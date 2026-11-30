"""Plate layouts: which wells hold which control or sample."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

from .plate import parse_well, well_name

CONTROL_ROLES = ("blank", "neg", "pos", "p10", "p1")
CONTROL_LABELS = {
    "blank": "Reagent blank",
    "neg": "Negative control",
    "pos": "Positive control",
    "p10": "Positive, 10 x LOD",
    "p1": "Positive at LOD",
}
CONTROL_SHORT = {"blank": "Blank", "neg": "Neg", "pos": "Pos", "p10": "P10", "p1": "P1"}


@dataclass
class Layout:
    """Wells of the run controls (all optional) and of each sample (in plate order)."""

    controls: dict[str, list[tuple[int, int]]]
    samples: list[tuple[str, list[tuple[int, int]]]]
    matrix: dict[str, str] = field(default_factory=dict)
    name: str = "custom"

    def validate(self) -> None:
        used: dict[tuple[int, int], str] = {}
        self.controls = {r: list(self.controls.get(r, [])) for r in CONTROL_ROLES}
        if not self.samples:
            raise ValueError(f"layout {self.name}: no sample wells")
        items = [(f"control {r}", w) for r, w in self.controls.items()] + list(self.samples)
        for label, wells in items:
            for w in wells:
                if w in used:
                    raise ValueError(
                        f"layout {self.name}: well {well_name(*w)} used by both {used[w]} and {label}"
                    )
                used[w] = label
        ids = [s for s, _ in self.samples]
        if len(ids) != len(set(ids)):
            raise ValueError(f"layout {self.name}: duplicate sample IDs")

    def rename(self, ids: list[str]) -> "Layout":
        """Return a copy with sample IDs replaced in plate order (blank lines keep the default)."""
        new = []
        for k, (sid, wells) in enumerate(self.samples):
            nid = ids[k].strip() if k < len(ids) and ids[k].strip() else sid
            new.append((nid, wells))
        out = Layout(dict(self.controls), new, {}, self.name)
        out.validate()
        return out


def anisakis_cl_elisa() -> Layout:
    """Default layout of the Anisakis simplex CL-S-ELISA protocol.

    Controls in duplicate across columns 1 and 2: Blank A1-A2, Neg B1-B2,
    P10 C1-C2, P1 D1-D2. Samples S1 to S44 in horizontal pairs, filling rows
    E to H of columns 1-2 and then each column pair from top to bottom
    (S1 = E1-E2, S5 = A3-A4, S44 = H11-H12).
    """
    controls = {
        role: [(r, 0), (r, 1)] for r, role in enumerate(("blank", "neg", "p10", "p1"))
    }
    samples = []
    for k in range(44):
        p = k + 4
        pair, row = divmod(p, 8)
        samples.append((f"S{k + 1}", [(row, 2 * pair), (row, 2 * pair + 1)]))
    lay = Layout(controls, samples, {}, "anisakis-cl-elisa")
    lay.validate()
    return lay


def _template(name: str, controls: list[str], replicates: int) -> Layout:
    """Controls in column 1 (or columns 1-2), one well each per replicate, from row A down; samples after them.

    Wells are filled down each column (or column pair, for duplicates), from left to right.
    """
    slots = []
    for col0 in range(0, 12, replicates):
        for row in range(8):
            slots.append([(row, col0 + k) for k in range(replicates)])
    ctl = {role: slots[i] for i, role in enumerate(controls)}
    samples = [(f"S{k + 1}", w) for k, w in enumerate(slots[len(controls):])]
    lay = Layout(ctl, samples, {}, name)
    lay.validate()
    return lay


def duplicates_template() -> Layout:
    """Blank A1-A2, negative control B1-B2, positive control C1-C2; samples S1 to S45 in horizontal pairs (S1 = D1-D2)."""
    return _template("duplicates", ["blank", "neg", "pos"], 2)


def singles_template() -> Layout:
    """Blank A1, negative control B1, positive control C1; samples S1 to S93 in single wells down the columns (S1 = D1)."""
    return _template("singles", ["blank", "neg", "pos"], 1)


TEMPLATES = {
    "anisakis": anisakis_cl_elisa,
    "duplicates": duplicates_template,
    "singles": singles_template,
}


def get_layout(arg: str) -> Layout:
    """A template by name (anisakis, duplicates, singles) or a layout table by path."""
    key = arg.strip().lower()
    if key in ("anisakis-cl-elisa", "default"):
        key = "anisakis"
    if key in TEMPLATES:
        return TEMPLATES[key]()
    return read_layout(arg)


def read_layout(path: str | Path) -> Layout:
    """Read a layout table with columns ``well``, ``role`` and, for samples, ``sample_id``.

    ``role`` is one of blank, neg, pos, p10, p1 or sample (every control is optional;
    ``positive`` and ``negative`` are accepted for pos and neg); an optional ``matrix`` column
    names the reference matrix of each sample. Wells not listed are ignored.
    """
    path = Path(path)
    controls: dict[str, list[tuple[int, int]]] = {r: [] for r in CONTROL_ROLES}
    order: list[str] = []
    wells: dict[str, list[tuple[int, int]]] = {}
    matrix: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8-sig") as fh:
        rdr = csv.DictReader(fh)
        cols = {c.strip().lower(): c for c in (rdr.fieldnames or [])}
        if "well" not in cols or "role" not in cols:
            raise ValueError(f"{path.name}: layout needs columns 'well' and 'role'")
        for row in rdr:
            w = parse_well(row[cols["well"]])
            role = row[cols["role"]].strip().lower()
            role = {"positive": "pos", "negative": "neg", "nc": "neg", "pc": "pos"}.get(role, role)
            if role in controls:
                controls[role].append(w)
            elif role == "sample":
                sid = row.get(cols.get("sample_id", ""), "") if "sample_id" in cols else ""
                sid = (sid or "").strip()
                if not sid:
                    raise ValueError(f"{path.name}: sample well {well_name(*w)} has no sample_id")
                if sid not in wells:
                    order.append(sid)
                    wells[sid] = []
                wells[sid].append(w)
                if "matrix" in cols and row[cols["matrix"]].strip():
                    matrix[sid] = row[cols["matrix"]].strip()
            elif role in {"", "empty", "none"}:
                continue
            else:
                raise ValueError(f"{path.name}: unknown role {role!r} in well {well_name(*w)}")
    lay = Layout(controls, [(s, wells[s]) for s in order], matrix, path.stem)
    lay.validate()
    return lay

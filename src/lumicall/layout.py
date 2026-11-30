"""Plate layouts: which wells hold which control or sample."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

from .plate import parse_well, well_name

CONTROL_ROLES = ("blank", "neg", "p10", "p1")
CONTROL_LABELS = {
    "blank": "Reagent blank",
    "neg": "Negative matrix",
    "p10": "Positive, 10 x LOD",
    "p1": "Positive at LOD",
}


@dataclass
class Layout:
    """Wells of the four run controls and of each sample (in plate order)."""

    controls: dict[str, list[tuple[int, int]]]
    samples: list[tuple[str, list[tuple[int, int]]]]
    matrix: dict[str, str] = field(default_factory=dict)
    name: str = "custom"

    def validate(self) -> None:
        used: dict[tuple[int, int], str] = {}
        for role in CONTROL_ROLES:
            if not self.controls.get(role):
                raise ValueError(f"layout {self.name}: no wells for control '{role}'")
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
        role: [(r, 0), (r, 1)] for r, role in enumerate(CONTROL_ROLES)
    }
    samples = []
    for k in range(44):
        p = k + 4
        pair, row = divmod(p, 8)
        samples.append((f"S{k + 1}", [(row, 2 * pair), (row, 2 * pair + 1)]))
    lay = Layout(controls, samples, {}, "anisakis-cl-elisa")
    lay.validate()
    return lay


def read_layout(path: str | Path) -> Layout:
    """Read a layout table with columns ``well``, ``role`` and, for samples, ``sample_id``.

    ``role`` is one of blank, neg, p10, p1 or sample; an optional ``matrix`` column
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

"""Reading 96-well plate readings.

Two inputs are accepted: a plate-shaped grid (rows A to H, twelve values each,
as exported by SkanIt, Gen5 or pasted from a spreadsheet) and a long table with
one row per well (columns ``well`` and ``rlu``, ``od``, ``signal`` or ``value``).
"""

from __future__ import annotations

import csv
import io
import re
from pathlib import Path

import numpy as np

ROWS = "ABCDEFGH"
N_ROWS, N_COLS = 8, 12

_WELL = re.compile(r"^\s*([A-Ha-h])\s*0?([1-9]|1[0-2])\s*$")


def well_name(row: int, col: int) -> str:
    """Return the well name for zero-based row and column, e.g. (0, 0) -> 'A1'."""
    return f"{ROWS[row]}{col + 1}"


def parse_well(name: str) -> tuple[int, int]:
    """Return zero-based (row, column) for a well name such as 'A1' or 'h12'."""
    m = _WELL.match(str(name))
    if not m:
        raise ValueError(f"not a 96-well name: {name!r}")
    return ROWS.index(m.group(1).upper()), int(m.group(2)) - 1


def _num(token: str) -> float:
    t = str(token).strip().replace(" ", "").replace(" ", "")
    if t == "":
        return float("nan")
    if "," in t and "." not in t:
        t = t.replace(",", ".")
    try:
        return float(t)
    except ValueError:
        return float("nan")


def sniff_delimiter(text: str) -> str:
    """Tab if present, else semicolon if present (decimal commas then stay intact), else comma."""
    sample = text[:8192]
    if "\t" in sample:
        return "\t"
    if ";" in sample:
        return ";"
    return ","


def _rows_from_text(text: str) -> list[list[str]]:
    return [r for r in csv.reader(io.StringIO(text), delimiter=sniff_delimiter(text))]


def _rows_from_xlsx(path: Path, sheet: str | int | None) -> list[list[str]]:
    try:
        import openpyxl
    except ImportError as exc:  # pragma: no cover - depends on optional extra
        raise ImportError("reading .xlsx needs openpyxl: pip install 'lumicall[xlsx]'") from exc
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet] if isinstance(sheet, str) else wb.worksheets[sheet or 0]
    return [["" if v is None else str(v) for v in row] for row in ws.iter_rows(values_only=True)]


def find_grids(rows: list[list[str]]) -> list[np.ndarray]:
    """Find every block of eight rows labelled A to H, each followed by twelve numbers."""
    grids: list[np.ndarray] = []
    i = 0
    while i < len(rows):
        block = []
        for k, letter in enumerate(ROWS):
            if i + k >= len(rows):
                break
            vals = _labelled_values(rows[i + k], letter)
            if vals is None:
                break
            block.append(vals)
        if len(block) == N_ROWS:
            grids.append(np.array(block, dtype=float))
            i += N_ROWS
        else:
            i += 1
    return grids


def _labelled_values(row: list[str], letter: str) -> list[float] | None:
    cells = [c for c in row]
    for j, c in enumerate(cells):
        if str(c).strip().upper() == letter:
            vals = [_num(x) for x in cells[j + 1 : j + 1 + N_COLS]]
            if len(vals) == N_COLS and any(np.isfinite(vals)):
                return vals
            return None
    return None


def read_plate(path: str | Path, block: int = 0, sheet: str | int | None = None) -> np.ndarray:
    """Read one 8 x 12 plate of RLU from a grid file (CSV, TSV, TXT, XLSX) or a long table.

    ``block`` selects the plate when a file holds several grids (for example two reads).
    Empty or non-numeric wells become NaN.
    """
    path = Path(path)
    if path.suffix.lower() in {".xlsx", ".xlsm"}:
        rows = _rows_from_xlsx(path, sheet)
    else:
        rows = _rows_from_text(path.read_text(encoding="utf-8-sig", errors="replace"))
    grids = find_grids(rows)
    if grids:
        if block >= len(grids):
            raise ValueError(f"{path.name}: found {len(grids)} plate grid(s), block {block} requested")
        return grids[block]
    return _long_to_grid(rows, path.name)


def _long_to_grid(rows: list[list[str]], name: str) -> np.ndarray:
    if not rows:
        raise ValueError(f"{name}: empty file")
    head = [h.strip().lower() for h in rows[0]]
    value_col = next((c for c in ("rlu", "od", "signal", "value") if c in head), None)
    if "well" not in head or value_col is None:
        raise ValueError(
            f"{name}: no plate grid (rows A to H with 12 values) and no long table "
            "with columns 'well' and 'rlu' (or 'od', 'signal', 'value') was found"
        )
    iw, iv = head.index("well"), head.index(value_col)
    grid = np.full((N_ROWS, N_COLS), np.nan)
    seen = set()
    for r in rows[1:]:
        if len(r) <= max(iw, iv) or not str(r[iw]).strip():
            continue
        rr, cc = parse_well(r[iw])
        if (rr, cc) in seen:
            raise ValueError(f"{name}: well {well_name(rr, cc)} appears twice")
        seen.add((rr, cc))
        grid[rr, cc] = _num(r[iv])
    return grid

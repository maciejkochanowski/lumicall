import numpy as np
import pytest

from lumicall.layout import anisakis_cl_elisa, read_layout
from lumicall.plate import parse_well, read_plate, well_name


def test_anisakis_layout_matches_protocol_calculator():
    lay = anisakis_cl_elisa()
    wells = [w for ws in lay.controls.values() for w in ws] + [w for _, ws in lay.samples for w in ws]
    assert len(wells) == 96 and len(set(wells)) == 96
    names = {sid: [well_name(*w) for w in ws] for sid, ws in lay.samples}
    assert names["S1"] == ["E1", "E2"]
    assert names["S4"] == ["H1", "H2"]
    assert names["S5"] == ["A3", "A4"]
    assert names["S44"] == ["H11", "H12"]
    assert [well_name(*w) for w in lay.controls["neg"]] == ["B1", "B2"]
    assert [well_name(*w) for w in lay.controls["p10"]] == ["C1", "C2"]


def test_parse_well():
    assert parse_well("a1") == (0, 0)
    assert parse_well("H12") == (7, 11)
    assert parse_well("B07") == (1, 6)
    with pytest.raises(ValueError):
        parse_well("I1")


def test_read_grid_and_long_and_blocks(tmp_path, example_paths):
    g = read_plate(example_paths["example_plate.tsv"])
    assert g.shape == (8, 12) and g[0, 0] == 14 and g[7, 11] == 25
    long = tmp_path / "long.csv"
    long.write_text("well,rlu\n" + "\n".join(f"{well_name(r, c)},{g[r, c]}" for r in range(8) for c in range(12)))
    assert np.array_equal(read_plate(long), g)
    two = tmp_path / "two.txt"
    txt = example_paths["example_plate.tsv"].read_text()
    two.write_text("Read 1\n" + txt + "\nRead 2\n" + txt.replace("1840", "1900"))
    assert read_plate(two, block=1)[2, 0] == 1900
    with pytest.raises(ValueError):
        read_plate(two, block=2)


def test_read_xlsx_with_decimal_commas(tmp_path, example_paths):
    openpyxl = pytest.importorskip("openpyxl")
    g = read_plate(example_paths["example_plate.tsv"])
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Luminoskan export"])
    ws.append([None] + list(range(1, 13)))
    for r, letter in enumerate("ABCDEFGH"):
        ws.append([letter] + [f"{v:.0f},5" for v in g[r]])
    p = tmp_path / "plate.xlsx"
    wb.save(p)
    assert np.allclose(read_plate(p), g + 0.5)


def test_custom_layout_rejects_reused_well(tmp_path):
    p = tmp_path / "lay.csv"
    p.write_text("well,role,sample_id\nA1,blank,\nA2,neg,\nA3,p10,\nA4,p1,\nA5,sample,X\nA5,sample,Y\n")
    with pytest.raises(ValueError, match="used by both"):
        read_layout(p)


def test_semicolon_grid_with_decimal_commas_everywhere(tmp_path):
    p = tmp_path / "plate.csv"
    lines = [";" + ";".join(str(i) for i in range(1, 13))]
    for r, letter in enumerate("ABCDEFGH"):
        lines.append(letter + ";" + ";".join(f"{r + 1},{c}" for c in range(12)))
    p.write_text("\n".join(lines))
    g = read_plate(p)
    assert g[0, 0] == 1.0 and g[7, 11] == 8.11

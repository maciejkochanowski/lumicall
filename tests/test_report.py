import hashlib
import json

import numpy as np

from lumicall import Settings, analyse_run, anisakis_cl_elisa, read_negatives, read_plate
from lumicall.report import write_outputs


def _run(example_paths, grid=None, **kw):
    ref = read_negatives(example_paths["example_negatives.txt"]).get(None)
    g = read_plate(example_paths["example_plate.tsv"]) if grid is None else grid
    lay = anisakis_cl_elisa()
    return analyse_run(g, lay, ref, Settings(**kw)), lay, g


def test_report_identifies_input_and_reference(tmp_path, example_paths):
    res, lay, g = _run(example_paths)
    src = example_paths["example_plate.tsv"]
    paths = write_outputs(res, lay, g, tmp_path / "r", source=src.name, source_path=src)
    html = paths["report"].read_text()
    digest = hashlib.sha256(src.read_bytes()).hexdigest()
    assert digest in html
    assert res.reference.fingerprint() in html
    assert html.count("<svg") == 2  # figure 1 and the quantile plot
    summ = json.loads(paths["summary"].read_text())
    assert summ["source_sha256"] == digest
    assert summ["reference_fingerprint"] == res.reference.fingerprint()


def test_reference_fingerprint_is_stable_and_sensitive(example_paths):
    a = read_negatives(example_paths["example_negatives.txt"]).get(None)
    b = read_negatives(example_paths["example_negatives.txt"]).get(None)
    assert a.fingerprint() == b.fingerprint()
    b.log_values[0] += 1e-9
    assert a.fingerprint() != b.fingerprint()


def test_rejected_run_report_lists_failed_checks(tmp_path, example_paths):
    g = read_plate(example_paths["example_plate.tsv"])
    g[0, 0] = 500  # blank above the cut-off
    res, lay, _ = _run(example_paths, grid=g)
    html = write_outputs(res, lay, g, tmp_path / "r")["report"].read_text()
    assert "Run rejected" in html and "Failed: Reagent blank" in html


def test_report_without_estimable_lod(tmp_path, example_paths):
    g = read_plate(example_paths["example_plate.tsv"])
    g[3, 0:2] = 20  # P1 below the negative control
    res, lay, _ = _run(example_paths, grid=g)
    assert not np.isfinite(res.info["lod"]["run_lod"])
    html = write_outputs(res, lay, g, tmp_path / "r")["report"].read_text()
    assert "not estimable" in html

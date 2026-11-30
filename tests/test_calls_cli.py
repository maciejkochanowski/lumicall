import math

import numpy as np
import pytest
from scipy import stats

from lumicall import Settings, analyse_run, anisakis_cl_elisa, read_negatives, read_plate
from lumicall.calls import benjamini_hochberg
from lumicall.cli import main
from lumicall.reference import MatrixReference
from lumicall.simulate import simulate_plate


def test_example_plate_reproduces_protocol_calculator(example_paths):
    ref = read_negatives(example_paths["example_negatives.txt"]).get(None)
    res = analyse_run(read_plate(example_paths["example_plate.tsv"]), anisakis_cl_elisa(), ref)
    assert res.run_ok
    prot = res.samples["protocol_call"].value_counts()
    assert (prot["Detected"], prot["Not detected"], prot["Retest"]) == (8, 34, 2)
    calls = res.samples.set_index("sample_id")["call"]
    assert calls["S26"] == "Retest" and calls["S34"] == "Retest"


def test_high_blank_rejects_run(example_paths):
    ref = read_negatives(example_paths["example_negatives.txt"]).get(None)
    g = read_plate(example_paths["example_plate.tsv"])
    g[0, 0] = 500
    res = analyse_run(g, anisakis_cl_elisa(), ref)
    assert not res.run_ok
    assert set(res.samples["call"]) == {"Run rejected"}


def test_bh_matches_scipy():
    p = np.random.default_rng(3).uniform(size=40) ** 2
    assert np.allclose(benjamini_hochberg(p), stats.false_discovery_control(p))


@pytest.mark.parametrize("slope", [1.0, 0.8])
def test_run_lod_recovers_noise_free_truth(slope):
    lay = anisakis_cl_elisa()
    g = simulate_plate(lay, np.random.default_rng(0), sigma=0.0, sd_r=0.0, slope=slope, net_at_lod=1.5)
    logs = np.log(np.linspace(20, 34, 30))
    ref = MatrixReference("m", logs, np.exp(logs))
    res = analyse_run(g, lay, ref, Settings(lod=0.5))
    lod = res.info["lod"]
    assert lod["slope"] == pytest.approx(slope, rel=1e-9)
    bg, k = 27.0, 1.5 * 27.0
    assert lod["run_lod"] == pytest.approx(0.5 * ((res.cutoff - bg) / k) ** (1 / slope), rel=1e-9)


def test_spiked_samples_are_detected_and_plate_fpr_is_controlled():
    lay = anisakis_cl_elisa()
    rng = np.random.default_rng(11)
    logs = np.log(rng.lognormal(math.log(27), 0.15, 30))
    ref = MatrixReference("m", logs, np.exp(logs))
    fp = accepted = 0
    for _ in range(300):
        g = simulate_plate(lay, rng, spiked={"S1": 2.0, "S2": 5.0})
        res = analyse_run(g, lay, ref, Settings(alpha=0.01, retest_z=0))
        if not res.run_ok:
            continue  # the negative-matrix control can exceed the cut-off by chance
        accepted += 1
        c = res.samples.set_index("sample_id")["call"]
        assert c["S1"] == "Detected" and c["S2"] == "Detected"
        fp += int((c.drop(["S1", "S2"]) == "Detected").sum())
    assert accepted >= 0.9 * 300
    # 42 true negatives per plate at alpha 0.01; one fixed reference set, so bound loosely
    assert fp / (42 * accepted) < 0.03


def test_cli_end_to_end(tmp_path, example_paths):
    ref = tmp_path / "ref.json"
    assert main(["reference", str(example_paths["example_negatives.txt"]), "--out", str(ref)]) == 0
    out = tmp_path / "rep"
    assert main(["run", str(example_paths["example_plate.tsv"]), "--reference", str(ref), "--out", str(out)]) == 0
    for f in ("samples.csv", "controls.csv", "summary.json", "report.html"):
        assert (out / f).stat().st_size > 0
    assert main(["run", str(tmp_path / "missing.tsv"), "--reference", str(ref)]) == 1


def test_large_reference_switches_calls_to_the_conformal_p_value(example_paths):
    rng = np.random.default_rng(5)
    small = read_negatives(example_paths["example_negatives.txt"]).get(None)
    # 149 log-normal negatives and one high one (70 RLU): the conformal cut-off is that value,
    # well above the model cut-off, so S26 (about 49 RLU) is called differently by the two rules
    logs = np.append(rng.normal(small.mean_log, small.sd_log, 149), math.log(70.0))
    big = MatrixReference("big", logs, np.exp(logs))
    res = analyse_run(read_plate(example_paths["example_plate.tsv"]), anisakis_cl_elisa(), big)
    assert res.info["decision_rule"] == "distribution-free"
    assert res.cutoff == pytest.approx(70.0)  # k = floor(0.01 * 151 - 1) = 0: the largest value
    assert res.info["model_cutoff"] < 45
    s26 = res.samples.set_index("sample_id").loc["S26"]
    assert s26["p_model"] < 0.01 and s26["call"] == "Not detected"
    assert "log-normal model would call this sample differently" in s26["note"]
    d = res.samples
    det = d["call"] == "Detected"
    assert det.sum() > 0 and (d.loc[det, "p_conformal"] <= 0.01).all() and (d.loc[det, "geo_mean"] > res.cutoff).all()
    nd = d["call"] == "Not detected"
    assert (d.loc[nd, "p_conformal"] > 0.01).all()
    assert np.allclose(d["q_bh"], benjamini_hochberg(d["p_conformal"].to_numpy()), equal_nan=True)

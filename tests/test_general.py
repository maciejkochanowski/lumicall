"""Assays other than the default protocol: lower-is-detected, linear scale, optional controls, templates."""

import json
import math

import numpy as np
import pytest
from scipy import stats

from lumicall.calls import Settings, analyse_run
from lumicall.cli import main
from lumicall.layout import Layout, duplicates_template, get_layout, read_layout, singles_template
from lumicall.plate import read_plate, well_name
from lumicall.reference import MatrixReference, read_negatives


def _ref(values, **kw):
    v = np.asarray(values, dtype=float)
    lv = np.log(v) if np.all(v > 0) else np.full(v.shape, np.nan)
    return MatrixReference("m", lv, v, **kw)


def _plate(rng, lay: Layout, neg_level, pos_level, sample_levels, sd):
    g = np.full((8, 12), np.nan)
    for role, level in (("blank", neg_level), ("neg", neg_level), ("pos", pos_level)):
        for r, c in lay.controls.get(role, []):
            g[r, c] = level * math.exp(rng.normal(0, sd))
    for (sid, wells), level in zip(lay.samples, sample_levels):
        for r, c in wells:
            g[r, c] = level * math.exp(rng.normal(0, sd))
    return g


def test_lower_direction_mirrors_reciprocal_signal():
    """On the log scale, 'lower is detected' on v must give the same calls and p-values as 'higher' on 1/v."""
    rng = np.random.default_rng(3)
    neg = np.exp(rng.normal(math.log(1000), 0.1, 40))
    lay = duplicates_template()
    levels = list(np.exp(rng.normal(math.log(1000), 0.1, 35))) + [300.0] * 5 + [700.0] * 5
    g = _plate(rng, lay, 1000.0, 200.0, levels, 0.02)
    lo = analyse_run(g, lay, _ref(neg), Settings(alpha=0.05, direction="lower"))
    hi = analyse_run(1 / g, lay, _ref(1 / neg), Settings(alpha=0.05, direction="higher"))
    assert lo.run_ok and hi.run_ok
    assert list(lo.samples["call"]) == list(hi.samples["call"])
    assert np.allclose(lo.samples["p_model"], hi.samples["p_model"])
    assert np.allclose(lo.samples["p_conformal"], hi.samples["p_conformal"])
    assert lo.cutoff == pytest.approx(1 / hi.cutoff)
    assert (lo.samples["call"].iloc[35:40] == "Detected").all()


def test_lower_direction_conformal_cutoff_is_smallest_negative():
    neg = np.linspace(500, 1500, 99)
    m = _ref(neg, direction="lower")
    assert m.distribution_free(0.01)
    assert m.cutoff(0.01) == pytest.approx(neg.min())
    # detected strictly below the smallest negative: p = 1/(n + 1)
    y = m.to_score(math.log(499.0), 499.0)
    assert float(m.p_conformal(y)) == pytest.approx(1 / 100)
    assert m.protocol_cutoff == pytest.approx(neg.mean() - 3 * neg.std(ddof=1))


def test_linear_scale_cutoff_matches_independent_t_limit():
    rng = np.random.default_rng(5)
    od = rng.normal(0.02, 0.015, 12)
    od[0] = -0.004  # blank-corrected absorbance can be negative
    m = _ref(od, scale="linear")
    n, mu, sd = od.size, od.mean(), od.std(ddof=1)
    expected = mu + stats.t.ppf(0.95, n - 1) * sd * math.sqrt(1 + 1 / n)
    assert m.cutoff(0.05) == pytest.approx(expected)
    with pytest.raises(ValueError, match="log scale cannot be used"):
        m.with_settings("log")


def test_linear_scale_is_shift_invariant():
    """Adding a constant to every reading (blank correction) moves the cut-off by it and changes no call."""
    rng = np.random.default_rng(11)
    neg = rng.normal(0.05, 0.02, 30)
    lay = duplicates_template()
    g = np.full((8, 12), np.nan)
    for role, lvl in (("blank", 0.0), ("neg", 0.05), ("pos", 1.2)):
        for r, c in lay.controls[role]:
            g[r, c] = lvl + rng.normal(0, 0.01)
    for k, (_, wells) in enumerate(lay.samples):
        lvl = 0.05 if k < 35 else 0.6
        for r, c in wells:
            g[r, c] = lvl + rng.normal(0, 0.02)
    s = Settings(alpha=0.05, scale="linear", unit="OD", cv_max=1e9)
    a = analyse_run(g, lay, _ref(neg), s)
    b = analyse_run(g + 0.3, lay, _ref(neg + 0.3), s)
    assert list(a.samples["call"]) == list(b.samples["call"])
    assert b.cutoff == pytest.approx(a.cutoff + 0.3)
    d = [g[w[0]] - g[w[1]] for _, w in lay.samples]
    s_r = 1.4826 * np.median(np.abs(d)) / math.sqrt(2)  # robust within-pair SD, linear scale
    assert a.info["repeatability_sd_log"] == pytest.approx(s_r)
    assert b.info["repeatability_sd_log"] == pytest.approx(s_r)
    assert a.info["decision_rule"] == "distribution-free"  # 30 negatives >= 19 at alpha 0.05
    assert (a.samples["call"].iloc[35:] == "Detected").all()


def test_templates_and_layout_without_controls(tmp_path):
    d = duplicates_template()
    assert [well_name(*w) for w in d.controls["pos"]] == ["C1", "C2"]
    assert len(d.samples) == 45 and [well_name(*w) for w in d.samples[0][1]] == ["D1", "D2"]
    s1 = singles_template()
    assert len(s1.samples) == 93 and [well_name(*w) for w in s1.samples[-1][1]] == ["H12"]
    assert get_layout("Anisakis").name == "anisakis-cl-elisa"

    p = tmp_path / "lay.csv"
    p.write_text("well,role,sample_id\n" + "".join(f"{r}{c},sample,X{r}{c}\n" for r in "AB" for c in range(1, 13)))
    lay = read_layout(p)
    rng = np.random.default_rng(2)
    g = np.full((8, 12), np.nan)
    g[:2, :] = np.exp(rng.normal(3, 0.1, (2, 12)))
    res = analyse_run(g, lay, _ref(np.exp(rng.normal(3, 0.1, 20))), Settings())
    assert res.checks == [] and res.run_ok
    assert "no negative, P1 and P10" in res.info["lod"]["note"]


def test_control_roles_pos_and_aliases(tmp_path):
    p = tmp_path / "lay.csv"
    p.write_text("well,role,sample_id\nA1,NC,\nA2,PC,\nB1,sample,s1\nB2,sample,s1\n")
    lay = read_layout(p)
    assert lay.controls["neg"] == [(0, 0)] and lay.controls["pos"] == [(0, 1)]


def test_negatives_and_long_table_with_od_columns(tmp_path):
    n = tmp_path / "neg.csv"
    n.write_text("sample_id,od1,od2\n" + "".join(f"n{k},{0.01 * k - 0.02:.3f},{0.01 * k - 0.015:.3f}\n" for k in range(10)))
    m = read_negatives(n).get(None)
    assert m.n == 10 and m.scale == "linear"
    assert m.raw_values[0] == pytest.approx(-0.0175)
    t = tmp_path / "plate.csv"
    t.write_text("well,od\nA1,0.5\nB3,-0.01\n")
    g = read_plate(t)
    assert g[0, 0] == 0.5 and g[1, 2] == -0.01


def test_cli_absorbance_assay(tmp_path):
    rng = np.random.default_rng(8)
    neg = tmp_path / "neg.txt"
    neg.write_text("\n".join(f"{v:.4f}" for v in rng.normal(0.04, 0.02, 25)))
    lay = duplicates_template()
    rows = ["well,od"]
    for role, lvl in (("blank", 0.0), ("neg", 0.04), ("pos", 1.5)):
        rows += [f"{well_name(r, c)},{lvl + rng.normal(0, 0.005):.4f}" for r, c in lay.controls[role]]
    for k, (_, wells) in enumerate(lay.samples):
        lvl = 0.9 if k < 5 else 0.04
        rows += [f"{well_name(r, c)},{lvl + rng.normal(0, 0.01):.4f}" for r, c in wells]
    plate = tmp_path / "plate.csv"
    plate.write_text("\n".join(rows) + "\n")
    out = tmp_path / "rep"
    code = main([
        "run", str(plate), "--reference", str(neg), "--layout", "duplicates", "--scale", "linear",
        "--unit", "OD", "--alpha", "0.05", "--out", str(out),
    ])
    assert code == 0
    summ = json.loads((out / "summary.json").read_text())
    assert summ["scale"] == "linear" and summ["unit"] == "OD"
    assert summ["counts"]["Detected"] == 5
    assert [c["check"] for c in summ["checks"]][:3] == [
        "Reagent blank: both wells below the cut-off",
        "Negative control: both wells below the cut-off",
        "Positive control above the cut-off",
    ]
    html = (out / "report.html").read_text()
    assert "OD" in html and "RLU" not in html and "run LOD, ng/mL" not in html
    # log scale is refused for these data, with a pointer to the linear scale
    assert main(["run", str(plate), "--reference", str(neg), "--layout", "duplicates", "--out", str(out)]) == 1


def test_lower_direction_does_not_check_the_reagent_blank():
    """In a competitive assay the reagent blank reads near zero; that must not reject the run."""
    rng = np.random.default_rng(4)
    lay = duplicates_template()
    g = _plate(rng, lay, 1.0, 0.2, [1.0] * 40 + [0.25] * 5, 0.03)
    for r, c in lay.controls["blank"]:
        g[r, c] = 0.001
    res = analyse_run(g, lay, _ref(np.exp(rng.normal(0, 0.05, 30))), Settings(alpha=0.05, direction="lower"))
    assert res.run_ok
    assert [t for t, _ in res.checks] == [
        "Negative control: both wells above the cut-off",
        "Positive control below the cut-off",
        "Positive control: duplicate CV <= 15%",
    ]
    assert (res.samples["call"].iloc[40:] == "Detected").all()

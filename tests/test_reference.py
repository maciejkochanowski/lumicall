import json
import math

import numpy as np
import pytest
from scipy import stats

from lumicall.reference import MatrixReference, Reference, read_negatives


def ref_from(logs):
    logs = np.asarray(logs, float)
    return MatrixReference("m", logs, np.exp(logs))


def test_frey_multiplier_n3():
    # Frey et al. 1998: n = 3, 95% upper prediction limit -> SD multiplier 3.372
    r = ref_from([0.1, 0.4, -0.2])
    assert r.multiplier(0.05) == pytest.approx(3.372, abs=5e-4)


def test_p_model_at_cutoff_equals_alpha():
    rng = np.random.default_rng(1)
    r = ref_from(rng.normal(3, 0.2, 12))
    for a in (0.05, 0.01, 0.001):
        assert float(r.p_model(r.model_log_cutoff(a))) == pytest.approx(a, rel=1e-10)
        assert r.log_cutoff(a) == r.model_log_cutoff(a)  # 12 negatives: too few for the conformal rule


def test_conformal_p_value_definition():
    r = ref_from([1.0, 2.0, 3.0, 4.0])
    assert np.allclose(r.p_conformal([0.0, 2.0, 2.5, 5.0]), [5 / 5, 4 / 5, 3 / 5, 1 / 5])
    assert r.conformal_floor == pytest.approx(0.2)


@pytest.mark.parametrize("n", [3, 5, 10, 30])
def test_model_p_value_is_calibrated_under_lognormal(n):
    # independent check: simulate reference sets and new negatives, count p <= alpha
    rng = np.random.default_rng(100 + n)
    reps, alpha, hits = 20000, 0.05, 0
    for _ in range(reps):
        logs = rng.normal(3.3, 0.3, n + 1)
        r = ref_from(logs[:n])
        hits += float(r.p_model(logs[n])) <= alpha
    rate = hits / reps
    se = math.sqrt(alpha * (1 - alpha) / reps)
    assert abs(rate - alpha) < 4 * se


def test_conformal_p_value_is_valid():
    rng = np.random.default_rng(7)
    n, reps = 9, 20000
    p = []
    for _ in range(reps):
        x = rng.standard_cauchy(n + 1)  # heavy tails: no normality needed
        p.append(float(MatrixReference("m", x[:n], x[:n]).p_conformal(x[n])))
    p = np.array(p)
    for k in (1, 2, 5):
        assert abs(np.mean(p <= k / (n + 1)) - k / (n + 1)) < 4 * math.sqrt(0.25 / reps)


@pytest.mark.parametrize("alpha, n_min", [(0.01, 99), (0.05, 19), (0.1, 9), (0.00135, 740)])
def test_rule_switches_where_the_conformal_p_value_can_reach_alpha(alpha, n_min):
    assert MatrixReference.min_n_distribution_free(alpha) == n_min
    below = ref_from(np.linspace(0, 1, n_min - 1))
    at = ref_from(np.linspace(0, 1, n_min))
    assert below.rule(alpha) == "log-normal model" and at.rule(alpha) == "distribution-free"
    assert below.conformal_floor > alpha >= at.conformal_floor - 1e-15


@pytest.mark.parametrize("n, alpha", [(99, 0.01), (100, 0.01), (199, 0.01), (250, 0.01), (40, 0.05)])
def test_conformal_cutoff_agrees_with_conformal_p_value_including_ties(n, alpha):
    # integer readings give ties; test every reference value and the midpoints between them
    rng = np.random.default_rng(n)
    r = ref_from(np.log(rng.integers(20, 60, n).astype(float)))
    c = r.log_cutoff(alpha)
    u = np.unique(r.log_values)
    ys = np.concatenate([u, (u[:-1] + u[1:]) / 2, [u[0] - 1, u[-1] + 1]])
    detected_by_p = r.p_decision(ys, alpha) <= alpha
    assert np.array_equal(detected_by_p, ys > c)
    assert c in set(r.log_values)


def test_distribution_free_rule_holds_alpha_under_heavy_tails():
    # ln values from a t distribution with 2 degrees of freedom: the exact false-positive
    # rate of each cut-off is computed from that distribution and averaged over reference sets
    rng = np.random.default_rng(11)
    n, alpha, reps = 99, 0.01, 4000
    fp_rule, fp_model = [], []
    for _ in range(reps):
        r = ref_from(stats.t.rvs(2, size=n, random_state=rng))
        fp_rule.append(stats.t.sf(r.log_cutoff(alpha), 2))
        fp_model.append(stats.t.sf(r.model_log_cutoff(alpha), 2))
    se = np.std(fp_rule) / math.sqrt(reps)
    assert abs(np.mean(fp_rule) - alpha) < 4 * se  # exact value is 1/(n + 1) = alpha
    assert np.mean(fp_model) > 1.5 * alpha  # control: the log-normal model fails on the same data


def test_read_negatives_table_with_matrices_and_duplicates(tmp_path):
    p = tmp_path / "neg.csv"
    p.write_text(
        "sample_id,matrix,rlu_1,rlu_2\n"
        + "\n".join(f"h{i},herring,{20 + i},{22 + i}" for i in range(5))
        + "\n"
        + "\n".join(f"s{i},salmon,{30 + i},{29 + i}" for i in range(4))
        + "\n"
    )
    ref = read_negatives(p)
    assert sorted(ref.matrices) == ["herring", "salmon"]
    h = ref.get("herring")
    assert h.n == 5
    assert h.log_values[0] == pytest.approx((math.log(20) + math.log(22)) / 2)
    assert h.raw_values[0] == pytest.approx(21)
    with pytest.raises(ValueError, match="several matrices"):
        ref.get(None)
    out = tmp_path / "ref.json"
    ref.save(out)
    back = Reference.load(out)
    assert np.allclose(back.get("salmon").log_values, ref.get("salmon").log_values)
    assert json.loads(out.read_text())["format"] == "lumicall-reference"


def test_protocol_cutoff_matches_calculator(example_paths):
    ref = read_negatives(example_paths["example_negatives.txt"])
    assert ref.get(None).protocol_cutoff == pytest.approx(39.6, abs=0.05)


def test_nonpositive_reference_needs_linear_scale(tmp_path):
    p = tmp_path / "neg.txt"
    p.write_text("10\n0\n12\n")
    m = read_negatives(p).get(None)
    assert m.scale == "linear"
    assert m.protocol_cutoff == pytest.approx(np.mean([10, 0, 12]) + 3 * np.std([10, 0, 12], ddof=1))
    with pytest.raises(ValueError, match="log scale cannot be used"):
        m.with_settings("log")


def test_one_value_per_line_with_decimal_commas(tmp_path):
    p = tmp_path / "neg.txt"
    p.write_text("RLU\n22,5\n25,1\n27\n24,4\n")
    assert np.allclose(read_negatives(p).get(None).raw_values, [22.5, 25.1, 27.0, 24.4])


def test_semicolon_table_with_decimal_commas(tmp_path):
    p = tmp_path / "neg.csv"
    p.write_text("sample_id;rlu_1;rlu_2\na;22,5;23,5\nb;25,0;26,0\nc;27,5;28,5\n")
    assert np.allclose(read_negatives(p).get(None).raw_values, [23.0, 25.5, 28.0])

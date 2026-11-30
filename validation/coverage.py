"""Per-sample false-positive rate of cut-off rules for new analyte-free samples.

Each scenario draws a reference set of n negative samples, computes the cut-off
with each rule, and evaluates the exact probability that a new negative sample
exceeds it (from the true distribution), averaged over reference sets.

Rules: protocol (arithmetic mean + 3 SD of raw RLU, nominal 0.135%), Frey 95%
on raw RLU, and lumicall's log-scale t prediction limit at alpha = 0.01 and 0.05: the
rule lumicall uses when the reference has fewer than 1/alpha - 1 negatives. With more it
uses the conformal p-value, whose rate is exact for any distribution (validation/kemis.py).
Run: python validation/coverage.py  (seeded; takes about a minute)
"""

import math

import numpy as np
from scipy import stats

from lumicall.reference import MatrixReference

REPS = 4000
rng = np.random.default_rng(20261130)


def exceed_prob(scenario, mu, sig, c):
    if scenario == "lognormal":
        return stats.norm.sf((math.log(c) - mu) / sig) if c > 0 else 1.0
    # normal on the raw scale with mean exp(mu) and CV sig
    m = math.exp(mu)
    return stats.norm.sf((c - m) / (sig * m))


def draw(scenario, mu, sig, n):
    if scenario == "lognormal":
        return np.exp(rng.normal(mu, sig, n))
    m = math.exp(mu)
    x = rng.normal(m, sig * m, n)
    return np.clip(x, 1e-6, None)


rows = []
for scenario in ("lognormal", "normal raw"):
    for sig in (0.15, 0.3, 0.6):
        if scenario == "normal raw" and sig > 0.3:
            continue
        for n in (5, 10, 30, 60):
            acc = {k: 0.0 for k in ("protocol", "frey95", "lum01", "lum05")}
            for _ in range(REPS):
                x = draw(scenario, math.log(27), sig, n)
                ref = MatrixReference("m", np.log(x), x)
                k95 = stats.t.ppf(0.95, n - 1) * math.sqrt(1 + 1 / n)
                cuts = {
                    "protocol": x.mean() + 3 * x.std(ddof=1),
                    "frey95": x.mean() + k95 * x.std(ddof=1),
                    "lum01": math.exp(ref.model_log_cutoff(0.01)),
                    "lum05": math.exp(ref.model_log_cutoff(0.05)),
                }
                for k, c in cuts.items():
                    acc[k] += exceed_prob(scenario, math.log(27), sig, c)
            rows.append((scenario, sig, n, *(100 * acc[k] / REPS for k in acc)))

print("| Negatives | SD of ln RLU or CV | n | mean + 3 SD (nominal 0.135%) | Frey 95% raw | lumicall alpha 1% | lumicall alpha 5% |")
print("| --- | --- | --- | --- | --- | --- | --- |")
for r in rows:
    print(f"| {r[0]} | {r[1]:.2f} | {r[2]} | {r[3]:.2f}% | {r[4]:.2f}% | {r[5]:.2f}% | {r[6]:.2f}% |")

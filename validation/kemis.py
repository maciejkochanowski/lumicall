"""False-positive control on real negative distributions (two SARS-CoV-2 IgG ELISAs).

Data: validation/data/kemis_elisa_od.csv (627 negative and 347 positive sera, two assays;
source and licence in validation/data/README.md). Run: python validation/kemis.py
(seeded; about ten minutes). Output: validation/kemis_results.md.

1. Tail of the negatives. If the ln values were normal, the share of negatives above
   mean + z(1 - alpha) SD would be alpha. Counted directly, with an exact binomial interval;
   this is the false-positive rate of the log-normal rule with a very large reference.

2. Reference sets of n negatives drawn at random; the false-positive rate is the share of
   the other negatives called detected, sensitivity the share of positives called detected,
   both averaged over reference sets. The interval treats the 627 negatives as a sample
   from the assay's population: each negative's rate of being called detected (over the
   reference sets that left it out) is averaged, with a normal interval from its SD. Rules:
     lumicall 0.1  log-normal t prediction limit for every n
     lumicall 0.2  conformal p-value when n >= 1/alpha - 1, otherwise as 0.1
     Box-Cox (ML), Box-Cox (averaged): candidates for small references, specified before
       they were run, with KWTRP as the development assay and InBios as the confirmation
       assay. Selection rule fixed in advance: among candidates whose mean false-positive
       rate on KWTRP is at most alpha for n = 5, 10 and 30 and alpha = 1% and 0.135%, take
       the one with the highest sensitivity at n = 30, alpha = 1%.
     Box-Cox (ML): lambda in [-1, 1] by maximum likelihood, t prediction limit on that scale.
     Box-Cox (averaged): the t predictive tail averaged over lambda in [-1, 1] with weights
       proportional to S(lambda)^(-(n-1)/2), S the residual sum of squares of the
       Jacobian-normalised transform (Box and Cox 1964, uniform prior on lambda); each
       transform's predictive is truncated to its range.

3. Reference from one cohort, routine negatives from another: whether a reference drawn
   from a different population of negatives keeps the rate.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from lumicall.reference import MatrixReference

HERE = Path(__file__).resolve().parent
REPS = 2000
SEED = 20261130
ASSAYS = (("kwtrp_od", "KWTRP in-house"), ("inbios_od", "InBios"))
DONORS, SURVEY = "Adult, Coastal Kenya blood donors, 2018", "Adult cross-sectional survey, 2018"


# ---------------------------------------------------------------- Box-Cox candidates
GRID = np.linspace(-1, 1, 81)


def _bc(x, lam):
    lx = np.log(np.asarray(x, float))
    lam = np.asarray(lam, float)[:, None]
    safe = np.where(lam == 0, 1.0, lam)
    return np.where(lam == 0, lx, np.expm1(lam * lx) / safe)


class BoxCox:
    def __init__(self, x, average: bool):
        x = np.asarray(x, float)
        n = x.size
        self.df = n - 1
        g = _bc(x, GRID)
        self.m, s = g.mean(1), g.std(1, ddof=1)
        log_s = 2 * np.log(s) + math.log(n - 1) - 2 * (GRID - 1) * np.log(x).mean()
        lw = -(n - 1) / 2 * log_s
        w = np.exp(lw - lw.max()) if average else (lw == lw.max()).astype(float)
        self.w = w / w.sum()
        self.sc = s * math.sqrt(1 + 1 / n)
        bound = -1 / np.where(GRID == 0, np.inf, GRID)
        zb = (bound - self.m) / self.sc
        self.sf_hi = np.where(GRID < 0, stats.t.sf(zb, self.df), 0.0)  # mass above the range (lambda < 0)
        self.sf_lo = np.where(GRID > 0, stats.t.sf(zb, self.df), 1.0)  # mass above the lower end (lambda > 0)
        self.top = np.where(GRID < 0, bound, np.inf)

    def tail(self, c: float) -> float:
        g = _bc([c], GRID)[:, 0]
        p = (stats.t.sf((g - self.m) / self.sc, self.df) - self.sf_hi) / (self.sf_lo - self.sf_hi)
        p = np.where(g >= self.top, 0.0, np.clip(p, 0, 1))
        return float(self.w @ p)

    def cutoff(self, alpha: float) -> float:
        lo, hi = -60.0, 5.0
        while self.tail(math.exp(hi)) > alpha:
            hi += 5
            if hi > 700:
                return math.inf
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if self.tail(math.exp(mid)) > alpha else (lo, mid)
        return math.exp(hi)


# ---------------------------------------------------------------- rules
def ref_of(x) -> MatrixReference:
    return MatrixReference("m", np.log(x), np.asarray(x, float))


def detect(rule: str, ref_x, alpha: float, y) -> np.ndarray:
    """Boolean calls for values y (single readings) under a rule fitted to reference values ref_x."""
    y = np.asarray(y, float)
    if rule == "lumicall 0.1":
        return ref_of(ref_x).p_model(np.log(y)) <= alpha
    if rule == "lumicall 0.2":
        return ref_of(ref_x).p_decision(np.log(y), alpha) <= alpha
    if rule.startswith("Box-Cox"):
        return y > BoxCox(ref_x, average=rule.endswith("(averaged)")).cutoff(alpha)
    raise ValueError(rule)


def split_eval(neg, pos, n, alpha, rules, rng):
    N = neg.size
    hit = {r: np.zeros(N) for r in rules}
    held = np.zeros(N)
    fp = {r: [] for r in rules}
    sens = {r: [] for r in rules}
    for _ in range(REPS):
        idx = rng.choice(N, n, replace=False)
        mask = np.ones(N, bool)
        mask[idx] = False
        held += mask
        for r in rules:
            d_neg = detect(r, neg[idx], alpha, neg) & mask
            hit[r] += d_neg
            fp[r].append(d_neg.sum() / mask.sum())
            sens[r].append(detect(r, neg[idx], alpha, pos).mean())
    out = {}
    for r in rules:
        rate = hit[r] / held
        m = float(np.mean(fp[r]))
        half = 1.96 * rate.std(ddof=1) / math.sqrt(N)
        out[r] = (100 * m, 100 * max(m - half, 0.0), 100 * (m + half), 100 * float(np.mean(sens[r])))
    return out


def main() -> None:
    d = pd.read_csv(HERE / "data" / "kemis_elisa_od.csv")
    rng = np.random.default_rng(SEED)
    lines = ["# False-positive control on two SARS-CoV-2 IgG ELISAs (KEMIS data)", "",
             "Generated by `validation/kemis.py`; numbers are percentages unless stated.", ""]

    lines += ["## 1. Tail of the negatives", "",
              "| assay | negatives | skewness of ln (SE) | alpha | above mean + z SD (expected) | share (exact 95% CI) |",
              "| --- | --- | --- | --- | --- | --- |"]
    for col, name in ASSAYS:
        x = np.log(d.loc[d.status == "negative", col].to_numpy())
        z = (x - x.mean()) / x.std(ddof=1)
        sk, se = stats.skew(x, bias=False), math.sqrt(6 * x.size * (x.size - 1) / ((x.size - 2) * (x.size + 1) * (x.size + 3)))
        for a in (0.01, 0.00135):
            k = int(np.sum(z > stats.norm.ppf(1 - a)))
            ci = stats.binomtest(k, x.size).proportion_ci()
            lines.append(f"| {name} | {x.size} | {sk:.2f} ({se:.2f}) | {100 * a:g} | {k} ({a * x.size:.1f}) | "
                         f"{100 * k / x.size:.2f} ({100 * ci.low:.2f} to {100 * ci.high:.2f}) |")

    lines += ["", "## 2. Random reference sets", "",
              f"{REPS} reference sets per row. FP: false-positive rate among the other negatives (95% interval over negatives). "
              "Sens: share of the 347 positives detected.", "",
              "| assay | n | alpha | rule | FP mean (95% interval) | sens |", "| --- | --- | --- | --- | --- | --- |"]
    designs = [(n, 0.01) for n in (5, 10, 30, 99, 199)] + [(n, 0.00135) for n in (5, 10, 30)]
    for col, name in ASSAYS:
        neg = d.loc[d.status == "negative", col].to_numpy()
        pos = d.loc[d.status == "positive", col].to_numpy()
        for n, a in designs:
            rules = ["lumicall 0.1", "lumicall 0.2"] if n >= 99 else ["lumicall 0.1", "Box-Cox (ML)", "Box-Cox (averaged)"]
            res = split_eval(neg, pos, n, a, rules, rng)
            for r, (m, lo, hi, s) in res.items():
                lines.append(f"| {name} | {n} | {100 * a:g} | {r} | {m:.2f} ({lo:.2f} to {hi:.2f}) | {s:.1f} |")
            print(name, n, a, "done", flush=True)
    lines += ["", "For n below 99 at alpha 1% (below 740 at 0.135%) lumicall 0.2 is identical to 0.1, so only 0.1 is listed."]

    lines += ["", "## 3. Reference from one cohort, routine negatives from another", "",
              "| assay | reference cohort (n) | tested on | rule | FP mean |", "| --- | --- | --- | --- | --- |"]
    for col, name in ASSAYS:
        a_ = d.loc[(d.status == "negative") & (d.cohort == DONORS), col].to_numpy()
        b_ = d.loc[(d.status == "negative") & (d.cohort == SURVEY), col].to_numpy()
        for ref_pool, test, rlab, tlab in ((a_, b_, "blood donors", "survey"), (b_, a_, "survey", "blood donors")):
            for n in (30, 99):
                rules = ["lumicall 0.1"] + (["lumicall 0.2"] if n >= 99 else [])
                acc = {r: [] for r in rules}
                for _ in range(REPS):
                    ref_x = rng.choice(ref_pool, n, replace=False)
                    for r in rules:
                        acc[r].append(detect(r, ref_x, 0.01, test).mean())
                for r in rules:
                    lines.append(f"| {name} | {rlab} ({n}) | {tlab} | {r} | {100 * np.mean(acc[r]):.2f} |")
    lines += ["", "alpha = 1% throughout section 3."]
    (HERE / "kemis_results.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

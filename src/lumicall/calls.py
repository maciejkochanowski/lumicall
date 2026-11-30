"""Run acceptance, per-sample calls and the run-specific detection limit."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .layout import CONTROL_LABELS, CONTROL_ROLES, Layout
from .plate import well_name
from .reference import MatrixReference

DETECTED = "Detected"
NOT_DETECTED = "Not detected"
RETEST = "Retest"
REJECTED = "Run rejected"
NO_DATA = "No data"


@dataclass
class Settings:
    alpha: float = 0.01
    lod: float = 0.5  # validated limit of detection, ng/mL (P1 = LOD, P10 = 10 x LOD)
    lod_unit: str = "ng/mL"
    cv_max: float = 15.0  # duplicate CV (%) allowed for P10 and for positive samples
    retest_z: float = 1.96  # half-width of the retest zone in standard errors; 0 switches it off
    repeatability_cv: float | None = None  # within-pair CV (%) from a precision study; None = estimate from plate


@dataclass
class RunResult:
    settings: Settings
    matrix: str
    cutoff: float
    protocol_cutoff: float
    checks: list[tuple[str, bool]]
    run_ok: bool
    p1_above: bool
    controls: pd.DataFrame
    samples: pd.DataFrame
    info: dict = field(default_factory=dict)
    reference: MatrixReference | None = None


def cv_percent(values) -> float:
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size < 2 or v.mean() <= 0:
        return float("nan")
    return float(v.std(ddof=1) / v.mean() * 100)


def _wells(grid: np.ndarray, wells) -> np.ndarray:
    return np.array([grid[r, c] for r, c in wells], dtype=float)


def _log_summary(v: np.ndarray) -> float:
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float("nan")
    if np.any(v <= 0):
        return float("-inf")
    return float(np.log(v).mean())


def benjamini_hochberg(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (q-values); NaN entries stay NaN."""
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = pv.size
    if m == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def repeatability_sd(grid: np.ndarray, layout: Layout) -> tuple[float, int]:
    """Robust within-pair SD of ln(RLU) from the sample duplicates on this plate.

    For a pair difference d = ln a - ln b with independent errors of SD s,
    median |d| = 0.6745 * sqrt(2) * s, so s = 1.4826 * median|d| / sqrt(2).
    """
    d = []
    for _, wells in layout.samples:
        v = _wells(grid, wells)
        if v.size == 2 and np.all(np.isfinite(v)) and np.all(v > 0):
            d.append(math.log(v[0]) - math.log(v[1]))
    if len(d) < 8:
        return float("nan"), len(d)
    return float(1.4826 * np.median(np.abs(d)) / math.sqrt(2)), len(d)


def run_lod(controls: pd.DataFrame, cutoff: float, lod: float) -> dict:
    """Concentration whose expected signal equals the decision cut-off in this run.

    Net signals above the negative-matrix control are assumed linear on log-log
    scales between P1 (= LOD) and P10 (= 10 x LOD):
    ln(net) = a + b ln(c), with b estimated from the two controls.
    """
    g = controls.set_index("role")["geo_mean"]
    bg, y1, y10 = g.get("neg"), g.get("p1"), g.get("p10")
    out = {"background": bg, "slope": float("nan"), "run_lod": float("nan"), "note": ""}
    if not all(np.isfinite([bg, y1, y10])):
        out["note"] = "controls missing"
        return out
    n1, n10, nc = y1 - bg, y10 - bg, cutoff - bg
    if n1 <= 0 or n10 <= n1:
        out["note"] = "P1 not above the negative control, or P10 not above P1; run LOD not estimable"
        return out
    if nc <= 0:
        out["note"] = "cut-off not above the negative control; run LOD not estimable"
        return out
    b = math.log(n10 / n1) / math.log(10.0)
    out.update({"p1": y1, "p10": y10, "net_p1": n1, "net_p10": n10, "net_cutoff": nc})
    out["slope"] = b
    out["run_lod"] = lod * (nc / n1) ** (1.0 / b)
    if not 0.5 <= b <= 1.5:
        out["note"] = f"log-log slope {b:.2f} outside 0.5 to 1.5; check P1 and P10"
    return out


def analyse_run(grid: np.ndarray, layout: Layout, ref: MatrixReference, settings: Settings | None = None) -> RunResult:
    s = settings or Settings()
    cut = ref.cutoff(s.alpha)
    pcut = ref.protocol_cutoff

    # --- controls and run acceptance -------------------------------------------------
    crow = []
    for role in CONTROL_ROLES:
        wells = layout.controls[role]
        v = _wells(grid, wells)
        ls = _log_summary(v)
        crow.append(
            {
                "role": role,
                "control": CONTROL_LABELS[role],
                "wells": ", ".join(well_name(*w) for w in wells),
                "rlu": ", ".join(_fmt(x) for x in v),
                "mean": float(np.nanmean(v)) if np.any(np.isfinite(v)) else float("nan"),
                "geo_mean": float(math.exp(ls)) if np.isfinite(ls) else (0.0 if ls == float("-inf") else float("nan")),
                "cv_percent": cv_percent(v),
                "_v": v,
            }
        )
    ctl = pd.DataFrame(crow)
    by = {r["role"]: r for r in crow}

    def acceptance(c: float) -> tuple[list[tuple[str, bool]], bool, bool]:
        ch = [
            ("Reagent blank: both wells below the cut-off", bool(np.all(by["blank"]["_v"] <= c))),
            ("Negative matrix: both wells below the cut-off", bool(np.all(by["neg"]["_v"] <= c))),
            ("Positive control 10 x LOD above the cut-off", bool(by["p10"]["mean"] > c)),
            (f"Positive control 10 x LOD: duplicate CV <= {s.cv_max:g}%", bool(by["p10"]["cv_percent"] <= s.cv_max)),
        ]
        return ch, all(ok for _, ok in ch), bool(by["p1"]["mean"] > c)

    checks, run_ok, p1_above = acceptance(cut)
    _, run_ok_protocol, _ = acceptance(pcut)
    ctl = ctl.drop(columns="_v")

    # --- repeatability for the retest zone ------------------------------------------
    if s.repeatability_cv is not None:
        s_r = math.sqrt(math.log(1 + (s.repeatability_cv / 100) ** 2))
        s_r_source = f"precision study, CV {s.repeatability_cv:g}%"
        n_pairs = None
    else:
        s_r, n_pairs = repeatability_sd(grid, layout)
        s_r_source = f"plate duplicates ({n_pairs} pairs, robust)"

    # --- samples --------------------------------------------------------------------
    rows = []
    for sid, wells in layout.samples:
        v = _wells(grid, wells)
        finite = v[np.isfinite(v)]
        y = _log_summary(v)
        rows.append(
            {
                "sample_id": sid,
                "wells": ", ".join(well_name(*w) for w in wells),
                "rlu": ", ".join(_fmt(x) for x in v),
                "n_wells": int(finite.size),
                "geo_mean": float(math.exp(y)) if np.isfinite(y) else (0.0 if y == float("-inf") else float("nan")),
                "mean": float(finite.mean()) if finite.size else float("nan"),
                "cv_percent": cv_percent(v),
                "ratio_to_cutoff": (math.exp(y) / cut) if np.isfinite(y) else (0.0 if y == float("-inf") else float("nan")),
                "_y": y,
                "_v": v,
            }
        )
    df = pd.DataFrame(rows)
    y = df["_y"].to_numpy(dtype=float)
    has = np.isfinite(y) | (y == -np.inf)
    p_mod = np.where(has, ref.p_model(np.where(has, y, 0.0)), np.nan)
    p_mod = np.where(y == -np.inf, 1.0, p_mod)
    p_conf = np.where(has, ref.p_conformal(np.where(np.isfinite(y), y, -1e300)), np.nan)
    df["p_model"] = p_mod
    df["p_conformal"] = p_conf
    free = ref.distribution_free(s.alpha)
    p_dec = p_conf if free else p_mod
    df["q_bh"] = benjamini_hochberg(p_dec)
    lc = math.log(cut)
    calls, reasons, prot_calls = [], [], []
    for i, r in df.iterrows():
        v = r["_v"]
        fin = v[np.isfinite(v)]
        note = []
        if fin.size == 0:
            call = NO_DATA
        elif not run_ok:
            call = REJECTED
        elif np.any(fin > cut) and np.any(fin <= cut):
            call, note = RETEST, ["wells on opposite sides of the cut-off"]
        elif (
            s.retest_z > 0
            and np.isfinite(s_r)
            and np.isfinite(r["_y"])
            and abs(r["_y"] - lc) < s.retest_z * s_r / math.sqrt(fin.size)
        ):
            call, note = RETEST, ["within the repeatability zone around the cut-off"]
        elif p_dec[i] <= s.alpha:
            if np.isfinite(r["cv_percent"]) and r["cv_percent"] > s.cv_max:
                call, note = RETEST, [f"duplicate CV {r['cv_percent']:.1f}%"]
            else:
                call = DETECTED
        else:
            call = NOT_DETECTED
        if np.any(fin <= 0):
            note.append("a well at or below the reader floor")
        if free and call in (DETECTED, NOT_DETECTED) and (r["p_conformal"] <= s.alpha) != (r["p_model"] <= s.alpha):
            note.append("the log-normal model would call this sample differently")
        calls.append(call)
        reasons.append("; ".join(note))
        prot_calls.append(_protocol_call(fin, pcut, s.cv_max, run_ok_protocol))
    df["call"] = calls
    df["note"] = reasons
    df["protocol_call"] = prot_calls
    df["changed_vs_protocol"] = [
        (a in (DETECTED, NOT_DETECTED, RETEST)) and (b in (DETECTED, NOT_DETECTED, RETEST)) and a != b
        for a, b in zip(df["call"], df["protocol_call"])
    ]
    df = df.drop(columns=["_y", "_v"])

    n_data = int((df["call"] != NO_DATA).sum())
    info = {
        "alpha": s.alpha,
        "decision_rule": ref.rule(s.alpha),
        "min_n_distribution_free": ref.min_n_distribution_free(s.alpha),
        "model_cutoff": math.exp(ref.model_log_cutoff(s.alpha)),
        "multiplier_log_sd": ref.multiplier(s.alpha),
        "expected_false_positives_max": s.alpha * n_data,
        "samples_with_data": n_data,
        "conformal_informative": free,
        "conformal_floor": ref.conformal_floor,
        "repeatability_sd_log": s_r,
        "repeatability_source": s_r_source,
        "run_ok_protocol": run_ok_protocol,
        "lod": run_lod(ctl, cut, s.lod),
        "reference": ref.diagnostics(),
    }
    return RunResult(s, ref.name, cut, pcut, checks, run_ok, p1_above, ctl, df, info, ref)


def _protocol_call(v: np.ndarray, c: float, cv_max: float, run_ok: bool) -> str:
    """Call of the protocol calculator: arithmetic mean against mean + 3 SD of raw negatives."""
    if v.size == 0:
        return NO_DATA
    if not run_ok:
        return REJECTED
    if np.any(v > c) and np.any(v <= c):
        return RETEST
    m = v.mean()
    if m > c and cv_percent(v) > cv_max:
        return RETEST
    return DETECTED if m > c else NOT_DETECTED


def _fmt(x: float) -> str:
    if not np.isfinite(x):
        return "NA"
    return f"{x:.0f}" if abs(x) >= 100 else f"{x:.3g}"

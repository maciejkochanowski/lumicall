"""Static SVG figures for the run report (no plotting library needed)."""

from __future__ import annotations

import html
import math

import numpy as np
from scipy import stats

from .calls import DETECTED, NO_DATA, RETEST, RunResult
from .layout import CONTROL_SHORT

INK = "#1d1d1f"
MUTE = "#6b6b70"
RULE = "#d9d9dd"
SOFT = "#ececef"
ACC = "#2a5bd7"
ACC_SOFT = "#dfe7fa"


def _fmt_rlu(v: float) -> str:
    if v < 0:
        return "\u2212" + _fmt_rlu(-v)
    if v == 0:
        return "0"
    if v >= 1000:
        return f"{v:,.0f}".replace(",", " ")
    if v >= 10:
        return f"{v:.0f}"
    return f"{v:.2g}"


def _fmt_cut(v: float) -> str:
    """Three significant digits, so close cut-offs stay distinguishable (39.2 vs 39.6)."""
    return f"{v:,.3g}".replace(",", "\u202f").replace("-", "\u2212") if abs(v) < 1000 else _fmt_rlu(v)


def _fmt_lin(v: float) -> str:
    """Three significant digits with a typographic minus, for linear-scale axes."""
    return f"{v:.3g}".replace("-", "\u2212")


def _lin_ticks(lo: float, hi: float) -> list[float]:
    """About five round tick values inside [lo, hi]."""
    span = hi - lo
    step = 10 ** math.floor(math.log10(span / 5))
    for m in (1, 2, 5, 10):
        if span / (m * step) <= 6:
            step *= m
            break
    first = math.ceil(lo / step) * step
    return [round(first + k * step, 12) for k in range(int((hi - first) / step) + 1)]


def _log_ticks(lo: float, hi: float) -> list[float]:
    """Tick values 1, 2, 5 x 10^k inside [lo, hi] (in RLU)."""
    out = []
    for k in range(math.floor(math.log10(lo)) - 1, math.ceil(math.log10(hi)) + 1):
        for m in (1, 2, 5):
            v = m * 10**k
            if lo <= v <= hi:
                out.append(v)
    if len(out) > 9:  # keep decades only on wide ranges
        out = [v for v in out if math.isclose(v / 10 ** math.floor(math.log10(v)), 1.0)]
    return out


def _jitter(i: int, n: int, half: float) -> float:
    """Deterministic spread inside a band (golden-ratio sequence)."""
    if n <= 1:
        return 0.0
    return ((i * 0.6180339887) % 1.0 - 0.5) * 2 * half


def strip_plot(res: RunResult) -> str:
    """Each sample and control against the reference negatives, the cut-off and the conventional rule."""
    ref = res.reference
    log_scale = res.settings.scale == "log"
    unit = html.escape(res.settings.unit)
    df = res.samples[res.samples["call"] != NO_DATA]
    ctl = res.controls
    W, left, right = 980, 150, 30
    band, gap, top = 64, 14, 62
    rows = [("Reference negatives", f"n = {ref.n}"), ("Samples", f"n = {len(df)}"), ("Controls", "")]
    H = top + len(rows) * band + (len(rows) - 1) * gap + 52

    ctl_col = "geo_mean" if log_scale else "mean"
    ref_vals = np.sort(np.exp(ref.log_values) if log_scale else ref.raw_values)
    pts = list(ref_vals) + list(df["summary"]) + list(ctl[ctl_col]) + [res.cutoff, res.protocol_cutoff]
    pts = [v for v in pts if np.isfinite(v) and (v > 0 or not log_scale)]
    if log_scale:
        lo, hi = min(pts) / 1.25, max(pts) * 1.25
        llo, lhi = math.log10(lo), math.log10(hi)
    else:
        pad = (max(pts) - min(pts)) * 0.06 or 1.0
        lo, hi = min(pts) - pad, max(pts) + pad
        llo, lhi = lo, hi

    def X(v: float) -> float:
        t = math.log10(max(v, lo)) if log_scale else min(max(v, lo), hi)
        return left + (t - llo) / (lhi - llo) * (W - left - right)

    def band_y(k: int) -> float:
        return top + k * (band + gap)

    out = [
        f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" aria-label="Samples and controls against the reference negatives and the cut-off" '
        f'font-family="system-ui,-apple-system,Segoe UI,Roboto,sans-serif" font-size="12">'
    ]
    # bands
    for k, (name, sub) in enumerate(rows):
        y0 = band_y(k)
        out.append(f'<rect x="{left}" y="{y0}" width="{W - left - right}" height="{band}" fill="#f7f7f8" stroke="none"/>')
        out.append(f'<text x="{left - 12}" y="{y0 + band / 2 - 2}" text-anchor="end" fill="{INK}" font-weight="600">{name}</text>')
        if sub:
            out.append(f'<text x="{left - 12}" y="{y0 + band / 2 + 14}" text-anchor="end" fill="{MUTE}" font-size="11">{sub}</text>')
    y_end = band_y(len(rows) - 1) + band

    # retest zone
    s_r = res.info.get("repeatability_sd_log", float("nan"))
    z = res.settings.retest_z
    if z > 0 and np.isfinite(s_r):
        lc = ref.log_cutoff(res.settings.alpha)
        a, b = sorted((ref.to_signal(lc - z * s_r / math.sqrt(2)), ref.to_signal(lc + z * s_r / math.sqrt(2))))
        out.append(f'<rect x="{X(a):.1f}" y="{top}" width="{max(X(b) - X(a), 1):.1f}" height="{y_end - top}" fill="{ACC_SOFT}" opacity="0.8"/>')

    # axis and ticks
    ax = y_end + 8
    out.append(f'<line x1="{left}" x2="{W - right}" y1="{ax}" y2="{ax}" stroke="{MUTE}" stroke-width="1"/>')
    for t in _log_ticks(lo, hi) if log_scale else _lin_ticks(lo, hi):
        x = X(t)
        out.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{top}" y2="{ax + 4}" stroke="{RULE}" stroke-width="1"/>')
        out.append(f'<text x="{x:.1f}" y="{ax + 18}" text-anchor="middle" fill="{MUTE}" font-size="11">{_fmt_rlu(t)}</text>')
    axis = f"{unit}, geometric mean of the replicate wells (log scale)" if log_scale else f"{unit}, mean of the replicate wells"
    out.append(f'<text x="{(left + W - right) / 2}" y="{ax + 38}" text-anchor="middle" fill="{MUTE}" font-size="11">{axis}</text>')

    # cut-off lines with labels placed apart
    xc, xp = X(res.cutoff), X(res.protocol_cutoff)
    out.append(f'<line x1="{xp:.1f}" x2="{xp:.1f}" y1="{top - 18}" y2="{y_end}" stroke="{MUTE}" stroke-width="1.25" stroke-dasharray="5 4"/>')
    out.append(f'<line x1="{xc:.1f}" x2="{xc:.1f}" y1="{top - 40}" y2="{y_end}" stroke="{INK}" stroke-width="1.5"/>')

    def label(x: float, y: float, text: str, color: str, weight: str = "400") -> str:
        anchor, dx = ("end", -6) if x > (left + W - right) / 2 else ("start", 6)
        return f'<text x="{x + dx:.1f}" y="{y}" text-anchor="{anchor}" fill="{color}" font-weight="{weight}">{html.escape(text)}</text>'

    u = res.settings.unit
    pm = "+" if res.settings.direction == "higher" else "\u2212"
    out.append(label(xc, top - 30, f"Decision cut-off {_fmt_cut(res.cutoff)} {u} (alpha {res.settings.alpha:g})", INK, "600"))
    out.append(label(xp, top - 8, f"Mean {pm} 3 SD rule {_fmt_cut(res.protocol_cutoff)} {u}", MUTE))

    # reference negatives
    y0 = band_y(0) + band / 2
    for i, v in enumerate(ref_vals):
        out.append(f'<circle cx="{X(v):.1f}" cy="{y0 + _jitter(i, len(ref_vals), band * 0.36):.1f}" r="3.2" fill="#9a9aa0" fill-opacity="0.85"><title>reference {_fmt_rlu(v)} {unit}</title></circle>')

    # samples
    y1 = band_y(1) + band / 2
    p_col = "p_conformal" if res.info["decision_rule"] == "distribution-free" else "p_model"
    for i, r in enumerate(df.itertuples()):
        v = r.summary if (r.summary > 0 or not log_scale) else lo
        cy = y1 + _jitter(i, len(df), band * 0.36)
        tip = html.escape(f"{r.sample_id} ({r.wells}): {_fmt_rlu(v)} {res.settings.unit}, p = {getattr(r, p_col):.2g}, {r.call}")
        if r.call == DETECTED:
            out.append(f'<circle cx="{X(v):.1f}" cy="{cy:.1f}" r="4.4" fill="{ACC}"><title>{tip}</title></circle>')
        elif r.call == RETEST:
            out.append(f'<circle cx="{X(v):.1f}" cy="{cy:.1f}" r="4.4" fill="#fff" stroke="{ACC}" stroke-width="1.8"><title>{tip}</title></circle>')
        else:
            out.append(f'<circle cx="{X(v):.1f}" cy="{cy:.1f}" r="3.6" fill="#fff" stroke="#8a8a90" stroke-width="1.3"><title>{tip}</title></circle>')

    # controls, labelled
    y2 = band_y(2) + band / 2
    offsets = {"blank": -14, "neg": 14, "pos": -14, "p1": -14, "p10": 14}
    for r in ctl.itertuples():
        cv = getattr(r, ctl_col)
        if not np.isfinite(cv) or (log_scale and not cv > 0):
            continue
        x = X(cv)
        dy = offsets.get(r.role, 0)
        out.append(f'<rect x="{x - 4:.1f}" y="{y2 - 4:.1f}" width="8" height="8" fill="{INK}" transform="rotate(45 {x:.1f} {y2:.1f})"><title>{html.escape(r.control)}: {_fmt_rlu(cv)} {unit}</title></rect>')
        out.append(f'<text x="{x:.1f}" y="{y2 + dy + (4 if dy > 0 else 0):.1f}" text-anchor="middle" fill="{INK}" font-size="11">{CONTROL_SHORT.get(r.role, r.role)}</text>')
    out.append("</svg>")
    return "".join(out)


def qq_plot(res: RunResult) -> str:
    """Normal quantile plot of the reference negatives on the analysis scale (ln or linear)."""
    ref = res.reference
    log_scale = res.settings.scale == "log"
    base = ref.log_values if log_scale else ref.raw_values
    mean_b, sd_b = float(base.mean()), float(base.std(ddof=1))
    y = np.sort(base)
    n = y.size
    p = (np.arange(1, n + 1) - 0.375) / (n + 0.25)  # Blom plotting positions
    q = stats.norm.ppf(p)
    W, H, l, r, t, b = 420, 300, 58, 16, 14, 46
    xlo, xhi = min(q.min(), -2.5), max(q.max(), 2.5)
    ylo, yhi = min(y.min(), mean_b - 3 * sd_b), max(y.max(), mean_b + 3 * sd_b)
    pad = (yhi - ylo) * 0.05
    ylo, yhi = ylo - pad, yhi + pad

    def X(v):
        return l + (v - xlo) / (xhi - xlo) * (W - l - r)

    def Y(v):
        return t + (yhi - v) / (yhi - ylo) * (H - t - b)

    out = [f'<svg viewBox="0 0 {W} {H}" width="420" role="img" aria-label="Normal quantile plot of the reference negatives" font-family="system-ui,-apple-system,Segoe UI,Roboto,sans-serif" font-size="11">']
    out.append(f'<rect x="{l}" y="{t}" width="{W - l - r}" height="{H - t - b}" fill="#f7f7f8"/>')
    for zq in (-2, -1, 0, 1, 2):
        out.append(f'<line x1="{X(zq):.1f}" x2="{X(zq):.1f}" y1="{t}" y2="{H - b}" stroke="{RULE}"/>')
        out.append(f'<text x="{X(zq):.1f}" y="{H - b + 15}" text-anchor="middle" fill="{MUTE}">{zq}</text>')
    for v in np.linspace(ylo + pad, yhi - pad, 4):
        out.append(f'<text x="{l - 6}" y="{Y(v) + 4:.1f}" text-anchor="end" fill="{MUTE}">{_fmt_rlu(math.exp(v)) if log_scale else _fmt_lin(v)}</text>')
    out.append(f'<text x="{(l + W - r) / 2}" y="{H - 8}" text-anchor="middle" fill="{MUTE}">Normal quantile</text>')
    out.append(f'<text x="14" y="{(t + H - b) / 2}" text-anchor="middle" fill="{MUTE}" transform="rotate(-90 14 {(t + H - b) / 2})">{html.escape(res.settings.unit)}{" (log scale)" if log_scale else ""}</text>')
    x1, x2 = xlo, xhi
    out.append(f'<line x1="{X(x1):.1f}" y1="{Y(mean_b + sd_b * x1):.1f}" x2="{X(x2):.1f}" y2="{Y(mean_b + sd_b * x2):.1f}" stroke="{ACC}" stroke-width="1.5"/>')
    for qi, yi in zip(q, y):
        out.append(f'<circle cx="{X(qi):.1f}" cy="{Y(yi):.1f}" r="3" fill="{INK}" fill-opacity="0.8"/>')
    out.append("</svg>")
    return "".join(out)

"""Run report: CSV tables, a JSON summary and a self-contained, printable HTML page."""

from __future__ import annotations

import hashlib
import html
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from . import __version__
from .calls import DETECTED, NO_DATA, NOT_DETECTED, REJECTED, RETEST, RunResult
from .figures import qq_plot, strip_plot
from .layout import Layout
from .plate import ROWS


def file_sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def write_outputs(
    res: RunResult,
    layout: Layout,
    grid: np.ndarray,
    out: str | Path,
    source: str = "",
    source_path: str | Path | None = None,
) -> dict[str, Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {
        "samples": out / "samples.csv",
        "controls": out / "controls.csv",
        "summary": out / "summary.json",
        "report": out / "report.html",
    }
    ident = identification(res, layout, source, source_path)
    res.samples.to_csv(paths["samples"], index=False, float_format="%.6g")
    res.controls.to_csv(paths["controls"], index=False, float_format="%.6g")
    paths["summary"].write_text(json.dumps(summary(res, ident), indent=2, default=_json), encoding="utf-8")
    paths["report"].write_text(render_html(res, layout, grid, ident), encoding="utf-8")
    return paths


def identification(res: RunResult, layout: Layout, source: str = "", source_path=None) -> dict:
    ref = res.reference
    return {
        "source": source,
        "source_sha256": file_sha256(source_path) if source_path else "",
        "matrix": res.matrix,
        "reference_n": ref.n if ref is not None else None,
        "reference_fingerprint": ref.fingerprint() if ref is not None else "",
        "layout": layout.name,
        "lumicall_version": __version__,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
    }


def summary(res: RunResult, ident: dict | None = None) -> dict:
    counts = res.samples["call"].value_counts().to_dict()
    ident = ident or {}
    return {
        "lumicall_version": __version__,
        "created_utc": ident.get("created_utc", ""),
        "source": ident.get("source", ""),
        "source_sha256": ident.get("source_sha256", ""),
        "reference_fingerprint": ident.get("reference_fingerprint", ""),
        "matrix": res.matrix,
        "alpha": res.settings.alpha,
        "decision_rule": res.info["decision_rule"],
        "cutoff_rlu": res.cutoff,
        "protocol_cutoff_rlu": res.protocol_cutoff,
        "run_accepted": res.run_ok,
        "run_accepted_with_protocol_cutoff": res.info["run_ok_protocol"],
        "checks": [{"check": t, "pass": ok} for t, ok in res.checks],
        "p1_above_cutoff": res.p1_above,
        "counts": counts,
        "calls_changed_vs_protocol": int(res.samples["changed_vs_protocol"].sum()),
        "info": res.info,
    }


def _json(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(type(o))


def _f(x, d=2) -> str:
    try:
        x = float(x)
    except (TypeError, ValueError):
        return html.escape(str(x))
    if not math.isfinite(x):
        return "&ndash;"
    if x != 0 and (abs(x) < 10 ** (-d) or abs(x) >= 1e6):
        return f"{x:.2e}"
    return f"{x:,.{d}f}".replace(",", "&#8239;")


def _p(x) -> str:
    try:
        x = float(x)
    except (TypeError, ValueError):
        return "&ndash;"
    if not math.isfinite(x):
        return "&ndash;"
    if x < 1e-4:
        return "&lt; 0.0001"
    return f"{x:.4f}" if x < 0.1 else f"{x:.3f}"


CSS = """
:root{--ink:#1d1d1f;--mute:#6b6b70;--rule:#d9d9dd;--soft:#f3f3f5;--acc:#2a5bd7;--accs:#e6edfb;--bad:#b3261e;--bads:#fbebeb;--ok:#1e6b34}
*{box-sizing:border-box}html{-webkit-print-color-adjust:exact;print-color-adjust:exact}
body{margin:0;font:13.5px/1.45 system-ui,-apple-system,'Segoe UI',Roboto,sans-serif;color:var(--ink);background:#fff}
main{max-width:1040px;margin:0 auto;padding:26px 24px 48px}h1{font-size:21px;margin:0}h2{font-size:15.5px;margin:26px 0 8px}
.sub{color:var(--mute);margin:2px 0 14px}.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:11.5px;word-break:break-all}
.ident{display:grid;grid-template-columns:150px 1fr 150px 1fr;gap:4px 14px;border:1px solid var(--rule);border-radius:8px;padding:10px 14px;font-size:12.5px}
.ident dt{color:var(--mute)}.ident dd{margin:0}
.verdict{margin:14px 0 4px;padding:10px 14px;border-radius:8px;border:1px solid var(--ok);background:#eef6ef}.verdict b{font-size:15px}
.verdict.bad{border-color:var(--bad);background:var(--bads)}.verdict ul{margin:6px 0 0 18px;padding:0}
.big{display:flex;gap:10px;flex-wrap:wrap;margin:12px 0}.big div{border:1px solid var(--rule);border-radius:8px;padding:8px 13px;min-width:120px}
.big b{display:block;font-size:20px}.big span{color:var(--mute);font-size:12px}.big .acc{border-color:var(--acc);background:var(--accs)}
table{border-collapse:collapse;width:100%;font-size:12.5px}th,td{border-bottom:1px solid var(--rule);padding:4px 7px;text-align:left;vertical-align:top}
th{font-weight:600;color:var(--mute);background:var(--soft)}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}tr{break-inside:avoid}
tr.det td{background:var(--accs)}.tag{display:inline-block;padding:0 7px;border-radius:9px;font-size:11.5px;border:1px solid var(--rule);white-space:nowrap}
.tag.det{background:var(--acc);border-color:var(--acc);color:#fff}.tag.re{border:1px dashed var(--acc);color:var(--acc)}.tag.rej{background:var(--bads);border-color:var(--bad)}
.note{color:var(--mute);font-size:11.5px}.ok{color:var(--ok)}.fail{color:var(--bad);font-weight:600}.chg{color:var(--acc);font-weight:600}
.sign{display:grid;grid-template-columns:1fr 1fr;gap:18px;margin-top:22px}.sign div{border-top:1px solid var(--ink);padding-top:4px;color:var(--mute);font-size:12px;height:46px}
figure{margin:8px 0 0}figcaption{color:var(--mute);font-size:12px;margin-top:4px}
.key{display:inline-flex;align-items:center;gap:5px;margin-right:12px}.dot{display:inline-block;width:9px;height:9px;border-radius:50%}
.map{display:grid;grid-template-columns:20px repeat(12,1fr);gap:3px;margin-top:6px}.map div{font-size:10px;text-align:center;padding:4px 1px;border-radius:4px}
.map .h{color:var(--mute);background:none}.map .w{background:var(--soft);border:1px solid var(--rule)}.map .w.det{background:var(--acc);color:#fff;border-color:var(--acc)}
.map .w.re{border:1.5px dashed var(--acc)}.map .w.ctl{background:repeating-linear-gradient(45deg,#e6e6e9,#e6e6e9 3px,#f8f8f9 3px,#f8f8f9 6px)}.map .w b{display:block;font-size:10.5px}
.two{display:grid;grid-template-columns:430px 1fr;gap:20px;align-items:start}
.foot{color:var(--mute);font-size:11.5px;margin-top:26px;border-top:1px solid var(--rule);padding-top:8px}
.appendix{break-before:page}
@page{size:A4;margin:13mm 12mm}
td.n,td.w{white-space:nowrap}@media print{body{font-size:11.5px}main{max-width:none;padding:0}h2{break-after:avoid;margin-top:16px}figure,.two,.sign,.ident,.verdict,.map,.plate{break-inside:avoid}.big{margin:8px 0}.big div{min-width:96px;padding:6px 10px}.big b{font-size:17px}table{font-size:10.5px}th,td{padding:2px 5px}.tag{font-size:10px;padding:0 5px}.map div{padding:2px 1px;font-size:9px}.map .w b{font-size:9.5px}.note{font-size:10.5px}.sign{margin-top:14px}}
"""


def _tag(c: str) -> str:
    k = "det" if c == DETECTED else "re" if c == RETEST else "rej" if c == REJECTED else ""
    return f'<span class="tag {k}">{html.escape(c)}</span>'


def render_html(res: RunResult, layout: Layout, grid: np.ndarray, ident: dict | None = None) -> str:
    e = html.escape
    s, info, df = res.settings, res.info, res.samples
    ident = ident or identification(res, layout)
    cnt = df["call"].value_counts()
    lod, refd = info["lod"], info["reference"]
    changed = int(df["changed_vs_protocol"].sum())
    free = info["decision_rule"] == "distribution-free"
    n_free = info["min_n_distribution_free"]

    # identification block
    ident_html = (
        '<dl class="ident">'
        f'<dt>Plate file</dt><dd>{e(ident["source"]) or "&ndash;"}</dd>'
        f'<dt>Created</dt><dd>{e(ident["created_utc"])}</dd>'
        f'<dt>File SHA-256</dt><dd class="mono">{e(ident["source_sha256"]) or "&ndash;"}</dd>'
        f'<dt>Software</dt><dd>lumicall {e(ident["lumicall_version"])}</dd>'
        f'<dt>Reference</dt><dd>matrix {e(str(ident["matrix"]))}, {ident["reference_n"]} negatives</dd>'
        f'<dt>Layout</dt><dd>{e(ident["layout"])}</dd>'
        f'<dt>Reference SHA-256</dt><dd class="mono">{e(ident["reference_fingerprint"])}</dd>'
        f'<dt>Settings</dt><dd>alpha {s.alpha:g}, {e(info["decision_rule"])} rule; LOD {s.lod:g} {e(s.lod_unit)}; CV max {s.cv_max:g}%; retest zone {s.retest_z:g} SE</dd>'
        "</dl>"
    )

    # verdict
    failed = [t for t, ok in res.checks if not ok]
    if res.run_ok:
        verdict = '<div class="verdict"><b>Run accepted.</b> All run acceptance checks passed.'
        if not res.p1_above:
            verdict += ' <span class="fail">The positive control at LOD is below the cut-off: sensitivity of this run is reduced.</span>'
        verdict += "</div>"
    else:
        verdict = '<div class="verdict bad"><b>Run rejected. Repeat all samples of this plate.</b><ul>' + "".join(
            f"<li>Failed: {e(t)}</li>" for t in failed
        ) + "</ul></div>"
    tiles = ""
    if res.run_ok:
        tiles = (
            '<div class="big">'
            f'<div class="acc"><b>{cnt.get(DETECTED, 0)}</b><span>detected</span></div>'
            f'<div><b>{cnt.get(NOT_DETECTED, 0)}</b><span>not detected</span></div>'
            f'<div><b>{cnt.get(RETEST, 0)}</b><span>to retest</span></div>'
            f'<div><b>&le; {_f(info["expected_false_positives_max"], 2)}</b><span>expected false positives on this plate'
            f'{"" if free else " if negatives are log-normal"}</span></div>'
            f'<div><b>{_f(lod["run_lod"], 3)}</b><span>run LOD, {e(s.lod_unit)}</span></div>'
            "</div>"
        )

    # results table, plate order
    rows = []
    for r in df.itertuples():
        if r.call == NO_DATA:
            continue
        rows.append(
            f"<tr class='{'det' if r.call == DETECTED else ''}'><td><b>{e(str(r.sample_id))}</b></td><td class='w'>{e(r.wells)}</td>"
            f"<td class='n'>{e(r.rlu)}</td><td class='n'>{_f(r.ratio_to_cutoff, 2)}</td><td class='n'>{_p(r.p_model)}</td>"
            f"<td class='n'>{_p(r.p_conformal)}</td><td>{_tag(r.call)}{'<br><span class=note>' + e(r.note) + '</span>' if r.note else ''}</td>"
            f"<td>{e(r.protocol_call)}{' <span class=chg>differs</span>' if r.changed_vs_protocol else ''}</td></tr>"
        )
    used = '<br><span class="note">used for calls</span>'
    results = (
        '<table><thead><tr><th>Sample</th><th>Wells</th><th class="n">RLU</th><th class="n">Signal / cut-off</th>'
        f'<th class="n">p (model){"" if free else used}</th><th class="n">p (conformal){used if free else ""}</th>'
        '<th>Result</th><th>Mean + 3 SD rule</th></tr></thead>'
        f"<tbody>{''.join(rows)}</tbody></table>"
    )

    # figure 1
    fig1 = (
        f"<figure>{strip_plot(res)}<figcaption>"
        f'<span class="key"><span class="dot" style="background:#2a5bd7"></span>detected</span>'
        f'<span class="key"><span class="dot" style="border:1.8px solid #2a5bd7"></span>retest</span>'
        f'<span class="key"><span class="dot" style="border:1.3px solid #8a8a90"></span>not detected</span>'
        f'<span class="key"><span class="dot" style="background:#9a9aa0"></span>reference negative</span>'
        "Solid line: decision cut-off. Dashed line: mean + 3 SD of the raw reference values. "
        "Shaded band: retest zone. Samples between the two lines are the ones the two rules call differently. "
        "Hover a point to see the sample.</figcaption></figure>"
    )

    # plate map
    role_of: dict[tuple[int, int], tuple[str, str]] = {}
    names = {"blank": "Blank", "neg": "Neg", "p10": "P10", "p1": "P1"}
    for role, wells in layout.controls.items():
        for w in wells:
            role_of[w] = (names[role], "ctl")
    call_of = dict(zip(df["sample_id"], df["call"]))
    for sid, wells in layout.samples:
        c = call_of.get(sid, NO_DATA)
        cls = "det" if c == DETECTED else "re" if c == RETEST else ""
        for w in wells:
            role_of[w] = (sid, cls)
    cells = ['<div class="h"></div>'] + [f'<div class="h">{c + 1}</div>' for c in range(12)]
    for r in range(8):
        cells.append(f'<div class="h">{ROWS[r]}</div>')
        for c in range(12):
            lab, cls = role_of.get((r, c), ("", ""))
            v = grid[r, c]
            val = "" if not np.isfinite(v) else (f"{v:.0f}" if abs(v) >= 10 else f"{v:.2g}")
            cells.append(f'<div class="w {cls}"><b>{e(str(lab))}</b>{val}</div>')
    plate_map = '<div class="map">' + "".join(cells) + "</div>"

    # controls and acceptance
    ctl_rows = "".join(
        f"<tr><td>{e(r.control)}</td><td>{e(r.wells)}</td><td class='n'>{e(r.rlu)}</td>"
        f"<td class='n'>{_f(r.mean, 1)}</td><td class='n'>{_f(r.cv_percent, 1)}</td><td class='n'>{_f(r.mean / res.cutoff, 2)}</td></tr>"
        for r in res.controls.itertuples()
    )
    checks = "".join(
        f'<tr><td>{e(t)}</td><td class="{"ok" if ok else "fail"}">{"Pass" if ok else "Fail"}</td></tr>' for t, ok in res.checks
    ) + (
        f'<tr><td>Positive control at LOD above the cut-off (sensitivity check, not a rejection rule)</td>'
        f'<td class="{"ok" if res.p1_above else "fail"}">{"Yes" if res.p1_above else "No"}</td></tr>'
    )

    # appendix
    norm_warn = ""
    if refd.get("shapiro_p_log", 1) < 0.05:
        norm_warn = '<p class="fail">The ln reference values deviate from normality (Shapiro-Wilk p &lt; 0.05). ' + (
            "The calls do not depend on this, because they use the distribution-free p-value.</p>"
            if free
            else f"The calls rest on normality; with at least {n_free} negatives they would not.</p>"
        )
    if free:
        rule_html = (
            f"<p>Each sample is summarised by the mean of ln(RLU) over its wells. With {refd['n']} reference negatives the conformal "
            f"p-value, (1 + number of reference negatives at or above the sample) / ({refd['n']} + 1), can reach alpha {s.alpha:g}, so calls use it: "
            f"a sample is detected when it lies above <b>{_f(res.cutoff, 2)} RLU</b>, a value of the reference set. This holds the per-sample "
            f"false-positive rate at {s.alpha:g} or below for any distribution of the negatives, provided the reference negatives and the routine "
            "samples come from the same population (exchangeability). Benjamini-Hochberg q-values are in samples.csv.</p>"
            f'<p class="note">For comparison, the t model on the ln scale (mean m = {_f(refd["mean_log"], 4)}, SD s = {_f(refd["sd_log"], 4)}) '
            f"gives the cut-off exp(m + {_f(info['multiplier_log_sd'], 3)} x s) = {_f(info['model_cutoff'], 2)} RLU; samples on which it "
            "disagrees are noted in the result column."
        )
    else:
        rule_html = (
            f"<p>Each sample is summarised by the mean of ln(RLU) over its wells. With {refd['n']} reference negatives (mean m = {_f(refd['mean_log'], 4)}, "
            f"SD s = {_f(refd['sd_log'], 4)} on the ln scale), a new analyte-free sample follows a t distribution with {refd['n'] - 1} degrees of freedom "
            f"after scaling by s x sqrt(1 + 1/n). The cut-off exp(m + {_f(info['multiplier_log_sd'], 3)} x s) = <b>{_f(res.cutoff, 2)} RLU</b> holds the "
            f"per-sample false-positive rate at {s.alpha:g} only if the ln values of negatives are normal. Benjamini-Hochberg q-values are in samples.csv.</p>"
            f'<p class="note">The distribution-free (conformal) p-value cannot fall below 1/(n + 1) = {_f(info["conformal_floor"], 4)}, '
            f"above alpha {s.alpha:g}; it is reported but does not change calls. With at least {n_free} reference negatives calls would use it "
            "and would no longer depend on the shape of the negative distribution."
        )
    if np.isfinite(lod["run_lod"]):
        lod_rows = (
            f"<tr><td>Background (negative-matrix control, geometric mean)</td><td class='n'>{_f(lod['background'], 1)} RLU</td></tr>"
            f"<tr><td>Net signal of P1 ({s.lod:g} {e(s.lod_unit)})</td><td class='n'>{_f(lod['net_p1'], 1)} RLU</td></tr>"
            f"<tr><td>Net signal of P10 ({10 * s.lod:g} {e(s.lod_unit)})</td><td class='n'>{_f(lod['net_p10'], 1)} RLU</td></tr>"
            f"<tr><td>Log-log slope b = log10(net P10 / net P1)</td><td class='n'>{_f(lod['slope'], 3)}</td></tr>"
            f"<tr><td>Net signal at the cut-off</td><td class='n'>{_f(lod['net_cutoff'], 1)} RLU</td></tr>"
            f"<tr><td><b>Run LOD = {s.lod:g} x (net cut-off / net P1)^(1/b)</b></td><td class='n'><b>{_f(lod['run_lod'], 3)} {e(s.lod_unit)}</b></td></tr>"
        )
        lod_note = ""
        if lod["run_lod"] > s.lod:
            lod_note = f'<p class="fail">This run detects less than the validated LOD ({_f(lod["run_lod"], 3)} &gt; {s.lod:g} {e(s.lod_unit)}).</p>'
    else:
        lod_rows = f"<tr><td>Run LOD</td><td>not estimable</td></tr>"
        lod_note = ""
    if lod.get("note"):
        lod_note += f'<p class="note">{e(lod["note"])}</p>'

    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>lumicall run report {e(ident['source'])}</title><style>{CSS}</style></head><body><main>
<h1>Qualitative chemiluminescent immunoassay: run report</h1>
<p class="sub">{e(ident['source'])}</p>
{ident_html}
{verdict}
{tiles}
<h2>Results</h2>
{results}
<p class="note">Signal / cut-off uses the geometric mean of the wells. p (model): probability that an analyte-free sample reads this high under the
log-normal t model. p (conformal): (1 + reference negatives at or above the sample) / (n + 1), without a distributional assumption.
A sample is detected when the p-value used for calls is &le; {s.alpha:g}. {changed} result(s) differ from the mean + 3 SD rule ({_f(res.protocol_cutoff, 1)} RLU).</p>
<div class="sign"><div>Analysed by, date</div><div>Reviewed by, date</div></div>
<h2>Figure 1. Samples against the reference negatives and the cut-off</h2>
{fig1}
<section class="plate"><h2>Plate</h2>
{plate_map}</section>
<h2>Run acceptance</h2>
<table><tbody>{checks}</tbody></table>
<h2>Controls</h2>
<table><thead><tr><th>Control</th><th>Wells</th><th class="n">RLU</th><th class="n">Mean</th><th class="n">CV %</th><th class="n">Mean / cut-off</th></tr></thead><tbody>{ctl_rows}</tbody></table>
<section class="appendix">
<h2>Appendix A. Decision rule</h2>
{rule_html} Retest zone: &plusmn; {s.retest_z:g} standard errors around the cut-off, with the within-pair SD on the ln scale
{_f(info['repeatability_sd_log'], 3)} from {e(info['repeatability_source'])}.</p>
<h2>Appendix B. Reference negatives</h2>
<div class="two"><figure>{qq_plot(res)}<figcaption>Normal quantile plot of ln(RLU). Points near the line support the model.</figcaption></figure>
<table><tbody>
<tr><td>Negatives</td><td class="n">{refd['n']}</td></tr>
<tr><td>Geometric mean</td><td class="n">{_f(refd['geometric_mean_rlu'], 2)} RLU</td></tr>
<tr><td>SD of ln(RLU)</td><td class="n">{_f(refd['sd_log'], 4)}</td></tr>
<tr><td>Skewness, raw / ln</td><td class="n">{_f(refd['skewness_raw'], 2)} / {_f(refd['skewness_log'], 2)}</td></tr>
<tr><td>Shapiro-Wilk p, raw / ln</td><td class="n">{_f(refd.get('shapiro_p_raw', float('nan')), 3)} / {_f(refd.get('shapiro_p_log', float('nan')), 3)}</td></tr>
<tr><td>Mean + 3 SD of raw values</td><td class="n">{_f(refd['protocol_cutoff_mean_plus_3sd'], 2)} RLU</td></tr>
</tbody></table></div>
{norm_warn}
<h2>Appendix C. Run limit of detection</h2>
<table><tbody>{lod_rows}</tbody></table>
{lod_note}
</section>
<p class="foot">lumicall {e(ident['lumicall_version'])}, doi:10.5281/zenodo.24666552. Calls are a decision aid; acceptance rules and the cut-off
follow the laboratory's validated protocol.</p>
</main></body></html>"""

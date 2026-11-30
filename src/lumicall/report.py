"""Run report: CSV tables, a JSON summary and a self-contained HTML page."""

from __future__ import annotations

import html
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from . import __version__
from .calls import DETECTED, NO_DATA, NOT_DETECTED, REJECTED, RETEST, RunResult
from .layout import Layout
from .plate import ROWS


def write_outputs(res: RunResult, layout: Layout, grid: np.ndarray, out: str | Path, source: str = "") -> dict[str, Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {
        "samples": out / "samples.csv",
        "controls": out / "controls.csv",
        "summary": out / "summary.json",
        "report": out / "report.html",
    }
    res.samples.to_csv(paths["samples"], index=False, float_format="%.6g")
    res.controls.to_csv(paths["controls"], index=False, float_format="%.6g")
    paths["summary"].write_text(json.dumps(summary(res, source), indent=2, default=_json), encoding="utf-8")
    paths["report"].write_text(render_html(res, layout, grid, source), encoding="utf-8")
    return paths


def summary(res: RunResult, source: str = "") -> dict:
    counts = res.samples["call"].value_counts().to_dict()
    return {
        "lumicall_version": __version__,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": source,
        "matrix": res.matrix,
        "alpha": res.settings.alpha,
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


CSS = """
:root{--ink:#1d1d1f;--mute:#6b6b70;--rule:#d9d9dd;--soft:#f3f3f5;--acc:#2a5bd7;--accs:#e6edfb}
*{box-sizing:border-box}body{margin:0;font:14px/1.45 system-ui,-apple-system,'Segoe UI',Roboto,sans-serif;color:var(--ink);background:#fff}
main{max-width:1060px;margin:0 auto;padding:28px 24px 56px}h1{font-size:22px;margin:0 0 4px}h2{font-size:16px;margin:28px 0 8px}
.sub{color:var(--mute);margin:0 0 18px}.big{display:flex;gap:12px;flex-wrap:wrap;margin:16px 0}
.big div{border:1px solid var(--rule);border-radius:8px;padding:10px 14px;min-width:130px}.big b{display:block;font-size:22px}
.big span{color:var(--mute);font-size:12.5px}.big .acc{border-color:var(--acc);background:var(--accs)}.big .bad{border-color:#b3261e;background:#fbebeb}
table{border-collapse:collapse;width:100%;font-size:13px}th,td{border-bottom:1px solid var(--rule);padding:5px 8px;text-align:left;vertical-align:top}
th{font-weight:600;color:var(--mute);background:var(--soft)}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
tr.det td{background:var(--accs)}.tag{display:inline-block;padding:1px 7px;border-radius:9px;font-size:12px;border:1px solid var(--rule)}
.tag.det{background:var(--acc);border-color:var(--acc);color:#fff}.tag.re{border:1px dashed var(--acc);color:var(--acc)}.tag.rej{background:#fbebeb;border-color:#b3261e}
.note{color:var(--mute);font-size:12px}.ok{color:#1e6b34}.fail{color:#b3261e;font-weight:600}
.map{display:grid;grid-template-columns:22px repeat(12,1fr);gap:3px;margin-top:6px}.map div{font-size:10.5px;text-align:center;padding:5px 2px;border-radius:4px}
.map .h{color:var(--mute);background:none}.map .w{background:var(--soft);border:1px solid var(--rule)}.map .w.det{background:var(--acc);color:#fff;border-color:var(--acc)}
.map .w.re{border:1.5px dashed var(--acc)}.map .w.ctl{background:repeating-linear-gradient(45deg,#ececef,#ececef 3px,#f8f8f9 3px,#f8f8f9 6px)}
.map .w b{display:block;font-size:11px}.foot{color:var(--mute);font-size:12px;margin-top:28px;border-top:1px solid var(--rule);padding-top:10px}
"""


def render_html(res: RunResult, layout: Layout, grid: np.ndarray, source: str = "") -> str:
    s, info, df = res.settings, res.info, res.samples
    cnt = df["call"].value_counts()
    lod = info["lod"]
    ref = info["reference"]
    e = html.escape

    if res.run_ok:
        big = (
            f'<div class="acc"><b>{cnt.get(DETECTED, 0)}</b><span>detected</span></div>'
            f'<div><b>{cnt.get(NOT_DETECTED, 0)}</b><span>not detected</span></div>'
            f'<div><b>{cnt.get(RETEST, 0)}</b><span>to retest</span></div>'
            f'<div><b>&le; {_f(info["expected_false_positives_max"], 2)}</b><span>expected false positives on this plate</span></div>'
        )
    else:
        big = '<div class="bad"><b>Run rejected</b><span>repeat all samples of this plate</span></div>'

    checks = "".join(
        f'<tr><td>{e(t)}</td><td class="{"ok" if ok else "fail"}">{"Pass" if ok else "Fail"}</td></tr>' for t, ok in res.checks
    )
    checks += (
        f'<tr><td>Positive control at LOD above the cut-off (sensitivity check, not a rejection rule)</td>'
        f'<td class="{"ok" if res.p1_above else "fail"}">{"Yes" if res.p1_above else "No"}</td></tr>'
    )

    # plate map
    role_of: dict[tuple[int, int], tuple[str, str]] = {}
    for role, wells in layout.controls.items():
        for w in wells:
            role_of[w] = ({"blank": "Blank", "neg": "Neg", "p10": "P10", "p1": "P1"}[role], "ctl")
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
            cells.append(f'<div class="w {cls}"><b>{e(lab)}</b>{val}</div>')
    plate_map = '<div class="map">' + "".join(cells) + "</div>"

    ctl_rows = "".join(
        f"<tr><td>{e(r.control)}</td><td>{e(r.wells)}</td><td class='n'>{e(r.rlu)}</td>"
        f"<td class='n'>{_f(r.mean, 1)}</td><td class='n'>{_f(r.cv_percent, 1)}</td><td class='n'>{_f(r.mean / res.cutoff, 2)}</td></tr>"
        for r in res.controls.itertuples()
    )

    def tag(c: str) -> str:
        k = "det" if c == DETECTED else "re" if c == RETEST else "rej" if c == REJECTED else ""
        return f'<span class="tag {k}">{e(c)}</span>'

    smp_rows = "".join(
        f"<tr class='{'det' if r.call == DETECTED else ''}'><td>{e(str(r.sample_id))}</td><td>{e(r.wells)}</td>"
        f"<td class='n'>{e(r.rlu)}</td><td class='n'>{_f(r.ratio_to_cutoff, 2)}</td><td class='n'>{_f(r.p_model, 4)}</td>"
        f"<td class='n'>{_f(r.p_conformal, 3)}</td><td class='n'>{_f(r.q_bh, 4)}</td><td>{tag(r.call)}"
        f"{'<br><span class=note>' + e(r.note) + '</span>' if r.note else ''}</td>"
        f"<td>{e(r.protocol_call)}{' <b>changed</b>' if r.changed_vs_protocol else ''}</td></tr>"
        for r in df.itertuples()
        if r.call != NO_DATA
    )

    lod_txt = (
        f"{_f(lod['run_lod'], 3)} {e(s.lod_unit)} (validated LOD {s.lod:g} {e(s.lod_unit)}; log-log slope {_f(lod['slope'], 2)})"
        if np.isfinite(lod["run_lod"])
        else "not estimable"
    )
    lod_warn = ""
    if np.isfinite(lod["run_lod"]) and lod["run_lod"] > s.lod:
        lod_warn = f'<p class="fail">This run detects less than the validated LOD: {_f(lod["run_lod"], 3)} &gt; {s.lod:g} {e(s.lod_unit)}.</p>'
    if lod["note"]:
        lod_warn += f'<p class="note">{e(lod["note"])}</p>'

    norm = ""
    if ref.get("shapiro_p_log", 1) < 0.05:
        norm = '<p class="fail">Reference log values deviate from normality (Shapiro-Wilk p &lt; 0.05); compare model and conformal p-values before relying on calls near the cut-off.</p>'
    conf = (
        f"Conformal p-values can reach {_f(info['conformal_floor'], 4)}, so they are compared with the model at alpha = {s.alpha:g}."
        if info["conformal_informative"]
        else f"With {ref['n']} reference samples the conformal p-value cannot fall below {_f(info['conformal_floor'], 4)}, "
        f"above alpha = {s.alpha:g}; it is reported but does not change calls. At least {math.ceil(1 / s.alpha - 1)} negatives are needed."
    )

    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>lumicall run report</title><style>{CSS}</style></head><body><main>
<h1>Run report</h1><p class="sub">{e(source)} &nbsp; matrix: {e(res.matrix)} &nbsp; layout: {e(layout.name)}</p>
<div class="big">{big}</div>
<h2>Decision rule</h2>
<p>Cut-off <b>{_f(res.cutoff, 1)} RLU</b> (geometric mean of the duplicate wells): one-sided prediction limit on ln(RLU) of
{ref['n']} reference negatives, per-sample false-positive rate {s.alpha:g}, multiplier {_f(info['multiplier_log_sd'], 3)} x SD.
The protocol rule (arithmetic mean + 3 SD) gives {_f(res.protocol_cutoff, 1)} RLU; {int(df['changed_vs_protocol'].sum())} sample call(s) differ between the two.</p>
<p class="note">{conf} Retest zone: &plusmn; {s.retest_z:g} standard errors around the cut-off, repeatability SD on ln scale {_f(info['repeatability_sd_log'], 3)} from {e(info['repeatability_source'])}.
Reference skewness: raw {_f(ref['skewness_raw'], 2)}, log {_f(ref['skewness_log'], 2)}.</p>{norm}
<h2>Run acceptance</h2><table><tbody>{checks}</tbody></table>
<h2>Run limit of detection</h2><p>Concentration giving the cut-off signal in this run: {lod_txt}.</p>{lod_warn}
<h2>Plate</h2>{plate_map}
<h2>Controls</h2><table><thead><tr><th>Control</th><th>Wells</th><th class="n">RLU</th><th class="n">Mean</th><th class="n">CV %</th><th class="n">Mean / cut-off</th></tr></thead><tbody>{ctl_rows}</tbody></table>
<h2>Samples</h2><table><thead><tr><th>Sample</th><th>Wells</th><th class="n">RLU</th><th class="n">GM / cut-off</th><th class="n">p (model)</th><th class="n">p (conformal)</th><th class="n">q (BH)</th><th>Call</th><th>Protocol rule</th></tr></thead><tbody>{smp_rows}</tbody></table>
<p class="foot">lumicall {__version__}. Calls are a decision aid; the run acceptance rules and the cut-off follow the laboratory's validated protocol.</p>
</main></body></html>"""

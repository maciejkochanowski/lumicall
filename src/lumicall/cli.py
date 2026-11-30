"""Command line interface: ``lumicall reference``, ``lumicall run`` and ``lumicall example``."""

from __future__ import annotations

import argparse
import shutil
import sys
from importlib import resources
from pathlib import Path

from . import __version__
from .calls import Settings, analyse_run
from .layout import get_layout
from .plate import read_plate
from .reference import Reference, read_negatives


def cmd_reference(a: argparse.Namespace) -> int:
    ref = read_negatives(a.negatives)
    ref.save(a.out)
    for m0 in ref.matrices.values():
        m = m0.with_settings(a.scale, a.direction)
        d = m.diagnostics()
        centre = (
            f"geometric mean {d['geometric_mean_rlu']:.4g}, SD(ln) {d['sd_log']:.3f}"
            if a.scale == "log"
            else f"mean {d['mean_raw']:.4g}, SD {d['sd_raw']:.4g}"
        )
        print(
            f"{m.name}: n = {d['n']}, {centre}, skewness raw {d['skewness_raw']:.2f} / log {d['skewness_log']:.2f}, "
            f"cut-off at alpha {a.alpha:g}: {m.cutoff(a.alpha):.4g}, {m.rule(a.alpha)} "
            f"(mean {'+' if a.direction == 'higher' else '-'} 3 SD: {m.protocol_cutoff:.4g})"
        )
        if not m.distribution_free(a.alpha):
            print(f"  {m.min_n_distribution_free(a.alpha)} negatives are needed for a distribution-free cut-off at alpha {a.alpha:g}")
    print(f"saved {a.out}")
    return 0


def cmd_run(a: argparse.Namespace) -> int:
    ref_path = Path(a.reference)
    ref = Reference.load(ref_path) if ref_path.suffix.lower() == ".json" else read_negatives(ref_path)
    m = ref.get(a.matrix)
    layout = get_layout(a.layout)
    if a.ids:
        layout = layout.rename(Path(a.ids).read_text(encoding="utf-8-sig").splitlines())
    grid = read_plate(a.plate, block=a.block)
    s = Settings(
        alpha=a.alpha, lod=a.lod, lod_unit=a.lod_unit, cv_max=a.cv_max, retest_z=a.retest_z,
        repeatability_cv=a.repeatability_cv, scale=a.scale, direction=a.direction, unit=a.unit,
    )
    res = analyse_run(grid, layout, m, s)
    from .report import write_outputs

    paths = write_outputs(res, layout, grid, a.out, source=Path(a.plate).name, source_path=a.plate)
    c = res.samples["call"].value_counts()
    print(
        f"run {'accepted' if res.run_ok else 'REJECTED'}; cut-off {res.cutoff:.4g} {a.unit}, {res.info['decision_rule']} "
        f"(protocol {res.protocol_cutoff:.4g}); "
        f"detected {c.get('Detected', 0)}, not detected {c.get('Not detected', 0)}, retest {c.get('Retest', 0)}; "
        f"{int(res.samples['changed_vs_protocol'].sum())} call(s) differ from the protocol rule"
    )
    lod = res.info["lod"]
    if lod["run_lod"] == lod["run_lod"]:
        print(f"run LOD {lod['run_lod']:.3g} {a.lod_unit} (validated {a.lod:g})")
    print(f"report: {paths['report']}")
    return 0 if res.run_ok else 2


def cmd_example(a: argparse.Namespace) -> int:
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for name in ("example_plate.tsv", "example_negatives.txt"):
        src = resources.files("lumicall").joinpath("data", name)
        with resources.as_file(src) as p:
            shutil.copy(p, out / name)
    print(f"wrote {out / 'example_plate.tsv'} and {out / 'example_negatives.txt'} (synthetic data)")
    print(f"try: lumicall run {out / 'example_plate.tsv'} --reference {out / 'example_negatives.txt'} --out {out / 'report'}")
    return 0


def _scale_args(p: argparse.ArgumentParser) -> None:
    p.add_argument(
        "--scale", choices=("log", "linear"), default="log",
        help="log (default; signals above 0, such as RLU) or linear (signals that can be 0 or negative, such as blank-corrected OD)",
    )
    p.add_argument(
        "--direction", choices=("higher", "lower"), default="higher",
        help="higher (default): a higher signal means detected; lower: competitive or inhibition assays",
    )


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="lumicall", description=__doc__)
    p.add_argument("--version", action="version", version=f"lumicall {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("reference", help="build a reference file from analyte-free samples")
    r.add_argument("negatives", help="table with rlu, od, signal or value columns (and optional sample_id, matrix) or one value per line")
    r.add_argument("--out", default="reference.json")
    r.add_argument("--alpha", type=float, default=0.01, help="per-sample false-positive rate shown in the summary")
    _scale_args(r)
    r.set_defaults(func=cmd_reference)

    u = sub.add_parser("run", help="evaluate one plate")
    u.add_argument("plate", help="plate grid (CSV, TSV, TXT, XLSX) or long table with columns well and rlu (or od, signal, value)")
    u.add_argument("--reference", required=True, help="reference.json or a negatives table")
    u.add_argument("--matrix", default=None, help="matrix in the reference (needed when it holds several)")
    u.add_argument(
        "--layout", default="anisakis",
        help="template 'anisakis' (default), 'duplicates' or 'singles', or a layout CSV with columns well, role, sample_id",
    )
    u.add_argument("--ids", default=None, help="text file with sample IDs, one per line, in layout order")
    u.add_argument("--block", type=int, default=0, help="which plate grid in the file (0 = first)")
    u.add_argument("--alpha", type=float, default=0.01, help="per-sample false-positive rate (default 0.01)")
    u.add_argument("--lod", type=float, default=0.5, help="validated LOD; P1 = LOD, P10 = 10 x LOD (default 0.5)")
    u.add_argument("--lod-unit", default="ng/mL")
    u.add_argument("--cv-max", type=float, default=15.0, help="maximum duplicate CV in percent (default 15)")
    u.add_argument("--retest-z", type=float, default=1.96, help="retest zone half-width in standard errors; 0 = off")
    u.add_argument("--repeatability-cv", type=float, default=None, help="within-pair CV (%%) from a precision study")
    u.add_argument("--out", default="lumicall-report")
    u.add_argument("--unit", default="RLU", help="label of the signal in the report (default RLU; for example OD)")
    _scale_args(u)
    u.set_defaults(func=cmd_run)

    x = sub.add_parser("example", help="write the synthetic example plate and negatives")
    x.add_argument("--out", default="lumicall-example")
    x.set_defaults(func=cmd_example)
    return p


def main(argv: list[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    try:
        return a.func(a)
    except (ValueError, FileNotFoundError) as exc:
        print(f"lumicall: error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())

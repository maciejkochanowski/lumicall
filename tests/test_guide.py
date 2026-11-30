import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import lumicall
from lumicall import MatrixReference, get_layout
from lumicall.layout import CONTROL_SHORT

GUIDE = Path(__file__).resolve().parents[1] / "docs" / "guide"


def test_guide_pins_the_package_version():
    m = re.search(r'const LUMICALL_VERSION = "([^"]+)"', (GUIDE / "index.html").read_text(encoding="utf-8"))
    assert m and m.group(1) == lumicall.__version__


def test_guide_templates_match_lumicall():
    text = (GUIDE / "layouts.js").read_text(encoding="utf-8")
    layouts = json.loads(re.search(r"const LAYOUTS = (\{.*\});", text).group(1))
    for name in ("anisakis", "duplicates", "singles"):
        lay = get_layout(name)
        expect = [["empty", ""] for _ in range(96)]
        for role, wells in lay.controls.items():
            for r, c in wells:
                expect[r * 12 + c] = [role, CONTROL_SHORT[role]]
        for sid, wells in lay.samples:
            for r, c in wells:
                expect[r * 12 + c] = ["sample", sid]
        assert layouts[name] == expect


@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_guide_cutoffs_match_lumicall():
    rng = np.random.default_rng(5)
    cases = [(n, a) for n in (3, 5, 30, 99, 150) for a in (0.001, 0.01, 0.05)]
    sets = [np.exp(rng.normal(np.log(27), 0.35, n)).round(3).tolist() for n, _ in cases]
    js = (
        f"const L = require({json.dumps(str(GUIDE / 'stats.js'))});"
        f"const S = {json.dumps(sets)}, A = {json.dumps([a for _, a in cases])};"
        "console.log(JSON.stringify(S.map((x, i) => L.cutoffs(x, A[i]))));"
    )
    out = json.loads(subprocess.run(["node", "-e", js], capture_output=True, text=True, check=True).stdout)
    for x, (n, a), got in zip(sets, cases, out):
        x = np.asarray(x)
        ref = MatrixReference("m", np.log(x), x)
        assert got["free"] == ref.distribution_free(a)
        assert got["lum"] == pytest.approx(ref.cutoff(a), rel=1e-9)
        assert got["protocol"] == pytest.approx(ref.protocol_cutoff, rel=1e-12)

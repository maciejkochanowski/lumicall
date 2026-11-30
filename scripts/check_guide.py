"""End-to-end check of the interactive user guide in a headless browser.

Usage: python scripts/check_guide.py URL [--wheel WHEEL_URL] [--shots DIR]
Runs the live walkthrough on the example plate at alpha 1% and 5%, and fails unless
the results match the command line (cut-off 39.16 and 36 RLU; 0 and 3 calls differ
from the mean + 3 SD rule). Also exercises the plate planner, the assay chooser and
the method explorer. With --shots, saves screenshots of each part.
"""

import argparse
import os
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("url")
    ap.add_argument("--wheel", default=None)
    ap.add_argument("--shots", default=None)
    a = ap.parse_args()
    url = a.url + (("?wheel=" + a.wheel) if a.wheel else "")
    shots = Path(a.shots) if a.shots else None
    if shots:
        shots.mkdir(parents=True, exist_ok=True)
    launch = {}
    proxy = os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy")
    if proxy:
        launch["proxy"] = {"server": proxy, "bypass": "localhost,127.0.0.1"}
    ok = True

    def check(cond, what):
        nonlocal ok
        print(("ok   " if cond else "FAIL ") + what)
        ok &= bool(cond)

    with sync_playwright() as p:
        b = p.chromium.launch(**launch)
        pg = b.new_page(viewport={"width": 1280, "height": 900}, device_scale_factor=2)
        errors = []
        pg.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.goto(url)

        def shot(name, sel):
            if shots:
                pg.locator(sel).screenshot(path=str(shots / f"{name}.png"))

        # plate planner
        check(pg.locator("#plateMap .well").count() == 96, "plate map has 96 wells")
        pg.click("#plateMap .well[data-i='0']")
        check("Reagent blank" in pg.inner_text("#wellInfo") and "A1, A2" in pg.inner_text("#wellInfo"), "well A1 is the blank in A1 and A2")
        shot("plate_anisakis", "#plate")
        pg.click("#tplSeg button[data-t='singles']")
        pg.click("#plateMap .well[data-i='95']")
        check("Sample S93" in pg.inner_text("#wellInfo"), "singles template ends with S93 in H12")
        pg.click("#tplSeg button[data-t='anisakis']")

        # assay chooser
        pg.click(".seg[data-q='sig'] button[data-v='odbc']")
        pg.click(".seg[data-q='dir'] button[data-v='lower']")
        pg.click(".seg[data-q='lay'] button[data-v='duplicates']")
        t = pg.inner_text("#assayOut")
        check("--layout duplicates" in t and "--scale linear" in t and "--direction lower" in t and "--unit OD" in t, "assay chooser builds the command")
        shot("assay", "#assay .card")
        for q, v in (("sig", "rlu"), ("dir", "higher"), ("lay", "anisakis")):
            pg.click(f".seg[data-q='{q}'] button[data-v='{v}']")

        # method explorer at n = 30, SD 0.3, alpha 1%
        rp, rl = pg.inner_text("#rP"), pg.inner_text("#rL")
        print("explorer:", rp, rl)
        check(1.2 < float(rp.rstrip("%")) < 1.8 and 0.85 < float(rl.rstrip("%")) < 1.15, "explorer matches validation/coverage_results.md")
        shot("method", "#method .card")

        # live walkthrough
        pg.click("#start")
        pg.wait_for_function("document.querySelector('#status').textContent.includes('running')", timeout=300_000)
        print(pg.inner_text("#status"))
        check(pg.locator("#valPlate .well").count() == 96, "plate values shown")
        kv = pg.inner_text("#refKv")
        check("39.16 RLU" in kv and "39.6" in kv and "log-normal model" in kv, "reference cut-off 39.16, mean + 3 SD 39.6")
        shot("step2_plate", "#st2")
        shot("step3_reference", "#st3")
        pg.click("#runBtn")
        pg.wait_for_selector("#runOut", state="visible", timeout=120_000)
        v = pg.inner_text("#verdict")
        print("alpha 1%:", v)
        check("Run accepted" in v and "Detected 8, not detected 34, retest 2; 0 call(s)" in v, "alpha 1% matches the command line")
        check("0.159 ng/mL" in pg.inner_text("#lodLine"), "run LOD 0.159 ng/mL")
        shot("step4_run", "#st4")
        pg.click("#alphaSeg button[data-a='0.05']")
        pg.click("#runBtn")
        pg.wait_for_function("document.querySelector('#verdict').textContent.includes('distribution-free')", timeout=60_000)
        v5 = pg.inner_text("#verdict")
        print("alpha 5%:", v5)
        check("cut-off 36.00 RLU" in v5 and "3 call(s) differ" in v5, "alpha 5% matches the command line")
        pg.click("#filt button[data-f='chg']")
        check(pg.locator("#sTab tr.chg").count() == 3, "three rows differ from mean + 3 SD")
        shot("step5_calls", "#st5")
        pg.click("#filt button[data-f='all']")
        pg.click("#alphaSeg button[data-a='0.01']")
        pg.click("#runBtn")
        pg.wait_for_function("document.querySelector('#verdict').textContent.includes('log-normal')", timeout=60_000)
        pg.click("#repShow")
        fr = pg.frame_locator("#repFrame")
        fr.locator("text=Run accepted.").wait_for(timeout=30_000)
        check(fr.locator("text=Run accepted.").count() == 1, "report shows the accepted run")
        if shots:
            pg.locator("#repFrame").screenshot(path=str(shots / "report.png"))
        bad = [e for e in errors if "favicon" not in e]
        check(not bad, "no page errors" + (": " + "; ".join(bad) if bad else ""))
        b.close()
    print("OK" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

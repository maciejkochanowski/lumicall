"""End-to-end check of the online page in a headless browser.

Usage: python scripts/check_web.py URL [--wheel WHEEL_URL] [--screenshot PNG]
Loads the example, evaluates it, then evaluates the same plate saved as .xlsx,
then a synthetic competitive absorbance assay (duplicates template, linear scale,
lower signal = detected), and fails unless the reports match the command line results.
"""

import argparse
import os
import random
import sys
import tempfile
from pathlib import Path

from playwright.sync_api import sync_playwright


EXPECTED_OD = "run accepted; cut-off 0.8871 OD, normal model (protocol 0.8658); detected 5, not detected 40, retest 0; 0 call(s) differ from the protocol rule"


def make_xlsx(tsv: str, path: Path) -> None:
    import openpyxl

    wb = openpyxl.Workbook()
    ws = wb.active
    for line in tsv.strip().splitlines():
        ws.append([float(x) if x.replace(".", "", 1).isdigit() else x for x in line.split("\t")])
    wb.save(path)


def competitive_od(folder: Path) -> tuple[Path, Path]:
    """Synthetic competitive ELISA read as blank-corrected OD: 25 negatives near 1.0; 5 of 45 samples near 0.3."""
    rnd = random.Random(1)
    neg = folder / "od_negatives.txt"
    neg.write_text("\n".join(f"{rnd.gauss(1.0, 0.05):.4f}" for _ in range(25)) + "\n")
    rows = ["well,od"]
    slots = [[f"{'ABCDEFGH'[r]}{c + 1}", f"{'ABCDEFGH'[r]}{c + 2}"] for c in range(0, 12, 2) for r in range(8)]
    levels = [0.002, 1.0, 0.2] + [1.0] * 40 + [0.3] * 5  # blank, negative, positive, samples
    for wells, lvl in zip(slots, levels):
        mean = lvl if lvl < 0.01 else rnd.gauss(lvl, 0.03)
        rows += [f"{w},{mean + rnd.gauss(0, 0.004):.4f}" for w in wells]
    plate = folder / "od_plate.csv"
    plate.write_text("\n".join(rows) + "\n")
    return plate, neg


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("url")
    ap.add_argument("--wheel", default=None)
    ap.add_argument("--screenshot", default=None)
    a = ap.parse_args()
    url = a.url + (("?wheel=" + a.wheel) if a.wheel else "")
    launch = {}
    proxy = os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy")
    if proxy:
        launch["proxy"] = {"server": proxy, "bypass": "localhost,127.0.0.1"}
    with sync_playwright() as p:
        b = p.chromium.launch(**launch)
        pg = b.new_page(viewport={"width": 1200, "height": 1000})
        pg.on("console", lambda m: print("console:", m.text) if m.type == "error" else None)
        pg.goto(url)
        pg.click("#example")
        pg.wait_for_function("!document.querySelector('#example').disabled", timeout=300_000)
        if not pg.inner_text("#status").startswith("Example loaded"):
            print("example not loaded:", pg.inner_text("#status"), pg.inner_text("#err"))
            return 1
        pg.click("#run")
        pg.wait_for_selector("#out", state="visible", timeout=120_000)
        msg = pg.inner_text("#outMsg")
        print("example:", msg)
        frame = pg.frame_locator("#frame")
        ok = "run accepted" in msg and "detected 8, not detected 34, retest 2" in msg
        ok &= frame.locator("text=Run accepted.").count() == 1
        if a.screenshot:
            pg.screenshot(path=a.screenshot, full_page=False)

        # same plate as .xlsx exercises the Excel reader
        tsv = pg.evaluate("new TextDecoder().decode(state.plate.bytes)")
        with tempfile.TemporaryDirectory() as td:
            x = Path(td) / "plate.xlsx"
            make_xlsx(tsv, x)
            pg.set_input_files("#filePlate", str(x))
            pg.wait_for_function("document.querySelector('#dropPlate').textContent.startsWith('plate.xlsx')")
            pg.evaluate("document.querySelector('#outMsg').textContent = ''")
            pg.click("#run")
            pg.wait_for_function("document.querySelector('#outMsg').textContent.length > 0", timeout=120_000)
            msg2 = pg.inner_text("#outMsg")
            print("xlsx:", msg2)
            ok &= msg2 == msg
            # a different kind of assay, set through the Assay section
            plate, neg = competitive_od(Path(td))
            pg.set_input_files("#filePlate", str(plate))
            pg.set_input_files("#fileRef", str(neg))
            pg.wait_for_function("document.querySelector('#dropRef').textContent.startsWith('od_negatives')")
            pg.select_option("#layoutSel", "duplicates")
            pg.select_option("#scale", "linear")
            pg.select_option("#direction", "lower")
            pg.evaluate("document.querySelector('#outMsg').textContent = ''")
            pg.click("#run")
            pg.wait_for_function("document.querySelector('#outMsg').textContent.length > 0", timeout=120_000)
            msg3 = pg.inner_text("#outMsg")
            print("competitive OD:", msg3)
            ok &= msg3 == EXPECTED_OD
            ok &= frame.locator("text=Positive control below the cut-off").count() == 1
        err = pg.inner_text("#err")
        if err.strip():
            print("page error:", err)
            ok = False
        b.close()
    print("OK" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

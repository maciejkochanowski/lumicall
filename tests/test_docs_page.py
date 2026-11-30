import re
from pathlib import Path

import lumicall

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs" / "index.html"


def test_online_page_pins_the_package_version():
    m = re.search(r'const LUMICALL_VERSION = "([^"]+)"', PAGE.read_text(encoding="utf-8"))
    assert m and m.group(1) == lumicall.__version__


def test_citation_file_names_the_package_version():
    m = re.search(r"^version: (\S+)$", (ROOT / "CITATION.cff").read_text(encoding="utf-8"), re.M)
    assert m and m.group(1) == lumicall.__version__

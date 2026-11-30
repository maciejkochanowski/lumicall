from importlib import resources

import pytest


@pytest.fixture
def example_paths(tmp_path):
    out = {}
    for name in ("example_plate.tsv", "example_negatives.txt"):
        data = resources.files("lumicall").joinpath("data", name).read_bytes()
        p = tmp_path / name
        p.write_bytes(data)
        out[name] = p
    return out

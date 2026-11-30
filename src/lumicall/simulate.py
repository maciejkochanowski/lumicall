"""Synthetic plates with known truth, for testing and for method comparisons."""

from __future__ import annotations

import math

import numpy as np

from .layout import Layout


def negative_wells(rng: np.random.Generator, n: int, mu: float, sigma: float, sd_r: float, n_wells: int = 2) -> np.ndarray:
    """RLU of n negative samples, shape (n, n_wells).

    Sample level ln(RLU) ~ N(mu, sigma); each well adds independent N(0, sd_r) on the log scale.
    """
    level = rng.normal(mu, sigma, size=(n, 1))
    return np.exp(level + rng.normal(0.0, sd_r, size=(n, n_wells)))


def simulate_plate(
    layout: Layout,
    rng: np.random.Generator,
    mu: float = math.log(27.0),
    sigma: float = 0.15,
    sd_r: float = 0.04,
    blank_mu: float = math.log(15.0),
    lod: float = 0.5,
    net_at_lod: float = 1.5,
    slope: float = 1.0,
    spiked: dict[str, float] | None = None,
) -> np.ndarray:
    """Return an 8 x 12 RLU grid.

    The net signal of a spiked sample at concentration c is
    net_at_lod * exp(mu) * (c / lod) ** slope, added to its own negative background.
    P1 and P10 are spiked at lod and 10 * lod; ``spiked`` maps sample IDs to concentrations.
    """
    spiked = spiked or {}
    grid = np.full((8, 12), np.nan)
    k = net_at_lod * math.exp(mu)

    def put(wells, conc: float, base_mu: float) -> None:
        level = rng.normal(base_mu, sigma)
        bg = math.exp(level)
        net = k * (conc / lod) ** slope if conc > 0 else 0.0
        for r, c in wells:
            grid[r, c] = (bg + net) * math.exp(rng.normal(0.0, sd_r))

    put(layout.controls["blank"], 0.0, blank_mu)
    put(layout.controls["neg"], 0.0, mu)
    put(layout.controls["p1"], lod, mu)
    put(layout.controls["p10"], 10 * lod, mu)
    for sid, wells in layout.samples:
        put(wells, spiked.get(sid, 0.0), mu)
    return grid

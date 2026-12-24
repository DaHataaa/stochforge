"""Demo: waiting-time distribution (WTD) bound and the 2601.04039 counterexample.

Reproduces the four-state counterexample from Jie Gu, arXiv:2601.04039, where
the WTD bound is strictly smaller than the TUR bound built from the same
partially observed link.  Also runs a short random search for new
counterexamples and plots the waiting-time densities.
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge import (
    entropy_bounds,
    plot_wtd_curves,
    search_wtd_tur_counterexample,
    wtd_bound,
)
from stochforge.wtd import counterexample_2601_04039

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


def main() -> None:
    ex = counterexample_2601_04039()
    W, link = ex["W"], ex["link"]
    eb = entropy_bounds(W, link)
    print("Explicit counterexample (arXiv:2601.04039, Eq. 12):")
    print(f"  observed link           = {eb['link']}")
    print(f"  exact entropy production= {eb['sigma_exact']:.8f}")
    print(f"  TUR bound sigma_TUR     = {eb['sigma_TUR']:.8f}")
    print(f"  WTD bound sigma_L       = {eb['sigma_WTD']:.8f}")
    print(f"    embedded-chain part   = {eb['sigma_l']:.8f}")
    print(f"    waiting-time part     = {eb['sigma_t']:.8f}")
    print(f"  both are valid bounds  = {eb['both_valid']}")
    print(f"  WTD tighter than TUR?  = {eb['wtd_tighter_than_tur']}")
    print(f"  ordering                = sigma_WTD={eb['sigma_WTD']:.3f} < sigma_TUR={eb['sigma_TUR']:.3f} < sigma={eb['sigma_exact']:.3f}")

    w = wtd_bound(W, link, return_curves=True)
    os.makedirs(FIG_DIR, exist_ok=True)
    fig, ax = plot_wtd_curves(w, save=os.path.join(FIG_DIR, "wtd_counterexample.png"))
    del fig, ax

    print("\nSearching random four-state networks for sigma_WTD < sigma_TUR ...")
    found = search_wtd_tur_counterexample(seed=3, max_trials=1500, n_grid=1500, tail_factor=28.0)
    if found is None:
        print("  no counterexample found in 1500 trials")
    else:
        print(f"  found at trial {found['trial']} (seed {found['seed']}):")
        print(f"    sigma_WTD = {found['sigma_WTD']:.6f}")
        print(f"    sigma_TUR = {found['sigma_TUR']:.6f}")
        print(f"    sigma     = {found['sigma_exact']:.6f}")
        print("    rates W (row convention):\n", np.round(found["W"], 5))
    print("saved figure: examples/figures/wtd_counterexample.png")


if __name__ == "__main__":
    main()

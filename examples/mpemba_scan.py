"""Scan random reversible equilibrium quenches for weak Mpemba crossings.

This is a small research probe: for each rate rule (Metropolis, Glauber,
heat-bath) and system size it samples quench protocols and reports:
  * fraction of protocols where the hot preparation starts farther (KL);
  * fraction of those with a detected crossing (weak or strong Mpemba);
  * median crossing time.

Run:  python examples/mpemba_scan.py
"""

from __future__ import annotations

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge import analyze_mpemba
from stochforge.search import random_quench


def scan(n: int, kind: str, trials: int, seed: int, t_max: float = 200.0) -> dict:
    rng = np.random.default_rng(seed)
    ordered = hits = strong = 0
    times = []
    for _ in range(trials):
        q = random_quench(n=n, rng=rng, kind=kind)
        r = analyze_mpemba(
            q["W"], q["p_hot"], q["p_cold"], metric="kl", tol=1e-8, t_max=t_max, n_grid=500
        )
        if r.initial_ordered:
            ordered += 1
            if r.has_mpemba:
                hits += 1
                times.append(r.crossing_time)
                if r.strong_relaxation:
                    strong += 1
    return {
        "n": n,
        "kind": kind,
        "trials": trials,
        "ordered": ordered,
        "mpemba": hits,
        "strong": strong,
        "median_t": float(np.median(times)) if times else float("nan"),
    }


def main() -> None:
    t0 = time.time()
    trials = 300
    print(f"{'n':>2} {'kind':>11} {'ordered':>8} {'mpemba':>8} {'weak/total':>11} {'strong':>7} {'med t*':>9}")
    for n in (3, 4, 5):
        for i, kind in enumerate(("metropolis", "glauber", "heatbath")):
            res = scan(n, kind, trials, seed=100 * n + i)
            frac = res["mpemba"] / max(1, res["ordered"])
            print(
                f"{n:2d} {kind:>11} {res['ordered']:8d} {res['mpemba']:8d} "
                f"{frac:11.3f} {res['strong']:7d} {res['median_t']:9.3g}"
            )
    print(f"elapsed {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()

"""Demo: exact first-passage/absorption tools and discrete-time Markov chains."""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge import (
    absorption_probabilities,
    check_first_passage_tur,
    committor,
    current_increments,
    dtmc_check_tur,
    dtmc_entropy_production,
    dtmc_finite_time_moments,
    dtmc_long_time_cumulants,
    first_passage_distribution,
    first_passage_ensemble,
    first_passage_stats,
    plot_first_passage_curves,
)

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


def main() -> None:
    # --- exact first-passage statistics for a 3-state CTMC -------------------
    W = np.array(
        [
            [-2.0, 1.0, 1.0],
            [0.5, -1.5, 1.0],
            [0.3, 0.2, -0.5],
        ]
    )
    st = first_passage_stats(W, [2], x0=0)
    print("CTMC first passage 0 -> {2}:")
    print(f"  exact mean = {st['mean']:.6f}, std = {st['std']:.6f}, CV = {st['cv']:.6f}")
    sim = first_passage_ensemble(W, 0, [2], 60.0, n_traj=20000, seed=5)
    print(f"  SSA   mean = {sim['mean_time']:.6f}, std = {sim['std_time']:.6f}")

    H = absorption_probabilities(W, [0, 2], x0=1)
    print(f"  absorption from state 1 into [0, 2]: {np.round(H, 6)}")
    print(f"  committor P(hit 0 before 2): {np.round(committor(W, [0], [2]), 6)}")

    dist = first_passage_distribution(W, [2], 0, np.linspace(0, 30, 2001))
    print(f"  integral of phase-type pdf = {np.trapezoid(dist['pdf'], dist['times']):.8f}")

    os.makedirs(FIG_DIR, exist_ok=True)
    fig, ax = plot_first_passage_curves(
        W, [2], 0, save=os.path.join(FIG_DIR, "first_passage_curves.png")
    )
    del fig, ax

    # First-passage TUR (large-current-threshold relation):
    # sigma * Var(T) / <T> >= 2.  Check the functional itself.
    print("\nfirst-passage TUR functional for sigma=4, <T>=2, Var(T)=3:")
    print(" ", check_first_passage_tur(4.0, 2.0, 3.0))

    # --- discrete-time Markov chain on a biased ring -------------------------
    n, p = 3, 0.6
    q = 1.0 - p
    P = np.zeros((n, n))
    for i in range(n):
        P[i, (i + 1) % n] += p
        P[i, (i - 1) % n] += q
    d = current_increments(n, 0, 1)
    sigma_step = dtmc_entropy_production(P)
    lt = dtmc_long_time_cumulants(P, d)
    res = dtmc_check_tur(sigma_step, lt["mean_rate"], lt["variance_rate"])
    print("\nbiased discrete-time ring (p=0.6, q=0.4):")
    print(f"  entropy production per step = {sigma_step:.6f}")
    print(f"  mean current rate           = {lt['mean_rate']:.6f}")
    print(f"  variance rate               = {lt['variance_rate']:.6f}")
    print("  discrete-time TUR (embedded CTMC bound, factor 2):")
    print(f"    ratio = sigma (Var + j^2)/j^2 = {res['ratio']:.6f}  satisfied={res['satisfied']}")
    print(f"    implied sigma bound           = {res['sigma_bound']:.6f}")
    print(f"    naive per-step ratio sigma Var/j^2 = {res['naive_ratio']:.6f} (< 2 possible)")
    ft = dtmc_finite_time_moments(P, d, 1000)
    print(f"  finite-time n=1000: mean={ft['mean']:.4f}, variance={ft['variance']:.4f}")
    print(f"  asymptotic check : n*mean_rate={1000*lt['mean_rate']:.4f}, "
          f"n*var_rate={1000*lt['variance_rate']:.4f}")
    print("saved figure: examples/figures/first_passage_curves.png")


if __name__ == "__main__":
    main()

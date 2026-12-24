"""Demo: multidimensional TUR (MTUR) with several monitored currents.

Computes the exact long-time current covariance matrix of a random six-state
nonequilibrium network, checks the matrix inequality
``C - (2/sigma) j j^T >= 0``, finds the best linear combination of currents and
compares the finite-time covariance with the asymptotic rate.
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge import (
    best_current_combination,
    check_mtur,
    current_increments,
    entropy_production_rate,
    finite_time_current_covariance,
    long_time_current_covariance,
    plot_current_covariance,
)

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


def main() -> None:
    rng = np.random.default_rng(11)
    n = 6
    W = rng.random((n, n)) + 0.05
    # Add a strong directed cycle to make the network clearly nonequilibrium.
    for i in range(n):
        W[i, (i + 1) % n] += 0.8
    np.fill_diagonal(W, 0.0)
    np.fill_diagonal(W, -W.sum(axis=1))

    currents = [
        current_increments(n, 0, 1),
        current_increments(n, 2, 3),
        current_increments(n, 4, 5),
    ]
    sigma = entropy_production_rate(W)
    lt = long_time_current_covariance(W, currents)
    mean = lt["mean_rate"]
    cov = lt["covariance_rate"]

    print(f"entropy production rate sigma = {sigma:.6f}")
    print("mean current rates          :", np.round(mean, 6))
    print("covariance rate matrix      :\n", np.round(cov, 6))

    res = check_mtur(sigma, mean, cov)
    print("\nMTUR check:")
    print(f"  Q = sigma / (j^T C^-1 j) = {res['ratio']:.6f}  (must be >= 2)")
    print(f"  implied sigma bound      = {res['sigma_bound']:.6f}")
    print(f"  matrix PSD               = {res['matrix_psd']}  (min eig = {res['min_eigenvalue']:.3e})")
    print(f"  satisfied                = {res['satisfied']}")
    print("  single-current ratios    :", np.round(res["per_current_ratio"], 4))

    best = best_current_combination(mean, cov)
    print("\noptimal current combination:")
    print("  weights        :", np.round(best["weights"], 4))
    print(f"  precision j^T C^-1 j = {best['precision']:.6f}")
    print(f"  tightened bound sigma >= {best['sigma_bound']:.6f}")

    ft = finite_time_current_covariance(W, currents, t=40.0)
    print("\nfinite-time t=40 (mean/t and cov/t vs asymptotic):")
    print("  mean/t :", np.round(ft["mean"] / 40.0, 6))
    print("  cov/t  :\n", np.round(ft["covariance"] / 40.0, 6))

    os.makedirs(FIG_DIR, exist_ok=True)
    fig, ax = plot_current_covariance(
        cov[:2, :2],
        mean[:2],
        sigma=sigma,
        save=os.path.join(FIG_DIR, "mtur_covariance.png"),
    )
    del fig, ax
    print("\nsaved figure: examples/figures/mtur_covariance.png")


if __name__ == "__main__":
    main()

"""Demo: observed-trajectory irreversibility bound on a hidden Markov chain.

Reproduces one of the strongest examples found by the adaptive campaign:
a hidden 5-state DTMC observed through a skewed 5 -> 4 mapping, where the
single-link TUR bound is tiny while the observed-path KL bound is large.

Run:  python examples/demo_trajectory_inference.py
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from stochforge import (
    best_observed_link_tur_bound_dtmc,
    deterministic_emission,
    dtmc_entropy_production,
    dtmc_stationary,
    estimate_observed_kl_rate,
)


def main() -> None:
    n_hidden, n_obs, alpha, seed = 5, 4, 0.189, 935287146
    rng = np.random.default_rng(seed)
    P = rng.dirichlet(np.full(n_hidden, alpha), size=n_hidden)
    pi = dtmc_stationary(P)
    # skewed surjective mapping (same construction as the campaign)
    labels = np.arange(n_obs)
    rng.shuffle(labels)
    m = np.full(n_hidden, labels[-1], dtype=np.int64)
    for o in range(n_obs - 1):
        m[o] = labels[o]
    m[n_obs - 1 :] = labels[-1]
    mapping = rng.permutation(n_obs)[m]
    E = deterministic_emission(mapping)
    sigma = dtmc_entropy_production(P, pi)
    old = best_observed_link_tur_bound_dtmc(P, mapping)

    out = estimate_observed_kl_rate(
        P, E, pi, T=200, n_sequences=2000, seed=12345, confidence=0.99, n_boot=300
    )
    print("hidden entropy production per step :", round(sigma, 6))
    print("mapping (hidden -> observed)       :", mapping.tolist())
    print("best single-link TUR bound         :", round(old["sigma_bound"], 6),
          f"({100 * old['sigma_bound'] / sigma:.1f}% of sigma)")
    print("observed-path KL estimate          :", round(out["sigma_obs"], 6),
          f"({100 * out['sigma_obs'] / sigma:.1f}% of sigma)")
    print("observed-path KL lower bound (99%) :", round(out["lower_bound"], 6),
          f"({100 * out['lower_bound'] / sigma:.1f}% of sigma)")
    print("CI                                 :", [round(out["ci_low"], 6), round(out["ci_high"], 6)])
    print("valid lower bound (<= sigma)       :", out["lower_bound"] <= sigma)


if __name__ == "__main__":
    main()

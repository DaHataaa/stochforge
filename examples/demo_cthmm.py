"""Demo: continuous-time observed-path KL bound on a hidden CTMC (waiting times).

Reproduces the strongest example found by the continuous-time adaptive campaign:
a hidden 5-state CTMC observed through a random 5 -> 4 partition.

Run:  python examples/demo_cthmm.py
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from stochforge import (
    ObservationModel,
    entropy_production_rate,
    evaluate_bounds,
    random_rate_matrix,
)
from stochforge.cthmm import estimate_observed_kl_rate_ctmc


def main() -> None:
    n_hidden, n_obs, sigma_log, seed = 5, 4, 1.315636367172659, 1614293513
    rng = np.random.default_rng(seed)
    W = random_rate_matrix(n_hidden, rng=rng, sigma_log=sigma_log)
    mapping = rng.integers(0, n_obs, size=n_hidden, dtype=np.int64)
    mapping[:n_obs] = np.arange(n_obs)
    rng.shuffle(mapping)
    model = ObservationModel.from_mapping(mapping)
    sigma = entropy_production_rate(W)
    links = [(a, b) for a in range(n_obs) for b in range(a + 1, n_obs)]
    eb = evaluate_bounds(
        W, model, link=links[0], links=links, include_wtd=True,
        wtd_kwargs={"n_grid": 2000, "tail_factor": 25.0},
    )
    old = eb["best_sigma_micro_bound"]
    out = estimate_observed_kl_rate_ctmc(
        W, mapping, n_paths=150, t_max=20.0, seed=12345, confidence=0.99, n_boot=250
    )
    print("hidden entropy production rate   :", round(sigma, 6))
    print("mapping (hidden -> observed)     :", mapping.tolist())
    print("old bounds (micro scope)         :")
    for b in eb["bounds"]:
        print(f"   {b.name:9s} {b.bound:.6f}  scope={b.scope}")
    print("best old bound                   :", round(old, 6), f"({100*old/sigma:.1f}% of sigma)")
    print("observed-path KL estimate        :", round(out["sigma_obs"], 6),
          f"({100*out['sigma_obs']/sigma:.1f}% of sigma)")
    print("observed-path KL lower bound 99% :", round(out["lower_bound"], 6),
          f"({100*out['lower_bound']/sigma:.1f}% of sigma)")
    print("CI                               :", [round(out["ci_low"], 6), round(out["ci_high"], 6)])
    print("valid lower bound (<= sigma)     :", out["lower_bound"] <= sigma)


if __name__ == "__main__":
    main()

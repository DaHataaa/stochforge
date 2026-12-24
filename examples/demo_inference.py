"""Demo of model-based inference bounds and finite-data estimators.

Run:  python examples/demo_inference.py
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge import (
    alternating_ring_example,
    estimate_tur_bound_from_samples,
    evaluate_bounds,
    gillespie_ensemble,
    observed_current_increments,
    observed_link_tur_bound,
    random_hidden_ctmc,
)


def show(title: str, out: dict) -> None:
    print("=" * 72)
    print(title)
    print("=" * 72)
    print(f"sigma_exact = {out['sigma_exact']:.6f}")
    if out.get("sigma_observed") is not None:
        print(f"sigma_observed = {out['sigma_observed']:.6f}")
    for b in out["bounds"]:
        print(f"  {b.name:9s} bound={b.bound:.6f}  scope={b.scope}  details_keys={sorted(b.details)}")
    if out.get("wtd_skipped"):
        print("  WTD skipped:", out["wtd_skipped"])
    print("best micro bound   :", out["best_sigma_micro_bound"])
    print("best observed bound:", out["best_sigma_observed_bound"])
    print()


def main() -> None:
    # 1. Driven ring observed through parity: bounds from observed currents see no current
    ring = alternating_ring_example()
    out = evaluate_bounds(ring["W"], ring["model"], link=(0, 1))
    show("1. Alternating ring: hidden dissipation (TUR/MTUR = 0)", out)

    # 2. Non-lumpable hidden chain: observed-link TUR/MTUR are valid micro bounds
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=1042, lumpable=False)
    out = evaluate_bounds(ex["W"], ex["model"], link=(0, 1), links=[(0, 1), (1, 2), (0, 2)])
    show("2. Non-lumpable hidden chain", out)

    # 3. Strongly lumpable hidden chain: WTD bound on the observed chain
    exl = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=1008, lumpable=True)
    out = evaluate_bounds(exl["W"], exl["model"], link=(0, 1), wtd_kwargs={"n_grid": 3000, "tail_factor": 30.0})
    show("3. Strongly lumpable hidden chain", out)

    # 4. Fully observed chain: all bounds have scope sigma_micro
    exf = random_hidden_ctmc(n_obs=4, n_hidden=1, seed=1007, lumpable=True)
    out = evaluate_bounds(exf["W"], exf["model"], link=(0, 1), wtd_kwargs={"n_grid": 3000, "tail_factor": 30.0})
    show("4. Fully observed chain", out)

    # 5. Finite-data TUR bound from simulated observed-link currents
    print("=" * 72)
    print("5. Finite-data TUR estimator (simulated trajectories)")
    print("=" * 72)
    T = 6.0
    d = observed_current_increments(ex["model"], (0, 1))
    ens = gillespie_ensemble(ex["W"], ex["pi"], T, n_traj=30000, seed=42, d=d)
    est = estimate_tur_bound_from_samples(ens["current"], T, n_boot=300, seed=1)
    exact = observed_link_tur_bound(ex["W"], ex["model"], (0, 1))
    exact_sigma = evaluate_bounds(ex["W"], ex["model"], include_wtd=False)["sigma_exact"]
    print(f"simulated mean rate   : {est['mean_rate']:.6f}   (exact {exact.details['mean_rate']:.6f})")
    print(f"simulated variance    : {est['variance_rate']:.6f}   (exact {exact.details['variance_rate']:.6f})")
    print(f"TUR bound estimate    : {est['sigma_bound']:.6f}   CI [{est['ci_low']:.6f}, {est['ci_high']:.6f}]")
    print(f"model TUR bound       : {exact.bound:.6f}")
    print(f"exact sigma           : {exact_sigma:.6f}")


if __name__ == "__main__":
    main()

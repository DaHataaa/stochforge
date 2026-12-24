"""Demo of partial-observation modules: lumping, hidden dissipation, HMM, waiting times.

Run:  python examples/demo_partial_observation.py
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from stochforge import (
    alternating_ring_example,
    benchmark_suite,
    empirical_occupation,
    hmm_forward,
    hmm_forward_backward,
    hmm_forward_batch,
    hmm_sample,
    is_strongly_lumpable,
    lumped_generator,
    projected_stationary,
    random_hidden_ctmc,
    simulate_observation,
    waiting_times,
)


def main() -> None:
    print("=" * 72)
    print("1. Driven 4-state ring observed through parity: hidden dissipation")
    print("=" * 72)
    ex = alternating_ring_example(k_plus=2.0, k_minus=0.5)
    print("lumpability error :", ex["lumpability_error"])
    print("strongly lumpable :", is_strongly_lumpable(ex["W"], ex["model"]))
    print("lumped generator  :\n", np.round(lumped_generator(ex["W"], ex["model"]), 6))
    print("pi observed       :", np.round(projected_stationary(ex["W"], ex["model"]), 6))
    print("sigma exact       :", round(ex["sigma_exact"], 6))
    print("sigma observed    :", round(ex["sigma_observed"], 6))

    print()
    print("=" * 72)
    print("2. Simulated micro path projected to observed transitions / waiting times")
    print("=" * 72)
    sim = simulate_observation(ex["W"], ex["model"], x0=0, t_max=20.0, seed=7)
    comp = sim["compressed"]
    print("micro jumps:", len(sim["times"]) - 1, " observed jumps:", len(comp["times"]) - 1)
    print("observed states (first 12):", comp["states"][:12])
    print("occupation fractions:", np.round(empirical_occupation(comp), 4))
    wt = waiting_times(comp)
    for key, arr in sorted(wt.items()):
        print(f"waiting times {key}: n={arr.size}, mean={arr.mean():.4f}")

    print()
    print("=" * 72)
    print("3. Non-lumpable hidden chain, coarse-grained generator")
    print("=" * 72)
    exn = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=4, lumpable=False)
    print("lumpability error:", round(exn["lumpability_error"], 6))
    print("sigma exact      :", round(exn["sigma_exact"], 6))
    from stochforge import coarse_grained_generator

    print("coarse-grained generator (approximation):\n", np.round(coarse_grained_generator(exn["W"], exn["model"]), 6))

    print()
    print("=" * 72)
    print("4. Discrete-time HMM: forward, forward-backward, batch native kernel")
    print("=" * 72)
    hmm = benchmark_suite("hmm", n_samples=1, seed=1)[0]
    P, E, pi = hmm["P"], hmm["E"], hmm["pi"]
    sample = hmm_sample(P, E, pi, 30, seed=5)
    fwd = hmm_forward(P, E, pi, sample["observations"])
    fb = hmm_forward_backward(P, E, pi, sample["observations"])
    print("log-likelihood:", round(fwd["log_likelihood"], 6))
    print("gamma shape:", fb["gamma"].shape, " row sums max err:", np.max(np.abs(fb["gamma"].sum(1) - 1)))
    rng = np.random.default_rng(0)
    seqs = [rng.integers(0, E.shape[0], size=int(rng.integers(1, 40))) for _ in range(200)]
    batch = hmm_forward_batch(P, E, pi, seqs)
    print("batch size:", batch["log_likelihood"].size, " native:", batch["native"])
    print("first three log-likelihoods:", np.round(batch["log_likelihood"][:3], 4))


if __name__ == "__main__":
    main()

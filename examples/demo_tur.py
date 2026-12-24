"""Basic TUR demonstration: two-state affinity scan and random networks.

Run:  python examples/demo_tur.py
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge import (
    check_tur,
    current_increments,
    entropy_production_rate,
    finite_time_current_moments,
    long_time_cumulants,
    stationary_distribution,
)


def ring_generator(affinity: float, n: int = 3) -> np.ndarray:
    """Unicyclic ring whose cycle affinity is ``affinity`` (a 3-state motor)."""
    k_plus = np.exp(affinity / (2.0 * n))
    k_minus = np.exp(-affinity / (2.0 * n))
    W = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        W[i, j] += k_plus
        W[j, i] += k_minus
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def random_generator(n: int, rng: np.random.Generator) -> np.ndarray:
    W = rng.random((n, n)) + 0.05
    np.fill_diagonal(W, 0.0)
    # add non-reversibility by biasing a random cycle
    for _ in range(2):
        i, j = rng.choice(n, size=2, replace=False)
        W[i, j] += rng.uniform(0.5, 2.0)
    np.fill_diagonal(W, 0.0)
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def main() -> None:
    print("=" * 72)
    print("3-state ring motor: TUR ratio Q = sigma * Var(J) / <J>^2 versus affinity")
    print("=" * 72)
    print(f"{'affinity':>10} {'sigma':>12} {'mean rate':>12} {'var rate':>12} {'Q':>10}")
    for affinity in [8.0, 4.0, 2.0, 1.0, 0.5, 0.2, 0.1, 0.03, 0.01]:
        W = ring_generator(affinity)
        sigma = entropy_production_rate(W)
        d = current_increments(3, 0, 1)
        lt = long_time_cumulants(W, d)
        q = sigma * lt["variance_rate"] / lt["mean_rate"] ** 2
        print(
            f"{affinity:10.3f} {sigma:12.6g} {lt['mean_rate']:12.6g} "
            f"{lt['variance_rate']:12.6g} {q:10.6f}"
        )
    print("As affinity -> 0 the ratio approaches the TUR bound 2.")

    print()
    print("=" * 72)
    print("Random 4-state networks: TUR check for every edge current")
    print("=" * 72)
    rng = np.random.default_rng(7)
    worst = np.inf
    for trial in range(5):
        W = random_generator(4, rng)
        sigma = entropy_production_rate(W)
        pi = stationary_distribution(W)
        rows = []
        for i in range(4):
            for j in range(i + 1, 4):
                d = current_increments(4, i, j)
                lt = long_time_cumulants(W, d)
                if abs(lt["mean_rate"]) < 1e-12:
                    continue
                chk = check_tur(sigma, lt["mean_rate"], lt["variance_rate"])
                rows.append((i, j, lt["mean_rate"], chk["ratio"], chk["satisfied"]))
                worst = min(worst, chk["ratio"])
        print(f"network {trial}: sigma={sigma:.4f}, pi={np.round(pi, 4)}")
        for i, j, mean, ratio, ok in rows:
            print(f"    edge {i}->{j}: mean={mean:+.5f}  Q={ratio:.5f}  TUR ok={ok}")
    print(f"minimum observed Q = {worst:.6f}  (must be >= 2)")

    print()
    print("=" * 72)
    print("Finite-time convergence to asymptotic cumulants (random network)")
    print("=" * 72)
    W = random_generator(4, np.random.default_rng(11))
    sigma = entropy_production_rate(W)
    d = current_increments(4, 0, 1)
    lt = long_time_cumulants(W, d)
    print(f"asymptotic: mean/t={lt['mean_rate']:.8f}, var/t={lt['variance_rate']:.8f}")
    print(f"{'t':>8} {'mean/t':>14} {'var/t':>14} {'Q_t':>10}")
    for t in [0.5, 1.0, 5.0, 20.0, 100.0, 500.0]:
        ft = finite_time_current_moments(W, d, t)
        qt = sigma * t * ft["variance"] / ft["mean"] ** 2 if ft["mean"] != 0 else np.nan
        print(
            f"{t:8.1f} {ft['mean']/t:14.8f} {ft['variance']/t:14.8f} {qt:10.6f}"
        )


if __name__ == "__main__":
    main()

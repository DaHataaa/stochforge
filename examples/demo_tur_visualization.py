"""TUR visualisation: network currents, TUR ratio, SCGF and rate function.

Run:  python examples/demo_tur_visualization.py
Outputs examples/figures/tur_dashboard.png
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from stochforge import (
    current_increments,
    entropy_production_rate,
    long_time_cumulants,
    plot_network,
    tur_ratio,
)

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


def ring_generator(affinity: float, n: int = 3) -> np.ndarray:
    kp = np.exp(affinity / (2 * n))
    km = np.exp(-affinity / (2 * n))
    W = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        W[i, j] += kp
        W[j, i] += km
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    d = current_increments(3, 0, 1)
    affinities = np.geomspace(0.02, 10.0, 80)
    qs = []
    for a in affinities:
        W = ring_generator(float(a))
        sigma = entropy_production_rate(W)
        lt = long_time_cumulants(W, d)
        qs.append(tur_ratio(sigma, lt["mean_rate"], lt["variance_rate"]))
    qs = np.asarray(qs)

    W = ring_generator(2.0)
    fig = plt.figure(figsize=(14.0, 9.0), layout="constrained")
    gs = fig.add_gridspec(2, 2)
    ax_net = fig.add_subplot(gs[0, 0])
    ax_q = fig.add_subplot(gs[0, 1])
    ax_scgf = fig.add_subplot(gs[1, 0])
    ax_rate = fig.add_subplot(gs[1, 1])
    plot_network(W, ax=ax_net, title="3-state ring motor: arrows = net current")
    ax_q.semilogx(affinities, qs, lw=2.0, color="#2ca02c")
    ax_q.axhline(2.0, color="k", ls="--", lw=1.0, label="TUR bound Q = 2")
    ax_q.set_xlabel("cycle affinity A")
    ax_q.set_ylabel(r"$Q=\sigma\,\mathrm{Var}(J)/\langle J\rangle^2$")
    ax_q.set_title("TUR saturation in linear response")
    ax_q.grid(True, which="both", alpha=0.25)
    ax_q.legend(fontsize=8)
    from stochforge import rate_function, scgf

    lt = long_time_cumulants(W, d)
    mean, var = lt["mean_rate"], lt["variance_rate"]
    chis = np.linspace(-5.0, 5.0, 161)
    lam = np.array([scgf(W, d, float(c)) for c in chis])
    ax_scgf.plot(chis, lam, color="#1f77b4", lw=2.0)
    ax_scgf.set_xlabel(r"$\chi$")
    ax_scgf.set_ylabel(r"$\lambda(\chi)$")
    ax_scgf.set_title("SCGF of the ring current (A = 2)")
    ax_scgf.grid(True, alpha=0.25)
    j_grid = np.linspace(max(0.0, mean - 5 * np.sqrt(var)), mean + 5 * np.sqrt(var), 121)
    I = rate_function(W, d, j_grid, chi_max=15.0)
    ax_rate.plot(j_grid, I, color="#d62728", lw=2.0)
    ax_rate.axvline(mean, color="k", ls=":", lw=1.0)
    ax_rate.set_xlabel(r"$j$")
    ax_rate.set_ylabel(r"$I(j)$")
    ax_rate.set_title("Rate function of the current")
    ax_rate.grid(True, alpha=0.25)
    out = os.path.join(FIG_DIR, "tur_dashboard.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print("saved", out)
    print("Q range:", float(qs.min()), float(qs.max()), "expected >= 2")


if __name__ == "__main__":
    main()

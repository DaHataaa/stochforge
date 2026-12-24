"""Mpemba effect demo: find a strong example, analyze it, plot relaxation.

Run:  python examples/demo_mpemba.py
Outputs a figure to examples/figures/mpemba_demo.png
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from stochforge import analyze_mpemba, evolve_from_modes, get_metric, spectral_modes
from stochforge.search import find_strong_mpemba_example, find_weak_mpemba_example


def print_result(title: str, ex: dict) -> None:
    r = ex["result"]
    print("=" * 72)
    print(title)
    print("=" * 72)
    print(f"edges={ex['edges']}  kind={ex['kind']}")
    print(f"energies={np.round(ex['energies'], 6)}")
    print(f"T_bath={ex['T_bath']:.6g}  T_hot={ex['T_hot']:.6g}  T_cold={ex['T_cold']:.6g}")
    print(r.summary())
    print("hot  coefficients:", np.round(r.coefficients_hot, 6))
    print("cold coefficients:", np.round(r.coefficients_cold, 6))
    print("eigenvalues      :", np.round(r.eigenvalues, 6))
    print()


def plot_pair(ax, ex: dict, metric_name: str, title: str) -> None:
    W = ex["W"]
    p_hot, p_cold = ex["p_hot"], ex["p_cold"]
    modes = spectral_modes(W)
    pi = modes.pi
    r = ex["result"]
    gap = -float(np.max(modes.eigenvalues[1:].real))
    t_max = max(50.0 / gap, (r.crossing_time or 1.0) * 3.0)
    t = np.geomspace(t_max * 1e-4, t_max, 500)
    metric = get_metric(metric_name)
    P_hot = evolve_from_modes(modes, p_hot, t)
    P_cold = evolve_from_modes(modes, p_cold, t)
    D_hot = np.array([metric(P_hot[i], pi) for i in range(len(t))])
    D_cold = np.array([metric(P_cold[i], pi) for i in range(len(t))])
    ax.loglog(t, D_hot, label="hot preparation", lw=2)
    ax.loglog(t, D_cold, label="cold preparation", lw=2)
    if r.crossing_time is not None:
        ax.axvline(r.crossing_time, color="k", ls="--", lw=1)
        ax.text(
            r.crossing_time,
            ax.get_ylim()[1] * 0.3,
            f"  t*={r.crossing_time:.3g}",
            fontsize=8,
        )
    ax.set_xlabel("time")
    ax.set_ylabel(f"{metric_name} distance to equilibrium")
    ax.set_title(title)
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.25)


def main() -> None:
    strong = find_strong_mpemba_example(seed=3)
    weak = find_weak_mpemba_example(seed=5)
    if strong is None or weak is None:
        print("Example search failed; increase max_trials.", file=sys.stderr)
        sys.exit(1)
    print_result("STRONG MPEMBA EXAMPLE (reversible, equilibrium quench)", strong)
    print_result("WEAK MPEMBA EXAMPLE (reversible, equilibrium quench)", weak)

    # Also show the strong example under other metrics.
    W, p_hot, p_cold = strong["W"], strong["p_hot"], strong["p_cold"]
    for metric in ["l1", "l2", "chi2", "hellinger", "max"]:
        r = analyze_mpemba(W, p_hot, p_cold, metric=metric)
        print(
            f"metric={metric:9s} has_mpemba={r.has_mpemba}  strong={r.strong_mpemba}  "
            f"t_cross={r.crossing_time}"
        )

    fig_dir = os.path.join(os.path.dirname(__file__), "figures")
    os.makedirs(fig_dir, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    plot_pair(axes[0], strong, "kl", "Strong Mpemba (KL divergence)")
    plot_pair(axes[1], weak, "kl", "Weak Mpemba (KL divergence)")
    fig.tight_layout()
    out = os.path.join(fig_dir, "mpemba_demo.png")
    fig.savefig(out, dpi=140)
    print("saved figure:", out)


if __name__ == "__main__":
    main()

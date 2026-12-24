"""Fokker-Planck Mpemba example in an asymmetric double-well potential.

Run:  python examples/demo_fokker.py
Outputs examples/figures/fokker_dashboard.png and fokker_interactive.html.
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
    analyze_fokker_mpemba,
    asymmetric_double_well,
    dashboard_fokker,
    distances_from_modes,
    interactive_relaxation_html,
    spectral_modes,
)

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    # Parameters found by random search over asymmetric double wells.
    b = 0.9598
    tilt = -0.4062
    cubic = 0.4304
    T_bath = 1.0
    T_hot = 2.1943
    T_cold = 1.5031
    Vf = lambda x: asymmetric_double_well(x, a=1.0, b=b, tilt=tilt, cubic=cubic)

    print("Grid convergence of the Fokker-Planck Mpemba crossing:")
    for N in (101, 121, 161, 241):
        ex = analyze_fokker_mpemba(
            Vf, T_bath, T_hot, T_cold, x_min=-2.5, x_max=2.5, N=N, n_grid=1200
        )
        r = ex["result"]
        modes = spectral_modes(ex["W"])
        Dstar = distances_from_modes(modes, ex["p_hot"], r.crossing_time, "kl")
        print(
            f"  N={N:3d}: has_mpemba={r.has_mpemba}, strong={r.strong_relaxation}, "
            f"t*={r.crossing_time:.5f}, D(t*)={Dstar:.3e}, lambda1={r.eigenvalues[1]:.5f}"
        )

    ex = analyze_fokker_mpemba(
        Vf, T_bath, T_hot, T_cold, x_min=-2.5, x_max=2.5, N=161, n_grid=2000
    )
    r = ex["result"]
    print()
    print(r.summary())
    print("hot  coefficients:", np.round(r.coefficients_hot[:5], 6))
    print("cold coefficients:", np.round(r.coefficients_cold[:5], 6))

    out = os.path.join(FIG_DIR, "fokker_dashboard.png")
    fig, _ = dashboard_fokker(
        ex,
        save=out,
        title="Mpemba effect in a 1D asymmetric double well (Fokker-Planck lattice)",
    )
    plt.close(fig)
    print("saved", out)

    out = os.path.join(FIG_DIR, "fokker_interactive.html")
    interactive_relaxation_html(ex, path=out)
    print("saved", out)


if __name__ == "__main__":
    main()

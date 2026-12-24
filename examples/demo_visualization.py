"""Visualisation dashboard: Mpemba, phase map, Gillespie trajectories, Plotly HTML.

Run:  python examples/demo_visualization.py
All outputs go to examples/figures/.
"""

from __future__ import annotations

import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from stochforge import (
    dashboard_mpemba,
    find_strong_mpemba_example,
    find_weak_mpemba_example,
    gillespie_ensemble,
    gillespie_trajectory,
    interactive_relaxation_html,
    interactive_trajectories_html,
    plot_mpemba_phase,
    plot_trajectories,
)

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    t0 = time.time()
    strong = find_strong_mpemba_example()
    weak = find_weak_mpemba_example()
    print("Strong example:", strong["kind"], strong["edges"], np.round(strong["energies"], 5))
    print(strong["result"].summary())
    print()

    # 1. Six-panel dashboard for the strong example
    out = os.path.join(FIG_DIR, "mpemba_dashboard_strong.png")
    dashboard_mpemba(strong, save=out, title="Strong Mpemba effect in a reversible Markov network")
    print("saved", out)

    # 2. Weak example dashboard
    out = os.path.join(FIG_DIR, "mpemba_dashboard_weak.png")
    dashboard_mpemba(weak, save=out, title="Weak Mpemba effect (no slow-mode suppression)")
    print("saved", out)

    # 3. Phase map (T_cold, T_hot)
    out = os.path.join(FIG_DIR, "mpemba_phase_map.png")
    plot_mpemba_phase(
        strong["edges"],
        strong["energies"],
        kind=strong["kind"],
        T_bath=strong["T_bath"],
        T_hot_range=(1.02, 1.9),
        T_cold_range=(1.005, 1.5),
        grid_size=18,
        save=out,
    )
    print("saved", out)

    # 4. Interactive HTML: relaxation curves and probabilities
    out = os.path.join(FIG_DIR, "mpemba_interactive.html")
    interactive_relaxation_html(strong, path=out)
    print("saved", out)

    # 5. Gillespie trajectories from the hot preparation
    W = strong["W"]
    x0 = int(np.argmax(strong["p_hot"]))
    t_max = 12.0
    trajs = [gillespie_trajectory(W, x0, t_max=t_max, seed=1000 + k) for k in range(14)]
    out = os.path.join(FIG_DIR, "gillespie_trajectories.png")
    fig, _ = plot_trajectories(trajs, max_trajectories=14, save=out)
    plt.close(fig)
    print("saved", out)
    out = os.path.join(FIG_DIR, "gillespie_interactive.html")
    interactive_trajectories_html(trajs, path=out, max_trajectories=14)
    print("saved", out)

    # 6. Parallel ensemble statistics vs exact time-averaged occupation
    t1 = time.time()
    ens = gillespie_ensemble(W, strong["p_hot"], t_max=t_max, n_traj=20_000, seed=7)
    print(
        f"Gillespie ensemble: 20000 trajectories in {time.time() - t1:.2f} s; "
        f"occupation mean = {np.round(ens['occupation_mean'], 4)}"
    )
    # exact time-averaged occupation  (1/T) int_0^T p0 exp(Wt) dt
    n = W.shape[0]
    M = np.block([[W, np.eye(n)], [np.zeros((n, n)), np.zeros((n, n))]])
    from scipy.linalg import expm

    E = expm(M * t_max)
    exact_occ = strong["p_hot"] @ E[:n, n:] / t_max
    print("exact occupation mean      =", np.round(exact_occ, 4))
    print(f"total time {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest

from stochforge import (
    analyze_fokker_mpemba,
    asymmetric_double_well,
    dashboard_fokker,
    dashboard_mpemba,
    find_strong_mpemba_example,
    gillespie_trajectory,
    interactive_relaxation_html,
    interactive_trajectories_html,
    plot_density_snapshots,
    plot_large_deviations,
    plot_mode_coefficients,
    plot_mpemba_phase,
    plot_network,
    plot_probabilities,
    plot_relaxation,
    plot_spectrum,
    plot_trajectories,
)


@pytest.fixture(scope="module")
def strong_example():
    return find_strong_mpemba_example()


@pytest.fixture(scope="module")
def fokker_example():
    Vf = lambda x: asymmetric_double_well(x, a=1.0, b=0.9598, tilt=-0.4062, cubic=0.4304)
    return analyze_fokker_mpemba(Vf, 1.0, 2.1943, 1.5031, x_min=-2.5, x_max=2.5, N=81, n_grid=600)


def test_particle_plots_smoke(strong_example, tmp_path):
    ex = strong_example
    fig, ax = plot_relaxation(ex, metrics=("kl", "l1"))
    fig.savefig(tmp_path / "rel.png")
    plt.close(fig)
    fig, ax = plot_probabilities(ex)
    plt.close(fig)
    fig, ax = plot_spectrum(ex["W"])
    plt.close(fig)
    fig, ax = plot_mode_coefficients(ex["result"])
    plt.close(fig)
    fig, ax = plot_network(ex["W"])
    plt.close(fig)
    fig, axes = dashboard_mpemba(ex)
    plt.close(fig)


def test_phase_map_smoke(strong_example):
    ex = strong_example
    fig, axes, data = plot_mpemba_phase(
        ex["edges"],
        ex["energies"],
        kind=ex["kind"],
        T_bath=ex["T_bath"],
        T_hot_range=(1.02, 1.9),
        T_cold_range=(1.005, 1.5),
        grid_size=6,
    )
    plt.close(fig)
    assert data["log_time"].shape == (6, 6)
    assert data["slow_overlap"].shape == (6, 6)


def test_gillespie_plots_and_html(strong_example, tmp_path):
    trajs = [gillespie_trajectory(strong_example["W"], 0, t_max=4.0, seed=100 + k) for k in range(4)]
    fig, ax = plot_trajectories(trajs)
    plt.close(fig)
    html = tmp_path / "traj.html"
    interactive_trajectories_html(trajs, path=str(html))
    assert html.exists() and html.stat().st_size > 1000
    html2 = tmp_path / "rel.html"
    interactive_relaxation_html(strong_example, path=str(html2))
    assert html2.exists() and html2.stat().st_size > 1000


def test_large_deviation_plot_smoke(tmp_path):
    from stochforge import current_increments

    n = 3
    A = 2.0
    kp, km = np.exp(A / (2 * n)), np.exp(-A / (2 * n))
    W = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        W[i, j] += kp
        W[j, i] += km
    np.fill_diagonal(W, -W.sum(axis=1))
    d = current_increments(n, 0, 1)
    fig, axes = plot_large_deviations(W, d, chi_max=3.0, n_chi=41)
    fig.savefig(tmp_path / "ld.png")
    plt.close(fig)


def test_fokker_dashboard_smoke(fokker_example, tmp_path):
    ex = fokker_example
    fig, axes = dashboard_fokker(ex)
    plt.close(fig)
    fig, ax = plot_density_snapshots(ex)
    plt.close(fig)
    fig, ax = plot_relaxation(ex, metrics=("kl",))
    plt.close(fig)
    assert ex["x"].shape == ex["V"].shape

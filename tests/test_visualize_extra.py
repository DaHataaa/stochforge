import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from stochforge import (
    analyze_local_mpemba,
    current_increments,
    entropy_production_rate,
    long_time_current_covariance,
    plot_current_covariance,
    plot_first_passage_curves,
    plot_local_mpemba,
    plot_wtd_curves,
    wtd_bound,
)
from stochforge.wtd import counterexample_2601_04039


def test_mtur_covariance_plot_smoke(tmp_path):
    rng = np.random.default_rng(1)
    n = 4
    W = rng.random((n, n)) + 0.05
    np.fill_diagonal(W, 0.0)
    np.fill_diagonal(W, -W.sum(axis=1))
    lt = long_time_current_covariance(
        W, [current_increments(n, 0, 1), current_increments(n, 1, 2)]
    )
    fig, ax = plot_current_covariance(
        lt["covariance_rate"], lt["mean_rate"], sigma=entropy_production_rate(W),
        save=str(tmp_path / "cov.png"),
    )
    plt.close(fig)
    assert (tmp_path / "cov.png").exists()


def test_first_passage_plot_smoke(tmp_path):
    W = np.array([[-2.0, 1.0, 1.0], [0.5, -1.5, 1.0], [0.3, 0.2, -0.5]])
    fig, ax = plot_first_passage_curves(W, [2], 0, save=str(tmp_path / "fpt.png"))
    plt.close(fig)
    assert (tmp_path / "fpt.png").exists()


def test_local_mpemba_and_wtd_plots_smoke(tmp_path):
    r = analyze_local_mpemba(
        4, 1.0, 3.505, 1.425, J=-1.0, h=0.2, observable="magnetization",
        k_modes=12, tol=1e-9, t_max=200.0, n_grid=200,
    )
    fig, ax = plot_local_mpemba(r, save=str(tmp_path / "local.png"))
    plt.close(fig)
    ex = counterexample_2601_04039()
    w = wtd_bound(ex["W"], ex["link"], n_grid=2000, return_curves=True)
    fig, ax = plot_wtd_curves(w, save=str(tmp_path / "wtd.png"))
    plt.close(fig)
    assert (tmp_path / "local.png").exists()
    assert (tmp_path / "wtd.png").exists()


def test_visualization_single_state_and_large_deviations_axes():
    from stochforge import (
        plot_large_deviations,
        plot_network,
        plot_probabilities,
        plot_relaxation,
        plot_spectrum,
    )

    W = np.zeros((1, 1))
    p = np.array([1.0])
    for fn, args in [
        (plot_probabilities, (W, p, p)),
        (plot_relaxation, (W, p, p)),
        (plot_spectrum, (W,)),
        (plot_network, (W,)),
    ]:
        fig, ax = fn(*args)
        plt.close(fig)
    # plot_large_deviations accepts an explicit axes array of length two.
    W3 = np.array([[-2.0, 1.0, 1.0], [0.5, -1.5, 1.0], [0.3, 0.2, -0.5]])
    d = current_increments(3, 0, 1)
    fig, axes = plt.subplots(1, 2)
    out_fig, out_axes = plot_large_deviations(W3, d, chi_max=3.0, n_chi=31, ax=np.array(axes))
    assert out_fig is fig and len(out_axes) == 2
    plt.close(fig)

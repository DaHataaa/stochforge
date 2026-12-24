"""Visualisation helpers for stochastic thermodynamics (matplotlib + optional plotly)."""

from __future__ import annotations

import os
from typing import Optional, Sequence

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

from .counting import long_time_cumulants, rate_function, scgf
from .markov import stationary_distribution
from .mpemba import (
    SpectralModes,
    analyze_mpemba,
    distances_from_modes,
    evolve_from_modes,
    spectral_modes,
)
from .networks import equilibrium_distribution, reversible_generator
from .thermodynamics import net_edge_currents

_PATH_COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]


def _save(fig, save: Optional[str]) -> None:
    if save:
        d = os.path.dirname(os.path.abspath(save))
        os.makedirs(d, exist_ok=True)
        fig.savefig(save, dpi=150, bbox_inches="tight")


def _unpack_example(ex_or_W, p_hot=None, p_cold=None):
    if isinstance(ex_or_W, dict):
        W = np.asarray(ex_or_W["W"], dtype=float)
        p_hot = ex_or_W["p_hot"] if p_hot is None else p_hot
        p_cold = ex_or_W["p_cold"] if p_cold is None else p_cold
        res = ex_or_W.get("result")
        return W, np.asarray(p_hot, float), np.asarray(p_cold, float), res
    if p_hot is None or p_cold is None:
        raise ValueError("p_hot and p_cold are required when W is given directly.")
    return np.asarray(ex_or_W, float), np.asarray(p_hot, float), np.asarray(p_cold, float), None


def _relaxation_gap(modes: SpectralModes) -> float:
    """Spectral gap of a generator (safe for single-state chains)."""
    if len(modes.eigenvalues) <= 1:
        return 1.0
    gap = -float(np.max(modes.eigenvalues[1:].real))
    if not np.isfinite(gap) or gap <= 0.0:
        return 1e-12
    return max(gap, 1e-12)


def _time_grid(modes: SpectralModes, t_max: Optional[float] = None, n_points: int = 500):
    gap = _relaxation_gap(modes)
    if t_max is None:
        t_max = 50.0 / gap
    t = np.geomspace(max(t_max * 1e-5, 1e-15), t_max, n_points)
    return t


def plot_relaxation(
    ex_or_W,
    p_hot=None,
    p_cold=None,
    metrics: Sequence[str] = ("kl",),
    t_max: Optional[float] = None,
    n_points: int = 500,
    ax=None,
    figsize=(8.0, 4.8),
    title: Optional[str] = None,
    loglog: bool = True,
    save: Optional[str] = None,
):
    """Plot distances to equilibrium for hot and cold preparations.

    Solid lines = hot preparation, dashed = cold; one colour per metric.
    Vertical dotted lines mark the first crossing time for each metric.
    """
    W, p_hot, p_cold, res = _unpack_example(ex_or_W, p_hot, p_cold)
    modes = spectral_modes(W)
    t = _time_grid(modes, t_max, n_points)
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    for im, mname in enumerate(metrics):
        color = _PATH_COLORS[im % len(_PATH_COLORS)]
        D_hot = np.asarray(distances_from_modes(modes, p_hot, t, mname), dtype=float)
        D_cold = np.asarray(distances_from_modes(modes, p_cold, t, mname), dtype=float)
        floor = 1e-300
        if loglog:
            ax.loglog(t, np.maximum(D_hot, floor), color=color, lw=2.0, label=f"hot, {mname}")
            ax.loglog(
                t, np.maximum(D_cold, floor), color=color, lw=1.8, ls="--", label=f"cold, {mname}"
            )
        else:
            ax.plot(t, D_hot, color=color, lw=2.0, label=f"hot, {mname}")
            ax.plot(t, D_cold, color=color, lw=1.8, ls="--", label=f"cold, {mname}")
        r = analyze_mpemba(W, p_hot, p_cold, metric=mname, t_max=t_max, n_grid=1500)
        if r.crossing_time is not None:
            ax.axvline(r.crossing_time, color=color, ls=":", lw=1.2, alpha=0.8)
            if loglog:
                ax.annotate(
                    f"t*={r.crossing_time:.3g}",
                    xy=(r.crossing_time, np.sqrt(float(np.nanmin(D_hot)) * float(D_hot[0])) if D_hot[0] > 0 else 1e-4),
                    color=color,
                    fontsize=8,
                    rotation=90,
                    va="bottom",
                    ha="right",
                )
    ax.set_xlabel("time")
    ax.set_ylabel("distance to equilibrium")
    if title is None:
        title = "Relaxation: hot vs cold" + (" (strong Mpemba)" if res is not None and res.strong_mpemba else "")
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, ncol=2, framealpha=0.85)
    if save:
        _save(fig, save)
    return fig, ax


def plot_probabilities(
    ex_or_W,
    p_hot=None,
    p_cold=None,
    states: Optional[Sequence[int]] = None,
    t_max: Optional[float] = None,
    n_points: int = 400,
    ax=None,
    figsize=(8.0, 4.8),
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Plot state probabilities p_i(t): hot solid, cold dashed, equilibrium dotted."""
    W, p_hot, p_cold, res = _unpack_example(ex_or_W, p_hot, p_cold)
    modes = spectral_modes(W)
    pi = modes.pi
    if states is None:
        states = list(range(len(pi)))
    gap = _relaxation_gap(modes)
    tt = np.linspace(0.0, t_max if t_max is not None else 15.0 / max(gap, 1e-12), n_points)
    P_hot = evolve_from_modes(modes, p_hot, tt)
    P_cold = evolve_from_modes(modes, p_cold, tt)
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    for k, i in enumerate(states):
        color = _PATH_COLORS[k % len(_PATH_COLORS)]
        ax.plot(tt, P_hot[:, i], color=color, lw=2.0, label=f"state {i} hot")
        ax.plot(tt, P_cold[:, i], color=color, lw=1.6, ls="--", label=f"state {i} cold")
        ax.axhline(pi[i], color=color, lw=0.8, ls=":", alpha=0.7)
    ax.set_xlabel("time")
    ax.set_ylabel(r"$p_i(t)$")
    ax.set_title(title or "State probabilities during relaxation")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.5, ncol=2, framealpha=0.85)
    if save:
        _save(fig, save)
    return fig, ax


def plot_spectrum(
    W_or_modes,
    ax=None,
    figsize=(5.2, 4.6),
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Scatter of the spectrum of the probability generator ``W.T`` in the complex plane."""
    modes = W_or_modes if isinstance(W_or_modes, SpectralModes) else spectral_modes(W_or_modes)
    ev = modes.eigenvalues
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(0.0, color="k", lw=0.8)
    ax.scatter(ev.real, ev.imag, s=55, color="#1f77b4", zorder=3)
    for k in range(1, len(ev)):  # skip stationary 0
        ax.annotate(
            f"$\\lambda_{k}$",
            (ev[k].real, ev[k].imag),
            textcoords="offset points",
            xytext=(5, 5),
            fontsize=9,
        )
    ax.set_xlabel(r"Re $\lambda$")
    ax.set_ylabel(r"Im $\lambda$")
    ax.set_title(title or "Relaxation spectrum")
    ax.grid(True, alpha=0.25)
    ax.set_xlim(min(ev.real) - 0.5 * (max(abs(ev.real)) + 1e-9), 0.5)
    if save:
        _save(fig, save)
    return fig, ax


def plot_mode_coefficients(
    result_or_coeffs,
    cold_coeffs=None,
    ax=None,
    figsize=(6.4, 4.2),
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Bar chart of non-stationary mode coefficients for hot and cold preparations."""
    if hasattr(result_or_coeffs, "coefficients_hot"):
        c_hot = np.asarray(result_or_coeffs.coefficients_hot)
        c_cold = np.asarray(result_or_coeffs.coefficients_cold)
    else:
        c_hot = np.asarray(result_or_coeffs)
        if cold_coeffs is None:
            raise ValueError("cold_coeffs is required when passing coefficient arrays.")
        c_cold = np.asarray(cold_coeffs)
    idx = np.arange(1, len(c_hot))
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    width = 0.38
    ax.bar(idx - width / 2, c_hot[idx], width=width, label="hot", color="#d62728")
    ax.bar(idx + width / 2, c_cold[idx], width=width, label="cold", color="#1f77b4")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_yscale("symlog", linthresh=1e-6)
    ax.set_xticks(idx)
    ax.set_xticklabels([f"$c_{{{k}}}$" for k in idx])
    ax.set_ylabel("mode coefficient")
    ax.set_title(title or "Spectral mode amplitudes")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend()
    if save:
        _save(fig, save)
    return fig, ax


def plot_network(
    W,
    positions=None,
    ax=None,
    figsize=(6.4, 6.0),
    title: Optional[str] = None,
    node_size: float = 650.0,
    cmap: str = "viridis",
    save: Optional[str] = None,
):
    """Draw the Markov network: node colour = stationary weight, arrows = net currents."""
    W = np.asarray(W, dtype=float)
    pi = stationary_distribution(W)
    J = net_edge_currents(W, pi)
    n = W.shape[0]
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for i in range(n):
        for j in range(i + 1, n):
            if W[i, j] + W[j, i] > 1e-14:
                G.add_edge(i, j)
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    if positions is None:
        if n <= 6:
            positions = nx.circular_layout(G)
        else:
            positions = nx.spring_layout(G, seed=0, weight=None)
    pos = np.array([positions[i] for i in range(n)], dtype=float)
    # topology
    for i, j in G.edges():
        ax.plot(
            [pos[i, 0], pos[j, 0]],
            [pos[i, 1], pos[j, 1]],
            color="#bbbbbb",
            lw=1.2,
            zorder=1,
        )
    # nodes
    sc = ax.scatter(
        pos[:, 0],
        pos[:, 1],
        s=node_size,
        c=pi,
        cmap=cmap,
        edgecolors="k",
        linewidths=1.0,
        zorder=3,
    )
    for i in range(n):
        ax.text(pos[i, 0], pos[i, 1], str(i), ha="center", va="center", fontsize=9, color="k", zorder=4)
    # net-current arrows
    max_cur = np.max(np.abs(J)) if n > 1 else 0.0
    if max_cur > 1e-14:
        for i in range(n):
            for j in range(i + 1, n):
                jij = J[i, j]
                if abs(jij) < 1e-12 * max_cur:
                    continue
                a, b = (i, j) if jij > 0 else (j, i)  # current flows a -> b
                start, end = pos[a], pos[b]
                vec = end - start
                L = np.linalg.norm(vec)
                if L < 1e-12:
                    continue
                shrink = node_size / 2500.0
                start2 = start + vec / L * min(0.18, 0.5 * shrink)
                end2 = end - vec / L * min(0.18, 0.5 * shrink)
                width = 1.0 + 4.5 * abs(jij) / max_cur
                ax.annotate(
                    "",
                    xy=end2,
                    xytext=start2,
                    arrowprops=dict(
                        arrowstyle="-|>",
                        color="#d62728",
                        lw=width,
                        shrinkA=0,
                        shrinkB=0,
                        alpha=0.85,
                        connectionstyle="arc3,rad=0.12",
                    ),
                    zorder=2,
                )
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title or "Markov network: colour = $\\pi_i$, arrows = net current")
    cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02)
    cbar.set_label(r"stationary weight $\pi_i$")
    if save:
        _save(fig, save)
    return fig, ax


def plot_trajectories(
    trajectories,
    ax=None,
    figsize=(8.0, 4.0),
    max_trajectories: int = 10,
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Plot piecewise-constant state trajectories from the Gillespie simulator.

    ``trajectories`` may be one dict ``{"times", "states"}`` or a list of such dicts.
    """
    if isinstance(trajectories, dict):
        trajectories = [trajectories]
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    for k, tr in enumerate(list(trajectories)[:max_trajectories]):
        ax.step(
            tr["times"],
            tr["states"],
            where="post",
            lw=1.1,
            alpha=0.8,
            color=_PATH_COLORS[k % len(_PATH_COLORS)],
        )
    ax.set_xlabel("time")
    ax.set_ylabel("state")
    ax.set_title(title or "Gillespie trajectories")
    ys = sorted({int(s) for tr in list(trajectories)[:max_trajectories] for s in tr["states"]})
    ax.set_yticks(ys)
    ax.grid(True, alpha=0.25)
    if save:
        _save(fig, save)
    return fig, ax


def plot_density_snapshots(
    ex,
    times: Optional[Sequence[float]] = None,
    ax=None,
    figsize=(8.0, 4.8),
    n_snapshots: int = 6,
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """For a Fokker-Planck example: density p(x,t) snapshots for hot and cold starts."""
    W = ex["W"]
    x = ex["x"]
    p_hot = ex["p_hot"]
    p_cold = ex["p_cold"]
    modes = spectral_modes(W)
    gap = _relaxation_gap(modes)
    if times is None:
        t_scale = 0.5 / max(gap, 1e-12)
        times = np.concatenate(([0.0], np.geomspace(t_scale * 0.02, t_scale * 2.0, n_snapshots - 1)))
    times = np.asarray(times, dtype=float)
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    cmap = plt.get_cmap("plasma")
    for k, t in enumerate(times):
        col = cmap(0.1 + 0.85 * k / max(1, len(times) - 1))
        ph = evolve_from_modes(modes, p_hot, float(t))
        pc = evolve_from_modes(modes, p_cold, float(t))
        ax.plot(x, ph, color=col, lw=2.0, label=f"hot t={t:.3g}")
        ax.plot(x, pc, color=col, lw=1.5, ls="--")
    ax.plot([], [], color="k", lw=1.5, ls="--", label="cold (dashed)")
    ax.set_xlabel("x")
    ax.set_ylabel(r"$p(x,t)$")
    ax.set_title(title or "Fokker-Planck density snapshots (hot solid, cold dashed)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.5, ncol=2)
    if save:
        _save(fig, save)
    return fig, ax


def plot_mpemba_phase(
    edges,
    energies,
    kind: str = "glauber",
    T_bath: float = 1.0,
    T_hot_range: tuple[float, float] = (1.05, 4.0),
    T_cold_range: tuple[float, float] = (1.02, 3.5),
    grid_size: int = 18,
    metric: str = "kl",
    figsize=(11.0, 4.4),
    save: Optional[str] = None,
):
    """Heatmaps of the crossing time and slow-mode overlap over (T_cold, T_hot).

    Returns ``(fig, axes, data)`` where data contains the grid and maps.
    """
    edges = list(edges)
    energies = np.asarray(energies, dtype=float)
    Th_vals = np.linspace(*T_hot_range, grid_size)
    Tc_vals = np.linspace(*T_cold_range, grid_size)
    W = reversible_generator(edges, energies, 1.0 / T_bath, kind=kind)
    Z = np.full((grid_size, grid_size), np.nan)  # rows T_hot, cols T_cold
    overlap = np.full_like(Z, np.nan)
    t_map = np.full_like(Z, np.nan)
    strong_map = np.zeros_like(Z, dtype=bool)
    for i, Th in enumerate(Th_vals):
        p_hot = equilibrium_distribution(energies, Th)
        for j, Tc in enumerate(Tc_vals):
            if Tc >= Th:
                continue
            p_cold = equilibrium_distribution(energies, Tc)
            r = analyze_mpemba(W, p_hot, p_cold, metric=metric, t_max=200.0, n_grid=300)
            overlap[i, j] = r.slow_overlap_hot
            if r.has_mpemba and r.initial_ordered:
                t_map[i, j] = r.crossing_time
                Z[i, j] = np.log10(max(r.crossing_time, 1e-12))
            strong_map[i, j] = r.strong_relaxation

    fig, axes = plt.subplots(1, 2, figsize=figsize)
    extent = [Tc_vals[0], Tc_vals[-1], Th_vals[0], Th_vals[-1]]
    im0 = axes[0].imshow(
        Z,
        origin="lower",
        aspect="auto",
        extent=extent,
        cmap="viridis",
        interpolation="nearest",
    )
    axes[0].set_xlabel(r"$T_{\rm cold}$")
    axes[0].set_ylabel(r"$T_{\rm hot}$")
    axes[0].set_title(f"Mpemba crossing time: log10(t*) ({kind})")
    fig.colorbar(im0, ax=axes[0], label=r"$\log_{10} t^*$")
    # mask invalid region for second panel
    ov = np.where(np.isfinite(overlap), np.log10(np.maximum(overlap, 1e-16)), np.nan)
    im1 = axes[1].imshow(
        ov,
        origin="lower",
        aspect="auto",
        extent=extent,
        cmap="magma",
        interpolation="nearest",
    )
    axes[1].set_xlabel(r"$T_{\rm cold}$")
    axes[1].set_ylabel(r"$T_{\rm hot}$")
    axes[1].set_title(r"Slow-mode overlap $\log_{10}|c_1^{\rm hot}|$")
    fig.colorbar(im1, ax=axes[1], label="log10 overlap")
    if strong_map.any():
        ii, jj = np.where(strong_map)
        axes[1].scatter(Tc_vals[jj], Th_vals[ii], s=8, color="cyan", label="strong")
        axes[1].legend(fontsize=8)
    fig.tight_layout()
    if save:
        _save(fig, save)
    return fig, axes, {
        "T_hot": Th_vals,
        "T_cold": Tc_vals,
        "log_time": Z,
        "slow_overlap": overlap,
        "strong": strong_map,
    }


def dashboard_mpemba(ex, save: Optional[str] = None, title: Optional[str] = None):
    """Six-panel overview of a particle-network Mpemba example."""
    W, p_hot, p_cold, res = _unpack_example(ex)
    fig, axes = plt.subplots(2, 3, figsize=(16.0, 9.0))
    plot_relaxation(ex, metrics=("kl", "l1"), ax=axes[0, 0])
    plot_probabilities(ex, ax=axes[0, 1])
    plot_spectrum(W, ax=axes[0, 2])
    plot_mode_coefficients(res if res is not None else analyze_mpemba(W, p_hot, p_cold), ax=axes[1, 0])
    try:
        plot_network(W, ax=axes[1, 1])
    except Exception:  # pragma: no cover - visual fallback only
        axes[1, 1].axis("off")
    # extra panel: other metrics
    plot_relaxation(ex, metrics=("l2", "chi2"), ax=axes[1, 2], title="Other metrics")
    if title:
        fig.suptitle(title, fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.96 if title else 1.0))
    if save:
        _save(fig, save)
    return fig, axes


def dashboard_fokker(ex, save: Optional[str] = None, title: Optional[str] = None):
    """Three-panel overview of a 1D Fokker-Planck Mpemba example."""
    W = ex["W"]
    x = ex["x"]
    V = ex["V"]
    modes = spectral_modes(W)
    gap = _relaxation_gap(modes)
    res = ex.get("result")
    tc = res.crossing_time if (res is not None and res.crossing_time is not None) else 0.3 / max(gap, 1e-12)
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.5))
    axes[0].plot(x, V, color="#1f77b4", lw=2.0)
    axes[0].fill_between(x, V, V.min() - 0.05 * np.ptp(V) - 1e-12, color="#1f77b4", alpha=0.12)
    axes[0].set_xlabel("x")
    axes[0].set_ylabel("V(x)")
    axes[0].set_title("Potential energy landscape")
    axes[0].grid(True, alpha=0.25)
    plot_relaxation(
        ex,
        metrics=("kl",),
        t_max=max(15.0 * tc, 1.0 / max(gap, 1e-12)),
        ax=axes[1],
        title="Relaxation (KL divergence)",
    )
    t_snaps = np.concatenate(([0.0], np.geomspace(tc * 0.05, tc * 4.0, 6)))
    plot_density_snapshots(ex, times=t_snaps, ax=axes[2], title="Density snapshots")
    if title:
        fig.suptitle(title, fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.95 if title else 1.0))
    if save:
        _save(fig, save)
    return fig, axes


def plot_large_deviations(
    W,
    d,
    chi_max: float = 6.0,
    n_chi: int = 161,
    ax=None,
    figsize=(10.5, 4.2),
    save: Optional[str] = None,
):
    """Two-panel plot: SCGF ``lambda(chi)`` and rate function ``I(j)`` of a current."""
    lt = long_time_cumulants(W, d)
    mean, var = lt["mean_rate"], lt["variance_rate"]
    if ax is None:
        fig, (ax0, ax1) = plt.subplots(1, 2, figsize=figsize)
    else:
        axes = np.atleast_1d(ax).ravel()
        if axes.size < 2:
            raise ValueError("Pass an axes array of length 2.")
        ax0, ax1 = axes[0], axes[1]
        fig = ax0.figure
    chis = np.linspace(-chi_max, chi_max, n_chi)
    lam = np.array([scgf(W, d, float(c)) for c in chis])
    ax0.plot(chis, lam, color="#1f77b4", lw=2.0)
    ax0.plot([0.0], [0.0], "o", color="k")
    ax0.set_xlabel(r"$\chi$")
    ax0.set_ylabel(r"$\lambda(\chi)$")
    ax0.set_title("SCGF (cumulant generating function)")
    ax0.grid(True, alpha=0.25)

    span = max(5.0 * np.sqrt(max(var, 1e-12)), 1e-3)
    j_grid = np.linspace(mean - span, mean + span, 121)
    I = rate_function(W, d, j_grid, chi_max=max(chi_max, 15.0))
    ax1.plot(j_grid, I, color="#d62728", lw=2.0)
    ax1.axvline(mean, color="k", ls=":", lw=1.0, label="mean current")
    ax1.set_xlabel(r"$j$")
    ax1.set_ylabel(r"$I(j)$")
    ax1.set_title("Large-deviation rate function")
    ax1.grid(True, alpha=0.25)
    ax1.legend(fontsize=8)
    fig.tight_layout()
    if save:
        _save(fig, save)
    return fig, (ax0, ax1)


# ---------------------------------------------------------------------------
# Interactive Plotly exports (optional; plotly is imported lazily)
# ---------------------------------------------------------------------------
def interactive_relaxation_html(ex, path: Optional[str] = None, n_points: int = 400):
    """Build an interactive Plotly figure with relaxation curves and probabilities."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    W, p_hot, p_cold, res = _unpack_example(ex)
    modes = spectral_modes(W)
    pi = modes.pi
    gap = _relaxation_gap(modes)
    t_max = 50.0 / max(gap, 1e-12)
    t = np.geomspace(max(t_max * 1e-5, 1e-15), t_max, n_points)
    fig = make_subplots(
        rows=1,
        cols=2,
        subplot_titles=("Distance to equilibrium", "State probabilities p_i(t)"),
    )
    colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]
    for k, mname in enumerate(("kl", "l1")):
        D_hot = np.maximum(np.asarray(distances_from_modes(modes, p_hot, t, mname), float), 1e-300)
        D_cold = np.maximum(np.asarray(distances_from_modes(modes, p_cold, t, mname), float), 1e-300)
        fig.add_trace(
            go.Scatter(x=t, y=D_hot, mode="lines", name=f"hot {mname}", line=dict(color=colors[k], width=3)),
            row=1,
            col=1,
        )
        fig.add_trace(
            go.Scatter(
                x=t, y=D_cold, mode="lines", name=f"cold {mname}",
                line=dict(color=colors[k], width=2, dash="dash"),
            ),
            row=1,
            col=1,
        )
    tlin = np.linspace(0, 15.0 / max(gap, 1e-12), 300)
    Ph = evolve_from_modes(modes, p_hot, tlin)
    Pc = evolve_from_modes(modes, p_cold, tlin)
    for i in range(len(pi)):
        fig.add_trace(
            go.Scatter(x=tlin, y=Ph[:, i], mode="lines", name=f"p{i} hot", line=dict(color=colors[i % 6], width=2)),
            row=1, col=2,
        )
        fig.add_trace(
            go.Scatter(
                x=tlin, y=Pc[:, i], mode="lines", name=f"p{i} cold",
                line=dict(color=colors[i % 6], width=1.5, dash="dash"),
            ),
            row=1, col=2,
        )
    fig.update_xaxes(title_text="time", type="log", row=1, col=1)
    fig.update_yaxes(title_text="distance", type="log", row=1, col=1)
    fig.update_xaxes(title_text="time", row=1, col=2)
    fig.update_yaxes(title_text="probability", row=1, col=2)
    fig.update_layout(template="plotly_white", height=480, width=1200)
    if path:
        d = os.path.dirname(os.path.abspath(path))
        os.makedirs(d, exist_ok=True)
        fig.write_html(path, include_plotlyjs="cdn")
    return fig


def interactive_trajectories_html(trajectories, path: Optional[str] = None, max_trajectories: int = 15):
    """Build an interactive Plotly figure of Gillespie state trajectories."""
    import plotly.graph_objects as go

    if isinstance(trajectories, dict):
        trajectories = [trajectories]
    fig = go.Figure()
    for k, tr in enumerate(list(trajectories)[:max_trajectories]):
        fig.add_trace(
            go.Scatter(
                x=tr["times"], y=tr["states"], mode="lines", name=f"traj {k}",
                line=dict(shape="hv", width=1.5),
            )
        )
    fig.update_layout(
        template="plotly_white",
        xaxis_title="time",
        yaxis_title="state",
        height=450,
        width=1000,
        title="Gillespie trajectories",
    )
    if path:
        d = os.path.dirname(os.path.abspath(path))
        os.makedirs(d, exist_ok=True)
        fig.write_html(path, include_plotlyjs="cdn")
    return fig

# ---------------------------------------------------------------------------
# Plots for the 0.4.0 engines: MTUR covariance, first passage, local Mpemba,
# waiting-time densities
# ---------------------------------------------------------------------------
def plot_current_covariance(
    covariance,
    mean=None,
    sigma: Optional[float] = None,
    ax=None,
    figsize=(5.6, 5.2),
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Covariance ellipses (1 and 2 sigma) of a two-current fluctuation vector.

    ``covariance`` is a 2x2 covariance (or covariance-rate) matrix and ``mean``
    is the mean-current vector.  If ``sigma`` (entropy production rate) is
    given, the MTUR bound ``sigma >= 2 * j^T C^{-1} j`` is annotated in the title.
    """
    from matplotlib.patches import Ellipse

    C = np.asarray(covariance, dtype=float)
    if C.shape != (2, 2):
        raise ValueError("plot_current_covariance needs a 2x2 covariance matrix.")
    C = 0.5 * (C + C.T)
    j = np.zeros(2) if mean is None else np.asarray(mean, dtype=float)
    if j.shape != (2,):
        raise ValueError("mean must be a length-2 vector.")
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    vals, vecs = np.linalg.eigh(C)
    order = np.argsort(vals)[::-1]
    vals = np.maximum(vals[order], 0.0)
    vecs = vecs[:, order]
    angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
    for factor, alpha in ((1.0, 0.28), (2.0, 0.12)):
        width = 2.0 * factor * np.sqrt(vals[0])
        height = 2.0 * factor * np.sqrt(vals[1])
        ell = Ellipse(
            xy=tuple(j), width=width, height=height, angle=angle,
            facecolor="#1f77b4", edgecolor="#1f77b4", alpha=alpha, lw=1.4,
        )
        ax.add_patch(ell)
    ax.annotate(
        "", xy=tuple(j), xytext=(0.0, 0.0),
        arrowprops=dict(arrowstyle="-|>", color="#d62728", lw=2.0),
    )
    ax.plot([0.0], [0.0], "ko", ms=4)
    ax.set_xlabel(r"$J_1$")
    ax.set_ylabel(r"$J_2$")
    ax.grid(True, alpha=0.25)
    ax.set_aspect("equal", adjustable="datalim")
    if title is None:
        title = "Current covariance (1 and 2 sigma)"
        if sigma is not None:
            try:
                from .mtur import mtur_precision

                prec = mtur_precision(j, C)
                if prec > 0.0:
                    title += f"  |  MTUR Q = {sigma / prec:.3g}"
            except Exception:  # pragma: no cover - annotation only
                pass
    ax.set_title(title)
    if save:
        _save(fig, save)
    return fig, ax


def plot_first_passage_curves(
    W,
    target,
    x0,
    t_max: Optional[float] = None,
    n_points: int = 400,
    ax=None,
    figsize=(8.0, 4.6),
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Plot the phase-type first-passage density and survival function."""
    from .first_passage import first_passage_distribution, first_passage_stats

    stats = first_passage_stats(W, target, x0=x0 if np.ndim(x0) == 0 else None)
    if t_max is None:
        if np.ndim(x0) == 0:
            scale = stats["mean"]
        else:
            mv = stats["mean_vector"]
            scale = float(np.max(mv[np.isfinite(mv)])) if np.any(np.isfinite(mv)) else 1.0
        t_max = 5.0 * max(float(scale), 1e-9)
    times = np.linspace(0.0, float(t_max), int(n_points))
    dist = first_passage_distribution(W, target, x0, times)
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    ax.plot(times, dist["survival"], color="#1f77b4", lw=2.0, label="survival S(t)")
    ax.plot(times, dist["cdf"], color="#2ca02c", lw=1.8, ls="--", label="CDF F(t)")
    ax.plot(times, dist["pdf"], color="#d62728", lw=1.8, label="density f(t)")
    if np.ndim(x0) == 0 and np.isfinite(stats.get("mean", np.nan)):
        ax.axvline(stats["mean"], color="k", ls=":", lw=1.0, label=f"mean={stats['mean']:.3g}")
    ax.set_xlabel("time")
    ax.set_ylabel("probability / density")
    ax.set_title(title or "First-passage distribution")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8)
    if save:
        _save(fig, save)
    return fig, ax


def plot_local_mpemba(
    result: dict,
    ax=None,
    figsize=(7.2, 4.6),
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Plot local-observable relaxation ``D_hot(t)`` vs ``D_cold(t)`` (log-log)."""
    times = np.asarray(result["times"], dtype=float)
    dh = np.maximum(np.asarray(result["D_hot"], dtype=float), 1e-300)
    dc = np.maximum(np.asarray(result["D_cold"], dtype=float), 1e-300)
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    ax.loglog(times[times > 0], dh[times > 0], color="#d62728", lw=2.0, label="hot")
    ax.loglog(times[times > 0], dc[times > 0], color="#1f77b4", lw=1.8, ls="--", label="cold")
    t_cross = result.get("crossing_time")
    if t_cross is not None:
        ax.axvline(t_cross, color="k", ls=":", lw=1.2)
        ax.annotate(
            f"t*={t_cross:.3g}", xy=(t_cross, 0.5), xycoords=("data", "axes fraction"),
            fontsize=8, rotation=90, va="center", ha="right",
        )
    obs = result.get("observable", "observable")
    ax.set_xlabel("time")
    ax.set_ylabel(f"|O(t) - O_eq|  ({obs})")
    if title is None:
        flags = []
        if result.get("has_mpemba"):
            flags.append("Mpemba")
        if result.get("strong_mpemba"):
            flags.append("strong")
        suffix = " (" + ", ".join(flags) + ")" if flags else ""
        title = f"Local Mpemba relaxation, N={result.get('N')}{suffix}"
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    if save:
        _save(fig, save)
    return fig, ax


def plot_wtd_curves(
    wtd_result: dict,
    ax=None,
    figsize=(7.6, 4.4),
    title: Optional[str] = None,
    save: Optional[str] = None,
):
    """Plot waiting-time densities ``psi_++`` and ``psi_--`` of a WTD bound.

    Pass the dictionary returned by
    ``wtd_bound(..., return_curves=True)``.
    """
    if "times" not in wtd_result or "psi_pp" not in wtd_result:
        raise ValueError("Pass a wtd_bound(..., return_curves=True) result.")
    times = np.asarray(wtd_result["times"], dtype=float)
    pp = np.maximum(np.asarray(wtd_result["psi_pp"], dtype=float), 1e-300)
    mm = np.maximum(np.asarray(wtd_result["psi_mm"], dtype=float), 1e-300)
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    ax.semilogy(times, pp, color="#d62728", lw=2.0, label=r"$\psi_{++}(t)$")
    ax.semilogy(times, mm, color="#1f77b4", lw=1.8, ls="--", label=r"$\psi_{--}(t)$")
    ax.set_xlabel("waiting time t")
    ax.set_ylabel("density")
    if title is None:
        title = (
            f"WTD densities (link {wtd_result.get('link')}): "
            f"sigma_L={wtd_result.get('sigma_L', float('nan')):.3g}"
        )
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    if save:
        _save(fig, save)
    return fig, ax

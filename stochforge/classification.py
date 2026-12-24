"""Classification helpers for strong Mpemba relaxation on finite graphs.

The strong Mpemba condition for an equilibrium quench is that the hot Gibbs
preparation has zero overlap with the slowest non-stationary mode of the
relaxation generator.  For a fixed graph and energy landscape the slow-mode
coefficient is scanned as a function of ``beta_hot`` and roots are refined by
Brent's method (same protocol as :func:`stochforge.search.find_strong_mpemba_example`).

This module factors that protocol into a reusable routine for a fixed network
and provides ``classify_graph_atlas`` for scanning all connected graphs with
``n <= 7`` nodes.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
from scipy.optimize import brentq

from .mpemba import _slow_subspace, analyze_mpemba, spectral_modes
from .networks import (
    connected_graph_atlas,
    equilibrium_distribution,
    reversible_generator,
)


def find_strong_mpemba_for_network(
    edges,
    energies,
    kind: str = "glauber",
    T_bath: float = 1.0,
    beta_scan: Optional[tuple[float, float]] = None,
    n_scan: int = 120,
    metrics: Sequence[str] = ("kl",),
    min_gap_ratio: float = 5.0,
    cold_fractions: Sequence[float] = (0.3, 0.5, 0.7),
    tol: float = 1e-7,
    n_grid: int = 2000,
) -> Optional[dict]:
    """Find a strong Mpemba quench for one graph and one energy landscape.

    Returns a protocol dictionary (same fields as
    :func:`stochforge.search.find_strong_mpemba_example`) or ``None``.
    """
    edges = [tuple(map(int, e)) for e in edges]
    energies = np.asarray(energies, dtype=float)
    n = energies.shape[0]
    if np.ptp(energies) < 1e-8:
        return None
    if beta_scan is None:
        beta_scan = (0.03 / T_bath, 0.97 / T_bath)
    W = reversible_generator(edges, energies, 1.0 / T_bath, kind=kind)
    modes = spectral_modes(W)
    slow = _slow_subspace(modes)
    if slow.size != 1:
        return None
    if len(modes.eigenvalues) >= 3:
        r1 = -float(modes.eigenvalues[1].real)
        r2 = -float(modes.eigenvalues[2].real)
        if r1 <= 1e-12 or r2 / r1 < min_gap_ratio:
            return None

    def coeff(beta: float) -> float:
        p = equilibrium_distribution(energies, 1.0 / beta)
        return float(np.real(modes.coefficients(p)[slow[0]]))

    betas = np.linspace(beta_scan[0], beta_scan[1], n_scan)
    vals = np.array([coeff(b) for b in betas])
    for i in range(len(betas) - 1):
        if vals[i] * vals[i + 1] >= 0.0:
            continue
        try:
            beta_hot = brentq(coeff, betas[i], betas[i + 1], xtol=1e-13)
        except ValueError:
            continue
        T_hot = 1.0 / beta_hot
        if T_hot <= T_bath * (1.0 + 1e-6):
            continue
        p_hot = equilibrium_distribution(energies, T_hot)
        for frac in cold_fractions:
            T_cold = T_bath + frac * (T_hot - T_bath)
            if T_cold <= T_bath or T_cold >= T_hot:
                continue
            p_cold = equilibrium_distribution(energies, T_cold)
            for metric in metrics:
                res = analyze_mpemba(
                    W, p_hot, p_cold, metric=metric, tol=tol, n_grid=n_grid
                )
                if res.strong_mpemba:
                    return {
                        "n": int(n),
                        "edges": edges,
                        "energies": energies,
                        "T_bath": float(T_bath),
                        "T_hot": float(T_hot),
                        "T_cold": float(T_cold),
                        "kind": kind,
                        "W": W,
                        "p_hot": p_hot,
                        "p_cold": p_cold,
                        "result": res,
                    }
    return None


def classify_graph_atlas(
    n: int = 4,
    n_energy_samples: int = 5,
    seed: int = 0,
    energy_scale: float = 2.0,
    kinds: Sequence[str] = ("glauber", "heatbath", "metropolis"),
    max_graphs: Optional[int] = None,
    **kwargs,
) -> dict:
    """Scan connected graphs on ``n`` nodes with random energy landscapes.

    For every graph and every energy sample the strong-Mpemba root search is
    run (one randomly chosen rate kind per energy sample).  Returns a summary
    with per-graph hit counts, the list of found examples and the total count.
    ``max_graphs`` limits the number of graphs for quick exploratory scans.
    """
    if n < 3 or n > 7:
        raise ValueError("connected_graph_atlas is available for 3 <= n <= 7.")
    rng = np.random.default_rng(seed)
    atlas = connected_graph_atlas(n)
    if max_graphs is not None:
        atlas = atlas[: int(max_graphs)]
    per_graph_hits = np.zeros(len(atlas), dtype=int)
    examples: list[dict] = []
    checked = 0
    for g_idx, edges in enumerate(atlas):
        for _ in range(int(n_energy_samples)):
            energies = rng.normal(0.0, energy_scale, n)
            energies -= energies[0]
            if np.ptp(energies) < 1e-8:
                continue
            kind = str(rng.choice(list(kinds)))
            checked += 1
            ex = find_strong_mpemba_for_network(
                edges, energies, kind=kind, **kwargs
            )
            if ex is not None:
                per_graph_hits[g_idx] += 1
                ex["graph_index"] = int(g_idx)
                examples.append(ex)
    return {
        "n": int(n),
        "n_graphs": len(atlas),
        "n_checked": int(checked),
        "per_graph_hits": per_graph_hits,
        "n_found": len(examples),
        "examples": examples,
    }


__all__ = ["find_strong_mpemba_for_network", "classify_graph_atlas"]

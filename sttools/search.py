"""Small search utilities: random quench protocols and example generators."""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.optimize import brentq

from .mpemba import _slow_subspace, analyze_mpemba, spectral_modes
from .networks import equilibrium_distribution, random_connected_edges, reversible_generator


def random_quench(
    n: int = 4,
    rng: Optional[np.random.Generator] = None,
    energy_scale: float = 1.5,
    T_bath: float = 1.0,
    T_hot_range: tuple[float, float] = (1.8, 5.0),
    T_cold_frac: tuple[float, float] = (0.1, 0.9),
    extra_edge_prob: float = 0.4,
    kind: Optional[str] = None,
) -> dict:
    """Sample a random reversible equilibrium-quench protocol.

    Returns a dict with ``edges, energies, T_bath, T_hot, T_cold, kind, W,
    p_hot, p_cold`` (``p_hot`` and ``p_cold`` are Gibbs distributions at
    ``T_hot`` and ``T_cold``).
    """
    rng = np.random.default_rng() if rng is None else rng
    edges = random_connected_edges(n, extra_edge_prob=extra_edge_prob, rng=rng)
    energies = rng.normal(0.0, energy_scale, n)
    energies -= energies[0]
    T_hot = float(rng.uniform(*T_hot_range))
    T_cold = float(T_bath + rng.uniform(*T_cold_frac) * (T_hot - T_bath))
    if kind is None:
        kind = str(rng.choice(["metropolis", "glauber", "heatbath"]))
    W = reversible_generator(edges, energies, 1.0 / T_bath, kind=kind)
    p_hot = equilibrium_distribution(energies, T_hot)
    p_cold = equilibrium_distribution(energies, T_cold)
    return {
        "edges": edges,
        "energies": energies,
        "T_bath": T_bath,
        "T_hot": T_hot,
        "T_cold": T_cold,
        "kind": kind,
        "W": W,
        "p_hot": p_hot,
        "p_cold": p_cold,
    }


def find_strong_mpemba_example(
    n: int = 5,
    seed: int = 3,
    max_trials: int = 20000,
    beta_scan: tuple[float, float] = (0.03, 0.97),
    n_scan: int = 120,
    metrics: tuple[str, ...] = ("kl",),
    min_gap_ratio: float = 5.0,
) -> Optional[dict]:
    """Search for a reversible equilibrium quench with strong Mpemba effect.

    For a random graph and energies, the slowest-mode coefficient of the hot
    Gibbs preparation is scanned as a function of ``beta_hot``; sign changes
    are refined by Brent's method.  A candidate is accepted when the resulting
    ``T_hot`` gives strong Mpemba relaxation and an actual crossing.

    ``min_gap_ratio`` filters out nearly degenerate slow modes: the second
    decay rate must exceed the first by this factor, so that the crossing
    happens at a well-resolved distance rather than at ~1e-70.

    Returns a dict with the protocol and the :class:`MpembaResult`, or ``None``.
    """
    rng = np.random.default_rng(seed)
    T_bath = 1.0
    for _ in range(max_trials):
        edges = random_connected_edges(n, extra_edge_prob=0.5, rng=rng)
        energies = rng.normal(0.0, 2.0, n)
        energies -= energies[0]
        if np.ptp(energies) < 1e-8:
            continue
        kind = str(rng.choice(["glauber", "heatbath", "metropolis"]))
        W = reversible_generator(edges, energies, 1.0 / T_bath, kind=kind)
        modes = spectral_modes(W)
        slow = _slow_subspace(modes)
        if slow.size != 1:
            continue
        if len(modes.eigenvalues) >= 3:
            r1 = -float(modes.eigenvalues[1].real)
            r2 = -float(modes.eigenvalues[2].real)
            if r1 <= 1e-12 or r2 / r1 < min_gap_ratio:
                continue

        def coeff(beta: float, energies=energies, modes=modes, slow=slow) -> float:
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
            for frac in (0.3, 0.5, 0.7):
                T_cold = T_bath + frac * (T_hot - T_bath)
                p_cold = equilibrium_distribution(energies, T_cold)
                for metric in metrics:
                    res = analyze_mpemba(
                        W, p_hot, p_cold, metric=metric, tol=1e-7, n_grid=2000
                    )
                    if res.strong_mpemba:
                        return {
                            "n": n,
                            "edges": edges,
                            "energies": energies,
                            "T_bath": T_bath,
                            "T_hot": T_hot,
                            "T_cold": T_cold,
                            "kind": kind,
                            "W": W,
                            "p_hot": p_hot,
                            "p_cold": p_cold,
                            "result": res,
                        }
    return None


def find_weak_mpemba_example(
    n: int = 4,
    seed: int = 5,
    max_trials: int = 3000,
    metric: str = "kl",
) -> Optional[dict]:
    """Search for a reversible equilibrium quench with weak (non-strong) Mpemba."""
    rng = np.random.default_rng(seed)
    for _ in range(max_trials):
        q = random_quench(n=n, rng=rng)
        res = analyze_mpemba(
            q["W"], q["p_hot"], q["p_cold"], metric=metric, tol=1e-8, t_max=200.0, n_grid=600
        )
        if res.has_mpemba and not res.strong_relaxation:
            return {**q, "result": res}
    return None

"""Steady-state thermodynamics: entropy production, activity, TUR functionals."""

from __future__ import annotations

from typing import Optional

import numpy as np

from .markov import stationary_distribution, validate_generator


def _get_pi(W, pi):
    if pi is None:
        return stationary_distribution(validate_generator(W))
    pi = np.asarray(pi, dtype=float)
    if pi.ndim != 1 or pi.shape[0] != np.shape(W)[0]:
        raise ValueError("pi has incompatible shape.")
    return pi


def entropy_production_rate(W, pi: Optional[np.ndarray] = None) -> float:
    """Entropy production rate ``sigma = sum_{i<j} (J_ij - J_ji) ln(J_ij / J_ji)``.

    ``J_ij = pi_i W_ij`` is the one-way stationary flux.  If an edge carries a
    nonzero current in only one direction, the rate diverges and ``inf`` is
    returned.
    """
    W = validate_generator(W)
    pi = _get_pi(W, pi)
    F = pi[:, None] * W
    n = W.shape[0]
    sigma = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            a = F[i, j]
            b = F[j, i]
            if a == 0.0 and b == 0.0:
                continue
            if a <= 0.0 or b <= 0.0:
                return float("inf")
            sigma += (a - b) * np.log(a / b)
    return float(max(sigma, 0.0))


def mean_activity(W, pi: Optional[np.ndarray] = None) -> float:
    """Mean number of jumps per unit time: ``sum_{i != j} pi_i W_ij``."""
    W = validate_generator(W)
    pi = _get_pi(W, pi)
    off = W.copy()
    np.fill_diagonal(off, 0.0)
    return float(np.sum(pi[:, None] * off))


def net_edge_currents(W, pi: Optional[np.ndarray] = None) -> np.ndarray:
    """Antisymmetric net current matrix ``J_ij = pi_i W_ij - pi_j W_ji``."""
    W = validate_generator(W)
    pi = _get_pi(W, pi)
    J = pi[:, None] * W
    return J - J.T


def tur_ratio(sigma: float, mean: float, variance: float) -> float:
    """Dimensionless TUR product ``Q = sigma * Var(J) / <J>^2``.

    The standard steady-state TUR for Markov jump processes reads ``Q >= 2``.
    """
    if mean == 0.0:
        raise ValueError("Mean current must be non-zero to define the TUR ratio.")
    if variance < 0.0 and variance > -1e-12:
        variance = 0.0
    if variance < 0.0:
        raise ValueError("Variance must be non-negative.")
    return float(sigma * variance / (mean * mean))


def tur_sigma_bound(mean: float, variance: float) -> float:
    """Lower bound on sigma implied by the TUR: ``sigma >= 2 <J>^2 / Var(J)``."""
    if variance <= 0.0:
        return float("inf")
    return float(2.0 * mean * mean / variance)


def check_tur(sigma: float, mean: float, variance: float, tol: float = 1e-8) -> dict:
    """Convenience checker returning both the ratio and the implied bound."""
    q = tur_ratio(sigma, mean, variance)
    return {
        "ratio": q,
        "satisfied": bool(q >= 2.0 - tol),
        "sigma_bound": tur_sigma_bound(mean, variance),
    }

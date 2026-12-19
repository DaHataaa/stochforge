"""Continuous-time Markov chains: validation, stationary distribution, propagation."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np
from scipy.linalg import expm


class MarkovChainError(ValueError):
    """Raised for invalid generators or degenerate stationary distributions."""


def validate_generator(W, atol: float = 1e-9) -> np.ndarray:
    """Return a sanitised float copy of ``W`` after checking generator axioms.

    Tiny negative off-diagonal roundoff (within ``atol``) is clipped to zero
    and the diagonal is recomputed so that every row sums to zero *exactly*
    (to floating-point rounding).  Larger violations raise
    :class:`MarkovChainError`.
    """
    W = np.array(W, dtype=float, copy=True)
    if W.ndim != 2 or W.shape[0] != W.shape[1]:
        raise MarkovChainError("Generator must be a square matrix.")
    if W.shape[0] == 0:
        raise MarkovChainError("Generator must be non-empty.")
    if not np.all(np.isfinite(W)):
        raise MarkovChainError("Generator entries must be finite.")
    off = W.copy()
    np.fill_diagonal(off, 0.0)
    if np.any(off < -atol):
        raise MarkovChainError("Off-diagonal rates must be non-negative.")
    row_sums = W.sum(axis=1)
    if not np.allclose(row_sums, 0.0, atol=1e-7 * max(1.0, np.max(np.abs(W)))):
        raise MarkovChainError("Rows of a generator must sum to zero.")
    # Sanitise tiny numerical noise and enforce exact conservation.
    np.fill_diagonal(off, 0.0)
    if np.any(off < 0.0):
        off[off < 0.0] = 0.0
    np.fill_diagonal(off, -off.sum(axis=1))
    return off


def stationary_distribution(W, tol: float = 1e-9) -> np.ndarray:
    """Solve ``pi @ W = 0``, ``sum(pi) = 1`` for an ergodic generator.

    Raises ``MarkovChainError`` if no non-negative normalised solution exists.
    """
    W = validate_generator(W)
    n = W.shape[0]
    # Try the native C/AVX2 kernel first (falls back to LAPACK solve below).
    try:
        from . import native as native_mod

        if native_mod.available():
            try:
                pi = native_mod.stationary(W)
                if pi.shape == (n,) and np.all(np.isfinite(pi)) and np.all(pi >= 0.0):
                    s = pi.sum()
                    if s > 0.0:
                        pi = pi / s
                        res = pi @ W
                        if np.max(np.abs(res)) <= 1e-7 * max(1.0, np.max(np.abs(W))) + tol:
                            return pi
            except Exception:
                pass
    except Exception:
        pass
    A = W.T.copy()
    # Replace the last equation by normalisation.
    A[-1, :] = 1.0
    b = np.zeros(n)
    b[-1] = 1.0
    try:
        pi = np.linalg.solve(A, b)
    except np.linalg.LinAlgError as exc:  # pragma: no cover - defensive
        raise MarkovChainError("Could not solve for a stationary distribution.") from exc
    if np.any(pi < -1e-7):
        raise MarkovChainError("Generator is not ergodic: negative stationary weight.")
    pi = np.clip(pi, 0.0, None)
    s = pi.sum()
    if s <= 0 or not np.isfinite(s):
        raise MarkovChainError("Generator is not ergodic.")
    pi /= s
    res = pi @ W
    if np.max(np.abs(res)) > 1e-7 * max(1.0, np.max(np.abs(W))) + tol:
        raise MarkovChainError(
            "Stationary distribution check failed (generator may be reducible)."
        )
    return pi


@dataclass
class CTMC:
    """Ergodic continuous-time Markov chain on ``n`` states."""

    W: np.ndarray
    pi: np.ndarray = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.W = validate_generator(self.W).copy()
        self.W.setflags(write=False)
        pi = stationary_distribution(self.W)
        self.pi = pi
        self.pi.setflags(write=False)

    @property
    def n(self) -> int:
        return self.W.shape[0]

    def is_reversible(self, atol: float = 1e-9) -> bool:
        """Detailed balance check."""
        J = self.pi[:, None] * self.W
        return bool(np.allclose(J, J.T, atol=atol, rtol=1e-7))

    def propagate(self, p0, t: float) -> np.ndarray:
        """Return ``p0 @ expm(W t)`` for a row probability vector (or matrix of rows)."""
        p0 = np.asarray(p0, dtype=float)
        if t < 0:
            raise ValueError("Time must be non-negative.")
        if p0.ndim == 1:
            return p0 @ expm(self.W * t)
        return p0 @ expm(self.W * t)

    def relax(self, p0, t: float) -> np.ndarray:
        """Alias for :meth:`propagate`."""
        return self.propagate(p0, t)

    def mean_jump_rate(self) -> float:
        """Mean number of jumps per unit time in stationarity (dynamical activity)."""
        off = self.W.copy()
        np.fill_diagonal(off, 0.0)
        return float(np.sum(self.pi[:, None] * off))

    def net_edge_currents(self, pi: Optional[np.ndarray] = None) -> np.ndarray:
        """Net currents ``J_ij = pi_i W_ij - pi_j W_ji`` (antisymmetric matrix)."""
        pi = self.pi if pi is None else np.asarray(pi, dtype=float)
        J = pi[:, None] * self.W
        return J - J.T

    def entropy_production_rate(self, pi: Optional[np.ndarray] = None) -> float:
        """Entropy production rate in a steady state.

        Returns ``inf`` if the stationary state is not supported on the
        reversible part of every edge with nonzero current.
        """
        pi = self.pi if pi is None else np.asarray(pi, dtype=float)
        F = pi[:, None] * self.W
        n = self.n
        sigma = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                a = F[i, j]
                b = F[j, i]
                if a == 0.0 and b == 0.0:
                    continue
                if a == 0.0 or b == 0.0:
                    return float("inf")
                sigma += (a - b) * np.log(a / b)
        return float(max(sigma, 0.0))

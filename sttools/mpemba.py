"""Mpemba effect for Markovian relaxation: spectral modes, crossing times, criteria."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional, Union

import numpy as np
from scipy.optimize import brentq

from .markov import stationary_distribution, validate_generator
from .metrics import get_metric, get_delta_metric, get_delta_metric_batch


@dataclass
class SpectralModes:
    """Eigen-decomposition of the distribution generator ``W.T``.

    Attributes
    ----------
    eigenvalues : ndarray, shape (n,)
        Sorted by decreasing real part; ``eigenvalues[0] ~ 0``.
    right : ndarray, shape (n, n)
        Columns ``v_k``: right eigenvectors of ``W.T`` (probability modes).
        ``right[:, 0]`` is the stationary distribution ``pi``.
    left : ndarray, shape (n, n)
        Rows ``w_k^T``: dual covectors (left eigenvectors of ``W.T``) with
        ``left @ right = I``.  ``left[0]`` is the vector of ones.
    reversible : bool
        Whether the generator satisfies detailed balance with respect to ``pi``.
    """

    eigenvalues: np.ndarray
    right: np.ndarray
    left: np.ndarray
    reversible: bool
    pi: np.ndarray

    def coefficients(self, p0) -> np.ndarray:
        """Coefficients ``c_k = w_k^T p0`` in the mode expansion of ``p0``."""
        p0 = np.asarray(p0, dtype=float)
        return self.left @ p0


def spectral_modes(W, pi: Optional[np.ndarray] = None, tol: float = 1e-9) -> SpectralModes:
    """Compute the spectral decomposition of the probability generator ``W.T``.

    For reversible chains the generator is symmetrised so that eigenvalues and
    eigenvectors are real and stable.  For general ergodic chains a complex
    eigendecomposition is matched into dual bases.
    """
    W = validate_generator(W)
    n = W.shape[0]
    if pi is None:
        pi = stationary_distribution(W)
    pi = np.asarray(pi, dtype=float)

    # Reversibility check.
    J = pi[:, None] * W
    reversible = bool(np.allclose(J, J.T, atol=1e-8, rtol=1e-7))
    # Symmetrisation requires strictly positive stationary weights; with
    # underflowed (numerically zero) weights fall back to the general branch.
    use_sym = reversible and bool(np.all(pi > 0.0))

    if use_sym:
        sq = np.sqrt(pi)
        S = (sq[:, None] * W) / sq[None, :]
        S = 0.5 * (S + S.T)
        vals, U = np.linalg.eigh(S)
        order = np.argsort(vals)[::-1]
        vals = vals[order].astype(float)
        U = U[:, order]
        if U[:, 0].sum() < 0:
            U[:, 0] *= -1.0
        right = sq[:, None] * U
        left = U.T / sq[None, :]
        # Clean tiny numerical eigenvalues.
        if abs(vals[0]) < 1e-8 * max(1.0, np.max(np.abs(vals))):
            vals[0] = 0.0
        # Exact stationary mode for numerical hygiene.
        right[:, 0] = pi
        left[0, :] = 1.0
        return SpectralModes(vals, right, left, True, pi)

    # General (non-reversible) case: match left and right eigenvectors by eigenvalue.
    A = W.T
    evals_r, V = np.linalg.eig(A)
    evals_l, U = np.linalg.eig(W)
    order = np.argsort(evals_r.real)[::-1]
    evals_r = evals_r[order]
    V = V[:, order]

    from scipy.optimize import linear_sum_assignment

    cost = np.abs(evals_r[:, None] - evals_l[None, :])
    rows, cols = linear_sum_assignment(cost)
    # rows should already be 0..n-1; reorder cols accordingly
    U = U[:, cols]

    # Normalise dual pairs w_k^T v_k = 1.
    for k in range(n):
        ov = U[:, k] @ V[:, k]
        if abs(ov) < 1e-12:
            # Degenerate matching: fall back to a pseudo-inverse based dual basis.
            pass
        else:
            U[:, k] = U[:, k] / ov

    # Force the stationary mode at index 0.
    zero_idx = int(np.argmin(np.abs(evals_r)))
    if zero_idx != 0:
        evals_r[[0, zero_idx]] = evals_r[[zero_idx, 0]]
        V[:, [0, zero_idx]] = V[:, [zero_idx, 0]]
        U[:, [0, zero_idx]] = U[:, [zero_idx, 0]]
    # Fix any drift of the stationary pair.
    V[:, 0] = pi
    U[:, 0] = 1.0
    right = V
    left = U.T
    # If the dual basis is still not exact due to degeneracy, use inverse of right.
    if not np.allclose(left @ right, np.eye(n), atol=1e-7):
        left = np.linalg.inv(right)
    # For complex modes ensure coefficients produce real probabilities by
    # construction; eigenvalues sorted by real part.
    return SpectralModes(evals_r, right, left, False, pi)


def evolve_from_modes(
    modes: SpectralModes,
    p0,
    t: Union[float, np.ndarray],
) -> np.ndarray:
    """Evolve initial distribution ``p0`` using the spectral expansion.

    Returns a real distribution for a scalar ``t`` or a matrix of rows
    ``(len(t), n)`` for a 1-D array of times.
    """
    p0 = np.asarray(p0, dtype=float)
    c = modes.coefficients(p0)
    if np.ndim(t) == 0:
        tt = float(t)
        p = modes.right @ (c * np.exp(modes.eigenvalues * tt))
        return np.real(p)
    tt = np.atleast_1d(np.asarray(t, dtype=float))
    coeff = c[None, :] * np.exp(np.outer(tt, modes.eigenvalues))
    P = coeff @ modes.right.T
    return np.real(P)


def deviation_from_modes(
    modes: SpectralModes,
    p0,
    t: Union[float, np.ndarray],
) -> np.ndarray:
    """Deviation ``p(t) - pi`` from the spectral expansion without adding ``pi``.

    This is accurate for exponentially tiny deviations where ``p(t)`` itself
    would round to ``pi`` in double precision.
    """
    p0 = np.asarray(p0, dtype=float)
    c = modes.coefficients(p0).copy()
    c[0] = 0.0
    ev = modes.eigenvalues
    if np.ndim(t) == 0:
        delta = modes.right @ (c * np.exp(ev * float(t)))
        return np.real(delta)
    tt = np.atleast_1d(np.asarray(t, dtype=float))
    coeff = c[None, :] * np.exp(np.outer(tt, ev))
    return np.real(coeff @ modes.right.T)


def distances_from_modes(
    modes: SpectralModes,
    p0,
    t: Union[float, np.ndarray],
    metric: Union[str, Callable] = "kl",
):
    """Distance(s) to equilibrium evaluated accurately from the deviation vector."""
    dm = get_delta_metric(metric)
    pi = modes.pi
    if dm is None:
        metric_fn = get_metric(metric)
        if np.ndim(t) == 0:
            return float(metric_fn(evolve_from_modes(modes, p0, float(t)), pi))
        P = evolve_from_modes(modes, p0, np.atleast_1d(t))
        return np.array([metric_fn(P[i], pi) for i in range(P.shape[0])])
    delta = deviation_from_modes(modes, p0, t)
    if np.ndim(t) == 0:
        return float(dm(delta, pi))
    delta = np.atleast_2d(delta)
    batch = get_delta_metric_batch(metric)
    if batch is not None:
        return np.asarray(batch(delta, pi), dtype=float)
    return np.array([float(dm(delta[i], pi)) for i in range(delta.shape[0])])


def _to_modes(W_or_modes, pi=None) -> SpectralModes:
    if isinstance(W_or_modes, SpectralModes):
        return W_or_modes
    return spectral_modes(W_or_modes, pi=pi)


def _slow_subspace(modes: SpectralModes, tol: float = 1e-8) -> np.ndarray:
    """Indices of the non-stationary modes with the largest real part."""
    n = len(modes.eigenvalues)
    if n < 2:
        return np.array([], dtype=int)
    lam1 = modes.eigenvalues[1].real
    scale = max(1.0, abs(lam1))
    return np.array(
        [k for k in range(1, n) if abs(modes.eigenvalues[k].real - lam1) <= tol * scale],
        dtype=int,
    )


def crossing_time(
    W_or_modes,
    p_hot,
    p_cold,
    pi: Optional[np.ndarray] = None,
    metric: Union[str, Callable] = "kl",
    t_max: Optional[float] = None,
    n_grid: int = 4000,
    tol: float = 1e-12,
) -> Optional[float]:
    """First time ``t > 0`` at which ``D(p_hot(t), pi) = D(p_cold(t), pi)``.

    The "hot" preparation is assumed to start farther from equilibrium:
    ``D(p_hot(0), pi) > D(p_cold(0), pi)``.  Returns ``None`` if the initial
    ordering is reverse or if no crossing is detected up to ``t_max``.
    """
    modes = _to_modes(W_or_modes, pi=pi)
    pi = modes.pi

    p_hot = np.asarray(p_hot, dtype=float)
    p_cold = np.asarray(p_cold, dtype=float)
    d_hot0 = float(distances_from_modes(modes, p_hot, 0.0, metric))
    d_cold0 = float(distances_from_modes(modes, p_cold, 0.0, metric))
    if not (d_hot0 > d_cold0 + tol):
        return None

    if t_max is None:
        if len(modes.eigenvalues) < 2:
            return None
        rates = -modes.eigenvalues[1:].real
        pos = rates[rates > 1e-14]
        if pos.size == 0:
            return None
        # D(t) ~ exp(-2 r1 t); below ~1e-280 the square underflows in double.
        t_max = 300.0 / float(np.min(pos))
    t_max = float(t_max)
    if t_max <= 0:
        return None

    # Geometric grid from very early times plus a few linear points.
    t_geo = np.geomspace(max(t_max * 1e-12, 1e-15), t_max, n_grid)
    gap1 = max(1e-14, -float(modes.eigenvalues[1].real))
    t_lin = np.linspace(0.0, min(t_max, 10.0 / gap1), 200)
    t_grid = np.unique(np.concatenate(([0.0], t_geo, t_lin)))
    D_hot = np.asarray(distances_from_modes(modes, p_hot, t_grid, metric), dtype=float)
    D_cold = np.asarray(distances_from_modes(modes, p_cold, t_grid, metric), dtype=float)
    f = D_hot - D_cold
    floor = 1e-280

    # First sign change from + to - (stop before both distances underflow).
    for i in range(len(t_grid) - 1):
        if D_hot[i] < floor and D_cold[i] < floor:
            break
        if f[i] > 0.0 and f[i + 1] <= 0.0:
            a, b = float(t_grid[i]), float(t_grid[i + 1])

            def g(t):
                return float(
                    distances_from_modes(modes, p_hot, float(t), metric)
                    - distances_from_modes(modes, p_cold, float(t), metric)
                )

            if f[i + 1] == 0.0:
                # Could be underflow rather than a true zero; check the sign just before b.
                mid = b - 1e-6 * max(1.0, b)
                if g(mid) <= 0.0:
                    return b
            try:
                return float(brentq(g, a, b, xtol=1e-14 * max(1.0, b), rtol=1e-12, maxiter=200))
            except ValueError:
                return 0.5 * (a + b)
    return None


@dataclass
class MpembaResult:
    """Diagnostics of a Mpemba comparison between two preparations."""

    metric: str
    D_hot_0: float
    D_cold_0: float
    initial_ordered: bool
    crossing_time: Optional[float]
    has_mpemba: bool
    strong_mpemba: bool
    strong_relaxation: bool
    slow_overlap_hot: float
    slow_overlap_cold: float
    suppressed_modes_hot: int
    suppressed_modes_cold: int
    leading_mode_hot: Optional[int]
    leading_mode_cold: Optional[int]
    coefficients_hot: np.ndarray
    coefficients_cold: np.ndarray
    eigenvalues: np.ndarray
    reversible: bool

    def summary(self) -> str:
        lines = [
            f"metric={self.metric}  reversible={self.reversible}",
            f"D_hot(0)={self.D_hot_0:.6g}  D_cold(0)={self.D_cold_0:.6g}  ordered={self.initial_ordered}",
            f"has_mpemba={self.has_mpemba}  t_cross={self.crossing_time}",
            f"strong_relaxation={self.strong_relaxation}  strong_mpemba={self.strong_mpemba}",
            f"slow_overlap_hot={self.slow_overlap_hot:.3e}  slow_overlap_cold={self.slow_overlap_cold:.3e}",
            f"suppressed_hot={self.suppressed_modes_hot}  suppressed_cold={self.suppressed_modes_cold}",
        ]
        return "\n".join(lines)


def analyze_mpemba(
    W,
    p_hot,
    p_cold,
    pi: Optional[np.ndarray] = None,
    metric: Union[str, Callable] = "kl",
    tol: float = 1e-8,
    t_max: Optional[float] = None,
    n_grid: int = 4000,
) -> MpembaResult:
    """Full Mpemba diagnostics for two initial distributions evolving under ``W``.

    ``p_hot`` is the preparation that starts farther from the stationary state
    (in the chosen metric); ``p_cold`` is the closer one.  The function checks
    the initial ordering, locates the first crossing time, and inspects the
    spectral coefficients to detect strong Mpemba relaxation (suppression of
    the slowest non-stationary mode).
    """
    W = validate_generator(W)
    modes = spectral_modes(W, pi=pi)
    pi = modes.pi
    metric_name = metric if isinstance(metric, str) else getattr(metric, "__name__", "custom")

    p_hot = np.asarray(p_hot, dtype=float)
    p_cold = np.asarray(p_cold, dtype=float)
    d_hot0 = float(distances_from_modes(modes, p_hot, 0.0, metric))
    d_cold0 = float(distances_from_modes(modes, p_cold, 0.0, metric))
    ordered = bool(d_hot0 > d_cold0 + 1e-12)

    c_hot = modes.coefficients(p_hot)
    c_cold = modes.coefficients(p_cold)

    slow_idx = _slow_subspace(modes)
    if slow_idx.size:
        slow_hot = float(np.sqrt(np.sum(np.abs(c_hot[slow_idx]) ** 2)))
        slow_cold = float(np.sqrt(np.sum(np.abs(c_cold[slow_idx]) ** 2)))
    else:
        slow_hot = slow_cold = 0.0

    def _suppressed(c):
        count = 0
        for k in range(1, len(c)):
            if abs(c[k]) <= tol:
                count += 1
            else:
                break
        return count

    def _leading(c):
        for k in range(1, len(c)):
            if abs(c[k]) > tol:
                return k
        return None

    strong_relax = bool(slow_hot <= tol and slow_cold > tol)
    t_cross = crossing_time(
        modes, p_hot, p_cold, pi=pi, metric=metric, t_max=t_max, n_grid=n_grid
    )
    has_mpemba = bool(t_cross is not None)
    strong_mpemba = bool(ordered and strong_relax and has_mpemba)

    return MpembaResult(
        metric=str(metric_name),
        D_hot_0=d_hot0,
        D_cold_0=d_cold0,
        initial_ordered=ordered,
        crossing_time=t_cross,
        has_mpemba=has_mpemba,
        strong_mpemba=strong_mpemba,
        strong_relaxation=strong_relax,
        slow_overlap_hot=slow_hot,
        slow_overlap_cold=slow_cold,
        suppressed_modes_hot=_suppressed(c_hot),
        suppressed_modes_cold=_suppressed(c_cold),
        leading_mode_hot=_leading(c_hot),
        leading_mode_cold=_leading(c_cold),
        coefficients_hot=c_hot,
        coefficients_cold=c_cold,
        eigenvalues=modes.eigenvalues,
        reversible=modes.reversible,
    )

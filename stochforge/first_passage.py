"""Exact first-passage, absorption and splitting statistics for CTMCs.

All results are computed by linear algebra on the transient sub-generator
``Q = W[U, U]`` (``U`` = states outside the target set):

* mean first-passage times: ``Q m = -1``;
* raw moments: ``Q m_k = -k m_{k-1}`` so ``Var(tau) = m_2 - m_1^2``;
* absorption probabilities into each target state: ``Q h = -R``;
* committor (splitting probabilities): ``Q h = -W[U, A]``;
* phase-type first-passage density: ``f(t) = p_U exp(Q t) r`` with
  ``r = -Q 1``.

Also includes the first-passage thermodynamic uncertainty relation
(Gingrich & Horowitz, PRL 119, 170601 (2017)) for the time to accumulate a
large current threshold: ``Var(T) / <T>^2 >= 2 / (<T> sigma)``, i.e.
``sigma * Var(T) / <T> >= 2``.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.linalg import expm

from .markov import MarkovChainError, stationary_distribution, validate_generator


def _target_indices(n: int, target) -> np.ndarray:
    t = np.atleast_1d(np.asarray(target, dtype=int)).ravel()
    if t.size == 0:
        raise ValueError("Target set must contain at least one state.")
    if np.any(t < 0) or np.any(t >= n):
        raise ValueError("Target state index out of range.")
    return np.unique(t)


def _transient_data(W: np.ndarray, target) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n = W.shape[0]
    T = _target_indices(n, target)
    mask_t = np.zeros(n, dtype=bool)
    mask_t[T] = True
    U = np.flatnonzero(~mask_t)
    return T, U, mask_t, W[np.ix_(U, U)]


def _solve_transient(Q: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    if Q.size == 0:
        return np.zeros_like(rhs)
    try:
        return np.linalg.solve(Q, rhs)
    except np.linalg.LinAlgError as exc:  # pragma: no cover - defensive
        raise MarkovChainError(
            "Transient generator is singular: the target set may not be reachable."
        ) from exc


def first_passage_moments(W, target, order: int = 2) -> np.ndarray:
    """Raw first-passage time moments ``E[tau^k]`` for every starting state.

    Returns an array of shape ``(order + 1, n)``; row ``k`` holds the k-th raw
    moment (row 0 is 1 on transient states and 0 on target states, row 1 is
    the mean first-passage time, etc.).  Target states have zero passage time.
    """
    W = validate_generator(W)
    n = W.shape[0]
    if order < 1:
        raise ValueError("order must be >= 1.")
    T, U, mask_t, Q = _transient_data(W, target)
    moments = np.zeros((order + 1, n), dtype=float)
    if U.size == 0:
        return moments
    moments[0, U] = 1.0  # tau^0 = 1 on transient states, 0 on target states
    prev = np.ones(U.size, dtype=float)
    for k in range(1, order + 1):
        cur = _solve_transient(Q, -k * prev)
        moments[k, U] = cur
        prev = cur
    return moments


def mean_first_passage_times(W, target) -> np.ndarray:
    """Mean first-passage time to ``target`` for every starting state."""
    return first_passage_moments(W, target, order=1)[1]


def first_passage_variance(W, target) -> np.ndarray:
    """Variance of the first-passage time to ``target`` for every state."""
    moms = first_passage_moments(W, target, order=2)
    m1, m2 = moms[1], moms[2]
    return np.maximum(m2 - m1 * m1, 0.0)


def first_passage_stats(W, target, x0: Optional[int] = None) -> dict:
    """Dictionary with mean, variance, std and second moment of the FPT.

    Per-state vectors are always returned (``*_vector`` keys).  When ``x0`` is
    given, scalar summary keys ``mean``, ``variance``, ``std``,
    ``second_moment`` and ``cv`` (coefficient of variation) are added.
    """
    W = validate_generator(W)
    n = W.shape[0]
    T = _target_indices(n, target)
    moms = first_passage_moments(W, T, order=2)
    m1 = moms[1]
    m2 = moms[2]
    var = np.maximum(m2 - m1 * m1, 0.0)
    std = np.sqrt(var)
    out = {
        "target": T,
        "mean_vector": m1,
        "variance_vector": var,
        "std_vector": std,
        "second_moment_vector": m2,
        "x0": None,
    }
    if x0 is not None:
        i = int(x0)
        if not (0 <= i < n):
            raise ValueError("x0 must be a valid state index.")
        out.update(
            {
                "x0": i,
                "mean": float(m1[i]),
                "variance": float(var[i]),
                "std": float(std[i]),
                "second_moment": float(m2[i]),
                "cv": float(std[i] / m1[i]) if m1[i] > 0 else float("nan"),
            }
        )
    return out


def absorption_probabilities(W, target, x0: Optional[int] = None) -> np.ndarray:
    """Probabilities of eventual absorption at each target state.

    Parameters
    ----------
    W : generator.
    target : target (absorbing) state indices.
    x0 : if given, return the vector of absorption probabilities starting from
        ``x0``; otherwise return the full ``(n, len(target))`` matrix.  Rows of
        target states are one-hot at the corresponding target.
    """
    W = validate_generator(W)
    n = W.shape[0]
    T, U, mask_t, Q = _transient_data(W, target)
    m = T.size
    H = np.zeros((n, m), dtype=float)
    for a, t_state in enumerate(T):
        H[t_state, a] = 1.0
    if U.size > 0:
        R = W[np.ix_(U, T)]
        H[U, :] = _solve_transient(Q, -R)
    # Numerical hygiene: tiny negative probabilities from roundoff.
    H = np.clip(H, 0.0, None)
    if x0 is None:
        return H
    i = int(x0)
    if not (0 <= i < n):
        raise ValueError("x0 must be a valid state index.")
    return H[i]


def committor(W, target_a, target_b) -> np.ndarray:
    """Splitting probability ``h_i = P_i(hit A before B)`` for every state.

    ``h = 1`` on A, ``h = 0`` on B; on the remaining states
    ``Q h = -W[U, A]`` with ``Q = W[U, U]``.
    """
    W = validate_generator(W)
    n = W.shape[0]
    A = _target_indices(n, target_a)
    B = _target_indices(n, target_b)
    if np.intersect1d(A, B).size:
        raise ValueError("Target sets A and B must be disjoint.")
    target = np.concatenate([A, B])
    T, U, mask_t, Q = _transient_data(W, target)
    h = np.zeros(n, dtype=float)
    h[A] = 1.0
    h[B] = 0.0
    if U.size > 0:
        rhs = -W[np.ix_(U, A)].sum(axis=1)
        h[U] = _solve_transient(Q, rhs)
    return h


def first_passage_distribution(W, target, x0, times) -> dict:
    """Phase-type first-passage distribution on a time grid.

    Returns ``{"times", "pdf", "cdf", "survival"}`` where ``survival(t) =
    P(tau > t)`` and ``pdf(t) = d/dt P(tau <= t)``.  ``x0`` may be a starting
    state index or an initial probability vector.
    """
    W = validate_generator(W)
    n = W.shape[0]
    T, U, mask_t, Q = _transient_data(W, target)
    times = np.atleast_1d(np.asarray(times, dtype=float))
    if np.any(times < 0):
        raise ValueError("times must be non-negative.")
    if np.ndim(x0) == 0:
        i = int(x0)
        if not (0 <= i < n):
            raise ValueError("x0 must be a valid state index.")
        pU = np.zeros(U.size, dtype=float)
        pos = np.searchsorted(U, i)
        if pos < U.size and U[pos] == i:
            pU[pos] = 1.0
    else:
        p = np.asarray(x0, dtype=float)
        if p.shape != (n,):
            raise ValueError("x0 vector must have length n.")
        total = float(p.sum())
        if not (np.isfinite(total) and total > 0.0) or np.any(p < 0.0):
            raise ValueError("x0 vector must be a non-negative distribution with positive sum.")
        pU = p[U] / total
    surv = np.empty(times.size, dtype=float)
    cdf = np.empty(times.size, dtype=float)
    pdf = np.empty(times.size, dtype=float)
    if U.size == 0:
        surv[:] = 0.0
        cdf[:] = 1.0
        pdf[:] = 0.0
        return {"times": times, "pdf": pdf, "cdf": cdf, "survival": surv}
    ones = np.ones(U.size)
    r = -Q @ ones  # exit rates from transient states into the target set
    for k, t in enumerate(times):
        if t == 0.0:
            E = np.eye(U.size)
        else:
            E = expm(Q * float(t))
        s = float(pU @ E @ ones)
        f = float(pU @ E @ r)
        surv[k] = s
        cdf[k] = 1.0 - s
        pdf[k] = f
    return {"times": times, "pdf": pdf, "cdf": cdf, "survival": surv}


def mean_return_time(W, state) -> float:
    """Mean recurrence time to ``state`` in continuous time: ``1/(pi_i q_i)``.

    Here ``q_i = -W[i, i]`` is the exit rate; the sojourn time in the state is
    included, so for a two-state chain with rates ``a, b`` the result is
    ``1/a + 1/b``.
    """
    W = validate_generator(W)
    pi = stationary_distribution(W)
    i = int(state)
    q = -float(W[i, i])
    if pi[i] <= 0.0 or q <= 0.0:
        return float("inf")
    return float(1.0 / (pi[i] * q))


# ---------------------------------------------------------------------------
# First-passage thermodynamic uncertainty relation (large current threshold)
# ---------------------------------------------------------------------------
def first_passage_tur_ratio(sigma: float, mean_time: float, variance_time: float) -> float:
    """First-passage TUR product ``Q = sigma * Var(T) / <T>`` (must be >= 2).

    This is the large-threshold first-passage bound of Gingrich & Horowitz
    (PRL 119, 170601 (2017)): ``Var(T)/<T>^2 >= 2/(<T> sigma)``.
    """
    if mean_time <= 0.0:
        raise ValueError("Mean first-passage time must be positive.")
    if variance_time < 0.0:
        raise ValueError("Variance must be non-negative.")
    return float(sigma * variance_time / mean_time)


def first_passage_sigma_bound(mean_time: float, variance_time: float) -> float:
    """Lower bound on sigma from the first-passage TUR: ``2 <T> / Var(T)``."""
    if variance_time <= 0.0:
        return float("inf")
    return float(2.0 * mean_time / variance_time)


def check_first_passage_tur(
    sigma: float, mean_time: float, variance_time: float, tol: float = 1e-8
) -> dict:
    """Convenience checker for the first-passage TUR."""
    q = first_passage_tur_ratio(sigma, mean_time, variance_time)
    return {
        "ratio": q,
        "satisfied": bool(q >= 2.0 - tol),
        "sigma_bound": first_passage_sigma_bound(mean_time, variance_time),
        "cv2": float(variance_time / (mean_time * mean_time)),
    }


__all__ = [
    "first_passage_moments",
    "mean_first_passage_times",
    "first_passage_variance",
    "first_passage_stats",
    "absorption_probabilities",
    "committor",
    "first_passage_distribution",
    "mean_return_time",
    "first_passage_tur_ratio",
    "first_passage_sigma_bound",
    "check_first_passage_tur",
]

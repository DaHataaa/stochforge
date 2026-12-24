"""Multidimensional thermodynamic uncertainty relation (MTUR).

For a vector of time-integrated currents ``J = (J_1, ..., J_k)`` with mean
``j`` and covariance matrix ``C`` in a nonequilibrium steady state, the
multidimensional TUR (Dechant 2018; Gingrich et al. 2016) states that for
every linear combination ``w . J`` the standard TUR holds, equivalently

    C  -  (2 / sigma) * j j^T   is positive semidefinite,

or, when ``C`` is invertible,

    sigma * j^T C^{-1} j >= 2.

The tightest lower bound on the entropy production rate implied by all linear
combinations of the monitored currents is

    sigma >= 2 * (j^T C^{-1} j),

which is the dual (analytic) solution of the corresponding SDP over covariance
matrices.  This module computes the finite-time and long-time current
covariance matrices exactly (uniformisation / eigenvalue perturbation theory)
and provides the MTUR functionals and checkers.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
from scipy.special import gammaln

from .counting import _validate_increments, current_increments
from .markov import stationary_distribution, validate_generator


def prepare_currents(W_shape, currents) -> list[np.ndarray]:
    """Normalise ``currents`` into a list of ``k`` increment matrices.

    ``currents`` may be a list/sequence of matrices of shape ``(n, n)``, a
    single ``(n, n)`` matrix, or a sequence of oriented edges ``(i, j)``.
    """
    n = int(W_shape)
    # A single oriented edge (i, j) is accepted as shorthand for one current.
    if (
        isinstance(currents, (tuple, list))
        and len(currents) == 2
        and all(np.ndim(c) == 0 for c in currents)
    ):
        currents = [tuple(currents)]
    # Single increment matrix.
    arr = None
    if isinstance(currents, np.ndarray):
        arr = currents
    if arr is not None:
        if arr.ndim == 2 and arr.shape == (n, n):
            currents = [arr]
        elif arr.ndim == 3 and arr.shape[1:] == (n, n):
            currents = [arr[a] for a in range(arr.shape[0])]
    out: list[np.ndarray] = []
    for c in currents:
        if isinstance(c, (tuple, list)) and len(c) == 2 and np.ndim(c[0]) == 0:
            out.append(current_increments(n, int(c[0]), int(c[1])))
        else:
            out.append(_validate_increments(c, n))
    if not out:
        raise ValueError("At least one current must be provided.")
    return out


def _derivative_blocks(W: np.ndarray, ds: Sequence[np.ndarray]):
    n = W.shape[0]
    k = len(ds)
    mask = (~np.eye(n, dtype=bool)).astype(float)
    Wm = W * mask
    B = np.empty((k, n, n), dtype=float)
    C = np.empty((k, k, n, n), dtype=float)
    for a, da in enumerate(ds):
        B[a] = Wm * da
        for b in range(k):
            C[a, b] = Wm * da * ds[b]
    return B, C


def long_time_current_covariance(W, currents) -> dict:
    """Asymptotic mean-current vector and covariance matrix per unit time.

    Uses second-order eigenvalue perturbation theory for the tilted generator
    with several counting fields.

    Returns
    -------
    dict with
        ``mean_rate`` : ndarray (k,) -- ``<J_a(t)> / t``
        ``covariance_rate`` : ndarray (k, k) -- ``Cov(J_a(t), J_b(t)) / t``
        ``diffusion`` : ndarray (k, k) -- ``covariance_rate / 2``
        ``poisson_vectors`` : ndarray (n, k) -- solutions of the Poisson
        equations used in second-order perturbation theory.
    """
    W = validate_generator(W)
    n = W.shape[0]
    ds = prepare_currents(n, currents)
    k = len(ds)
    B, C = _derivative_blocks(W, ds)
    pi = stationary_distribution(W)
    ones = np.ones(n)

    mean_rate = np.array([float(pi @ B[a] @ ones) for a in range(k)])

    # Solve (W - 0 I) r_b = -(B_b - j_b I) 1,  pi . r_b = 0.
    idx = int(np.argmax(pi))
    A = W.copy()
    A[idx, :] = pi
    r = np.zeros((n, k), dtype=float)
    for b in range(k):
        rhs = -(B[b] @ ones - mean_rate[b] * ones)
        rhs[idx] = 0.0
        r[:, b] = np.linalg.solve(A, rhs)

    cov_rate = np.empty((k, k), dtype=float)
    for a in range(k):
        for b in range(k):
            val = float(pi @ C[a, b] @ ones)
            val += float(pi @ B[a] @ r[:, b])
            val += float(pi @ B[b] @ r[:, a])
            cov_rate[a, b] = val
    cov_rate = 0.5 * (cov_rate + cov_rate.T)
    # Remove tiny negative diagonal roundoff.
    for a in range(k):
        if cov_rate[a, a] < 0.0 and cov_rate[a, a] > -1e-9 * max(1.0, abs(mean_rate[a])):
            cov_rate[a, a] = 0.0
    return {
        "mean_rate": mean_rate,
        "covariance_rate": cov_rate,
        "diffusion": 0.5 * cov_rate,
        "poisson_vectors": r,
    }


def finite_time_current_covariance(
    W,
    currents,
    t: float,
    p0: Optional[np.ndarray] = None,
) -> dict:
    """Exact finite-time mean vector and covariance matrix of several currents.

    The moments follow from the multi-parameter moment generating function

        Z(chi) = p0 @ exp((W + sum_a chi_a B_a
                           + 1/2 sum_{ab} chi_a chi_b C_{ab}) t) @ 1,

    evaluated by uniformisation (Poisson series of the shifted generator).

    Returns
    -------
    dict with ``mean`` (k,), ``covariance`` (k, k), ``second_moment``
    (k, k), ``mgf`` (float), ``t`` and ``n_currents``.
    """
    W = validate_generator(W)
    n = W.shape[0]
    ds = prepare_currents(n, currents)
    k = len(ds)
    if t < 0:
        raise ValueError("Time must be non-negative.")
    if p0 is None:
        p0 = stationary_distribution(W)
    p0 = np.asarray(p0, dtype=float)
    if p0.shape != (n,):
        raise ValueError("p0 must be a probability vector.")
    p0 = p0 / p0.sum()
    if t == 0.0:
        return {
            "mean": np.zeros(k),
            "covariance": np.zeros((k, k)),
            "second_moment": np.zeros((k, k)),
            "mgf": 1.0,
            "t": 0.0,
            "n_currents": k,
        }

    B, C = _derivative_blocks(W, ds)
    lam = float(np.max(-np.diag(W)))
    if lam <= 0.0:
        return {
            "mean": np.zeros(k),
            "covariance": np.zeros((k, k)),
            "second_moment": np.zeros((k, k)),
            "mgf": 1.0,
            "t": float(t),
            "n_currents": k,
        }
    P0 = np.eye(n) + W / lam
    P1 = B / lam                       # (k, n, n)
    P2 = C / lam                       # (k, k, n, n)
    mu = lam * t
    kmax = int(mu + 12.0 * np.sqrt(mu + 1.0) + 60.0)
    ks = np.arange(kmax + 1, dtype=float)
    logw = -mu + ks * np.log(mu) - gammaln(ks + 1.0)
    weights = np.exp(logw)

    a = p0.copy()                              # (n,)
    x = np.zeros((k, n), dtype=float)          # (k, n)
    y = np.zeros((k, k, n), dtype=float)       # (k, k, n)
    z = z1 = 0.0
    z1 = np.zeros(k)
    z2 = np.zeros((k, k))

    for step in range(kmax + 1):
        w = weights[step]
        if w != 0.0:
            z += w * float(np.sum(a))
            z1 += w * np.sum(x, axis=1)
            z2 += w * np.sum(y, axis=2)
        if step == kmax:
            break
        # a_new = a @ P0
        aP0 = a @ P0
        # x_new = x @ P0 + a @ P1   (row-vector convention)
        xP0 = x @ P0
        aP1 = np.einsum("i,aij->aj", a, P1, optimize=True)
        x_new = xP0 + aP1
        # y_new = y @ P0 + x_a P1_b + x_b P1_a + a P2_{ab}
        y_new = (y.reshape(k * k, n) @ P0).reshape(k, k, n)
        if k == 1:
            y_new[0, 0] += 2.0 * (x[0] @ P1[0]) + a @ P2[0, 0]
        else:
            # term x_a P1_b  (indices a, b, j); x is a row vector in the a-index
            term = np.einsum("ai,bij->abj", x, P1, optimize=True)
            y_new += term + np.swapaxes(term, 0, 1)
            y_new += np.einsum("i,abij->abj", a, P2, optimize=True)
        a, x, y = aP0, x_new, y_new

    if z <= 0.0 or not np.isfinite(z):
        raise RuntimeError("uniformisation failed to produce a finite MGF")
    mean = z1 / z
    second = z2 / z
    second = 0.5 * (second + second.T)
    cov = second - np.outer(mean, mean)
    cov = 0.5 * (cov + cov.T)
    # Clamp tiny negative variances from roundoff.
    for a_idx in range(k):
        if cov[a_idx, a_idx] < 0.0 and cov[a_idx, a_idx] > -1e-9 * max(1.0, abs(second[a_idx, a_idx])):
            cov[a_idx, a_idx] = 0.0
    return {
        "mean": mean,
        "covariance": cov,
        "second_moment": second,
        "mgf": float(z),
        "t": float(t),
        "n_currents": k,
    }


def mtur_precision(mean, covariance) -> float:
    """Return ``j^T C^+ j`` (the precision of the optimal current combination)."""
    j = np.atleast_1d(np.asarray(mean, dtype=float))
    C = np.atleast_2d(np.asarray(covariance, dtype=float))
    if C.shape != (j.size, j.size):
        raise ValueError("Covariance matrix shape does not match the mean vector.")
    C = 0.5 * (C + C.T)
    if j.size == 1:
        c = float(C[0, 0])
        if c <= 0.0:
            return 0.0
        return float(j[0] * j[0] / c)
    # Pseudoinverse handles singular covariance matrices (e.g. conserved currents).
    C_pinv = np.linalg.pinv(C, hermitian=True)
    val = float(j @ C_pinv @ j)
    return max(val, 0.0)


def mtur_ratio(sigma: float, mean, covariance) -> float:
    """Dimensionless MTUR product ``Q = sigma / (j^T C^{-1} j)`` (must be >= 2).

    If the monitored currents have zero mean (``j^T C^-1 j = 0``) the bound is
    trivially satisfied and ``inf`` is returned for positive ``sigma``.  For
    equilibrium states with ``sigma = 0`` and zero mean current the ratio is
    undefined (``nan``).
    """
    if sigma < 0.0:
        raise ValueError("Entropy production rate must be non-negative.")
    prec = mtur_precision(mean, covariance)
    if prec <= 0.0:
        return float("inf") if sigma > 0.0 else float("nan")
    if sigma == 0.0:
        return 0.0
    return float(sigma / prec)


def mtur_sigma_bound(mean, covariance) -> float:
    """Tightest lower bound on sigma implied by the MTUR covariance matrix.

    Follows from ``C - (2/sigma) j j^T`` being positive semidefinite:
    ``sigma >= 2 * j^T C^{-1} j``.
    """
    return float(2.0 * mtur_precision(mean, covariance))


def mtur_matrix(mean, covariance, sigma: float) -> np.ndarray:
    """Return the matrix ``M = C - (2 / sigma) j j^T`` that must be PSD."""
    j = np.atleast_1d(np.asarray(mean, dtype=float))
    C = np.atleast_2d(np.asarray(covariance, dtype=float))
    if sigma <= 0.0:
        raise ValueError("Entropy production rate must be positive.")
    return C - (2.0 / sigma) * np.outer(j, j)


def check_mtur(sigma: float, mean, covariance, tol: float = 1e-8) -> dict:
    """Check the multidimensional TUR for a vector of currents.

    The inequality ``C - (2/sigma) j j^T >= 0`` is proven for time-antisymmetric
    currents (increment matrices with ``d[i, j] = -d[j, i]``, as produced by
    :func:`current_increments`).  Counting observables with symmetric or
    non-negative increments obey kinetic uncertainty relations instead.

    Returns a dictionary with the scalar MTUR ratio, the tightest sigma bound
    ``2 * j^T C^+ j``, the minimal eigenvalue of ``C - (2/sigma) j j^T`` and a
    boolean ``satisfied``.  An equilibrium state (``sigma = 0``) with zero mean
    currents (zero precision) is treated as trivially satisfied.
    """
    if sigma < 0.0:
        raise ValueError("Entropy production rate must be non-negative.")
    j = np.atleast_1d(np.asarray(mean, dtype=float))
    C = np.atleast_2d(np.asarray(covariance, dtype=float))
    if C.shape != (j.size, j.size):
        raise ValueError("Covariance matrix shape does not match the mean vector.")
    C = 0.5 * (C + C.T)
    prec = mtur_precision(j, C)
    scale_c = max(1.0, float(np.max(np.abs(C))))
    if sigma > 0.0:
        ratio = float("inf") if prec <= 0.0 else float(sigma / prec)
        M = mtur_matrix(j, C, sigma)
        eigvals = np.linalg.eigvalsh(M)
        min_eig = float(eigvals[0])
        scale = max(1.0, scale_c, float(np.max(np.abs(M))))
        matrix_psd = bool(min_eig >= -tol * scale)
        satisfied = bool(matrix_psd and (ratio >= 2.0 - tol * max(1.0, ratio)))
    else:
        # sigma == 0: the PSD inequality cannot be divided by sigma.  It holds
        # if and only if j = 0 and C is positive semidefinite (which is the
        # case in equilibrium for antisymmetric currents).
        eig_C = np.linalg.eigvalsh(C)
        min_eig = float(eig_C[0])
        matrix_psd = bool(min_eig >= -tol * scale_c)
        if float(np.max(np.abs(j))) <= tol * max(1.0, float(np.sqrt(np.max(np.abs(C))))) and matrix_psd:
            ratio = float("inf")
            satisfied = True
        else:
            ratio = 0.0
            satisfied = False
    per_current = []
    for a in range(j.size):
        if C[a, a] > 0.0 and j[a] != 0.0:
            per_current.append(float(sigma * C[a, a] / j[a] ** 2))
        else:
            per_current.append(float("inf") if j[a] != 0.0 else 0.0)
    return {
        "ratio": ratio,
        "sigma_bound": mtur_sigma_bound(j, C),
        "min_eigenvalue": min_eig,
        "matrix_psd": matrix_psd,
        "satisfied": satisfied,
        "per_current_ratio": per_current,
        "precision": prec,
    }


def best_current_combination(mean, covariance) -> dict:
    """Optimal linear combination of currents maximizing the TUR precision.

    The maximiser of ``(w . j)^2 / (w^T C w)`` is ``w* = C^+ j``.  Returns the
    normalised weights (largest absolute component equal to 1, preserving sign),
    the combination's mean and variance rates, the MTUR precision
    ``j^T C^-1 j`` and the resulting entropy-production lower bound
    ``sigma >= 2 * precision``.
    """
    j = np.atleast_1d(np.asarray(mean, dtype=float))
    C = np.atleast_2d(np.asarray(covariance, dtype=float))
    C = 0.5 * (C + C.T)
    w_raw = np.linalg.pinv(C, hermitian=True) @ j if j.size > 1 else np.array([j[0] / C[0, 0]]) if C[0, 0] > 0 else np.zeros(1)
    if not np.any(np.abs(w_raw) > 0):
        return {
            "weights": np.zeros_like(j),
            "mean": 0.0,
            "variance": 0.0,
            "precision": 0.0,
            "sigma_bound": float("inf"),
        }
    scale = np.max(np.abs(w_raw))
    weights = w_raw / scale
    m = float(weights @ j)
    v = float(weights @ C @ weights)
    prec = float(m * m / v) if v > 0.0 else 0.0
    return {
        "weights": weights,
        "mean": m,
        "variance": v,
        "precision": prec,
        "sigma_bound": float(2.0 * prec),
    }



__all__ = [
    "prepare_currents",
    "long_time_current_covariance",
    "finite_time_current_covariance",
    "mtur_precision",
    "mtur_ratio",
    "mtur_sigma_bound",
    "mtur_matrix",
    "check_mtur",
    "best_current_combination",
]

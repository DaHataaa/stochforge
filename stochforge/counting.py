"""Current fluctuations: tilted generators, SCGF, finite- and long-time cumulants."""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import gammaln

from .markov import stationary_distribution, validate_generator


def _validate_increments(d, n: int) -> np.ndarray:
    d = np.asarray(d, dtype=float)
    if d.shape != (n, n):
        raise ValueError(f"Current increment matrix must have shape {(n, n)}.")
    return d


def current_increments(n: int, i: int, j: int) -> np.ndarray:
    """Increment matrix for the net current through the oriented edge ``i -> j``.

    A jump ``i -> j`` contributes ``+1``, a jump ``j -> i`` contributes ``-1``.
    """
    if i == j:
        raise ValueError("Edge endpoints must be distinct.")
    if not (0 <= int(i) < n and 0 <= int(j) < n):
        raise ValueError("Edge endpoints must be valid state indices.")
    i, j = int(i), int(j)
    d = np.zeros((n, n), dtype=float)
    d[i, j] = 1.0
    d[j, i] = -1.0
    return d


def tilted_generator(W, d, chi: float | complex) -> np.ndarray:
    """Tilted generator ``W_ij(chi) = W_ij * exp(chi * d_ij)`` (``i != j``)."""
    W = validate_generator(W)
    n = W.shape[0]
    d = _validate_increments(d, n)
    Wt = np.array(W, dtype=np.result_type(float, np.asarray(chi).dtype), copy=True)
    off = ~np.eye(n, dtype=bool)
    Wt[off] = W[off] * np.exp(chi * d[off])
    np.fill_diagonal(Wt, np.diag(W))
    return Wt


def scgf(W, d, chi: float | complex) -> float | complex:
    """Scaled cumulant generating function: dominant eigenvalue of ``W(chi)``.

    For ergodic chains the dominant eigenvalue is the one with the largest real
    part and is real for real ``chi``.
    """
    Wt = tilted_generator(W, d, chi)
    ev = np.linalg.eigvals(Wt)
    idx = np.argmax(ev.real)
    val = ev[idx]
    if np.isrealobj(chi):
        return float(val.real)
    return complex(val)


def _tilt_derivative_matrices(W: np.ndarray, d: np.ndarray):
    n = W.shape[0]
    mask = ~np.eye(n, dtype=bool)
    B = np.zeros_like(W)
    C = np.zeros_like(W)
    B[mask] = W[mask] * d[mask]
    C[mask] = W[mask] * d[mask] ** 2
    return B, C


def finite_time_current_moments(
    W,
    d,
    t: float,
    p0: Optional[np.ndarray] = None,
) -> dict:
    """Mean and variance of the time-integrated current ``J_t`` over ``[0, t]``.

    The moments are obtained from the moment generating function

        Z(chi) = p0 @ exp((W + chi B + chi^2/2 C) t) @ 1,
        <J_t>  = Z'(0),   Var(J_t) = Z''(0) - Z'(0)^2,

    using uniformisation (Poisson series of the shifted generator).  The
    recurrence propagates only vectors, so the cost is ``O(K n^2)`` where
    ``K ~ Lambda * t`` and avoids cancellation issues of large block matrix
    exponentials.

    Parameters
    ----------
    W : generator (rows sum to zero).
    d : increment matrix, ``d[i, j]`` is the contribution of a jump ``i -> j``.
    t : observation time.
    p0 : initial distribution; stationary distribution by default.
    """
    W = validate_generator(W)
    n = W.shape[0]
    d = _validate_increments(d, n)
    if t < 0:
        raise ValueError("Time must be non-negative.")
    if p0 is None:
        p0 = stationary_distribution(W)
    p0 = np.asarray(p0, dtype=float)
    if p0.shape != (n,):
        raise ValueError("p0 must be a probability vector.")
    p0 = p0 / p0.sum()

    try:
        from . import native as native_mod

        if native_mod.available():
            return native_mod.finite_time_moments(W, d, float(t), p0)
    except Exception:
        pass

    B, C = _tilt_derivative_matrices(W, d)
    if t == 0.0:
        return {"mean": 0.0, "variance": 0.0, "mgf": 1.0, "t": 0.0}

    lam = float(np.max(-np.diag(W)))
    if lam <= 0.0:
        return {"mean": 0.0, "variance": 0.0, "mgf": 1.0, "t": float(t)}
    P0 = np.eye(n) + W / lam
    P1 = B / lam
    P2 = C / lam
    mu = lam * t

    # Poisson truncation: mean mu, std sqrt(mu), keep ~12 sigma + 60 terms.
    kmax = int(mu + 12.0 * np.sqrt(mu + 1.0) + 60.0)
    ks = np.arange(kmax + 1, dtype=float)
    if mu == 0.0:
        logw = np.full(kmax + 1, -np.inf)
        logw[0] = 0.0
    else:
        logw = -mu + ks * np.log(mu) - gammaln(ks + 1.0)
    weights = np.exp(logw)

    a = p0.copy()  # p0 P0^k
    x = np.zeros(n)  # d/dchi (p0 P(chi)^k) at 0
    y = np.zeros(n)  # d^2/dchi^2 (p0 P(chi)^k) at 0
    z = z1 = z2 = 0.0
    for k in range(kmax + 1):
        wk = weights[k]
        if wk != 0.0:
            z += wk * float(np.sum(a))
            z1 += wk * float(np.sum(x))
            z2 += wk * float(np.sum(y))
        if k == kmax:
            break
        aP0 = a @ P0
        xP0 = x @ P0
        xP1 = x @ P1
        y_new = y @ P0 + 2.0 * xP1 + a @ P2
        x = xP0 + a @ P1
        y = y_new
        a = aP0

    # z should equal 1 up to roundoff; use it to normalise.
    mean = z1 / z
    var = z2 / z - mean * mean
    if var < 0.0 and var > -1e-8 * max(1.0, abs(z2 / z)):
        var = 0.0
    return {"mean": float(mean), "variance": float(var), "mgf": float(z), "t": float(t)}


def long_time_cumulants(W, d) -> dict:
    """Asymptotic mean current rate and variance rate (cumulants per unit time).

    Uses first- and second-order eigenvalue perturbation theory for the tilted
    generator around ``chi = 0``.  Returns ``mean_rate`` and ``variance_rate``,
    i.e. ``<J_t>/t -> mean_rate`` and ``Var(J_t)/t -> variance_rate``.
    """
    W = validate_generator(W)
    n = W.shape[0]
    d = _validate_increments(d, n)

    try:
        from . import native as native_mod

        if native_mod.available():
            return native_mod.long_time_cumulants(W, d)
    except Exception:
        pass

    pi = stationary_distribution(W)
    ones = np.ones(n)
    B, C = _tilt_derivative_matrices(W, d)

    lam1 = float(pi @ B @ ones)

    # Solve (W - lam0 I) r1 = -(B - lam1 I) 1,  lam0 = 0,  pi^T r1 = 0.
    idx = int(np.argmax(pi))
    A = W.copy()
    A[idx, :] = pi
    rhs = -(B @ ones - lam1 * ones)
    rhs[idx] = 0.0
    r1 = np.linalg.solve(A, rhs)
    lam2 = float(pi @ C @ ones + 2.0 * pi @ B @ r1)
    if lam2 < 0.0 and lam2 > -1e-8 * max(1.0, abs(lam1)):
        lam2 = 0.0
    return {"mean_rate": lam1, "variance_rate": lam2, "r1": r1}


def rate_function(W, d, j_values, chi_max: float = 15.0) -> np.ndarray:
    """Large-deviation rate function ``I(j) = sup_chi [chi*j - lambda(chi)]``.

    The supremum is evaluated numerically over ``chi in [-chi_max, chi_max]``;
    returns a non-negative array matching ``j_values``.
    """
    W = validate_generator(W)
    j_values = np.atleast_1d(np.asarray(j_values, dtype=float))
    out = np.empty_like(j_values)
    for idx, j in enumerate(j_values):
        def neg(chi, j=j):
            return -(chi * j - scgf(W, d, float(chi)))

        res = minimize_scalar(
            neg,
            bounds=(-chi_max, chi_max),
            method="bounded",
            options={"xatol": 1e-8, "maxiter": 500},
        )
        out[idx] = max(0.0, -float(res.fun))
    return out


def cumulants_numeric(W, d, order: int = 2, h: float = 1e-3) -> np.ndarray:
    """Numerical cumulants per unit time from finite differences of the SCGF.

    Intended as a cross-check for :func:`long_time_cumulants`.
    """
    if order not in (1, 2, 3, 4):
        raise ValueError("order must be 1..4")
    if order == 1:
        return np.array([(scgf(W, d, h) - scgf(W, d, -h)) / (2 * h)])
    if order == 2:
        return np.array([(scgf(W, d, h) - 2 * scgf(W, d, 0.0) + scgf(W, d, -h)) / h**2])
    if order == 3:
        return np.array(
            [
                (scgf(W, d, 2 * h) - 2 * scgf(W, d, h) + 2 * scgf(W, d, -h) - scgf(W, d, -2 * h))
                / (2 * h**3)
            ]
        )
    # order == 4
    return np.array(
        [
            (
                scgf(W, d, 2 * h)
                - 4 * scgf(W, d, h)
                + 6 * scgf(W, d, 0.0)
                - 4 * scgf(W, d, -h)
                + scgf(W, d, -2 * h)
            )
            / h**4
        ]
    )

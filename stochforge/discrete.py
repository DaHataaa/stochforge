"""Discrete-time Markov chains (DTMC): stationary state, currents, SCGF, TUR.

Conventions
-----------
* ``P[i, j] = Prob(X_{n+1} = j | X_n = i)`` is a row-stochastic matrix.
* Probability row vectors evolve as ``p(n) = p(0) @ P**n``.
* A trajectory current over ``n`` steps is ``J_n = sum_{m=0}^{n-1} d[X_m, X_{m+1}]``
  for an increment matrix ``d``.
* The steady-state entropy production per step is
  ``sigma = sum_{i<j} (pi_i P_ij - pi_j P_ji) ln(pi_i P_ij / (pi_j P_ji))``.

The tilted matrix is ``P(chi)_ij = P_ij exp(chi d_ij)`` (all entries).  Its
logarithmic Perron eigenvalue is the discrete-time SCGF.

Discrete-time TUR
-----------------
Embedding the chain as the jump chain of the CTMC with generator ``W = P - I``
(unit total exit rate) preserves the stationary distribution and the entropy
production per step, and adds ``j**2`` to the current variance rate because
the number of jumps in a unit time window is Poisson with mean 1.  The CTMC
TUR then gives the discrete-time bound

    sigma * (Var_rate + j**2) / j**2 >= 2,

which is saturated by a biased random walk near equilibrium.  The naive
product ``sigma * Var_rate / j**2`` can be slightly below 2 in discrete time,
so it is reported separately as ``naive_ratio`` for diagnostics.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.optimize import minimize_scalar

from .counting import _validate_increments
from .markov import MarkovChainError


def validate_transition_matrix(P, atol: float = 1e-9) -> np.ndarray:
    """Return a sanitised float copy of ``P`` after checking stochasticity.

    Tiny negative entries within ``atol`` are clipped to zero and rows are
    renormalised to sum to one exactly (to floating-point rounding).
    """
    P = np.array(P, dtype=float, copy=True)
    if P.ndim != 2 or P.shape[0] != P.shape[1]:
        raise MarkovChainError("Transition matrix must be square.")
    if P.shape[0] == 0:
        raise MarkovChainError("Transition matrix must be non-empty.")
    if not np.all(np.isfinite(P)):
        raise MarkovChainError("Transition probabilities must be finite.")
    if np.any(P < -atol):
        raise MarkovChainError("Transition probabilities must be non-negative.")
    row_sums = P.sum(axis=1)
    if not np.allclose(row_sums, 1.0, atol=1e-7 * max(1.0, np.max(np.abs(P)))):
        raise MarkovChainError("Rows of a transition matrix must sum to one.")
    P[P < 0.0] = 0.0
    rs = P.sum(axis=1, keepdims=True)
    if np.any(rs <= 0.0):  # pragma: no cover - defensive
        raise MarkovChainError("Transition matrix has an empty row.")
    return P / rs


def dtmc_stationary(P, tol: float = 1e-9) -> np.ndarray:
    """Solve ``pi @ P = pi``, ``sum(pi) = 1`` for an ergodic transition matrix."""
    P = validate_transition_matrix(P)
    n = P.shape[0]
    A = P.T - np.eye(n)
    A[-1, :] = 1.0
    b = np.zeros(n)
    b[-1] = 1.0
    try:
        pi = np.linalg.solve(A, b)
    except np.linalg.LinAlgError as exc:  # pragma: no cover - defensive
        raise MarkovChainError("Could not solve for a stationary distribution.") from exc
    if np.any(pi < -1e-7):
        raise MarkovChainError("Transition matrix is not ergodic: negative stationary weight.")
    pi = np.clip(pi, 0.0, None)
    s = pi.sum()
    if s <= 0.0 or not np.isfinite(s):
        raise MarkovChainError("Transition matrix is not ergodic.")
    pi /= s
    res = pi @ P - pi
    if np.max(np.abs(res)) > 1e-7 * max(1.0, float(np.max(np.abs(P)))) + tol:
        raise MarkovChainError(
            "Stationary distribution check failed (chain may be reducible)."
        )
    return pi


def dtmc_entropy_production(P, pi: Optional[np.ndarray] = None) -> float:
    """Entropy production per step of a stationary DTMC."""
    P = validate_transition_matrix(P)
    n = P.shape[0]
    if pi is None:
        pi = dtmc_stationary(P)
    pi = np.asarray(pi, dtype=float)
    if pi.shape != (n,):
        raise ValueError("pi has incompatible shape.")
    sigma = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            a = pi[i] * P[i, j]
            b = pi[j] * P[j, i]
            if a == 0.0 and b == 0.0:
                continue
            if a <= 0.0 or b <= 0.0:
                return float("inf")
            sigma += (a - b) * np.log(a / b)
    return float(max(sigma, 0.0))


def dtmc_tilted_matrix(P, d, chi: float | complex) -> np.ndarray:
    """Tilted transition matrix ``P_ij * exp(chi * d_ij)``."""
    P = validate_transition_matrix(P)
    n = P.shape[0]
    d = _validate_increments(d, n)
    dtype = np.result_type(float, np.asarray(chi).dtype)
    return np.asarray(P, dtype=dtype) * np.exp(chi * d)


def dtmc_scgf(P, d, chi: float | complex) -> float | complex:
    """Scaled cumulant generating function: log Perron eigenvalue of P(chi)."""
    M = dtmc_tilted_matrix(P, d, chi)
    ev = np.linalg.eigvals(M)
    idx = int(np.argmax(ev.real))
    # The spectral radius is real positive; log of the dominant eigenvalue.
    val = ev[idx]
    if np.isrealobj(chi):
        r = float(abs(val)) if abs(val) > 0 else 0.0
        return float(np.log(r)) if r > 0 else float("-inf")
    return complex(np.log(val))


def dtmc_long_time_cumulants(P, d) -> dict:
    """Asymptotic mean current and variance per step for a DTMC current.

    Uses first- and second-order perturbation theory of the dominant
    eigenvalue of ``P(chi)`` around ``chi = 0``.
    """
    P = validate_transition_matrix(P)
    n = P.shape[0]
    d = _validate_increments(d, n)
    pi = dtmc_stationary(P)
    ones = np.ones(n)
    B = P * d
    C = P * d * d
    lam1 = float(pi @ B @ ones)

    A = P - np.eye(n)
    idx = int(np.argmax(pi))
    A[idx, :] = pi
    rhs = -(B @ ones - lam1 * ones)
    rhs[idx] = 0.0
    try:
        r1 = np.linalg.solve(A, rhs)
    except np.linalg.LinAlgError as exc:  # pragma: no cover - defensive
        raise MarkovChainError("Could not solve the Poisson equation for the DTMC.") from exc
    # lambda(chi) = log rho(chi), where rho is the dominant eigenvalue of
    # P(chi) with rho(0) = 1.  Hence lambda''(0) = rho''(0) - rho'(0)^2.
    rho2 = float(pi @ C @ ones + 2.0 * pi @ B @ r1)
    var_rate = rho2 - lam1 * lam1
    if var_rate < 0.0 and var_rate > -1e-8 * max(1.0, abs(rho2), abs(lam1)):
        var_rate = 0.0
    return {"mean_rate": lam1, "variance_rate": var_rate, "r": r1}


def _poly_mul(A, B):
    """Multiply second-order matrix polynomials ``A0 + x A1 + x^2/2 A2``."""
    A0, A1, A2 = A
    B0, B1, B2 = B
    R0 = A0 @ B0
    R1 = A0 @ B1 + A1 @ B0
    R2 = A0 @ B2 + 2.0 * (A1 @ B1) + A2 @ B0
    return R0, R1, R2


def dtmc_finite_time_moments(
    P, d, n_steps: int, p0: Optional[np.ndarray] = None
) -> dict:
    """Exact mean and variance of the current accumulated over ``n_steps``.

    The moment generating function is ``p0 @ (P * exp(chi d))**n_steps @ 1``;
    the second-order Taylor algebra (``Z0, Z1, Z2``) is exponentiated by
    repeated squaring, so the cost is ``O(n^3 log n_steps)``.
    """
    P = validate_transition_matrix(P)
    n = P.shape[0]
    d = _validate_increments(d, n)
    n_steps = int(n_steps)
    if n_steps < 0:
        raise ValueError("n_steps must be non-negative.")
    if p0 is None:
        p0 = dtmc_stationary(P)
    p0 = np.asarray(p0, dtype=float)
    if p0.shape != (n,):
        raise ValueError("p0 must be a probability vector.")
    p0 = p0 / p0.sum()
    if n_steps == 0:
        return {
            "mean": 0.0,
            "variance": 0.0,
            "second_moment": 0.0,
            "mgf": 1.0,
            "steps": 0,
            "t": 0.0,
        }
    eye = np.eye(n)
    zero = np.zeros((n, n))
    base = (P.copy(), P * d, P * d * d)
    res = (eye, zero, zero)
    e = n_steps
    while e > 0:
        if e & 1:
            res = _poly_mul(res, base)
        e >>= 1
        if e > 0:
            base = _poly_mul(base, base)
    v0 = p0 @ res[0]
    v1 = p0 @ res[1]
    v2 = p0 @ res[2]
    z = float(v0.sum())
    z1 = float(v1.sum())
    z2 = float(v2.sum())
    mean = z1 / z
    second = z2 / z
    var = second - mean * mean
    if var < 0.0 and var > -1e-8 * max(1.0, abs(second)):
        var = 0.0
    return {
        "mean": float(mean),
        "variance": float(var),
        "second_moment": float(second),
        "mgf": z,
        "steps": n_steps,
        "t": float(n_steps),
    }


def dtmc_rate_function(P, d, j_values, chi_max: float = 15.0) -> np.ndarray:
    """Large-deviation rate function per step ``I(j) = sup_chi [chi j - lambda(chi)]``."""
    P = validate_transition_matrix(P)
    j_values = np.atleast_1d(np.asarray(j_values, dtype=float))
    out = np.empty_like(j_values)
    for idx, j in enumerate(j_values):
        def neg(chi, j=j):
            return -(chi * j - dtmc_scgf(P, d, float(chi)))

        res = minimize_scalar(
            neg,
            bounds=(-chi_max, chi_max),
            method="bounded",
            options={"xatol": 1e-8, "maxiter": 500},
        )
        out[idx] = max(0.0, -float(res.fun))
    return out


def dtmc_tur_ratio(sigma: float, mean_rate: float, variance_rate: float) -> float:
    """Dimensionless discrete-time TUR product ``sigma (Var + j^2) / j^2``."""
    if mean_rate == 0.0:
        raise ValueError("Mean current must be non-zero to define the TUR ratio.")
    if variance_rate < 0.0 and variance_rate > -1e-12:
        variance_rate = 0.0
    if variance_rate < 0.0:
        raise ValueError("Variance rate must be non-negative.")
    return float(sigma * (variance_rate + mean_rate * mean_rate) / (mean_rate * mean_rate))


def dtmc_sigma_bound(mean_rate: float, variance_rate: float) -> float:
    """Discrete-time TUR lower bound ``2 j^2 / (Var_rate + j^2)``."""
    denom = variance_rate + mean_rate * mean_rate
    if denom <= 0.0:
        return float("inf")
    return float(2.0 * mean_rate * mean_rate / denom)


def dtmc_check_tur(
    sigma: float, mean_rate: float, variance_rate: float, tol: float = 1e-8
) -> dict:
    """Convenience checker for the discrete-time TUR.

    ``ratio`` refers to the valid embedded-CTMC bound
    ``sigma (Var_rate + j^2) / j^2 >= 2`` for transition currents (increment
    matrices with zero diagonal, ``d[i, i] = 0``); ``naive_ratio`` is the
    per-step product ``sigma Var_rate / j^2`` which may dip slightly below 2.
    """
    q = dtmc_tur_ratio(sigma, mean_rate, variance_rate)
    return {
        "ratio": q,
        "satisfied": bool(q >= 2.0 - tol),
        "sigma_bound": dtmc_sigma_bound(mean_rate, variance_rate),
        "naive_ratio": float(sigma * variance_rate / (mean_rate * mean_rate)),
    }


__all__ = [
    "validate_transition_matrix",
    "dtmc_stationary",
    "dtmc_entropy_production",
    "dtmc_tilted_matrix",
    "dtmc_scgf",
    "dtmc_long_time_cumulants",
    "dtmc_finite_time_moments",
    "dtmc_rate_function",
    "dtmc_tur_ratio",
    "dtmc_sigma_bound",
    "dtmc_check_tur",
]

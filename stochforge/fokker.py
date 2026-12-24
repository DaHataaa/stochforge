"""1D overdamped Fokker-Planck engine on a lattice (reversible birth-death chain).

SDE:  dx = -mu * V'(x) dt + sqrt(2 * mu * T) dW,   D = mu * T.
Stationary distribution:  pi(x) ∝ exp(-V(x) / T).

The generator is discretised on a uniform grid with Scharfetter-Gummel-like
rates that satisfy detailed balance with the Gibbs weights:
    W[i, i+1] = (D / h^2) * exp(-(V[i+1] - V[i]) / (2 T)),
which yields the correct drift -mu V' and diffusion D in the continuum limit.
"""

from __future__ import annotations

from typing import Callable, Optional

import numpy as np

from .mpemba import analyze_mpemba


def fokker_planck_generator(
    x: np.ndarray,
    V: np.ndarray,
    T: float,
    mobility: float = 1.0,
) -> np.ndarray:
    """Reversible nearest-neighbour generator approximating the FP operator."""
    x = np.asarray(x, dtype=float)
    V = np.asarray(V, dtype=float)
    if x.ndim != 1 or V.shape != x.shape:
        raise ValueError("x and V must be 1-D arrays of equal length.")
    if x.size < 2 or T <= 0 or mobility <= 0:
        raise ValueError("Need at least two grid points and positive T, mobility.")
    h = x[1] - x[0]
    if h <= 0 or not np.allclose(np.diff(x), h, rtol=1e-8, atol=1e-12):
        raise ValueError("x must be a strictly increasing uniform grid.")
    N = x.size
    D = mobility * T
    pref = D / (h * h)
    W = np.zeros((N, N), dtype=float)
    dV = np.diff(V)
    arg = np.clip(-dV / (2.0 * T), -700.0, 700.0)
    k_plus = pref * np.exp(arg)  # i -> i+1
    k_minus = pref * np.exp(-arg)  # i+1 -> i
    idx = np.arange(N - 1)
    W[idx, idx + 1] = k_plus
    W[idx + 1, idx] = k_minus
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def equilibrium_on_grid(V: np.ndarray, T: float) -> np.ndarray:
    """Gibbs weights ``pi_i ∝ exp(-V_i / T)`` on the grid."""
    V = np.asarray(V, dtype=float)
    a = -V / T
    a -= a.max()
    p = np.exp(a)
    return p / p.sum()


def analyze_fokker_mpemba(
    V_of_x: Callable[[np.ndarray], np.ndarray],
    T_bath: float,
    T_hot: float,
    T_cold: float,
    x_min: float = -2.5,
    x_max: float = 2.5,
    N: int = 241,
    mobility: float = 1.0,
    metric="kl",
    tol: float = 1e-8,
    t_max: Optional[float] = None,
    n_grid: int = 2000,
) -> dict:
    """Discretise a 1D potential and run the full Mpemba analysis."""
    x = np.linspace(x_min, x_max, N)
    V = np.asarray(V_of_x(x), dtype=float)
    W = fokker_planck_generator(x, V, T=T_bath, mobility=mobility)
    p_hot = equilibrium_on_grid(V, T_hot)
    p_cold = equilibrium_on_grid(V, T_cold)
    # Sanity: generator's stationary distribution should match Gibbs at T_bath.
    result = analyze_mpemba(
        W, p_hot, p_cold, metric=metric, tol=tol, t_max=t_max, n_grid=n_grid
    )
    return {
        "x": x,
        "V": V,
        "W": W,
        "p_hot": p_hot,
        "p_cold": p_cold,
        "T_bath": T_bath,
        "T_hot": T_hot,
        "T_cold": T_cold,
        "result": result,
    }


def double_well(x: np.ndarray, a: float = 1.0, b: float = 1.0) -> np.ndarray:
    """Symmetric quartic double well ``a * (x^2 - b^2)^2``."""
    return a * (x * x - b * b) ** 2


def asymmetric_double_well(
    x: np.ndarray, a: float = 1.0, b: float = 1.0, tilt: float = 0.0, cubic: float = 0.0
) -> np.ndarray:
    """Double well with a linear tilt and a cubic deformation."""
    return a * (x * x - b * b) ** 2 + tilt * x + cubic * x**3

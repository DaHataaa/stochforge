"""Reusable numerical diagnostics for Project B inference workflow.

The routines implement the observable tests described in Section 8 of the
Project B manuscript for a given symmetric kernel ``M(t)`` and observed
fluxes ``J_{a,D}``:

* the Horn copositive witness for a 5x5 matrix;
* the single-window multi-time moment matrix
  ``K_ab = int_0^1 int_0^1 M_ab(s+t) ds dt`` (general window [a,b]);
* the numerical constant ``Gamma`` of Theorem B4i and the resulting certified
  lower bound ``Delta / Gamma``.

The functions are deliberately model-agnostic: ``M`` is a callable taking a
nonnegative time and returning a 5x5 symmetric numpy array.
"""

from __future__ import annotations

from typing import Callable, Sequence

import numpy as np

HORN_5 = np.array(
    [
        [1, -1, 1, 1, -1],
        [-1, 1, -1, 1, 1],
        [1, -1, 1, -1, 1],
        [1, 1, -1, 1, -1],
        [-1, 1, 1, -1, 1],
    ],
    dtype=float,
)


def horn_functional(matrix: np.ndarray) -> float:
    """Return ``sum_{ij} Horn_ij matrix_ij``."""
    a = np.asarray(matrix, dtype=float)
    if a.shape != (5, 5):
        raise ValueError("Horn functional requires a 5x5 matrix")
    return float(np.sum(HORN_5 * a))


def min_eigenvalue(matrix: np.ndarray) -> float:
    """Smallest eigenvalue of a symmetric matrix."""
    a = np.asarray(matrix, dtype=float)
    if a.ndim != 2 or a.shape[0] != a.shape[1]:
        raise ValueError("matrix must be square")
    return float(np.linalg.eigvalsh(a)[0])


def gauss_legendre_pair_integral(
    kernel: Callable[[float], np.ndarray],
    window: tuple[float, float] = (0.0, 1.0),
    order: int = 60,
) -> np.ndarray:
    """Compute ``int_a^b int_a^b kernel(s+t) ds dt`` by Gauss-Legendre."""
    a, b = float(window[0]), float(window[1])
    if not (np.isfinite(a) and np.isfinite(b) and a >= 0.0 and b > a):
        raise ValueError("window must satisfy 0 <= a < b < infinity")
    nodes, weights = np.polynomial.legendre.leggauss(int(order))
    s = a + 0.5 * (b - a) * (nodes + 1.0)
    ws = 0.5 * (b - a) * weights
    first = np.asarray(kernel(float(s[0]) + float(s[0])), dtype=float)
    out = np.zeros_like(first)
    for i, si in enumerate(s):
        for j, tj in enumerate(s):
            out += ws[i] * ws[j] * np.asarray(kernel(float(si + tj)), dtype=float)
    return out


def b4i_single_window_bound(
    kernel: Callable[[float], np.ndarray],
    fluxes: Sequence[float],
    window: tuple[float, float] = (0.0, 1.0),
    Hkernel: Callable[[float], np.ndarray] | None = None,
    horn: np.ndarray | None = None,
    n_grid: int = 4000,
    order: int = 60,
) -> dict:
    """Evaluate the Theorem B4i witness for one indicator test window.

    Parameters
    ----------
    kernel:
        Callable ``M(t)`` returning a symmetric 5x5 array.
    fluxes:
        Observed fluxes ``J_{a,D}`` (length 5).
    window:
        Support ``[a,b]`` of ``phi_0 = 1_[a,b]``.
    Hkernel:
        Optional callable ``H(t)`` for the observed channel kernels.  When
        supplied, the routine encloses ``sup M_ab/H_ab`` on the convolution
        support; when omitted it assumes symmetric kernels ``M=H`` (all ratios
        equal 1).
    horn:
        Optional copositive 5x5 witness (defaults to the Horn matrix).
    n_grid, order:
        Numerical resolution for the sup-ratio grid and quadrature.

    Returns
    -------
    dict with ``Delta``, ``Gamma``, ``bound`` and the intermediate matrix.
    """
    C = HORN_5 if horn is None else np.asarray(horn, dtype=float)
    if C.shape != (5, 5):
        raise ValueError("witness must be 5x5")
    J = np.asarray(fluxes, dtype=float)
    if J.shape != (5,) or np.any(J <= 0.0):
        raise ValueError("five strictly positive fluxes are required")
    a, b = float(window[0]), float(window[1])
    if not (np.isfinite(a) and np.isfinite(b) and a >= 0.0 and b > a):
        raise ValueError("window must satisfy 0 <= a < b < infinity")
    K = gauss_legendre_pair_integral(kernel, window=(a, b), order=order)
    delta = float(-np.sum(C * K))
    # The convolution 1_[a,b] * 1_[a,b] is supported on [2a, 2b] with peak b-a.
    w_max = b - a
    sup_ratio = np.ones((5, 5), dtype=float)
    if Hkernel is not None:
        grid = np.linspace(2.0 * a + 1e-9, 2.0 * b, int(n_grid))
        for t in grid:
            H = np.asarray(Hkernel(float(t)), dtype=float)
            M = np.asarray(kernel(float(t)), dtype=float)
            if H.shape != (5, 5) or M.shape != (5, 5):
                raise ValueError("kernels must return 5x5 matrices")
            for i in range(5):
                for j in range(5):
                    if i != j and H[i, j] > 1e-15:
                        sup_ratio[i, j] = max(sup_ratio[i, j], M[i, j] / H[i, j])
    gamma = w_max * max(
        sum(abs(C[i, j]) * sup_ratio[i, j] for j in range(5)) / J[i]
        for i in range(5)
    )
    return {
        "Delta": delta,
        "Gamma": float(gamma),
        "bound": float(delta / gamma) if gamma > 0.0 else float("nan"),
        "K": K,
        "sup_ratio": sup_ratio,
        "positive_part": delta > 0.0,
    }

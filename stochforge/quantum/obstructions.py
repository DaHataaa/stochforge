"""Bridges from the Project A/B complete-positivity theory to quantum kernels.

The central quantum-computing use case is a *multi-time kernel diagnostic*:
given a matrix-valued kernel H(t) (for example a projected quantum Markov
semigroup or a reconstructed observed block), sample it at test times and
build the block moment matrix of Theorem B1e.  If a known copositive witness
has a negative inner product, the kernel cannot arise from a tight finite
Markovian dilation.
"""

from __future__ import annotations

import itertools
from typing import Callable, Sequence

import numpy as np

from .linalg import is_psd


def spectral_moment_matrix(
    atom_matrices: Sequence[np.ndarray],
    test_values: Sequence[Sequence[float]] | np.ndarray,
) -> np.ndarray:
    """Return sum_k (a_k a_k^T) (x) S_k with test-major indices.

    ``test_values`` has shape ``(n_tests, n_atoms)`` and entries are the
    nonnegative test-function values at each spectral atom.
    """
    values = np.asarray(test_values, dtype=float)
    if values.ndim != 2 or values.shape[1] != len(atom_matrices):
        raise ValueError("test_values must have shape (n_tests, n_atoms)")
    n_tests, n_atoms = values.shape
    r = np.asarray(atom_matrices[0]).shape[0]
    out = np.zeros((r * n_tests, r * n_tests), dtype=complex)
    for k, atom in enumerate(atom_matrices):
        s = np.asarray(atom, dtype=complex)
        if s.shape != (r, r):
            raise ValueError("all atom matrices must have the same square shape")
        a = values[:, k]
        out += np.kron(np.outer(a, a), s)
    return out


def moment_matrix_from_kernel(
    kernel: Callable[[float], np.ndarray],
    times: Sequence[float],
) -> np.ndarray:
    """Sample a matrix kernel at sums of test times.

    For point-mass test measures at times ``s_i``, K_{(i,a),(j,b)} equals
    H_{ab}(s_i + s_j).  This is the multi-time moment matrix of Theorem B1e.
    """
    times = [float(t) for t in times]
    if not times or min(times) < 0.0:
        raise ValueError("test times must be nonnegative and nonempty")
    first = np.asarray(kernel(0.0), dtype=float)
    if first.ndim != 2 or first.shape[0] != first.shape[1]:
        raise ValueError("kernel(t) must return a square matrix")
    r = first.shape[0]
    n = len(times)
    out = np.zeros((r * n, r * n), dtype=float)
    for i, si in enumerate(times):
        for j, sj in enumerate(times):
            block = np.asarray(kernel(si + sj), dtype=float)
            if block.shape != (r, r):
                raise ValueError("kernel returned inconsistent dimensions")
            out[i * r : (i + 1) * r, j * r : (j + 1) * r] = block
    return out


def horn_matrix(order: int = 5) -> np.ndarray:
    if order != 5:
        raise ValueError("the Horn witness is 5x5")
    return np.array(
        [
            [1, -1, 1, 1, -1],
            [-1, 1, -1, 1, 1],
            [1, -1, 1, -1, 1],
            [1, 1, -1, 1, -1],
            [-1, 1, 1, -1, 1],
        ],
        dtype=float,
    )


def horn_principal_scores(matrix: np.ndarray) -> list[dict[str, object]]:
    """Evaluate all 5x5 principal Horn functionals of a symmetric matrix."""
    a = np.asarray(matrix, dtype=float)
    a = 0.5 * (a + a.T)
    n = a.shape[0]
    if n < 5:
        return []
    horn = horn_matrix()
    out: list[dict[str, object]] = []
    for idx in itertools.combinations(range(n), 5):
        sub = a[np.ix_(idx, idx)]
        score = float(np.sum(horn * sub))
        out.append({"indices": list(idx), "value": score, "normalized": float(score / np.trace(sub)) if np.trace(sub) else float("nan")})
    out.sort(key=lambda item: item["value"])
    return out


def cp_screen(matrix: np.ndarray, copositive_witness: np.ndarray | None = None, tol: float = 1e-8) -> dict[str, object]:
    """Finite-screen a candidate moment matrix for complete positivity.

    The screen is exact for orders <= 4 (Diananda's theorem) and for any
    supplied copositive witness with a negative inner product; otherwise it is
    reported as an open/undecided finite screen.
    """
    k = np.asarray(matrix, dtype=float)
    k = 0.5 * (k + k.T)
    n = k.shape[0]
    psd = bool(np.linalg.eigvalsh(k)[0] >= -tol)
    entrywise = bool(np.min(k) >= -tol)
    src = np.asarray(copositive_witness, dtype=float) if copositive_witness is not None else None
    witness_value = None
    if src is not None:
        if src.shape != k.shape:
            raise ValueError("copositive witness has the wrong shape")
        witness_value = float(np.sum(src * k))
    if witness_value is not None and witness_value < -tol:
        status = "not_cp"
    elif psd and entrywise and n <= 4:
        status = "cp"
    elif psd and entrywise:
        status = "open_screen"
    elif not entrywise:
        status = "not_entrywise_nonnegative"
    else:
        status = "not_psd"
    return {
        "order": n,
        "psd": psd,
        "entrywise_nonnegative": entrywise,
        "trace": float(np.trace(k)),
        "min_entry": float(np.min(k)),
        "witness_value": witness_value,
        "status": status,
        "horn_scores": horn_principal_scores(k)[:6],
    }


def kernel_diagnostic(
    kernel: Callable[[float], np.ndarray],
    times: Sequence[float],
    copositive_witness: np.ndarray | None = None,
) -> dict[str, object]:
    k = moment_matrix_from_kernel(kernel, times)
    out = cp_screen(k, copositive_witness=copositive_witness)
    out["times"] = [float(t) for t in times]
    out["matrix"] = k.tolist()
    return out

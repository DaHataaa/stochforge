"""Small, dependency-light linear algebra for quantum states and channels.

The module uses the standard basis convention in which qubit ``0`` is the
leftmost (most significant) tensor factor.  All routines are local and work
with dense NumPy arrays; they are intended for small-dimensional quantum
information, open-system and quantum-thermodynamics experiments.
"""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=complex) / np.sqrt(2.0)
S = np.array([[1.0, 0.0], [0.0, 1.0j]], dtype=complex)
T = np.array([[1.0, 0.0], [0.0, np.exp(1.0j * np.pi / 4.0)]], dtype=complex)
PAULIS = {"I": I2, "X": X, "Y": Y, "Z": Z}


def kron_all(matrices: Sequence[np.ndarray]) -> np.ndarray:
    """Kronecker product of a nonempty sequence of matrices."""
    if not matrices:
        raise ValueError("matrices must be nonempty")
    out = np.asarray(matrices[0], dtype=complex)
    for mat in matrices[1:]:
        out = np.kron(out, np.asarray(mat, dtype=complex))
    return out


def dagger(matrix: np.ndarray) -> np.ndarray:
    return np.asarray(matrix, dtype=complex).conj().T


def is_hermitian(matrix: np.ndarray, tol: float = 1e-9) -> bool:
    a = np.asarray(matrix, dtype=complex)
    return bool(a.ndim == 2 and a.shape[0] == a.shape[1] and np.allclose(a, a.conj().T, atol=tol))


def is_psd(matrix: np.ndarray, tol: float = 1e-9) -> bool:
    a = np.asarray(matrix, dtype=complex)
    if a.ndim != 2 or a.shape[0] != a.shape[1]:
        return False
    if not np.allclose(a, a.conj().T, atol=10 * tol):
        return False
    try:
        return bool(np.linalg.eigvalsh(0.5 * (a + a.conj().T))[0] >= -tol)
    except np.linalg.LinAlgError:
        return False


def matrix_sqrt_psd(matrix: np.ndarray, clip: float = 0.0) -> np.ndarray:
    a = 0.5 * (np.asarray(matrix, dtype=complex) + np.asarray(matrix, dtype=complex).conj().T)
    vals, vecs = np.linalg.eigh(a)
    vals = np.maximum(vals, clip)
    return (vecs * np.sqrt(vals)) @ vecs.conj().T


def matrix_power_psd(matrix: np.ndarray, power: float) -> np.ndarray:
    a = 0.5 * (np.asarray(matrix, dtype=complex) + np.asarray(matrix, dtype=complex).conj().T)
    vals, vecs = np.linalg.eigh(a)
    if power < 0 and np.min(vals) < -1e-10:
        raise ValueError("negative power requires a positive semidefinite matrix")
    vals = np.maximum(vals, 0.0) ** power
    return (vecs * vals) @ vecs.conj().T


def matrix_log_psd(matrix: np.ndarray, tol: float = 1e-12) -> np.ndarray:
    a = 0.5 * (np.asarray(matrix, dtype=complex) + np.asarray(matrix, dtype=complex).conj().T)
    vals, vecs = np.linalg.eigh(a)
    logs = np.where(vals > tol, np.log(np.maximum(vals, tol)), 0.0)
    return (vecs * logs) @ vecs.conj().T


def partial_trace(rho: np.ndarray, keep: Iterable[int], dims: Sequence[int] | None = None) -> np.ndarray:
    """Partial trace of a density matrix over all subsystems not in ``keep``.

    ``dims`` lists the local dimensions of the tensor factors in order.  For
    qubits the default is ``[2] * n``.  The returned matrix is ordered by the
    retained factors in increasing index order.
    """
    rho = np.asarray(rho, dtype=complex)
    if dims is None:
        total = rho.shape[0]
        n = int(round(np.log2(total)))
        if 2**n != total:
            raise ValueError("dims must be supplied when the dimension is not a power of two")
        dims = [2] * n
    dims = [int(d) for d in dims]
    n = len(dims)
    if int(np.prod(dims)) != rho.shape[0] or rho.shape[0] != rho.shape[1]:
        raise ValueError("rho shape does not match dims")
    keep = tuple(dict.fromkeys(int(q) for q in keep))
    if any(q < 0 or q >= n for q in keep):
        raise ValueError("keep contains an out-of-range subsystem index")
    if not keep:
        return np.array([[np.trace(rho)]], dtype=complex)
    if len(keep) == n:
        return rho.copy()
    kept = set(keep)
    letters = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if 2 * n > len(letters):
        raise ValueError("too many tensor factors for partial_trace")
    # rho.reshape(dims + dims) has axes
    # [out_0, ..., out_{n-1}, in_0, ..., in_{n-1}].
    tensor = rho.reshape([d for d in dims] + [d for d in dims])
    in_labels: list[str] = []
    for q in range(n):
        in_labels.append(letters[q])
    for q in range(n):
        in_labels.append(letters[q] if q not in kept else letters[n + q])
    out_labels: list[str] = []
    for q in keep:
        out_labels.extend([letters[q], letters[n + q]])
    result = np.einsum("".join(in_labels) + "->" + "".join(out_labels), tensor)
    out_dim = int(np.prod([dims[q] for q in keep]))
    return np.asarray(result, dtype=complex).reshape(out_dim, out_dim)


def expectation(operator: np.ndarray, rho: np.ndarray) -> complex:
    return complex(np.trace(np.asarray(operator, dtype=complex) @ np.asarray(rho, dtype=complex)))


def purity(rho: np.ndarray) -> float:
    rho = np.asarray(rho, dtype=complex)
    return float(np.real(np.trace(rho @ rho)))


def von_neumann_entropy(rho: np.ndarray, base: float = 2.0, tol: float = 1e-12) -> float:
    rho = 0.5 * (np.asarray(rho, dtype=complex) + np.asarray(rho, dtype=complex).conj().T)
    vals = np.linalg.eigvalsh(rho)
    vals = vals[vals > tol]
    if vals.size == 0:
        return 0.0
    if base == 2.0:
        return float(-np.sum(vals * np.log2(vals)))
    if base == np.e:
        return float(-np.sum(vals * np.log(vals)))
    return float(-np.sum(vals * np.log(vals)) / np.log(base))


def quantum_relative_entropy(rho: np.ndarray, sigma: np.ndarray, base: float = 2.0, tol: float = 1e-12) -> float:
    """Umegaki relative entropy D(rho || sigma), with support-aware handling."""
    rho = np.asarray(rho, dtype=complex)
    sigma = np.asarray(sigma, dtype=complex)
    vals_r, vecs_r = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    vals_s, vecs_s = np.linalg.eigh(0.5 * (sigma + sigma.conj().T))
    if np.min(vals_s) < -1e-9:
        raise ValueError("sigma is not positive semidefinite")
    support = vals_r > tol
    if not np.any(support):
        return 0.0
    vr = vecs_r[:, support]
    lr = vals_r[support]
    # <e_i|sigma|e_j> in the eigenbasis of rho
    sigma_eff = vr.conj().T @ sigma @ vr
    sigma_eff = 0.5 * (sigma_eff + sigma_eff.conj().T)
    vals_se, vecs_se = np.linalg.eigh(sigma_eff)
    if np.min(vals_se) <= tol:
        return float("inf")
    log_sigma_eff = (vecs_se * np.log(np.maximum(vals_se, tol))) @ vecs_se.conj().T
    value = np.sum(lr * np.log(lr)) - np.sum(lr * np.diag(log_sigma_eff).real)
    if base == 2.0:
        return float(value / np.log(2.0))
    if base == np.e:
        return float(value)
    return float(value / np.log(base))


def fidelity(rho: np.ndarray, sigma: np.ndarray, tol: float = 1e-12) -> float:
    """Squared Uhlmann fidelity F(rho, sigma) = ||sqrt(rho) sqrt(sigma)||_1^2."""
    rho = np.asarray(rho, dtype=complex)
    sigma = np.asarray(sigma, dtype=complex)
    sr = matrix_sqrt_psd(rho)
    middle = sr @ sigma @ sr
    vals = np.linalg.eigvalsh(0.5 * (middle + middle.conj().T))
    vals = np.maximum(vals, 0.0)
    return float(np.clip(np.sum(np.sqrt(vals)) ** 2, 0.0, 1.0))


def trace_distance(rho: np.ndarray, sigma: np.ndarray) -> float:
    diff = np.asarray(rho, dtype=complex) - np.asarray(sigma, dtype=complex)
    return float(0.5 * np.sum(np.abs(np.linalg.eigvalsh(0.5 * (diff + diff.conj().T)))))


def l1_coherence(rho: np.ndarray) -> float:
    rho = np.asarray(rho, dtype=complex)
    return float(np.sum(np.abs(rho)) - np.sum(np.abs(np.diag(rho))))


def negativity(rho: np.ndarray, dims: Sequence[int]) -> float:
    """Negativity (sum of absolute values of negative eigenvalues of partial transpose)."""
    rho = np.asarray(rho, dtype=complex)
    dims = [int(d) for d in dims]
    if len(dims) != 2:
        raise ValueError("negativity currently expects a bipartite state with two subsystems")
    d1, d2 = dims
    tensor = rho.reshape(d1, d2, d1, d2)
    partial_transpose = np.transpose(tensor, (0, 3, 2, 1)).reshape(d1 * d2, d1 * d2)
    vals = np.linalg.eigvalsh(0.5 * (partial_transpose + partial_transpose.conj().T))
    return float(np.sum(np.abs(vals[vals < 0.0])))


def log_negativity(rho: np.ndarray, dims: Sequence[int]) -> float:
    n = negativity(rho, dims)
    return float(np.log2(1.0 + 2.0 * n))


def bloch_vector(rho: np.ndarray) -> np.ndarray:
    rho = np.asarray(rho, dtype=complex)
    if rho.shape != (2, 2):
        raise ValueError("bloch_vector expects a single-qubit state")
    return np.array([np.real(np.trace(rho @ P)) for P in (X, Y, Z)], dtype=float)


def density_from_bloch(vec: Sequence[float]) -> np.ndarray:
    x, y, z = (float(v) for v in vec)
    return 0.5 * (I2 + x * X + y * Y + z * Z)


def is_density_matrix(rho: np.ndarray, tol: float = 1e-9) -> bool:
    rho = np.asarray(rho, dtype=complex)
    if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
        return False
    return bool(
        np.allclose(rho, rho.conj().T, atol=tol)
        and abs(np.trace(rho) - 1.0) <= tol
        and is_psd(rho, tol=tol)
    )


def random_unitary(dim: int, rng: np.random.Generator | None = None) -> np.ndarray:
    rng = rng or np.random.default_rng()
    z = rng.normal(size=(dim, dim)) + 1.0j * rng.normal(size=(dim, dim))
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    q = q @ np.diag(d / np.abs(d))
    return q


def random_density_matrix(dim: int, rank: int | None = None, rng: np.random.Generator | None = None) -> np.ndarray:
    rng = rng or np.random.default_rng()
    rank = dim if rank is None else min(int(rank), dim)
    a = rng.normal(size=(dim, rank)) + 1.0j * rng.normal(size=(dim, rank))
    rho = a @ a.conj().T
    return rho / np.trace(rho)


def pauli_operator(n: int, label: str) -> np.ndarray:
    """Pauli string on ``n`` qubits; ``label[q]`` acts on qubit q (leftmost first)."""
    if len(label) != n:
        raise ValueError("label length must equal n")
    return kron_all([PAULIS[ch] for ch in label])


def matrix_to_vector(matrix: np.ndarray) -> np.ndarray:
    """Column-stacking vectorization vec(A) with vec(ABC) = (C^T x A) vec(B)."""
    return np.asarray(matrix, dtype=complex).reshape(-1, order="F")


def vector_to_matrix(vector: np.ndarray, dim: int) -> np.ndarray:
    return np.asarray(vector, dtype=complex).reshape((dim, dim), order="F")

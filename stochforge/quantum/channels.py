"""Quantum channels, Kraus operators, Choi matrices and standard noise models."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

from .linalg import (
    I2,
    PAULIS,
    X,
    Y,
    Z,
    dagger,
    is_hermitian,
    is_psd,
    matrix_to_vector,
    partial_trace,
    vector_to_matrix,
)


def maximally_entangled(dim: int) -> np.ndarray:
    """Normalized vector |Omega> = d^{-1/2} sum_i |i>|i> (first factor = input)."""
    v = np.zeros(dim * dim, dtype=complex)
    for i in range(dim):
        v[i * dim + i] = 1.0 / np.sqrt(dim)
    return v


def choi_from_kraus(kraus_ops: Sequence[np.ndarray]) -> np.ndarray:
    if not kraus_ops:
        raise ValueError("at least one Kraus operator is required")
    dim = np.asarray(kraus_ops[0]).shape[0]
    j = np.zeros((dim * dim, dim * dim), dtype=complex)
    for k in kraus_ops:
        k = np.asarray(k, dtype=complex)
        if k.shape != (dim, dim):
            raise ValueError("all Kraus operators must have the same square shape")
        v = matrix_to_vector(k)
        j += np.outer(v, v.conj())
    return j


def kraus_from_choi(choi: np.ndarray, tol: float = 1e-12) -> list[np.ndarray]:
    choi = np.asarray(choi, dtype=complex)
    if choi.ndim != 2 or choi.shape[0] != choi.shape[1]:
        raise ValueError("Choi matrix must be square")
    dim = int(round(np.sqrt(choi.shape[0])))
    if dim * dim != choi.shape[0]:
        raise ValueError("Choi matrix dimension must be a perfect square")
    vals, vecs = np.linalg.eigh(0.5 * (choi + choi.conj().T))
    out: list[np.ndarray] = []
    for val, vec in zip(vals, vecs.T):
        if val > tol:
            out.append(np.sqrt(val) * vector_to_matrix(vec, dim))
    return out


def superoperator_from_kraus(kraus_ops: Sequence[np.ndarray]) -> np.ndarray:
    """Column-stacking superoperator: vec(E(rho)) = S vec(rho)."""
    if not kraus_ops:
        raise ValueError("at least one Kraus operator is required")
    dim = np.asarray(kraus_ops[0]).shape[0]
    out = np.zeros((dim * dim, dim * dim), dtype=complex)
    for k in kraus_ops:
        k = np.asarray(k, dtype=complex)
        out += np.kron(k.conj(), k)
    return out


def choi_from_superoperator(superop: np.ndarray, dim: int) -> np.ndarray:
    """Convert a column-stacking superoperator to its Choi matrix."""
    superop = np.asarray(superop, dtype=complex)
    if superop.shape != (dim * dim, dim * dim):
        raise ValueError("superoperator shape does not match dim")
    j = np.zeros((dim * dim, dim * dim), dtype=complex)
    for i in range(dim):
        for k in range(dim):
            e = np.zeros((dim, dim), dtype=complex)
            e[i, k] = 1.0
            out = (superop @ matrix_to_vector(e)).reshape((dim, dim), order="F")
            j[i * dim : (i + 1) * dim, k * dim : (k + 1) * dim] = out
    return j


def channel_from_superoperator(superop: np.ndarray, dim: int) -> "QuantumChannel":
    return channel_from_choi(choi_from_superoperator(superop, dim))


def intermediate_channel(channel_after: "QuantumChannel", channel_before: "QuantumChannel", tol: float = 1e-10) -> "QuantumChannel":
    """Return Lambda such that channel_after = Lambda o channel_before."""
    if channel_after.dim != channel_before.dim:
        raise ValueError("channels must have the same dimension")
    s_after = channel_after.superoperator()
    s_before = channel_before.superoperator()
    if abs(np.linalg.det(s_before)) < tol:
        raise ValueError("channel_before is singular; intermediate map is not unique")
    return channel_from_superoperator(s_after @ np.linalg.inv(s_before), channel_after.dim)


def is_cp_divisible(channel_path: Sequence["QuantumChannel"], tol: float = 1e-8) -> bool:
    """Check CP-divisibility of an ordered channel path via intermediate maps."""
    if len(channel_path) < 2:
        return True
    dim = channel_path[0].dim
    if any(ch.dim != dim for ch in channel_path):
        raise ValueError("all channels in the path must have the same dimension")
    for i in range(len(channel_path)):
        for k in range(i + 1, len(channel_path)):
            try:
                inter = intermediate_channel(channel_path[k], channel_path[i])
            except ValueError:
                return False
            if not (inter.is_cp(tol=tol) and inter.is_tp(tol=tol)):
                return False
    return True


def blp_trace_distance(
    channel_path: Sequence["QuantumChannel"],
    rho_a: np.ndarray,
    rho_b: np.ndarray,
    times: Sequence[float] | None = None,
    tol: float = 1e-10,
) -> dict[str, object]:
    """Discrete BLP trace-distance diagnostic for a channel path.

    Positive increments of the trace distance between two evolved states
    indicate information backflow (non-Markovianity).  The channels are
    assumed to be ordered at equal time steps unless ``times`` is supplied.
    """
    from .linalg import trace_distance

    if len(channel_path) == 0:
        raise ValueError("channel_path must be nonempty")
    distances = [float(trace_distance(ch(rho_a), ch(rho_b))) for ch in channel_path]
    increments = [distances[i + 1] - distances[i] for i in range(len(distances) - 1)]
    measure = float(sum(max(0.0, inc) for inc in increments))
    return {
        "times": [float(i) for i in range(len(channel_path))] if times is None else [float(t) for t in times],
        "trace_distances": distances,
        "increments": increments,
        "blp_measure": measure,
        "non_markovian_backflow": bool(measure > tol),
    }


def _apply_to_second(rho: np.ndarray, channel: "QuantumChannel", dim: int) -> np.ndarray:
    """Apply a channel to the second factor of a two-factor operator."""
    out = np.zeros_like(rho, dtype=complex)
    for i in range(dim):
        for j in range(dim):
            block = rho[i * dim : (i + 1) * dim, j * dim : (j + 1) * dim]
            out[i * dim : (i + 1) * dim, j * dim : (j + 1) * dim] = channel.act(block)
    return out


@dataclass(frozen=True)
class QuantumChannel:
    """Linear CPTP map represented by a list of Kraus operators."""

    kraus_ops: tuple[np.ndarray, ...]

    def __init__(self, kraus_ops: Sequence[np.ndarray]):
        ops = tuple(np.asarray(k, dtype=complex) for k in kraus_ops)
        if not ops:
            raise ValueError("QuantumChannel needs at least one Kraus operator")
        dim = ops[0].shape[0] if ops[0].ndim == 2 else -1
        if dim <= 0 or ops[0].shape != (dim, dim) or any(k.shape != (dim, dim) for k in ops):
            raise ValueError("all Kraus operators must be square matrices of the same size")
        object.__setattr__(self, "kraus_ops", ops)

    @property
    def dim(self) -> int:
        return int(self.kraus_ops[0].shape[0])

    def num_kraus(self) -> int:
        return len(self.kraus_ops)

    def choi(self) -> np.ndarray:
        return choi_from_kraus(self.kraus_ops)

    def choi_rank(self, tol: float = 1e-10) -> int:
        vals = np.linalg.eigvalsh(0.5 * (self.choi() + self.choi().conj().T))
        return int(np.sum(vals > tol))

    def is_cp(self, tol: float = 1e-9) -> bool:
        return is_psd(self.choi(), tol=tol)

    def is_tp(self, tol: float = 1e-9) -> bool:
        s = sum(dagger(k) @ k for k in self.kraus_ops)
        return bool(np.allclose(s, np.eye(self.dim), atol=tol))

    def is_unital(self, tol: float = 1e-9) -> bool:
        s = sum(k @ dagger(k) for k in self.kraus_ops)
        return bool(np.allclose(s, np.eye(self.dim), atol=tol))

    def act(self, rho: np.ndarray) -> np.ndarray:
        rho = np.asarray(rho, dtype=complex)
        return sum((k @ rho @ dagger(k) for k in self.kraus_ops), np.zeros_like(rho, dtype=complex))

    def __call__(self, rho: np.ndarray) -> np.ndarray:
        return self.act(rho)

    def superoperator(self) -> np.ndarray:
        return superoperator_from_kraus(self.kraus_ops)

    def compose(self, other: "QuantumChannel") -> "QuantumChannel":
        """Return self after other: rho -> self(other(rho))."""
        if not isinstance(other, QuantumChannel) or other.dim != self.dim:
            raise ValueError("channels must have the same dimension")
        return QuantumChannel([a @ b for a in self.kraus_ops for b in other.kraus_ops])

    def tensor(self, other: "QuantumChannel") -> "QuantumChannel":
        if not isinstance(other, QuantumChannel):
            raise ValueError("other must be a QuantumChannel")
        return QuantumChannel([np.kron(a, b) for a in self.kraus_ops for b in other.kraus_ops])

    def pauli_transfer_matrix(self) -> np.ndarray:
        """Pauli transfer matrix for a qubit channel (rows/cols I,X,Y,Z)."""
        if self.dim != 2:
            raise ValueError("Pauli transfer matrix is implemented for qubits (dim=2)")
        basis = [I2, X, Y, Z]
        out = np.zeros((4, 4), dtype=float)
        for i, pi in enumerate(basis):
            for j, pj in enumerate(basis):
                out[i, j] = float(np.real(0.5 * np.trace(pi @ self.act(pj))))
        return out

    def entanglement_fidelity(self) -> float:
        """Entanglement fidelity with respect to the identity channel."""
        d = self.dim
        iso = maximally_entangled(d)
        rho_iso = np.outer(iso, iso.conj())
        # rho_iso is ordered as input (first factor) x output (second factor)
        processed = _apply_to_second(rho_iso, self, d)
        return float(np.clip(np.real(np.trace(rho_iso @ processed)), 0.0, 1.0))

    def process_fidelity(self) -> float:
        """Process fidelity F_pro = (F_e * d + 1) / (d + 1) for a CPTP map."""
        d = self.dim
        return float((self.entanglement_fidelity() * d + 1.0) / (d + 1.0))

    def average_gate_fidelity(self) -> float:
        d = self.dim
        return float((self.entanglement_fidelity() * d + 1.0) / (d + 1.0))


def identity_channel(dim: int = 2) -> QuantumChannel:
    return QuantumChannel([np.eye(dim, dtype=complex)])


def depolarizing_channel(p: float, dim: int = 2) -> QuantumChannel:
    """Depolarizing channel E(rho) = (1-p) rho + p Tr(rho) I/d."""
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    if dim == 2:
        # canonical Pauli representation E(rho) = (1-3q)rho + q(X rho X + Y rho Y + Z rho Z)
        # with p = 4q, i.e. q = p/4.
        q = p / 4.0
        ops = [np.sqrt(max(1.0 - 3.0 * q, 0.0)) * I2, np.sqrt(q) * X, np.sqrt(q) * Y, np.sqrt(q) * Z]
        return QuantumChannel(ops)
    # General dimension: a mixture of identity and the completely depolarizing map.
    # Choose a channel with Kraus rank 1 for the identity part and rank d^2-1
    # for a trace-orthonormal basis of traceless matrices.
    # Use a Hilbert-Schmidt orthonormal traceless basis.
    traceless = []
    for i in range(dim):
        for j in range(i + 1, dim):
            e1 = np.zeros((dim, dim), dtype=complex)
            e1[i, j] = 1.0
            e1[j, i] = 1.0
            traceless.append(e1 / np.sqrt(2.0))
            e2 = np.zeros((dim, dim), dtype=complex)
            e2[i, j] = -1.0j
            e2[j, i] = 1.0j
            traceless.append(e2 / np.sqrt(2.0))
    for k in range(1, dim):
        e = np.zeros((dim, dim), dtype=complex)
        for i in range(k):
            e[i, i] = 1.0
        e[k, k] = -float(k)
        traceless.append(e / np.sqrt(k * (k + 1)))
    # Normalize the orthogonal basis: Tr(B_a^dagger B_b)=delta_ab.
    # For E(rho)=(1-p)rho + p Tr(rho) I/d, the Choi matrix has one
    # eigenvector vec(I/sqrt(d)) with weight 1-p+p/d^2 and d^2-1
    # orthogonal traceless vectors with weight p/d^2.
    lam0 = max(1.0 - p + p / (dim * dim), 0.0)
    ops = [np.sqrt(lam0) * np.eye(dim, dtype=complex)]
    lam = np.sqrt(max(p / dim, 0.0))
    for b in traceless:
        ops.append(lam * b)
    return QuantumChannel(ops)


def amplitude_damping(gamma: float) -> QuantumChannel:
    if not (0.0 <= gamma <= 1.0):
        raise ValueError("gamma must lie in [0, 1]")
    k0 = np.array([[1.0, 0.0], [0.0, np.sqrt(1.0 - gamma)]], dtype=complex)
    k1 = np.array([[0.0, np.sqrt(gamma)], [0.0, 0.0]], dtype=complex)
    return QuantumChannel([k0, k1])


def phase_damping(gamma: float) -> QuantumChannel:
    if not (0.0 <= gamma <= 1.0):
        raise ValueError("gamma must lie in [0, 1]")
    k0 = np.array([[1.0, 0.0], [0.0, np.sqrt(1.0 - gamma)]], dtype=complex)
    k1 = np.array([[0.0, 0.0], [0.0, np.sqrt(gamma)]], dtype=complex)
    return QuantumChannel([k0, k1])


def bit_flip(p: float) -> QuantumChannel:
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    return QuantumChannel([np.sqrt(1.0 - p) * I2, np.sqrt(p) * X])


def phase_flip(p: float) -> QuantumChannel:
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    return QuantumChannel([np.sqrt(1.0 - p) * I2, np.sqrt(p) * Z])


def pauli_channel(px: float, py: float, pz: float) -> QuantumChannel:
    if min(px, py, pz) < 0.0 or px + py + pz > 1.0 + 1e-12:
        raise ValueError("probabilities must be nonnegative and sum to at most 1")
    p0 = max(1.0 - px - py - pz, 0.0)
    return QuantumChannel([np.sqrt(p0) * I2, np.sqrt(px) * X, np.sqrt(py) * Y, np.sqrt(pz) * Z])


def channel_from_choi(choi: np.ndarray) -> QuantumChannel:
    return QuantumChannel(kraus_from_choi(choi))


def verify_channel(channel: QuantumChannel, tol: float = 1e-9) -> dict[str, object]:
    return {
        "dim": channel.dim,
        "num_kraus": channel.num_kraus(),
        "choi_rank": channel.choi_rank(),
        "cp": channel.is_cp(tol=tol),
        "tp": channel.is_tp(tol=tol),
        "unital": channel.is_unital(tol=tol),
        "entanglement_fidelity": channel.entanglement_fidelity(),
        "process_fidelity": channel.process_fidelity(),
    }

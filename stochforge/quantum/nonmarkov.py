"""Exact classical-telegraph dephasing channels (WP2 non-Markovian noise).

A qubit accumulates a phase ``exp(i g integral_0^t s(tau) dtau)`` where
``s(tau) in {+1, -1}`` is a symmetric two-state Markov (telegraph) process
with switching rate ``lambda``.  The averaged coherence factor is obtained
from the exact 2x2 Feynman-Kac matrix exponential

    M = [[-lambda + i g, lambda], [lambda, -lambda - i g]],
    C(t) = [1, 1] exp(t M) [1/2, 1/2]^T.

The process is non-Markovian at the qubit level: the intermediate dephasing
maps are CPTP iff ``|C(t2) / C(t1)| <= 1`` for all ``t1 < t2``.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
from scipy.linalg import expm

from .channels import QuantumChannel
from .linalg import I2, Z


def telegraph_coherence(t: float, switching_rate: float, coupling: float) -> float:
    """Exact averaged coherence factor ``C(t)`` of symmetric telegraph noise."""
    lam = float(switching_rate)
    g = float(coupling)
    if lam < 0.0:
        raise ValueError("switching_rate must be nonnegative")
    if t < 0.0:
        raise ValueError("t must be nonnegative")
    if t == 0.0 or g == 0.0:
        return 1.0
    matrix = np.array(
        [[-lam + 1.0j * g, lam], [lam, -lam - 1.0j * g]],
        dtype=complex,
    )
    weights = expm(matrix * float(t)) @ np.array([0.5, 0.5], dtype=complex)
    return float(np.real(np.sum(weights)))


def telegraph_dephasing_channel(
    t: float,
    switching_rate: float,
    coupling: float,
) -> QuantumChannel:
    """Qubit dephasing channel with coherence factor ``C(t)``."""
    coherence = telegraph_coherence(t, switching_rate, coupling)
    coherence = float(np.clip(coherence, -1.0, 1.0))
    return QuantumChannel(
        [
            np.sqrt(0.5 * (1.0 + coherence)) * np.eye(2, dtype=complex),
            np.sqrt(0.5 * (1.0 - coherence)) * Z,
        ]
    )


def telegraph_dephasing_path(
    times: Sequence[float],
    switching_rate: float,
    coupling: float,
) -> list[QuantumChannel]:
    return [telegraph_dephasing_channel(float(t), switching_rate, coupling) for t in times]


def _collective_zsums(n_qubits: int, couplings: Sequence[float] | None = None) -> np.ndarray:
    if couplings is None:
        weights = np.ones(n_qubits, dtype=float)
    else:
        weights = np.asarray(couplings, dtype=float)
        if weights.shape != (n_qubits,):
            raise ValueError("couplings must have length n_qubits")
    dim = 1 << n_qubits
    zsum = np.zeros(dim, dtype=float)
    for m in range(dim):
        total = 0.0
        for q in range(n_qubits):
            total += weights[q] * (1.0 if ((m >> q) & 1) == 0 else -1.0)
        zsum[m] = total
    return zsum


def collective_telegraph_factor_matrix(
    n_qubits: int,
    t: float,
    switching_rate: float,
    coupling: float,
    couplings: Sequence[float] | None = None,
) -> np.ndarray:
    """Matrix of coherence factors for collective telegraph dephasing.

    The Hamiltonian coupling is ``(g/2) s(t) sum_q couplings[q] Z_q``; a
    computational-basis matrix element ``|m><k|`` acquires the factor
    ``C((g/2) * (zsum[m] - zsum[k]), t)``.
    """
    zsum = _collective_zsums(int(n_qubits), couplings)
    dim = zsum.size
    factors = np.zeros((dim, dim), dtype=float)
    cache: dict[float, float] = {}
    for m in range(dim):
        for k in range(dim):
            delta = 0.5 * float(zsum[m] - zsum[k])
            key = round(delta, 14)
            if key not in cache:
                cache[key] = 1.0 if delta == 0.0 else telegraph_coherence(t, switching_rate, coupling * delta)
            factors[m, k] = cache[key]
    return factors


def collective_telegraph_channel(
    rho: np.ndarray,
    t: float,
    switching_rate: float,
    coupling: float,
    couplings: Sequence[float] | None = None,
) -> np.ndarray:
    """Apply the collective telegraph dephasing channel to an n-qubit state."""
    rho = np.asarray(rho, dtype=complex)
    if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
        raise ValueError("rho must be a square matrix")
    n_qubits = int(round(np.log2(rho.shape[0])))
    if (1 << n_qubits) != rho.shape[0]:
        raise ValueError("rho dimension must be a power of two")
    return collective_telegraph_factor_matrix(n_qubits, t, switching_rate, coupling, couplings) * rho


def collective_telegraph_repetition3_logical_fidelity(
    t: float,
    switching_rate: float,
    coupling: float,
    couplings: Sequence[float] | None = None,
) -> dict[str, float]:
    """Logical fidelity of the 3-qubit repetition code under collective noise.

    For equal/diagonal couplings the coherence between |000> and |111> is
    ``c_L = C(g * sum(couplings), t)`` and the dephasing entanglement fidelity
    is ``(1 + c_L^2) / 2``.
    """
    weights = np.ones(3, dtype=float) if couplings is None else np.asarray(couplings, dtype=float)
    if weights.shape != (3,):
        raise ValueError("couplings must have length 3")
    coherence = telegraph_coherence(t, switching_rate, coupling * float(np.sum(np.abs(weights))))
    return {
        "coherence_factor": float(coherence),
        "logical_entanglement_fidelity": float(0.5 * (1.0 + coherence * coherence)),
    }


def collective_telegraph_5q_logical_fidelity(
    t: float,
    switching_rate: float,
    coupling: float,
    couplings: Sequence[float] | None = None,
) -> dict[str, float]:
    """Logical entanglement fidelity of the 5-qubit code under collective noise.

    Applies the exact 32x32 collective dephasing channel followed by the ideal
    5-qubit syndrome recovery, then evaluates the logical channel on the two
    encoded basis states.
    """
    from .qec import _five_qubit_recovery_map, five_qubit_logical_basis

    state0, state1 = five_qubit_logical_basis()
    basis = [state0, state1]
    factors = collective_telegraph_factor_matrix(5, t, switching_rate, coupling, couplings)
    entanglement = 0.0 + 0.0j
    for a in range(2):
        for b in range(2):
            inp = np.outer(basis[a], basis[b].conj())
            output = _five_qubit_recovery_map(factors * inp)
            entanglement += basis[a].conj() @ output @ basis[b]
    return {
        "logical_entanglement_fidelity": float(np.real(entanglement / 4.0)),
        "factor_matrix_min_eigenvalue": float(np.min(np.linalg.eigvalsh(0.5 * (factors + factors.T)))),
    }

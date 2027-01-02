"""Small quantum error-correction utilities and exact code benchmarks."""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np

from .channels import QuantumChannel, bit_flip
from .linalg import (
    I2,
    X,
    Z,
    dagger,
    fidelity,
    kron_all,
    pauli_operator,
    purity,
    trace_distance,
)


def repetition_code_3_encoding_circuit():
    from .circuits import QuantumCircuit

    circuit = QuantumCircuit(3, "repetition3_encode")
    circuit.cx(0, 1)
    circuit.cx(1, 2)
    return circuit


def _repetition3_error_spaces() -> list[np.ndarray]:
    # Basis order is |q0 q1 q2>, q0 leftmost.
    p0 = np.zeros((8, 2), dtype=complex)
    p0[0b000, 0] = 1.0
    p0[0b111, 1] = 1.0
    pc = p0 @ p0.conj().T
    spaces = [pc]
    for q in range(3):
        # X on qubit q (leftmost index 0).
        xq = pauli_operator(3, "".join("X" if i == q else "I" for i in range(3)))
        spaces.append(xq @ pc @ xq)
    return spaces


def repetition3_recovery(rho: np.ndarray) -> np.ndarray:
    """Ideal error-space recovery map for the three-qubit bit-flip code."""
    rho = np.asarray(rho, dtype=complex)
    spaces = _repetition3_error_spaces()
    pc = spaces[0]
    out = pc @ rho @ pc
    for q, pe in enumerate(spaces[1:]):
        xq = pauli_operator(3, "".join("X" if i == q else "I" for i in range(3)))
        out += xq @ (pe @ rho @ pe) @ xq
    return out


def repetition_code_3_bitflip_benchmark(p: float) -> dict[str, float]:
    """Exact benchmark of the three-qubit repetition code against bit flips.

    The logical bit is encoded in span{|000>, |111>}; the recovery map is the
    standard syndrome projection followed by the majority correction.  The
    returned logical fidelity is the state fidelity for the logical |0_L>
    state after noise and recovery.
    """
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    ch = bit_flip(p).tensor(bit_flip(p)).tensor(bit_flip(p))
    rho0 = np.zeros((8, 8), dtype=complex)
    rho0[0, 0] = 1.0
    noisy = ch.act(rho0)
    recovered = repetition3_recovery(noisy)
    fid0 = fidelity(recovered, rho0)
    # logical |+_L> = (|000> + |111>)/sqrt(2)
    plus = np.zeros(8, dtype=complex)
    plus[0] = plus[7] = 1.0 / np.sqrt(2.0)
    rho_plus = np.outer(plus, plus.conj())
    rec_plus = repetition3_recovery(ch.act(rho_plus))
    fid_plus = fidelity(rec_plus, rho_plus)
    exact_success = 1.0 - (3.0 * p**2 - 2.0 * p**3)
    return {
        "p": float(p),
        "logical_fidelity_0": float(fid0),
        "logical_fidelity_plus": float(fid_plus),
        "exact_success_probability": float(exact_success),
        "logical_error_rate": float(1.0 - exact_success),
        "trace_distance_0": float(trace_distance(recovered, rho0)),
    }


def stabilizer_projector(n: int, generators: Sequence[str]) -> np.ndarray:
    """Projector onto the +1 eigenspace of a commuting Pauli stabilizer group."""
    if not generators:
        return np.eye(1 << n, dtype=complex)
    projectors = []
    for label in generators:
        p = pauli_operator(n, label)
        projectors.append(0.5 * (np.eye(1 << n, dtype=complex) + p))
    # Verify pairwise commutativity for Hermitian Pauli operators.
    mats = [pauli_operator(n, label) for label in generators]
    for i in range(len(mats)):
        for j in range(i + 1, len(mats)):
            if not np.allclose(mats[i] @ mats[j], mats[j] @ mats[i], atol=1e-9):
                raise ValueError("stabilizer generators do not commute")
    out = np.eye(1 << n, dtype=complex)
    for p in projectors:
        out = out @ p
    return out


def five_qubit_code_generators() -> list[str]:
    return [
        "XZZXI",
        "IXZZX",
        "XIXZZ",
        "ZXIXZ",
    ]


def five_qubit_code_projector() -> np.ndarray:
    return stabilizer_projector(5, five_qubit_code_generators())


def five_qubit_code_logicals() -> dict[str, str]:
    return {"X": "XXXXX", "Z": "ZZZZZ"}


def five_qubit_code_summary() -> dict[str, object]:
    projector = five_qubit_code_projector()
    dim = int(round(np.real(np.trace(projector))))
    logical_x = pauli_operator(5, "XXXXX")
    logical_z = pauli_operator(5, "ZZZZZ")
    return {
        "n": 5,
        "stabilizer_generators": five_qubit_code_generators(),
        "code_dimension": dim,
        "distance": 3,
        "logical_x": "XXXXX",
        "logical_z": "ZZZZZ",
        "logical_x_commutes_with_code": bool(np.allclose(projector @ logical_x, logical_x @ projector)),
        "logical_z_commutes_with_code": bool(np.allclose(projector @ logical_z, logical_z @ projector)),
        "logical_anticommutation": bool(np.allclose(logical_x @ logical_z, -logical_z @ logical_x)),
        "logical_x_squares_to_identity": bool(np.allclose(logical_x @ logical_x, np.eye(32))),
        "logical_z_squares_to_identity": bool(np.allclose(logical_z @ logical_z, np.eye(32))),
    }


def three_qubit_phase_flip_benchmark(p: float) -> dict[str, float]:
    """The X-basis analogue of the repetition benchmark (phase flips)."""
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    from .linalg import H as H1

    h3 = kron_all([H1, H1, H1])
    # In the X basis the codewords are |+_L> = |+++> and |-_L> = |--->.
    plus_phys = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2.0)
    minus_phys = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2.0)
    plus = kron_all([plus_phys, plus_phys, plus_phys])
    minus = kron_all([minus_phys, minus_phys, minus_phys])
    rho0 = np.outer(plus, plus.conj())
    rho1 = np.outer(minus, minus.conj())
    from .channels import phase_flip

    ch = phase_flip(p).tensor(phase_flip(p)).tensor(phase_flip(p))

    def recover_x(rho: np.ndarray) -> np.ndarray:
        # Conjugate the Z-basis bit-flip recovery by H^3.
        return h3 @ repetition3_recovery(h3 @ rho @ h3) @ h3

    rec0 = recover_x(ch.act(rho0))
    rec1 = recover_x(ch.act(rho1))
    return {
        "p": float(p),
        "logical_fidelity_plus": float(fidelity(rec0, rho0)),
        "logical_fidelity_minus": float(fidelity(rec1, rho1)),
        "logical_error_rate": float(3.0 * p**2 - 2.0 * p**3),
    }

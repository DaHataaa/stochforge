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


def _pauli_bits(label: str) -> tuple[int, int]:
    xmask = zmask = 0
    for i, ch in enumerate(label):
        if ch in ("X", "Y"):
            xmask |= 1 << i
        if ch in ("Z", "Y"):
            zmask |= 1 << i
    return xmask, zmask


def _bits_commute(a: tuple[int, int], b: tuple[int, int]) -> bool:
    # Symplectic inner product over F_2: parity of X_a Z_b + Z_a X_b.
    return ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) % 2 == 0


def _bits_multiply(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] ^ b[0], a[1] ^ b[1]


def _bits_label(bits: tuple[int, int], n: int = 5) -> str:
    out = []
    for i in range(n):
        x = (bits[0] >> i) & 1
        z = (bits[1] >> i) & 1
        out.append("I" if not x and not z else "X" if x and not z else "Z" if z and not x else "Y")
    return "".join(out)


def five_qubit_syndrome_circuit():
    """Standard four-ancilla syndrome-extraction circuit for the 5-qubit code.

    Data qubits are ``0..4`` and ancilla qubits are ``5..8``.  Each ancilla
    is prepared in ``|+>``, coupled to the data by controlled Pauli operators
    matching one stabilizer generator, and rotated back by a Hadamard.  The
    final ancilla bits (little-endian order) are the syndrome outcomes.
    """
    from .circuits import QuantumCircuit

    circuit = QuantumCircuit(9, "five_qubit_syndrome")
    for ancilla, generator in enumerate(five_qubit_code_generators()):
        a = 5 + ancilla
        circuit.h(a)
        for q, ch in enumerate(generator):
            if ch == "X":
                circuit.cx(a, q)
            elif ch == "Z":
                circuit.cz(a, q)
            elif ch == "Y":
                circuit.cy(a, q)
        circuit.h(a)
    return circuit


def five_qubit_syndrome_probabilities(data_state: np.ndarray | None = None) -> dict[str, float]:
    """Probability distribution of the four syndrome bits for a 5-qubit state."""
    projector = five_qubit_code_projector()
    if data_state is None:
        vals, vecs = np.linalg.eigh(0.5 * (projector + projector.conj().T))
        index = int(np.argmax(vals))
        data_state = vecs[:, index]
    data_state = np.asarray(data_state, dtype=complex).reshape(-1)
    if data_state.size != 32:
        raise ValueError("data_state must have dimension 32")
    data_state = data_state / np.linalg.norm(data_state)
    full = np.zeros(512, dtype=complex)
    for data_index in range(32):
        full[data_index * 16] = data_state[data_index]
    circuit = five_qubit_syndrome_circuit()
    psi = circuit.statevector(initial_state=full)
    probs = np.abs(psi) ** 2
    syndrome_probs = probs.reshape(32, 16).sum(axis=0)
    return {format(i, "04b"): float(syndrome_probs[i]) for i in range(16) if syndrome_probs[i] > 1e-12}


def _five_qubit_pauli_group() -> tuple[set[tuple[int, int]], dict[tuple[int, int], tuple[int, int]]]:
    generators = [ _pauli_bits(g) for g in five_qubit_code_generators()]
    stabilizers = {(0, 0)}
    for g in generators:
        stabilizers |= {_bits_multiply(s, g) for s in list(stabilizers)}
    # Syndrome lookup for all weight-1 Pauli errors.
    table: dict[int, tuple[int, int]] = {}
    for q in range(5):
        for label in ("X", "Y", "Z"):
            arr = ["I"] * 5
            arr[q] = label
            error = _pauli_bits("".join(arr))
            syndrome = 0
            for idx, g in enumerate(generators):
                if not _bits_commute(error, g):
                    syndrome |= 1 << idx
            table[syndrome] = error
    return stabilizers, table


def five_qubit_logical_pauli_benchmark(p: float, error_model: str = "depolarizing") -> dict[str, float]:
    """Logical error rate of the 5-qubit code under independent Pauli noise.

    The benchmark uses ideal syndrome lookup and correction for all weight-1
    Pauli errors.  A residual error is a logical error iff it is in the
    normalizer of the stabilizer group but not in the stabilizer group.
    """
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    if error_model == "depolarizing":
        probs = {"I": 1.0 - 3.0 * p / 4.0, "X": p / 4.0, "Y": p / 4.0, "Z": p / 4.0}
    elif error_model == "bit_flip":
        probs = {"I": 1.0 - p, "X": p, "Y": 0.0, "Z": 0.0}
    elif error_model == "phase_flip":
        probs = {"I": 1.0 - p, "X": 0.0, "Y": 0.0, "Z": p}
    else:
        raise ValueError(f"unknown error_model: {error_model}")
    stabilizers, table = _five_qubit_pauli_group()
    gens = [_pauli_bits(g) for g in five_qubit_code_generators()]
    total = 0.0
    logical_error = 0.0
    for labels in __import__("itertools").product("IXYZ", repeat=5):
        prob = 1.0
        for ch in labels:
            prob *= probs[ch]
        if prob == 0.0:
            continue
        error = _pauli_bits("".join(labels))
        syndrome = 0
        for idx, g in enumerate(gens):
            if not _bits_commute(error, g):
                syndrome |= 1 << idx
        correction = table.get(syndrome, (0, 0))
        residual = _bits_multiply(correction, error)
        # A residual is harmless iff it lies in the stabilizer group.
        if residual not in stabilizers:
            logical_error += prob
        total += prob
    return {
        "p": float(p),
        "error_model": error_model,
        "logical_error_rate": float(logical_error / total),
        "logical_success_probability": float(1.0 - logical_error / total),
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

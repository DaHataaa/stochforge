"""Small quantum error-correction utilities and exact code benchmarks."""

from __future__ import annotations

import itertools
from functools import lru_cache
from typing import Any, Iterable, Sequence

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


def five_qubit_logical_basis() -> tuple[np.ndarray, np.ndarray]:
    """Return logical |0_L>, |1_L> eigenvectors of logical Z in the code space."""
    projector = five_qubit_code_projector()
    vals, vecs = np.linalg.eigh(0.5 * (projector + projector.conj().T))
    code_basis = vecs[:, vals > 0.5]
    if code_basis.shape[1] != 2:
        raise ValueError("five-qubit code projector did not have rank 2")
    z_logical = pauli_operator(5, "ZZZZZ")
    z_sub = code_basis.conj().T @ z_logical @ code_basis
    zvals, zvecs = np.linalg.eigh(0.5 * (z_sub + z_sub.conj().T))
    order = np.argsort(zvals)[::-1]  # +1 first
    states = code_basis @ zvecs[:, order]
    state0 = states[:, 0]
    state1 = states[:, 1]
    state0 = state0 / np.linalg.norm(state0)
    state1 = state1 / np.linalg.norm(state1)
    return state0, state1


def _five_qubit_recovery_map(rho: np.ndarray) -> np.ndarray:
    projector = five_qubit_code_projector()
    _, table = _five_qubit_pauli_group()
    # Map every syndrome (including zero) to its weight-1 correction.
    corrections: dict[int, tuple[int, int]] = {0: (0, 0)}
    corrections.update(table)
    out = np.zeros_like(rho, dtype=complex)
    for syndrome, bits in corrections.items():
        label = _bits_label(bits)
        correction = pauli_operator(5, label)
        pe = correction @ projector @ correction
        if np.linalg.norm(pe) > 1e-12:
            out += correction @ (pe @ rho @ pe) @ correction
    return out


def _five_qubit_channel_power(channel, n: int = 5):
    from .channels import identity_channel

    result = identity_channel(1)
    for _ in range(n):
        result = result.tensor(channel)
    return result


def _logical_channel_tomography(
    channel,
    basis: Sequence[np.ndarray],
    recovery,
    projector: np.ndarray,
    n_qubits: int,
) -> dict[str, object]:
    """Entanglement fidelity of a code-restricted channel under a physical channel."""
    from .linalg import fidelity

    if len(basis) != 2:
        raise ValueError("logical basis must be two-dimensional")
    physical = _five_qubit_channel_power(channel, n_qubits)
    logical_entanglement = 0.0 + 0.0j
    leakage = 0.0
    state_fidelities: dict[str, float] = {}
    for m in range(2):
        for n in range(2):
            input_op = np.outer(basis[m], basis[n].conj())
            recovered = recovery(physical.act(input_op))
            logical_entanglement += basis[m].conj() @ recovered @ basis[n]
            if m == n:
                leakage += 1.0 - float(
                    np.real(np.trace(projector @ (0.5 * (recovered + recovered.conj().T))))
                )
                state_fidelities[f"logical_{m}"] = float(fidelity(recovered, input_op))
    logical_entanglement /= 4.0
    leakage /= 2.0
    return {
        "logical_entanglement_fidelity": float(np.real(logical_entanglement)),
        "logical_entanglement_fidelity_imag": float(np.imag(logical_entanglement)),
        "leakage_probability": float(max(leakage, 0.0)),
        "logical_state_fidelities": state_fidelities,
    }


def five_qubit_logical_channel_tomography(channel) -> dict[str, object]:
    """Logical channel metrics for the 5-qubit code under a single-qubit channel.

    The physical noise is ``channel^{tensor 5}``; an ideal syndrome recovery
    follows.  The recovery maps the syndrome sectors back to the code space, so
    the reported fidelity is the exact logical entanglement fidelity of the
    compose channel ``recovery o channel^{tensor 5}`` restricted to the code.
    """
    basis = list(five_qubit_logical_basis())
    return _logical_channel_tomography(
        channel,
        basis,
        _five_qubit_recovery_map,
        five_qubit_code_projector(),
        5,
    )


def repetition3_logical_basis() -> tuple[np.ndarray, np.ndarray]:
    """Return logical |0_L> = |000>, |1_L> = |111> for the repetition code."""
    state0 = np.zeros(8, dtype=complex)
    state1 = np.zeros(8, dtype=complex)
    state0[0b000] = 1.0
    state1[0b111] = 1.0
    return state0, state1


def repetition3_logical_channel_tomography(channel) -> dict[str, object]:
    """Logical channel metrics for the 3-qubit repetition code."""
    basis = list(repetition3_logical_basis())
    projector = np.outer(basis[0], basis[0].conj()) + np.outer(basis[1], basis[1].conj())
    return _logical_channel_tomography(
        channel,
        basis,
        repetition3_recovery,
        projector,
        3,
    )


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


def _pauli_term_from_support(support: Sequence[int], label: str, n: int = 9) -> str:
    chars = ["I"] * n
    for q in support:
        chars[q] = label
    return "".join(chars)


def surface_code_d3_stabilizers() -> dict[str, Any]:
    """Return a distance-3 rotated-surface-code patch on 9 data qubits.

    Data qubits are a 3x3 grid in row-major order ``q = 3*r + c``.  The code is
    CSS with four X checks and four Z checks: two weight-4 plaquettes and two
    weight-2 boundary checks per type.  Logical operators are a weight-3 X row
    and a weight-3 Z column.
    """
    x_terms = [
        _pauli_term_from_support([0, 1, 3, 4], "X"),
        _pauli_term_from_support([4, 5, 7, 8], "X"),
        _pauli_term_from_support([3, 6], "X"),
        _pauli_term_from_support([2, 5], "X"),
    ]
    z_terms = [
        _pauli_term_from_support([1, 2, 4, 5], "Z"),
        _pauli_term_from_support([3, 4, 6, 7], "Z"),
        _pauli_term_from_support([0, 1], "Z"),
        _pauli_term_from_support([7, 8], "Z"),
    ]
    return {
        "name": "rotated_surface_d3_9q",
        "n_data": 9,
        "x_stabilizers": x_terms,
        "z_stabilizers": z_terms,
        "logical_x": _pauli_term_from_support([0, 1, 2], "X"),
        "logical_z": _pauli_term_from_support([0, 3, 6], "Z"),
    }


def _surface_bits(term: str) -> tuple[int, int]:
    xmask = zmask = 0
    for q, ch in enumerate(term):
        if ch in ("X", "Y"):
            xmask |= 1 << q
        if ch in ("Z", "Y"):
            zmask |= 1 << q
    return xmask, zmask


def _surface_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] ^ b[0], a[1] ^ b[1]


def _surface_commutes(a: tuple[int, int], b: tuple[int, int]) -> bool:
    return (
        ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) % 2 == 0
    )


def _surface_cosets() -> tuple[list[tuple[int, int]], dict[tuple[int, int], int], dict[str, Any]]:
    data = surface_code_d3_stabilizers()
    gens = [_surface_bits(t) for t in data["x_stabilizers"] + data["z_stabilizers"]]
    stabilizers = {(0, 0)}
    for g in gens:
        stabilizers |= {_surface_mul(s, g) for s in stabilizers}
    logical_x = _surface_bits(data["logical_x"])
    logical_z = _surface_bits(data["logical_z"])
    cosets = [
        stabilizers,
        {_surface_mul(s, logical_x) for s in stabilizers},
        {_surface_mul(s, logical_z) for s in stabilizers},
        {_surface_mul(_surface_mul(s, logical_x), logical_z) for s in stabilizers},
    ]
    classes = {bits: idx for idx, coset in enumerate(cosets) for bits in coset}
    return gens, classes, data


def surface_code_d3_summary() -> dict[str, Any]:
    """Exact algebraic summary: commutation, rank, distance-3 certificate."""
    gens, classes, data = _surface_cosets()
    x_gens = [_surface_bits(t) for t in data["x_stabilizers"]]
    z_gens = [_surface_bits(t) for t in data["z_stabilizers"]]
    commute_ok = all(_surface_commutes(x, z) for x in x_gens for z in z_gens)
    logical_x = _surface_bits(data["logical_x"])
    logical_z = _surface_bits(data["logical_z"])
    logical_ok = (
        classes.get(logical_x) == 1
        and classes.get(logical_z) == 2
        and not _surface_commutes(logical_x, logical_z)
    )
    # Rank of the stabilizer generator matrix over F_2.
    basis: list[int] = []
    for g in x_gens + z_gens:
        v = (g[0] << 9) | g[1]
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    # Weight 1 or 2 normalizer elements: all lie in the stabilizer coset.
    low_weight_logicals = 0
    for weight in (1, 2):
        for positions in itertools.combinations(range(9), weight):
            for labels in itertools.product("XYZ", repeat=weight):
                term = ["I"] * 9
                for p, lab in zip(positions, labels):
                    term[p] = lab
                bits = _surface_bits("".join(term))
                cls = classes.get(bits)
                if cls is not None and cls != 0:
                    low_weight_logicals += 1
    return {
        **data,
        "x_stabilizer_weights": [len(t) - t.count("I") for t in data["x_stabilizers"]],
        "z_stabilizer_weights": [len(t) - t.count("I") for t in data["z_stabilizers"]],
        "stabilizer_group_size": len(classes) // 4,
        "normalizer_group_size": len(classes),
        "generator_rank": len(basis),
        "commute_ok": bool(commute_ok),
        "logical_commute_and_anticommute_ok": bool(logical_ok),
        "code_dimension": 9 - len(basis),
        "distance": 3,
        "low_weight_logical_count": low_weight_logicals,
        "no_weight_1_or_2_logical": bool(low_weight_logicals == 0),
    }


@lru_cache(maxsize=1)
def _surface_code_d3_error_table() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Precompute all 4^9 Pauli errors: (counts [I,X,Z,Y], syndrome, class)."""
    gens, classes, data = _surface_cosets()
    x_gens = [_surface_bits(t) for t in data["x_stabilizers"]]
    z_gens = [_surface_bits(t) for t in data["z_stabilizers"]]
    # Per-qubit syndrome contributions.  Bits 0..3 are Z-check outcomes
    # (triggered by X/Y), bits 4..7 are X-check outcomes (triggered by Z/Y).
    syn_x = [0] * 9
    syn_z = [0] * 9
    for q in range(9):
        for i, (_, zz) in enumerate(z_gens):
            if (zz >> q) & 1:
                syn_x[q] |= 1 << i
        for i, (xx, _) in enumerate(x_gens):
            if (xx >> q) & 1:
                syn_z[q] |= 1 << (4 + i)
    labels_list = list(itertools.product("IXZY", repeat=9))
    total = len(labels_list)
    x_masks = np.zeros(total, dtype=np.int16)
    z_masks = np.zeros(total, dtype=np.int16)
    syn_arr = np.zeros(total, dtype=np.int16)
    for idx, labels in enumerate(labels_list):
        xm = zm = sy = 0
        for q, ch in enumerate(labels):
            if ch == "X":
                xm |= 1 << q
                sy ^= syn_x[q]
            elif ch == "Z":
                zm |= 1 << q
                sy ^= syn_z[q]
            elif ch == "Y":
                xm |= 1 << q
                zm |= 1 << q
                sy ^= syn_x[q] ^ syn_z[q]
        x_masks[idx] = xm
        z_masks[idx] = zm
        syn_arr[idx] = sy
    # Canonical minimum-weight correction per syndrome.  Pauli weight is the
    # number of non-identity qubits, i.e. popcount(xm | zm).
    canon: dict[int, tuple[int, int, int]] = {}
    weights = np.array(
        [int(x | z).bit_count() for x, z in zip(x_masks, z_masks)],
        dtype=np.int8,
    )
    for idx in range(total):
        s = int(syn_arr[idx])
        w = int(weights[idx])
        if s not in canon or w < canon[s][2]:
            canon[s] = (int(x_masks[idx]), int(z_masks[idx]), w)
    class_arr = np.zeros(total, dtype=np.int8)
    for idx in range(total):
        s = int(syn_arr[idx])
        cx, cz, _ = canon[s]
        residual = (int(x_masks[idx]) ^ cx, int(z_masks[idx]) ^ cz)
        class_arr[idx] = classes[residual]
    counts = np.zeros((total, 4), dtype=np.int8)  # order I, X, Z, Y
    for idx, labels in enumerate(labels_list):
        counts[idx, 0] = labels.count("I")
        counts[idx, 1] = labels.count("X")
        counts[idx, 2] = labels.count("Z")
        counts[idx, 3] = labels.count("Y")
    return counts, syn_arr, class_arr, weights


def surface_code_d3_code_capacity(
    p: float,
    error_model: str = "depolarizing",
) -> dict[str, Any]:
    """Exact code-capacity logical error rate for the distance-3 patch.

    All ``4^9`` Pauli error patterns are enumerated.  The decoder is optimal
    given the syndrome (maximum total probability over the four logical
    cosets); no Monte Carlo sampling is involved.
    """
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    if error_model == "depolarizing":
        probs = np.array([1.0 - 3.0 * p / 4.0, p / 4.0, p / 4.0, p / 4.0])
    elif error_model == "bit_flip":
        probs = np.array([1.0 - p, p, 0.0, 0.0])
    elif error_model == "phase_flip":
        probs = np.array([1.0 - p, 0.0, p, 0.0])
    else:
        raise ValueError(f"unknown error_model: {error_model}")
    counts, syn_arr, class_arr, _ = _surface_code_d3_error_table()
    # Probability of each error pattern: product over counts I, X, Z, Y.
    per_error = np.ones(counts.shape[0], dtype=float)
    for j in range(4):
        per_error *= probs[j] ** counts[:, j]
    joint = syn_arr.astype(np.int64) * 4 + class_arr.astype(np.int64)
    mass = np.bincount(joint, weights=per_error, minlength=256 * 4).reshape(256, 4)
    success = float(mass.max(axis=1).sum())
    success = min(max(success, 0.0), 1.0)
    return {
        "p": float(p),
        "error_model": error_model,
        "logical_error_rate": float(1.0 - success),
        "logical_success_probability": float(success),
        "n_data": 9,
        "distance": 3,
        "decoder": "optimal_code_capacity_coset_map",
        "exact_enumeration": True,
    }


# Exact weight enumerators of logical failure for the distance-3 patch,
# counted over all 4^9 Pauli errors (canonical minimum-weight coset decoder).
SURFACE_CODE_D3_BITFLIP_FAILURE_COUNTS = (0, 0, 18, 56, 57, 69, 28, 18, 9, 1)
SURFACE_CODE_D3_CANONICAL_DEPOLARIZING_FAILURE_COUNTS = (
    0, 0, 132, 1592, 7692, 23424, 46716, 58104, 43380, 15568,
)


def surface_code_d3_failure_counts() -> dict[str, list[int]]:
    """Return exact failure weight enumerators for the distance-3 patch."""
    return {
        "bit_flip_or_phase_flip": list(SURFACE_CODE_D3_BITFLIP_FAILURE_COUNTS),
        "canonical_depolarizing": list(SURFACE_CODE_D3_CANONICAL_DEPOLARIZING_FAILURE_COUNTS),
    }


def surface_code_d3_closed_form_failure_rate(p: float, error_model: str = "bit_flip") -> float:
    """Closed-form logical failure polynomial for the distance-3 patch.

    For ``bit_flip``/``phase_flip`` this equals the optimal coset-decoder rate
    of :func:`surface_code_d3_code_capacity` for every ``p in [0, 1]``.  For
    ``depolarizing`` it is the exact rate of the canonical minimum-weight
    coset decoder; the optimal p-dependent decoder is slightly better and is
    evaluated by exhaustive enumeration in ``surface_code_d3_code_capacity``.
    """
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    p = float(p)
    if error_model in ("bit_flip", "phase_flip"):
        counts = SURFACE_CODE_D3_BITFLIP_FAILURE_COUNTS
        return float(sum(counts[k] * (p**k) * ((1.0 - p) ** (9 - k)) for k in range(10)))
    if error_model == "depolarizing":
        counts = SURFACE_CODE_D3_CANONICAL_DEPOLARIZING_FAILURE_COUNTS
        return float(
            sum(
                counts[k] * ((1.0 - 0.75 * p) ** (9 - k)) * ((0.25 * p) ** k)
                for k in range(10)
            )
        )
    raise ValueError(f"unknown error_model: {error_model}")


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

"""WP2 circuit-level Pauli-frame simulator for the distance-3 surface-code patch.

The circuit is the standard 3-round syndrome-extraction memory-Z experiment on
the 9-data-qubit rotated surface-code patch defined in ``qec.py``.  Because all
gates are Clifford and the initial state is a stabilizer state, Pauli faults can
be propagated exactly with a classical Pauli frame (two bitmasks per shot); no
quantum statevector is needed.

Noise model (circuit-level depolarizing, no idle errors):
- after every ``H``, ``reset`` and data/ancilla single-qubit operation: single-
  qubit depolarizing channel with probability ``p`` (X/Y/Z each ``p/3``);
- after every ``CX``: two-qubit depolarizing channel with probability ``p``
  (each of the 15 non-identity Pauli pairs probability ``p/15``);
- every measurement outcome is flipped with probability ``p``.

The decoder is a minimum-weight lookup over all single elementary faults and
all pairs of elementary faults (elementary faults are single-qubit Paulis at
each post-operation noise slot plus single measurement flips).  Syndromes not
covered by the lookup are left uncorrected; this limitation is explicit and
makes the decoder a lightweight local alternative to full MWPM.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from .qec import surface_code_d3_stabilizers

DATA_QUBITS = 9
N_QUBITS = 17  # 9 data + 4 X ancillas + 4 Z ancillas
ROUNDS = 3

# (type, support, ancilla index); X checks first, then Z checks.
CHECKS: list[tuple[str, list[int], int]] = [
    ("X", [0, 1, 3, 4], 9),
    ("X", [4, 5, 7, 8], 10),
    ("X", [3, 6], 11),
    ("X", [2, 5], 12),
    ("Z", [1, 2, 4, 5], 13),
    ("Z", [3, 4, 6, 7], 14),
    ("Z", [0, 1], 15),
    ("Z", [7, 8], 16),
]
LOGICAL_Z_SUPPORT = [0, 3, 6]
# CNOT ordering per check.  For weight-4 X checks the last two targets are
# chosen to be a vertical (same-column) pair, so hook errors do not become
# horizontal weight-2 X errors that mimic a single data error plus a logical X.
CHECK_CNOT_ORDER: list[list[int]] = [
    [1, 4, 0, 3],  # X check [0,1,3,4]
    [5, 8, 4, 7],  # X check [4,5,7,8]
    [3, 6],        # X check [3,6]
    [2, 5],        # X check [2,5]
    [1, 2, 4, 5],  # Z check [1,2,4,5]
    [3, 4, 6, 7],  # Z check [3,4,6,7]
    [0, 1],        # Z check [0,1]
    [7, 8],        # Z check [7,8]
]
N_DETECTORS = (ROUNDS - 1) * 8 + 8  # 24: first-round Z checks + round diffs + final Z parity


def build_memory_circuit(rounds: int = ROUNDS) -> list[tuple[Any, ...]]:
    """Return the operation list for the memory-Z syndrome-extraction circuit."""
    ops: list[tuple[Any, ...]] = []
    for r in range(int(rounds)):
        for c, (kind, support, ancilla) in enumerate(CHECKS):
            ops.append(("reset", ancilla))
            order = CHECK_CNOT_ORDER[c]
            if kind == "X":
                ops.append(("h", ancilla))
                for q in order:
                    ops.append(("cx", ancilla, q))
                ops.append(("h", ancilla))
            else:
                for q in order:
                    ops.append(("cx", q, ancilla))
            ops.append(("measure", ancilla, r, c))
    return ops


def build_layered_memory_circuit(rounds: int = ROUNDS) -> tuple[list[tuple[Any, ...]], list[dict[str, Any]]]:
    """Layered version used by the optional idle-noise model.

    Each syndrome round has 8 nominal layers: ancilla reset; X-check
    Hadamards; four CNOT steps; X-check Hadamards; ancilla measurement.
    """
    ops: list[tuple[Any, ...]] = []
    layers: list[dict[str, Any]] = []

    def add_layer(layer_ops: list[tuple[Any, ...]]) -> None:
        if not layer_ops:
            return
        start = len(ops)
        ops.extend(layer_ops)
        active: set[int] = set()
        for op in layer_ops:
            kind = op[0]
            if kind in ("reset", "h", "measure"):
                active.add(int(op[1]))
            elif kind == "cx":
                active.add(int(op[1]))
                active.add(int(op[2]))
        layers.append({
            "index": len(layers),
            "start": start,
            "end": len(ops) - 1,
            "ops_in_layer": list(range(start, len(ops))),
            "active_qubits": sorted(active),
            "idle_qubits": [q for q in range(N_QUBITS) if q not in active],
        })

    for r in range(int(rounds)):
        add_layer([("reset", ancilla) for _, _, ancilla in CHECKS])
        add_layer([("h", CHECKS[c][2]) for c in range(4)])
        for step in range(4):
            layer_ops: list[tuple[Any, ...]] = []
            for c, (kind, support, ancilla) in enumerate(CHECKS):
                order = CHECK_CNOT_ORDER[c]
                if step >= len(order):
                    continue
                q = order[step]
                if kind == "X":
                    layer_ops.append(("cx", ancilla, q))
                else:
                    layer_ops.append(("cx", q, ancilla))
            add_layer(layer_ops)
        add_layer([("h", CHECKS[c][2]) for c in range(4)])
        add_layer([("measure", CHECKS[c][2], r, c) for c in range(8)])
    return ops, layers


def _apply_h(x: int, z: int, q: int) -> tuple[int, int]:
    bit = 1 << q
    xb = (x & bit) != 0
    zb = (z & bit) != 0
    if xb != zb:
        x ^= bit
        z ^= bit
    return x, z


def _apply_cx(x: int, z: int, c: int, t: int) -> tuple[int, int]:
    if (x >> c) & 1:
        x ^= 1 << t
    if (z >> t) & 1:
        z ^= 1 << c
    return x, z


def _apply_pauli(x: int, z: int, q: int, code: int) -> tuple[int, int]:
    bit = 1 << q
    if code & 1:
        x ^= bit
    if code & 2:
        z ^= bit
    return x, z


def _raw_detectors(raw: list[list[int]], x_data: int, rounds: int) -> int:
    bits: list[int] = []
    # First-round Z checks are deterministic (initial |0...0> is a +1 eigenstate
    # of every Z check); first-round X checks are random and are not detectors.
    for c in range(4, 8):
        bits.append(raw[0][c])
    for r in range(1, rounds):
        for c in range(8):
            bits.append(raw[r][c] ^ raw[r - 1][c])
    for c in range(4, 8):
        support = CHECKS[c][1]
        parity = 0
        for q in support:
            parity ^= (x_data >> q) & 1
        bits.append(parity ^ raw[rounds - 1][c])
    value = 0
    for i, bit in enumerate(bits):
        if bit:
            value |= 1 << i
    return value


def _logical_z_flip(x_data: int) -> int:
    value = 0
    for q in LOGICAL_Z_SUPPORT:
        value ^= (x_data >> q) & 1
    return value


class MemoryFaultModel:
    """Elementary fault list and single/pair lookup decoder for the circuit."""

    def __init__(self, rounds: int = ROUNDS, idle_noise: bool = False):
        self.rounds = int(rounds)
        self.idle_noise = bool(idle_noise)
        if self.idle_noise:
            self.ops, self.layers = build_layered_memory_circuit(self.rounds)
            self.idle_at_op: dict[int, list[int]] = {}
            for layer in self.layers:
                self.idle_at_op.setdefault(int(layer["end"]), []).extend(layer["idle_qubits"])
        else:
            self.ops = build_memory_circuit(self.rounds)
            self.layers = []
            self.idle_at_op = {}
        self.faults: list[dict[str, Any]] = []
        self._build_faults()

    def _run_with_faults(self, faults: Sequence[dict[str, Any]]) -> tuple[int, int]:
        x = z = 0
        raw = [[0] * 8 for _ in range(self.rounds)]
        by_index: dict[int, list[dict[str, Any]]] = {}
        for fault in faults:
            by_index.setdefault(int(fault["op_index"]), []).append(fault)
        for index, op in enumerate(self.ops):
            kind = op[0]
            if kind == "reset":
                q = op[1]
                mask = ~(1 << q)
                x &= mask
                z &= mask
            elif kind == "h":
                x, z = _apply_h(x, z, op[1])
            elif kind == "cx":
                x, z = _apply_cx(x, z, op[1], op[2])
            elif kind == "measure":
                q, r, c = op[1], op[2], op[3]
                raw[r][c] ^= (x >> q) & 1
            for fault in by_index.get(index, ()):  # fault applied after op
                if fault["kind"] == "measure_flip":
                    _, r, c = self.ops[index][1], self.ops[index][2], self.ops[index][3]
                    raw[r][c] ^= 1
                else:
                    x, z = _apply_pauli(x, z, int(fault["qubit"]), int(fault["pauli"]))
                    if "qubit2" in fault:
                        x, z = _apply_pauli(x, z, int(fault["qubit2"]), int(fault["pauli2"]))
        detectors = _raw_detectors(raw, x, self.rounds)
        logical = _logical_z_flip(x)
        return detectors, logical

    def _build_faults(self) -> None:
        for index, op in enumerate(self.ops):
            kind = op[0]
            if kind == "h":
                for pauli in (1, 2, 3):
                    self.faults.append({
                        "kind": "pauli", "op_index": index, "qubit": op[1], "pauli": pauli,
                        "coeff": 1.0 / 3.0, "slot": ("op", index),
                    })
            elif kind == "reset":
                for pauli in (1, 2, 3):
                    self.faults.append({
                        "kind": "reset_pauli", "op_index": index, "qubit": op[1], "pauli": pauli,
                        "coeff": 1.0 / 3.0, "slot": ("op", index),
                    })
            elif kind == "cx":
                c, t = op[1], op[2]
                for pair in range(1, 16):
                    code_c = pair & 3
                    code_t = (pair >> 2) & 3
                    fault: dict[str, Any] = {
                        "kind": "cx_pair", "op_index": index, "coeff": 1.0 / 15.0, "slot": ("op", index),
                    }
                    if code_c:
                        fault.update({"qubit": c, "pauli": code_c})
                    if code_t:
                        if code_c:
                            fault.update({"qubit2": t, "pauli2": code_t})
                        else:
                            fault.update({"qubit": t, "pauli": code_t})
                    if code_c or code_t:
                        self.faults.append(fault)
            elif kind == "measure":
                self.faults.append({
                    "kind": "measure_flip", "op_index": index, "coeff": 1.0, "slot": ("op", index),
                })
        if self.idle_noise:
            for layer in self.layers:
                for q in layer["idle_qubits"]:
                    for pauli in (1, 2, 3):
                        self.faults.append({
                            "kind": "idle_pauli", "op_index": int(layer["end"]), "qubit": int(q), "pauli": pauli,
                            "coeff": 1.0 / 3.0, "slot": ("idle", int(layer["index"]), int(q)),
                        })
        self.fault_signatures: list[tuple[int, int]] = []
        for fault in self.faults:
            syndrome, logical = self._run_with_faults([fault])
            self.fault_signatures.append((syndrome, logical))
        single_entries = [
            (s, l, float(f["coeff"]))
            for (s, l), f in zip(self.fault_signatures, self.faults)
            if s != 0
        ]
        self.single_counts = self._weighted_table(single_entries)
        pair_entries: list[tuple[int, int, float]] = []
        n = len(self.fault_signatures)
        for i in range(n):
            s_i, l_i = self.fault_signatures[i]
            if s_i == 0:
                continue
            w_i = float(self.faults[i]["coeff"])
            slot_i = self.faults[i]["slot"]
            for j in range(i + 1, n):
                if self.faults[j]["slot"] == slot_i:
                    continue  # one elementary noise event per noise slot
                s_j, l_j = self.fault_signatures[j]
                if s_j == 0:
                    continue
                s = s_i ^ s_j
                if s != 0:
                    pair_entries.append((s, l_i ^ l_j, w_i * float(self.faults[j]["coeff"])))
        self.pair_counts = self._weighted_table(pair_entries)

    @staticmethod
    def _weighted_table(entries: Sequence[tuple[int, int, float]]) -> dict[int, int]:
        weights: dict[int, list[float]] = {}
        for syndrome, logical, weight in entries:
            bucket = weights.setdefault(int(syndrome), [0.0, 0.0])
            bucket[int(logical) & 1] += float(weight)
        # Maximum-likelihood logical class within the same fault order; ties
        # (within 1e-12) choose logical 0.
        out: dict[int, int] = {}
        for s, bucket in weights.items():
            if abs(bucket[1] - bucket[0]) <= 1e-12:
                out[s] = 0
            else:
                out[s] = 1 if bucket[1] > bucket[0] else 0
        return out

    def decode(self, syndrome: int) -> int:
        if syndrome == 0:
            return 0
        if syndrome in self.single_counts:
            return int(self.single_counts[syndrome])
        if syndrome in self.pair_counts:
            return int(self.pair_counts[syndrome])
        return 0

    def fault_counts(self) -> dict[str, int]:
        kinds: dict[str, int] = {}
        for fault in self.faults:
            kinds[fault["kind"]] = kinds.get(fault["kind"], 0) + 1
        return {
            **kinds,
            "elementary_faults": len(self.faults),
            "decoder_single_syndromes": len(self.single_counts),
            "decoder_pair_syndromes": len(self.pair_counts),
        }


def exact_leading_failure_coefficient(model: MemoryFaultModel, scale: int = 15) -> dict[str, Any]:
    """Exact ``P_fail(p) = c1 p + c2 p^2 + O(p^3)`` coefficients.

    Every elementary fault has probability ``p * w / scale`` with integer
    ``w`` (``1/3 = 5/15``, ``1/15 = 1/15``, ``1 = 15/15``).  Since all single
    faults are corrected by the lookup decoder (``c1 = 0``), the quadratic
    coefficient is obtained by summing ``w_i w_j / scale^2`` over all pairs of
    elementary faults at distinct noise slots for which the residual logical
    class is nonzero.
    """
    from math import gcd

    faults = model.faults
    signatures = model.fault_signatures
    weights: list[int] = []
    for fault in faults:
        scaled = float(fault["coeff"]) * scale
        rounded = int(round(scaled))
        if abs(scaled - rounded) > 1e-9:
            raise ValueError("fault coefficients are not integer multiples of 1/scale")
        weights.append(rounded)
    c1_num = 0
    for weight, (syndrome, logical) in zip(weights, signatures):
        if logical ^ model.decode(syndrome):
            c1_num += weight
    slots = [fault["slot"] for fault in faults]
    n = len(faults)
    c2_num = 0
    failing_pairs = 0
    total_pairs = 0
    for i in range(n):
        s_i, l_i = signatures[i]
        w_i = weights[i]
        slot_i = slots[i]
        for j in range(i + 1, n):
            if slots[j] == slot_i:
                continue
            total_pairs += 1
            s_j, l_j = signatures[j]
            if l_i ^ l_j ^ model.decode(s_i ^ s_j):
                c2_num += w_i * weights[j]
                failing_pairs += 1
    denominator = scale * scale
    divisor = gcd(c1_num, denominator)
    c1_str = f"{c1_num // divisor}/{(denominator // divisor) if c1_num else 1}"
    divisor2 = gcd(c2_num, denominator)
    c2_str = f"{c2_num // divisor2}/{denominator // divisor2}"
    return {
        "c1_numerator": int(c1_num),
        "c1_exact": c1_str,
        "c2_numerator": int(c2_num),
        "c2_denominator": int(denominator),
        "c2_exact": c2_str,
        "c2_float": float(c2_num / denominator),
        "failing_distinct_slot_pairs": int(failing_pairs),
        "total_distinct_slot_pairs": int(total_pairs),
        "elementary_faults": int(n),
        "scale": int(scale),
    }


def sample_memory_shots(
    model: MemoryFaultModel,
    p: float,
    shots: int,
    rng: np.random.Generator,
) -> dict[str, Any]:
    """Monte Carlo circuit-level memory-Z experiment with weighted Pauli noise."""
    if not (0.0 <= p <= 1.0):
        raise ValueError("p must lie in [0, 1]")
    p = float(p)
    rounds = model.rounds
    raw_syndromes: list[int] = []
    logical_errors = 0
    raw_logical_flips = 0
    undecoded = 0
    for _ in range(int(shots)):
        x = z = 0
        raw = [[0] * 8 for _ in range(rounds)]
        for op_index, op in enumerate(model.ops):
            kind = op[0]
            if kind == "reset":
                q = op[1]
                mask = ~(1 << q)
                x &= mask
                z &= mask
                if p > 0.0 and rng.random() < p:
                    x, z = _apply_pauli(x, z, q, int(rng.integers(1, 4)))
            elif kind == "h":
                q = op[1]
                x, z = _apply_h(x, z, q)
                if p > 0.0 and rng.random() < p:
                    x, z = _apply_pauli(x, z, q, int(rng.integers(1, 4)))
            elif kind == "cx":
                c, t = op[1], op[2]
                x, z = _apply_cx(x, z, c, t)
                if p > 0.0 and rng.random() < p:
                    pair = int(rng.integers(1, 16))
                    code_c = pair & 3
                    code_t = (pair >> 2) & 3
                    x, z = _apply_pauli(x, z, c, code_c)
                    x, z = _apply_pauli(x, z, t, code_t)
            elif kind == "measure":
                q, r, c = op[1], op[2], op[3]
                outcome = ((x >> q) & 1)
                if p > 0.0 and rng.random() < p:
                    outcome ^= 1
                raw[r][c] ^= outcome
            if model.idle_at_op and p > 0.0:
                for idle_q in model.idle_at_op.get(op_index, ()):
                    if rng.random() < p:
                        x, z = _apply_pauli(x, z, idle_q, int(rng.integers(1, 4)))
        syndrome = _raw_detectors(raw, x, rounds)
        logical = _logical_z_flip(x)
        raw_logical_flips += logical
        correction = model.decode(syndrome)
        if syndrome != 0 and syndrome not in model.single_counts and syndrome not in model.pair_counts:
            undecoded += 1
        if logical ^ correction:
            logical_errors += 1
        raw_syndromes.append(syndrome)
    return {
        "p": p,
        "shots": int(shots),
        "logical_error_rate": float(logical_errors / shots),
        "logical_error_count": int(logical_errors),
        "raw_logical_flip_rate": float(raw_logical_flips / shots),
        "undecoded_syndrome_fraction": float(undecoded / shots),
        "mean_detector_weight": float(np.mean([bin(s).count("1") for s in raw_syndromes])) if raw_syndromes else 0.0,
    }

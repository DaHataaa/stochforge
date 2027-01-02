"""Deterministic cross-validation of the local quantum simulator against Qiskit.

The check bank compares statevectors for a fixed set of circuits and noisy
density matrices for single-qubit Kraus channels.  Qubit ordering is mapped by
reversing register indices, matching the convention documented in
``circuits.py``.  If Qiskit/Qiskit-Aer are not installed the check returns an
explicit unavailable record instead of failing.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .channels import (
    QuantumChannel,
    amplitude_damping,
    depolarizing_channel,
    phase_damping,
)
from .circuits import QuantumCircuit, apply_channel_to_qubits, bell_circuit, ghz_circuit


def _test_circuits() -> list[tuple[str, QuantumCircuit]]:
    circuits: list[tuple[str, QuantumCircuit]] = []
    circuits.append(("bell", bell_circuit()))
    circuits.append(("ghz3", ghz_circuit(3)))
    c = QuantumCircuit(3, "phase_bank").h(0).s(1).t(2).cx(0, 1).cz(1, 2).swap(0, 2).rx(0, 0.37).ry(1, -0.21).rz(2, 0.83)
    circuits.append(("mixed_clifford_rotations", c))
    c2 = QuantumCircuit(2, "u3_bank").u3(0, 0.4, -0.7, 1.1).cx(0, 1).p(1, 0.23).h(1).cx(1, 0)
    circuits.append(("u3_phase", c2))
    c3 = QuantumCircuit(3, "ccx_bank").x(0).x(1).ccx(0, 1, 2).h(2).sdg(0).tdg(1)
    circuits.append(("toffoli_sdg", c3))
    return circuits


def _qiskit_available() -> bool:
    try:
        import qiskit  # noqa: F401
        from qiskit.quantum_info import DensityMatrix, Kraus, Statevector  # noqa: F401

        return True
    except ImportError:
        return False


def qiskit_crosscheck() -> dict[str, Any]:
    if not _qiskit_available():
        return {"available": False, "statevector_circuits": [], "noisy_channels": [], "all_ok": None}
    from qiskit.quantum_info import DensityMatrix, Kraus, Statevector

    state_rows: list[dict[str, Any]] = []
    for name, circuit in _test_circuits():
        ours = circuit.statevector()
        qc = circuit.to_qiskit()
        qiskit_sv = Statevector.from_instruction(qc).data
        overlap = abs(np.vdot(ours, qiskit_sv))
        probs_ours = np.abs(ours) ** 2
        probs_qiskit = np.abs(qiskit_sv) ** 2
        state_rows.append({
            "name": name,
            "n_qubits": circuit.n_qubits,
            "overlap_abs": float(overlap),
            "max_probability_diff": float(np.max(np.abs(probs_ours - probs_qiskit))),
            "ok": bool(abs(overlap - 1.0) < 1e-10 and np.max(np.abs(probs_ours - probs_qiskit)) < 1e-10),
        })

    noisy_rows: list[dict[str, Any]] = []
    base = bell_circuit()
    base_psi = base.statevector()
    base_rho = np.outer(base_psi, base_psi.conj())
    qbase = DensityMatrix.from_instruction(base.to_qiskit())
    channels: list[tuple[str, QuantumChannel]] = [
        ("amplitude_damping_0.2", amplitude_damping(0.2)),
        ("phase_damping_0.25", phase_damping(0.25)),
        ("depolarizing_0.1", depolarizing_channel(0.1)),
    ]
    for name, channel in channels:
        ours = apply_channel_to_qubits(base_rho, channel, (0,), 2)
        kraus = Kraus([np.asarray(k, dtype=complex) for k in channel.kraus_ops])
        # register qubit 0 maps to Qiskit index n-1 = 1
        qiskit_rho = qbase.evolve(kraus, qargs=[1]).data
        diff = float(np.max(np.abs(ours - qiskit_rho)))
        noisy_rows.append({"name": name, "max_density_matrix_diff": diff, "ok": bool(diff < 1e-10)})

    return {
        "available": True,
        "statevector_circuits": state_rows,
        "noisy_channels": noisy_rows,
        "all_ok": bool(all(r["ok"] for r in state_rows) and all(r["ok"] for r in noisy_rows)),
    }

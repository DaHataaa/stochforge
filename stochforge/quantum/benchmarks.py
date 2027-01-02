"""Reproducible quantum-information benchmarks for the StochForge toolkit."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .channels import (
    QuantumChannel,
    amplitude_damping,
    bit_flip,
    depolarizing_channel,
    identity_channel,
    pauli_channel,
    phase_damping,
    phase_flip,
    verify_channel,
)
from .circuits import NoiseModel, bell_circuit, ghz_circuit
from .channels import blp_trace_distance, is_cp_divisible
from .linalg import (
    I2,
    X,
    Y,
    Z,
    density_from_bloch,
    fidelity,
    negativity,
    partial_trace,
    purity,
    trace_distance,
    von_neumann_entropy,
)
from .lindblad import (
    amplitude_damping_model,
    dephasing_model,
    gibbs_state,
    quantum_fidelity_of_evolution,
    thermal_chain_model,
    thermal_qubit_model,
)
from .thermo import detailed_balance_summary, observed_entropy_budget
from .qec import (
    five_qubit_code_summary,
    five_qubit_logical_pauli_benchmark,
    five_qubit_syndrome_probabilities,
    repetition_code_3_bitflip_benchmark,
)


def qiskit_status() -> dict[str, Any]:
    try:
        import qiskit  # type: ignore
        import qiskit_aer  # type: ignore
    except ImportError:
        return {"available": False}
    return {"available": True, "qiskit_version": getattr(qiskit, "__version__", "unknown"), "qiskit_aer_version": getattr(qiskit_aer, "__version__", "unknown")}


def bell_state_benchmark(noise: str = "depolarizing", param: float = 0.01) -> dict[str, Any]:
    circuit = bell_circuit()
    psi_ideal = circuit.statevector()
    ideal = np.outer(psi_ideal, psi_ideal.conj())
    if noise == "depolarizing":
        channel = depolarizing_channel(param)
    elif noise == "amplitude_damping":
        channel = amplitude_damping(param)
    elif noise == "phase_damping":
        channel = phase_damping(param)
    elif noise == "bit_flip":
        channel = bit_flip(param)
    elif noise == "phase_flip":
        channel = phase_flip(param)
    else:
        raise ValueError(f"unknown noise: {noise}")
    # Apply the noise channel after the Bell pair is prepared, on qubit 0.
    from .circuits import apply_channel_to_qubits

    rho = apply_channel_to_qubits(ideal, channel, (0,), 2)
    reduced = partial_trace(rho, [0], [2, 2])
    return {
        "noise": noise,
        "param": float(param),
        "fidelity_to_bell": float(fidelity(rho, ideal)),
        "trace_distance_to_bell": float(trace_distance(rho, ideal)),
        "purity": float(purity(rho)),
        "von_neumann_entropy": float(von_neumann_entropy(rho)),
        "negativity": float(negativity(rho, [2, 2])),
        "reduced_entropy": float(von_neumann_entropy(reduced)),
    }


def ghz_state_benchmark(n_qubits: int = 3, p_depolarizing: float = 0.01) -> dict[str, Any]:
    circuit = ghz_circuit(n_qubits)
    psi = circuit.statevector()
    ideal = np.outer(psi, psi.conj())
    from .circuits import apply_channel_to_qubits

    rho = ideal
    channel = depolarizing_channel(p_depolarizing)
    for q in range(n_qubits):
        rho = apply_channel_to_qubits(rho, channel, (q,), n_qubits)
    # bipartite entanglement across first qubit / rest
    return {
        "n_qubits": n_qubits,
        "p_depolarizing": float(p_depolarizing),
        "fidelity_to_ideal_ghz": float(fidelity(rho, ideal)),
        "purity": float(purity(rho)),
        "entropy": float(von_neumann_entropy(rho)),
        "negativity_across_first_qubit": float(negativity(rho, [2, 2 ** (n_qubits - 1)])),
    }


def amplitude_damping_curve(gammas: Sequence[float] = (0.0, 0.1, 0.25, 0.5, 0.9)) -> list[dict[str, float]]:
    rows: list[dict[str, float]] = []
    rho0 = density_from_bloch((1.0, 0.0, 0.0))  # |+><+|
    steady = np.diag([1.0, 0.0]).astype(complex)
    for gamma in gammas:
        model = amplitude_damping_model(gamma)
        rho = model.propagate(rho0, 1.0)
        rows.append(
            {
                "gamma": float(gamma),
                "t": 1.0,
                "fidelity_to_steady": float(fidelity(rho, steady)),
                "trace_distance_to_steady": float(trace_distance(rho, steady)),
                "purity": float(purity(rho)),
                "entropy": float(von_neumann_entropy(rho)),
                "coherence_l1": float(model.coherence(rho)),
                "spohn_entropy_production": float(model.spohn_entropy_production(rho, steady)),
            }
        )
    return rows


def thermal_model_benchmark(omega: float = 1.0, beta: float = 1.0, gamma: float = 0.3) -> dict[str, Any]:
    model = thermal_qubit_model(omega, beta, gamma)
    steady = model.steady_state()
    gibbs = gibbs_state(model.hamiltonian, beta)
    rho0 = density_from_bloch((0.2, 0.0, -0.6))
    rho_t = model.propagate(rho0, 2.0)
    return {
        "omega": float(omega),
        "beta": float(beta),
        "gamma": float(gamma),
        "steady_fidelity_to_gibbs": float(fidelity(steady, gibbs)),
        "trace_distance_steady_gibbs": float(trace_distance(steady, gibbs)),
        "entropy_production_initial": float(model.spohn_entropy_production(rho0, steady)),
        "entropy_production_final": float(model.spohn_entropy_production(rho_t, steady)),
        "relative_entropy_initial": float(model.summary(rho0, steady)["relative_entropy"]),
        "relative_entropy_final": float(model.summary(rho_t, steady)["relative_entropy"]),
    }


def channel_table() -> list[dict[str, Any]]:
    channels: list[tuple[str, QuantumChannel]] = [
        ("identity", identity_channel(2)),
        ("depolarizing_0.1", depolarizing_channel(0.1)),
        ("amplitude_damping_0.2", amplitude_damping(0.2)),
        ("phase_damping_0.2", phase_damping(0.2)),
        ("bit_flip_0.05", bit_flip(0.05)),
        ("phase_flip_0.05", phase_flip(0.05)),
        ("pauli_0.01_0.02_0.03", pauli_channel(0.01, 0.02, 0.03)),
    ]
    out = []
    for name, ch in channels:
        row = verify_channel(ch)
        row["name"] = name
        out.append(row)
    return out


def non_markovianity_benchmark() -> dict[str, Any]:
    """CP-divisibility and BLP trace-distance diagnostics on two channel paths."""
    rho_plus = density_from_bloch((1.0, 0.0, 0.0))
    rho_minus = density_from_bloch((-1.0, 0.0, 0.0))
    markovian = [amplitude_damping(1.0 - math.exp(-0.2 * t)) for t in (0.0, 0.5, 1.0, 2.0)]
    markovian_blp = blp_trace_distance(markovian, density_from_bloch((0, 0, 1)), density_from_bloch((1, 0, 0)))
    nonmarkovian = [identity_channel(), phase_damping(0.5), identity_channel()]
    nonmarkovian_blp = blp_trace_distance(nonmarkovian, rho_plus, rho_minus)
    return {
        "markovian_path": {
            "description": "amplitude-damping semigroup path",
            "cp_divisible": is_cp_divisible(markovian),
            "blp": markovian_blp,
        },
        "nonmarkovian_path": {
            "description": "identity -> phase damping -> identity (information backflow)",
            "cp_divisible": is_cp_divisible(nonmarkovian),
            "blp": nonmarkovian_blp,
        },
    }


def five_qubit_logical_table() -> list[dict[str, Any]]:
    rows = []
    for model in ("depolarizing", "bit_flip", "phase_flip"):
        for p in (0.0, 0.01, 0.05, 0.1):
            rows.append(five_qubit_logical_pauli_benchmark(p, model))
    return rows


def qec_noise_atlas() -> dict[str, Any]:
    """Logical channel tomography for the 5-qubit and 3-qubit repetition codes.

    Every row applies the same single-qubit channel independently to all code
    qubits, then an ideal syndrome/error-space recovery, and reports the logical
    entanglement fidelity and leakage.  Rows whose noise is Pauli are
    cross-checked against the exact Pauli logical-error table.
    """
    from .qec import (
        five_qubit_logical_channel_tomography,
        repetition3_logical_channel_tomography,
        repetition_code_3_bitflip_benchmark,
        surface_code_d3_code_capacity,
        surface_code_d3_summary,
    )

    def _channel(noise: str, p: float) -> QuantumChannel:
        if noise == "depolarizing":
            return depolarizing_channel(p)
        if noise == "bit_flip":
            return bit_flip(p)
        if noise == "phase_flip":
            return phase_flip(p)
        if noise == "amplitude_damping":
            return amplitude_damping(p)
        if noise == "phase_damping":
            return phase_damping(p)
        raise ValueError(f"unknown noise: {noise}")

    five_specs = [
        ("depolarizing", 0.01),
        ("depolarizing", 0.05),
        ("depolarizing", 0.1),
        ("bit_flip", 0.01),
        ("bit_flip", 0.05),
        ("phase_flip", 0.01),
        ("phase_flip", 0.05),
        ("amplitude_damping", 0.05),
        ("amplitude_damping", 0.1),
        ("amplitude_damping", 0.2),
        ("phase_damping", 0.1),
        ("phase_damping", 0.2),
    ]
    five_rows: list[dict[str, Any]] = []
    for noise, p in five_specs:
        metrics = five_qubit_logical_channel_tomography(_channel(noise, p))
        row: dict[str, Any] = {
            "noise": noise,
            "param": float(p),
            "logical_entanglement_fidelity": metrics["logical_entanglement_fidelity"],
            "leakage_probability": metrics["leakage_probability"],
            "logical_state_fidelities": metrics["logical_state_fidelities"],
        }
        if noise in ("depolarizing", "bit_flip", "phase_flip"):
            pauli = five_qubit_logical_pauli_benchmark(p, noise)
            row["pauli_logical_error_rate"] = pauli["logical_error_rate"]
            row["fidelity_minus_one_minus_pauli_error"] = float(
                metrics["logical_entanglement_fidelity"] - (1.0 - pauli["logical_error_rate"])
            )
            row["pauli_consistent"] = bool(abs(row["fidelity_minus_one_minus_pauli_error"]) < 1e-9)
        five_rows.append(row)

    rep_specs = [
        ("bit_flip", 0.01),
        ("bit_flip", 0.05),
        ("bit_flip", 0.1),
        ("depolarizing", 0.01),
        ("depolarizing", 0.05),
        ("amplitude_damping", 0.05),
        ("amplitude_damping", 0.1),
        ("phase_damping", 0.1),
    ]
    rep_rows: list[dict[str, Any]] = []
    for noise, p in rep_specs:
        metrics = repetition3_logical_channel_tomography(_channel(noise, p))
        row = {
            "noise": noise,
            "param": float(p),
            "logical_entanglement_fidelity": metrics["logical_entanglement_fidelity"],
            "leakage_probability": metrics["leakage_probability"],
            "logical_state_fidelities": metrics["logical_state_fidelities"],
        }
        if noise == "bit_flip":
            analytic = repetition_code_3_bitflip_benchmark(p)["logical_fidelity_0"]
            row["analytic_bitflip_fidelity"] = analytic
            row["analytic_consistent"] = bool(abs(metrics["logical_entanglement_fidelity"] - analytic) < 1e-9)
        rep_rows.append(row)

    surface_capacity: list[dict[str, Any]] = []
    for model in ("depolarizing", "bit_flip", "phase_flip"):
        for p in (0.001, 0.005, 0.01, 0.02, 0.05):
            surface_capacity.append(surface_code_d3_code_capacity(p, model))

    return {
        "description": "WP2 logical channel tomography atlas for small quantum codes",
        "five_qubit": five_rows,
        "repetition3": rep_rows,
        "surface_code_d3": {
            "summary": surface_code_d3_summary(),
            "code_capacity": surface_capacity,
            "description": (
                "exact enumeration of all 4^9 Pauli errors with optimal "
                "syndrome-coset decoding; code-capacity noise only"
            ),
        },
        "all_pauli_rows_consistent": bool(all(r.get("pauli_consistent", True) for r in five_rows)),
        "all_repetition_rows_consistent": bool(all(r.get("analytic_consistent", True) for r in rep_rows)),
    }


def quantum_thermo_benchmark() -> dict[str, Any]:
    """WP3 finite-time entropy budgets, detailed balance and Gibbs-sampler checks."""
    times = [0.0, 0.5, 1.0, 2.0, 4.0]
    # Thermal qubit: coherent vs diagonal initial states.
    qubit = thermal_qubit_model(1.0, 1.0, 0.3)
    qubit_sigma = qubit.steady_state()
    qubit_rows: dict[str, Any] = {}
    for name, rho0 in (
        ("diagonal_excited", density_from_bloch((0.0, 0.0, -0.5))),
        ("coherent", density_from_bloch((0.6, 0.0, 0.5))),
    ):
        budget = observed_entropy_budget(qubit, rho0, times, steady_state=qubit_sigma)
        budget["steady_state_fidelity_to_gibbs"] = float(
            fidelity(qubit_sigma, gibbs_state(qubit.hamiltonian, 1.0))
        )
        qubit_rows[name] = budget

    # Three-level thermal ladder: Gibbs sampler convergence and budgets.
    chain = thermal_chain_model([0.0, 1.0, 2.0], 1.0, 0.2)
    chain_sigma = chain.steady_state()
    chain_gibbs = gibbs_state(chain.hamiltonian, 1.0)
    rng = np.random.default_rng(2027)
    psi = rng.normal(size=3) + 1.0j * rng.normal(size=3)
    psi = psi / np.linalg.norm(psi)
    chain_rows: dict[str, Any] = {}
    for name, rho0 in (
        ("diagonal", np.diag([0.2, 0.3, 0.5]).astype(complex)),
        ("pure_coherent", np.outer(psi, psi.conj())),
    ):
        budget = observed_entropy_budget(chain, rho0, times, steady_state=chain_sigma)
        budget["gibbs_fidelities"] = [
            float(fidelity(chain.propagate(rho0, t), chain_gibbs)) for t in times
        ]
        budget["steady_state_fidelity_to_gibbs"] = float(fidelity(chain_sigma, chain_gibbs))
        chain_rows[name] = budget

    # Low-temperature qubit with stronger coherence contribution.
    cold = thermal_qubit_model(1.0, 3.0, 0.2)
    cold_sigma = cold.steady_state()
    cold_budget = observed_entropy_budget(
        cold, density_from_bloch((0.6, 0.0, 0.5)), times, steady_state=cold_sigma
    )
    cold_budget["steady_state_fidelity_to_gibbs"] = float(
        fidelity(cold_sigma, gibbs_state(cold.hamiltonian, 3.0))
    )

    controls = {
        "pure_dephasing_gns": detailed_balance_summary(dephasing_model(0.3))["gns_detailed_balance"],
        "thermal_qubit": detailed_balance_summary(qubit),
        "thermal_chain": detailed_balance_summary(chain),
    }
    return {
        "description": "WP3 quantum thermodynamic diagnostics (nats, exact dense propagation)",
        "times": times,
        "thermal_qubit": qubit_rows,
        "thermal_chain_3level": chain_rows,
        "low_temperature_qubit": cold_budget,
        "detailed_balance_controls": controls,
        "checks": {
            "qubit_diagonal_visibility_is_one": bool(
                all(
                    abs(row["visibility"] - 1.0) < 1e-9
                    for row in qubit_rows["diagonal_excited"]["records"][1:]
                )
            ),
            "qubit_coherent_visibility_below_one": bool(
                all(
                    0.0 < row["visibility"] < 1.0
                    for row in qubit_rows["coherent"]["records"][1:]
                )
            ),
            "chain_gibbs_state_matches": bool(
                np.max(np.abs(chain_sigma - chain_gibbs)) < 1e-12
            ),
            "population_detailed_balance_holds": bool(
                controls["thermal_qubit"]["population_detailed_balance"]["detailed_balance"]
                and controls["thermal_chain"]["population_detailed_balance"]["detailed_balance"]
            ),
            "pure_dephasing_gns_defect_is_zero": bool(
                controls["pure_dephasing_gns"]["gns_defect_abs"] < 1e-10
            ),
            "thermal_qubit_gns_defect_nonzero": bool(
                controls["thermal_qubit"]["gns_detailed_balance"]["gns_defect_abs"] > 0.1
            ),
        },
    }


def run_all(write_path: str | Path | None = None) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "description": "StochForge local quantum toolkit benchmark suite",
        "qiskit": qiskit_status(),
        "channels": channel_table(),
        "bell": [bell_state_benchmark(n, p) for n, p in [("depolarizing", 0.0), ("depolarizing", 0.05), ("amplitude_damping", 0.2), ("phase_damping", 0.2), ("bit_flip", 0.05)]],
        "ghz": ghz_state_benchmark(3, 0.01),
        "amplitude_damping_curve": amplitude_damping_curve(),
        "thermal_model": thermal_model_benchmark(),
        "qec_repetition3": [repetition_code_3_bitflip_benchmark(p) for p in (0.0, 0.01, 0.05, 0.1, 0.2)],
        "five_qubit_code": five_qubit_code_summary(),
        "five_qubit_logical": five_qubit_logical_table(),
        "non_markovianity": non_markovianity_benchmark(),
    }
    if write_path is not None:
        path = Path(write_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return payload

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
        surface_code_d3_closed_form_failure_rate,
        surface_code_d3_code_capacity,
        surface_code_d3_failure_counts,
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
    surface_closed_form_checks: list[dict[str, Any]] = []
    for model in ("depolarizing", "bit_flip", "phase_flip"):
        for p in (0.001, 0.005, 0.01, 0.02, 0.05):
            row = surface_code_d3_code_capacity(p, model)
            surface_capacity.append(row)
            if model in ("bit_flip", "phase_flip"):
                closed = surface_code_d3_closed_form_failure_rate(p, model)
                surface_closed_form_checks.append({
                    "p": p,
                    "model": model,
                    "closed_form": closed,
                    "exact_enumeration": row["logical_error_rate"],
                    "difference": float(closed - row["logical_error_rate"]),
                    "consistent": bool(abs(closed - row["logical_error_rate"]) < 1e-14),
                })

    return {
        "description": "WP2 logical channel tomography atlas for small quantum codes",
        "five_qubit": five_rows,
        "repetition3": rep_rows,
        "surface_code_d3": {
            "summary": surface_code_d3_summary(),
            "failure_weight_enumerators": surface_code_d3_failure_counts(),
            "closed_form_vs_enumeration": surface_closed_form_checks,
            "code_capacity": surface_capacity,
            "description": (
                "exact enumeration of all 4^9 Pauli errors with optimal "
                "syndrome-coset decoding; code-capacity noise only; closed-form "
                "bit/phase-flip polynomials verified against enumeration"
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


def tomography_robustness_benchmark(
    n_trials: int = 12,
    shots: Sequence[int] = (50, 200, 1000, 10000),
    seed: int = 2027,
) -> dict[str, Any]:
    """WP4 finite-shot qubit process tomography with CPTP projection."""
    from .tomography import (
        choi_diagnostics,
        choi_process_fidelity,
        coherent_information_profile,
        normalized_choi_trace_distance,
        pauli_transfer_matrix_from_channel,
        channel_from_pauli_transfer_matrix,
        qubit_process_tomography,
    )

    channels = [
        ("identity", identity_channel(2)),
        ("depolarizing_0.05", depolarizing_channel(0.05)),
        ("amplitude_damping_0.2", amplitude_damping(0.2)),
        ("phase_damping_0.1", phase_damping(0.1)),
        ("bit_flip_0.05", bit_flip(0.05)),
    ]
    rng = np.random.default_rng(seed)
    summary: dict[str, Any] = {}
    exact_roundtrip_max_error = 0.0
    for name, channel in channels:
        transfer = pauli_transfer_matrix_from_channel(channel)
        restored = channel_from_pauli_transfer_matrix(transfer)
        probe = np.array([[0.3, 0.1 + 0.2j], [0.1 - 0.2j, 0.7]])
        roundtrip_error = float(np.max(np.abs(channel.act(probe) - restored.act(probe))))
        exact_roundtrip_max_error = max(exact_roundtrip_max_error, roundtrip_error)
        reference_choi = channel.choi()
        rows: list[dict[str, Any]] = []
        for shot_count in shots:
            process_fidelities: list[float] = []
            trace_distances: list[float] = []
            raw_min_eigenvalues: list[float] = []
            raw_tp_errors: list[float] = []
            projection_distances: list[float] = []
            iterations: list[int] = []
            raw_cp_count = 0
            final_cp_tp_count = 0
            for _ in range(int(n_trials)):
                result = qubit_process_tomography(channel, int(shot_count), rng)
                process_fidelities.append(result["process_fidelity"])
                trace_distances.append(result["choi_trace_distance"])
                raw_min_eigenvalues.append(result["raw_diagnostics"]["min_eigenvalue"])
                raw_tp_errors.append(result["raw_diagnostics"]["tp_error"])
                projection_distances.append(result["projection_info"]["projection_distance_frobenius"])
                iterations.append(int(result["projection_info"]["iterations"]))
                if result["raw_diagnostics"]["cp"]:
                    raw_cp_count += 1
                cptp = result["projected_cptp_diagnostics"]
                if cptp["cp"] and cptp["tp"]:
                    final_cp_tp_count += 1
            rows.append({
                "shots": int(shot_count),
                "n_trials": int(n_trials),
                "mean_process_fidelity": float(np.mean(process_fidelities)),
                "std_process_fidelity": float(np.std(process_fidelities)),
                "min_process_fidelity": float(np.min(process_fidelities)),
                "mean_choi_trace_distance": float(np.mean(trace_distances)),
                "mean_projection_distance_frobenius": float(np.mean(projection_distances)),
                "mean_raw_min_eigenvalue": float(np.mean(raw_min_eigenvalues)),
                "mean_raw_tp_error": float(np.mean(raw_tp_errors)),
                "raw_cp_fraction": float(raw_cp_count / n_trials),
                "projected_cptp_fraction": float(final_cp_tp_count / n_trials),
                "mean_projection_iterations": float(np.mean(iterations)),
            })
        summary[name] = {
            "exact_ptm_roundtrip_max_error": roundtrip_error,
            "exact_choi_diagnostics": choi_diagnostics(reference_choi, 2),
            "reference_entanglement_fidelity_identity": float(channel.entanglement_fidelity()),
            "coherent_information_profile": coherent_information_profile(channel),
            "shots": rows,
        }

    checks = {
        "exact_ptm_roundtrip_ok": bool(exact_roundtrip_max_error < 1e-10),
        "all_projected_matrices_cptp": bool(
            all(row["projected_cptp_fraction"] == 1.0 for data in summary.values() for row in data["shots"])
        ),
        "high_shot_identity_fidelity_above_0.995": bool(
            summary["identity"]["shots"][-1]["mean_process_fidelity"] > 0.995
        ),
        "fidelity_improves_with_shots_for_identity": bool(
            summary["identity"]["shots"][-1]["mean_process_fidelity"]
            > summary["identity"]["shots"][0]["mean_process_fidelity"]
        ),
    }
    return {
        "description": "WP4 finite-shot qubit process tomography, linear inversion and CPTP projection",
        "n_trials": int(n_trials),
        "shots": [int(s) for s in shots],
        "seed": int(seed),
        "channels": summary,
        "checks": checks,
    }


def nonmarkovian_telegraph_qec_benchmark() -> dict[str, Any]:
    """WP2: non-Markovian telegraph dephasing and logical-fidelity revivals."""
    from .nonmarkov import telegraph_coherence, telegraph_dephasing_channel
    from .qec import (
        five_qubit_logical_channel_tomography,
        repetition3_logical_channel_tomography,
    )

    switching_rate = 0.2
    coupling = 1.0
    key_times = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0]
    path_times = [round(0.25 * i, 2) for i in range(0, 25)]  # 0 .. 6
    channels = [telegraph_dephasing_channel(t, switching_rate, coupling) for t in path_times]
    rho_plus = density_from_bloch((1.0, 0.0, 0.0))
    rho_minus = density_from_bloch((-1.0, 0.0, 0.0))
    blp = blp_trace_distance(channels, rho_plus, rho_minus, times=path_times)
    positive_increments = [
        index for index, increment in enumerate(blp["increments"]) if increment > 1e-9
    ]

    key_rows: list[dict[str, Any]] = []
    for t in key_times:
        channel = telegraph_dephasing_channel(t, switching_rate, coupling)
        coherence = telegraph_coherence(t, switching_rate, coupling)
        five = five_qubit_logical_channel_tomography(channel)
        repetition = repetition3_logical_channel_tomography(channel)
        markov_factor = float(np.exp(-(coupling**2) * t / (2.0 * switching_rate)))
        key_rows.append({
            "time": float(t),
            "coherence_factor": coherence,
            "five_qubit_logical_fidelity": five["logical_entanglement_fidelity"],
            "repetition3_logical_fidelity": repetition["logical_entanglement_fidelity"],
            "markov_reference_coherence": markov_factor,
        })

    by_time = {row["time"]: row for row in key_rows}
    return {
        "description": "WP2 classical-telegraph dephasing: BLP backflow and coded logical revivals",
        "switching_rate": switching_rate,
        "coupling": coupling,
        "key_times": key_times,
        "path_times": path_times,
        "coherence_path": [telegraph_coherence(t, switching_rate, coupling) for t in path_times],
        "cp_divisible": bool(is_cp_divisible(channels)),
        "blp": blp,
        "positive_increment_indices": positive_increments,
        "key_points": key_rows,
        "checks": {
            "not_cp_divisible": bool(not is_cp_divisible(channels)),
            "blp_backflow_positive": bool(blp["blp_measure"] > 0.1),
            "five_qubit_logical_revival_t6_over_t3": bool(
                by_time[6.0]["five_qubit_logical_fidelity"]
                > by_time[3.0]["five_qubit_logical_fidelity"] + 0.1
            ),
            "repetition_logical_revival_t6_over_t3": bool(
                by_time[6.0]["repetition3_logical_fidelity"]
                > by_time[3.0]["repetition3_logical_fidelity"] + 0.01
            ),
            "coherence_at_t0_is_one": bool(abs(by_time[0.0]["coherence_factor"] - 1.0) < 1e-12),
        },
    }


def circuit_level_surface_code_benchmark(
    p_values: Sequence[float] = (0.0005, 0.001, 0.002, 0.005, 0.01, 0.02),
    shots: int = 10000,
    seed: int = 2027,
) -> dict[str, Any]:
    """WP2 circuit-level noise benchmark for the distance-3 surface-code patch."""
    from .circuit_noise import (
        CHECK_CNOT_ORDER,
        CHECKS,
        MemoryFaultModel,
        N_DETECTORS,
        ROUNDS,
        exact_leading_failure_coefficient,
        sample_memory_shots,
    )

    model = MemoryFaultModel(ROUNDS)
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []
    for p in p_values:
        result = sample_memory_shots(model, float(p), int(shots), rng)
        rate = result["logical_error_rate"]
        result["binomial_standard_error"] = float(np.sqrt(max(rate * (1.0 - rate), 1e-12) / shots))
        rows.append(result)
    misdecoded_single = 0
    single_logical = 0
    zero_syndrome_logical = 0
    order_p_coefficient = 0.0
    for fault, (syndrome, logical) in zip(model.faults, model.fault_signatures):
        if logical:
            single_logical += 1
        if logical and syndrome == 0:
            zero_syndrome_logical += 1
        if logical != model.decode(syndrome):
            misdecoded_single += 1
            order_p_coefficient += float(fault["coeff"])
    noiseless = sample_memory_shots(model, 0.0, 20, np.random.default_rng(seed + 1))
    return {
        "description": (
            "WP2 circuit-level depolarizing memory-Z experiment on the 9-data-qubit "
            "distance-3 rotated surface code with 3 syndrome rounds and a "
            "single/pair minimum-order lookup decoder"
        ),
        "noise_model": {
            "single_qubit_depolarizing_after_h_reset": "p (X,Y,Z each p/3)",
            "two_qubit_depolarizing_after_cx": "p (15 non-identity pairs each p/15)",
            "measurement_flip": "p",
            "idle_errors": False,
        },
        "rounds": ROUNDS,
        "n_data_qubits": 9,
        "n_detectors": N_DETECTORS,
        "checks": [
            {"kind": kind, "support": support, "ancilla": ancilla, "cnot_order": order}
            for (kind, support, ancilla), order in zip(CHECKS, CHECK_CNOT_ORDER)
        ],
        "fault_counts": model.fault_counts(),
        "single_fault_stats": {
            "elementary_faults": len(model.faults),
            "single_faults_with_logical_effect": int(single_logical),
            "zero_syndrome_logical_single_faults": int(zero_syndrome_logical),
            "misdecoded_single_faults": int(misdecoded_single),
            "leading_order_p_failure_coefficient": float(order_p_coefficient),
        },
        "exact_leading_order": exact_leading_failure_coefficient(model, scale=15),
        "noiseless_shots": noiseless,
        "p_values": [float(p) for p in p_values],
        "shots_per_point": int(shots),
        "seed": int(seed),
        "rows": rows,
        "checks_status": {
            "noiseless_logical_error_rate_zero": bool(noiseless["logical_error_rate"] == 0.0),
            "single_fault_order_p_coefficient_zero": bool(abs(order_p_coefficient) < 1e-12),
            "no_zero_syndrome_logical_single_faults": bool(zero_syndrome_logical == 0),
            "error_rate_grows_with_p": bool(rows[-1]["logical_error_rate"] > rows[0]["logical_error_rate"]),
            "decoder_covers_low_p_syndromes": bool(rows[0]["undecoded_syndrome_fraction"] < 1e-3),
        },
    }


def correlated_telegraph_qec_benchmark() -> dict[str, Any]:
    """WP2 correlated collective telegraph dephasing on small codes."""
    from .nonmarkov import (
        collective_telegraph_5q_logical_fidelity,
        collective_telegraph_factor_matrix,
        collective_telegraph_repetition3_logical_fidelity,
    )

    switching_rate = 0.2
    coupling = 0.2
    times = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0]
    rows: list[dict[str, Any]] = []
    min_factor_eigenvalue = 0.0
    for t in times:
        rep = collective_telegraph_repetition3_logical_fidelity(t, switching_rate, coupling)
        five = collective_telegraph_5q_logical_fidelity(t, switching_rate, coupling)
        factors = collective_telegraph_factor_matrix(5, t, switching_rate, coupling)
        min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (factors + factors.T))))
        min_factor_eigenvalue = min(min_factor_eigenvalue, min_eig)
        rows.append({
            "time": float(t),
            "repetition3_coherence_factor": rep["coherence_factor"],
            "repetition3_logical_fidelity": rep["logical_entanglement_fidelity"],
            "five_qubit_logical_fidelity": five["logical_entanglement_fidelity"],
            "five_qubit_factor_min_eigenvalue": min_eig,
        })
    by_time = {row["time"]: row for row in rows}
    return {
        "description": (
            "WP2 collective telegraph dephasing with equal couplings (n=5, "
            "lambda=0.2, g=0.2): repetition-code logical revival and 5-qubit "
            "recovered logical fidelity"
        ),
        "switching_rate": switching_rate,
        "coupling": coupling,
        "couplings": [1.0, 1.0, 1.0, 1.0, 1.0],
        "times": times,
        "rows": rows,
        "checks": {
            "factor_matrices_psd": bool(min_factor_eigenvalue >= -1e-9),
            "noiseless_limit_is_one": bool(
                abs(by_time[0.0]["repetition3_logical_fidelity"] - 1.0) < 1e-12
                and abs(by_time[0.0]["five_qubit_logical_fidelity"] - 1.0) < 1e-12
            ),
            "repetition_revival_t6_over_t4": bool(
                by_time[6.0]["repetition3_logical_fidelity"]
                > by_time[4.0]["repetition3_logical_fidelity"] + 0.01
            ),
            "five_qubit_degradation_at_t8": bool(
                by_time[8.0]["five_qubit_logical_fidelity"]
                < by_time[2.0]["five_qubit_logical_fidelity"] - 0.1
            ),
        },
    }


def thermal_bridge_benchmark() -> dict[str, Any]:
    """WP3 coherently coupled two-bath three-level thermal bridge."""
    from .lindblad import two_bath_chain_model
    from .thermo import heat_currents

    energies = [0.0, 1.0, 2.0]
    betas = [2.0, 0.5]  # bath 0 (cold) on 0-1; bath 1 (hot) on 1-2
    gamma = 0.2
    rows: list[dict[str, Any]] = []
    for drive in (0.0, 0.1, 0.3, 0.6):
        model, bath_indices = two_bath_chain_model(energies, betas, gamma, drive=drive)
        rho = model.steady_state()
        currents = heat_currents(model, bath_indices, rho)
        j_cold, j_hot = currents["currents_into_system"]
        entropy_production = float(-(betas[0] * j_cold + betas[1] * j_hot))
        coherence = float(np.sum(np.abs(rho)) - np.sum(np.abs(np.diag(rho))))
        rows.append({
            "drive": float(drive),
            "steady_state_diagonal": [float(x) for x in np.real(np.diag(rho))],
            "coherence_l1": coherence,
            "j_cold_into_system": float(j_cold),
            "j_hot_into_system": float(j_hot),
            "total_current": float(currents["total_current"]),
            "entropy_production_rate": entropy_production,
            "steady_state_is_stationary": bool(model.is_stationary(rho)),
            "steady_state_purity": float(purity(rho)),
        })
    by_drive = {row["drive"]: row for row in rows}
    return {
        "description": (
            "WP3 three-level two-bath thermal bridge with coherent drive 0<->2; "
            "heat currents and entropy production in natural units"
        ),
        "energies": energies,
        "betas": betas,
        "gamma": gamma,
        "rows": rows,
        "checks": {
            "all_stationary": bool(all(row["steady_state_is_stationary"] for row in rows)),
            "energy_conservation": bool(all(abs(row["total_current"]) < 1e-9 for row in rows)),
            "entropy_production_nonnegative": bool(
                all(row["entropy_production_rate"] >= -1e-10 for row in rows)
            ),
            "driven_current_exceeds_undriven": bool(
                abs(by_drive[0.6]["j_cold_into_system"])
                > abs(by_drive[0.0]["j_cold_into_system"]) + 1e-3
            ),
            "driven_state_has_coherence": bool(
                by_drive[0.6]["coherence_l1"] > 1e-4
                and by_drive[0.0]["coherence_l1"] < 1e-10
            ),
        },
    }


def qutrit_tomography_benchmark(
    n_trials: int = 8,
    shots: Sequence[int] = (100, 500, 2000),
    seed: int = 2027,
) -> dict[str, Any]:
    """WP4 general-dimension process tomography benchmark on qutrit channels."""
    from .tomography import (
        choi_diagnostics,
        choi_process_fidelity,
        estimate_ptm_linear_inversion_general,
        process_tomography,
        project_choi_to_cptp,
    )

    rng = np.random.default_rng(seed)
    gamma = 0.15
    dephasing = QuantumChannel([
        np.diag([1.0, np.sqrt(1.0 - gamma), np.sqrt(1.0 - gamma)]).astype(complex),
        np.diag([0.0, np.sqrt(gamma), np.sqrt(gamma)]).astype(complex),
    ])
    channels = [
        ("identity_3", identity_channel(3)),
        ("depolarizing_0.2_3", depolarizing_channel(0.2, dim=3)),
        ("dephasing_0.15_3", dephasing),
        ("random_unitary_3", QuantumChannel([__import__("stochforge.quantum.linalg", fromlist=["random_unitary"]).random_unitary(3, np.random.default_rng(seed + 5))])),
    ]
    summary: dict[str, Any] = {}
    exact_ok = True
    for name, channel in channels:
        exact_estimate = estimate_ptm_linear_inversion_general(channel, None, rng)
        exact_raw = exact_estimate["choi_raw"]
        exact_diag = choi_diagnostics(exact_raw, 3, tol=1e-9)
        exact_proj, _ = project_choi_to_cptp(exact_raw, 3)
        exact_fidelity = choi_process_fidelity(exact_proj, channel.choi(), 3)
        exact_ok = exact_ok and bool(exact_diag["cp"] and exact_diag["tp"] and exact_fidelity > 1.0 - 1e-10)
        rows: list[dict[str, Any]] = []
        for shot_count in shots:
            fidelities: list[float] = []
            distances: list[float] = []
            raw_cp = 0
            cptp_count = 0
            for _ in range(int(n_trials)):
                result = process_tomography(channel, int(shot_count), rng)
                fidelities.append(result["process_fidelity"])
                distances.append(result["choi_trace_distance"])
                if result["raw_diagnostics"]["cp"]:
                    raw_cp += 1
                diag = result["projected_cptp_diagnostics"]
                if diag["cp"] and diag["tp"]:
                    cptp_count += 1
            rows.append({
                "shots": int(shot_count),
                "n_trials": int(n_trials),
                "mean_process_fidelity": float(np.mean(fidelities)),
                "std_process_fidelity": float(np.std(fidelities)),
                "mean_choi_trace_distance": float(np.mean(distances)),
                "raw_cp_fraction": float(raw_cp / n_trials),
                "projected_cptp_fraction": float(cptp_count / n_trials),
            })
        summary[name] = {
            "exact_diagnostics": exact_diag,
            "exact_process_fidelity": float(exact_fidelity),
            "shots": rows,
        }
    checks = {
        "exact_reconstruction_ok": bool(exact_ok),
        "all_projected_cptp": bool(
            all(row["projected_cptp_fraction"] == 1.0 for data in summary.values() for row in data["shots"])
        ),
        "identity_fidelity_improves_with_shots": bool(
            summary["identity_3"]["shots"][-1]["mean_process_fidelity"]
            > summary["identity_3"]["shots"][0]["mean_process_fidelity"]
        ),
        "depolarizing_fidelity_improves_with_shots": bool(
            summary["depolarizing_0.2_3"]["shots"][-1]["mean_process_fidelity"]
            > summary["depolarizing_0.2_3"]["shots"][0]["mean_process_fidelity"]
        ),
    }
    return {
        "description": "WP4 general-dimension (qutrit) finite-shot process tomography with generalized Gell-Mann basis and CPTP projection",
        "dim": 3,
        "n_trials": int(n_trials),
        "shots": [int(s) for s in shots],
        "seed": int(seed),
        "channels": summary,
        "checks": checks,
    }


def circuit_level_idle_surface_code_benchmark(
    p_values: Sequence[float] = (0.0005, 0.001, 0.002, 0.005, 0.01),
    shots: int = 5000,
    seed: int = 2027,
) -> dict[str, Any]:
    """WP2 circuit-level noise with per-layer idle depolarizing errors."""
    from .circuit_noise import MemoryFaultModel, exact_leading_failure_coefficient, sample_memory_shots

    rng = np.random.default_rng(seed)
    models = {
        "no_idle": MemoryFaultModel(3, idle_noise=False),
        "idle": MemoryFaultModel(3, idle_noise=True),
    }
    single_stats: dict[str, Any] = {}
    noiseless: dict[str, Any] = {}
    for name, model in models.items():
        single_logical = 0
        zero_syndrome = 0
        misdecoded = 0
        order_p_coeff = 0.0
        for fault, (syndrome, logical) in zip(model.faults, model.fault_signatures):
            if logical:
                single_logical += 1
            if logical and syndrome == 0:
                zero_syndrome += 1
            if logical != model.decode(syndrome):
                misdecoded += 1
                order_p_coeff += float(fault["coeff"])
        single_stats[name] = {
            "elementary_faults": len(model.faults),
            "single_faults_with_logical_effect": int(single_logical),
            "zero_syndrome_logical_single_faults": int(zero_syndrome),
            "misdecoded_single_faults": int(misdecoded),
            "leading_order_p_failure_coefficient": float(order_p_coeff),
            "fault_counts": model.fault_counts(),
            "exact_leading_order": exact_leading_failure_coefficient(model, scale=15),
        }
        noiseless[name] = sample_memory_shots(model, 0.0, 10, np.random.default_rng(seed + 1))
    rows: list[dict[str, Any]] = []
    for p in p_values:
        row: dict[str, Any] = {"p": float(p)}
        for name, model in models.items():
            result = sample_memory_shots(model, float(p), int(shots), rng)
            row[f"{name}_logical_error_rate"] = result["logical_error_rate"]
            row[f"{name}_undecoded_syndrome_fraction"] = result["undecoded_syndrome_fraction"]
            row[f"{name}_mean_detector_weight"] = result["mean_detector_weight"]
        rows.append(row)
    return {
        "description": (
            "WP2 distance-3 surface-code memory-Z circuit-level benchmark comparing "
            "gate/measurement/reset noise only against the same model with per-layer "
            "idle single-qubit depolarizing noise (8 nominal layers per round, "
            "24 layers total; idle_qubits = qubits not touched in a layer)"
        ),
        "p_values": [float(p) for p in p_values],
        "shots_per_point": int(shots),
        "seed": int(seed),
        "layers_per_round": 8,
        "rows": rows,
        "single_fault_stats": single_stats,
        "noiseless": noiseless,
        "checks": {
            "noiseless_zero_both": bool(
                noiseless["no_idle"]["logical_error_rate"] == 0.0
                and noiseless["idle"]["logical_error_rate"] == 0.0
            ),
            "single_fault_order_p_coefficient_zero_both": bool(
                abs(single_stats["no_idle"]["leading_order_p_failure_coefficient"]) < 1e-12
                and abs(single_stats["idle"]["leading_order_p_failure_coefficient"]) < 1e-12
            ),
            "no_zero_syndrome_logical_single_faults_both": bool(
                single_stats["no_idle"]["zero_syndrome_logical_single_faults"] == 0
                and single_stats["idle"]["zero_syndrome_logical_single_faults"] == 0
            ),
            "idle_noise_worsens_error_at_every_p": bool(
                all(row["idle_logical_error_rate"] >= row["no_idle_logical_error_rate"] for row in rows)
                and rows[-1]["idle_logical_error_rate"] > rows[-1]["no_idle_logical_error_rate"]
            ),
            "error_rate_grows_with_p_both": bool(
                rows[-1]["idle_logical_error_rate"] > rows[0]["idle_logical_error_rate"]
                and rows[-1]["no_idle_logical_error_rate"] > rows[0]["no_idle_logical_error_rate"]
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

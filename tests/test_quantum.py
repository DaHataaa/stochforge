from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from stochforge.quantum import (
    I2,
    X,
    Y,
    Z,
    QuantumChannel,
    QuantumCircuit,
    LindbladModel,
    amplitude_damping,
    amplitude_damping_curve,
    amplitude_damping_model,
    apply_channel_to_qubits,
    bell_circuit,
    bell_state_benchmark,
    bit_flip,
    MemoryFaultModel,
    blp_trace_distance,
    bloch_vector,
    build_layered_memory_circuit,
    build_memory_circuit,
    sample_memory_shots,
    channel_from_choi,
    channel_from_pauli_transfer_matrix,
    channel_table,
    choi_diagnostics,
    choi_process_fidelity,
    choi_tp_marginal,
    choi_unital_marginal,
    coherent_information,
    exact_leading_failure_coefficient,
    collective_telegraph_5q_logical_fidelity,
    collective_telegraph_factor_matrix,
    collective_telegraph_repetition3_logical_fidelity,
    cp_screen,
    dephasing_model,
    depolarizing_channel,
    density_from_bloch,
    detailed_balance_summary,
    energy_basis,
    fidelity,
    five_qubit_code_projector,
    five_qubit_code_summary,
    five_qubit_logical_basis,
    five_qubit_logical_channel_tomography,
    five_qubit_logical_pauli_benchmark,
    five_qubit_syndrome_circuit,
    five_qubit_syndrome_probabilities,
    ghz_circuit,
    gibbs_state,
    heat_currents,
    identity_channel,
    is_cp_divisible,
    kernel_diagnostic,
    liouvillian,
    lindblad_rhs,
    moment_matrix_from_kernel,
    negativity,
    observed_entropy_budget,
    partial_trace,
    pauli_channel,
    pauli_operator,
    phase_damping,
    phase_flip,
    population_detailed_balance,
    orthonormal_hermitian_basis,
    process_tomography,
    project_channel_to_cptp,
    project_choi_to_cptp,
    purity,
    qiskit_status,
    qubit_process_tomography,
    quantum_thermo_benchmark,
    estimate_ptm_linear_inversion_general,
    tomography_probe_states,
    relative_entropy_of_coherence,
    quantum_relative_entropy,
    repetition3_logical_channel_tomography,
    repetition_code_3_bitflip_benchmark,
    run_all,
    spectral_moment_matrix,
    surface_code_d3_closed_form_failure_rate,
    surface_code_d3_code_capacity,
    surface_code_d3_failure_counts,
    surface_code_d3_summary,
    telegraph_coherence,
    telegraph_dephasing_channel,
    thermal_chain_model,
    thermal_model_benchmark,
    thermal_qubit_model,
    two_bath_chain_model,
    three_qubit_phase_flip_benchmark,
    trace_distance,
    verify_channel,
    von_neumann_entropy,
)

from stochforge.quantum.linalg import matrix_to_vector

ROOT = Path(__file__).resolve().parents[1]


def test_single_and_two_qubit_states_and_partial_trace():
    psi = bell_circuit().statevector()
    rho = np.outer(psi, psi.conj())
    reduced = partial_trace(rho, [0], [2, 2])
    assert np.allclose(reduced, np.eye(2) / 2, atol=1e-10)
    assert abs(von_neumann_entropy(reduced) - 1.0) < 1e-10
    assert abs(purity(reduced) - 0.5) < 1e-10
    assert abs(negativity(rho, [2, 2]) - 0.5) < 1e-10

    ghz = ghz_circuit(3).statevector()
    assert np.allclose(ghz, np.array([1, 0, 0, 0, 0, 0, 0, 1]) / np.sqrt(2.0), atol=1e-12)
    rho_ghz = np.outer(ghz, ghz.conj())
    assert np.allclose(partial_trace(rho_ghz, [0], [2, 2, 2]), np.eye(2) / 2, atol=1e-10)

    assert np.allclose(bloch_vector(density_from_bloch((0.1, -0.2, 0.3))), [0.1, -0.2, 0.3], atol=1e-12)


def test_fidelity_trace_distance_relative_entropy():
    rho = density_from_bloch((0.0, 0.0, 1.0))
    sigma = density_from_bloch((0.0, 0.0, -1.0))
    assert abs(fidelity(rho, sigma)) < 1e-12
    assert abs(trace_distance(rho, sigma) - 1.0) < 1e-12
    assert abs(fidelity(rho, rho) - 1.0) < 1e-12
    assert math.isinf(quantum_relative_entropy(rho, sigma))
    mixed = np.eye(2) / 2
    assert abs(quantum_relative_entropy(rho, mixed) - 1.0) < 1e-10
    assert quantum_relative_entropy(mixed, mixed) < 1e-12


def test_circuit_gate_order_bell_ghz_and_sampling():
    assert np.allclose(QuantumCircuit(2).x(0).statevector(), np.array([0, 0, 1, 0]), atol=1e-12)
    assert np.allclose(QuantumCircuit(2).x(1).statevector(), np.array([0, 1, 0, 0]), atol=1e-12)
    assert np.allclose(QuantumCircuit(2).x(0).cx(0, 1).statevector(), np.array([0, 0, 0, 1]), atol=1e-12)
    circuit = bell_circuit()
    assert circuit.depth() == 2 and circuit.count_ops() == {"h": 1, "cx": 1}
    counts = circuit.sample_counts(shots=200, seed=7)
    assert set(counts) <= {"00", "11"} and sum(counts.values()) == 200
    # H, T and rotations are unitary.
    u = QuantumCircuit(1).h(0).t(0).rx(0, 0.3).statevector()
    assert abs(np.linalg.norm(u) - 1.0) < 1e-12
    # Noise model applies a bit-flip channel after a gate.
    from stochforge.quantum import NoiseModel

    noisy = bell_circuit().density_matrix(noise=NoiseModel().add_gate_noise("cx", bit_flip(0.1), qubits=(0,)))
    ideal_counts = bell_circuit().sample_counts(1000, seed=1)
    assert ideal_counts.get("00", 0) + ideal_counts.get("11", 0) == 1000
    assert abs(np.trace(noisy) - 1.0) < 1e-10


def test_standard_channels_cptp_and_choi_roundtrip():
    for ch in [
        identity_channel(),
        depolarizing_channel(0.1),
        amplitude_damping(0.2),
        phase_damping(0.2),
        bit_flip(0.05),
        phase_flip(0.05),
        pauli_channel(0.01, 0.02, 0.03),
        depolarizing_channel(0.2, 3),
    ]:
        info = verify_channel(ch)
        assert info["cp"] is True and info["tp"] is True
        assert info["choi_rank"] >= 1
    assert amplitude_damping(0.2).is_unital() is False
    assert depolarizing_channel(0.2).is_unital() is True
    assert depolarizing_channel(0.2, 3).is_unital() is True
    # Choi -> Kraus -> channel roundtrip.
    ch = amplitude_damping(0.15)
    recovered = channel_from_choi(ch.choi())
    rho = density_from_bloch((0.2, -0.1, 0.4))
    assert np.allclose(ch.act(rho), recovered.act(rho), atol=1e-10)
    # Composition and tensor products preserve CPTP.
    composed = amplitude_damping(0.2).compose(depolarizing_channel(0.1))
    assert composed.is_cp() and composed.is_tp()
    tensor = amplitude_damping(0.2).tensor(phase_damping(0.1))
    assert tensor.is_cp() and tensor.is_tp()
    assert abs(identity_channel().entanglement_fidelity() - 1.0) < 1e-10


def test_pauli_transfer_matrix_and_bell_noise_benchmark():
    # Amplitude damping shrinks X/Y by sqrt(1-gamma) and maps Z -> (1-gamma)Z + gamma I.
    gamma = 0.2
    r = amplitude_damping(gamma).pauli_transfer_matrix()
    assert abs(r[1, 1] - math.sqrt(1.0 - gamma)) < 1e-10
    assert abs(r[2, 2] - math.sqrt(1.0 - gamma)) < 1e-10
    assert abs(r[3, 3] - (1.0 - gamma)) < 1e-10
    assert abs(r[3, 0] - gamma) < 1e-10
    row = bell_state_benchmark("depolarizing", 0.05)
    assert abs(row["fidelity_to_bell"] - 0.9625) < 1e-6
    assert row["negativity"] > 0.4


def test_lindblad_amplitude_damping_thermal_and_spohn():
    sm = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    h = np.zeros((2, 2), dtype=complex)
    rho = np.array([[0.2, 0.1], [0.1, 0.8]], dtype=complex)
    lmat = liouvillian(h, [sm], [0.2])
    rhs = lindblad_rhs(rho, h, [sm], [0.2])
    assert np.allclose((lmat @ matrix_to_vector(rho)).reshape((2, 2), order="F"), rhs, atol=1e-12)

    model = amplitude_damping_model(0.5)
    steady = model.steady_state()
    assert np.allclose(steady, np.diag([1.0, 0.0]), atol=1e-10)
    excited = np.diag([0.0, 1.0]).astype(complex)
    assert abs(np.real(model.propagate(excited, 1.0)[1, 1]) - math.exp(-0.5)) < 1e-10
    dephasing = dephasing_model(0.3)
    plus = density_from_bloch((1.0, 0.0, 0.0))
    assert abs(np.real(dephasing.propagate(plus, 1.0)[0, 1]) - 0.5 * math.exp(-0.6)) < 1e-10

    thermal = thermal_qubit_model(1.0, 1.0, 0.3)
    ts = thermal.steady_state()
    gs = gibbs_state(thermal.hamiltonian, 1.0)
    assert fidelity(ts, gs) > 1.0 - 1e-10
    assert trace_distance(ts, gs) < 1e-10
    initial = density_from_bloch((0.2, 0.0, -0.6))
    assert thermal.spohn_entropy_production(initial, ts) > 0.0
    final = thermal.propagate(initial, 2.0)
    assert thermal.summary(final, ts)["relative_entropy"] < thermal.summary(initial, ts)["relative_entropy"]
    row = thermal_model_benchmark()
    assert row["steady_fidelity_to_gibbs"] > 1.0 - 1e-10
    assert row["entropy_production_final"] > 0.0


def test_qec_repetition_and_five_qubit_code():
    for p in (0.0, 0.01, 0.05, 0.1):
        row = repetition_code_3_bitflip_benchmark(p)
        assert abs(row["logical_fidelity_0"] - (1.0 - (3.0 * p**2 - 2.0 * p**3))) < 1e-10
        assert abs(row["logical_fidelity_plus"] - 1.0) < 1e-10
    phase = three_qubit_phase_flip_benchmark(0.1)
    assert abs(phase["logical_fidelity_plus"] - (1.0 - (3.0 * 0.1**2 - 2.0 * 0.1**3))) < 1e-6
    summary = five_qubit_code_summary()
    assert summary["code_dimension"] == 2
    assert summary["logical_x_commutes_with_code"] and summary["logical_z_commutes_with_code"]
    assert summary["logical_anticommutation"] is True

    # Syndrome extraction: code states have zero syndrome; single-qubit X has
    # a deterministic non-zero syndrome.
    projector = five_qubit_code_projector()
    vals, vecs = np.linalg.eigh(projector)
    code_state = vecs[:, int(np.argmax(vals))]
    syndrome = five_qubit_syndrome_probabilities(code_state)
    assert syndrome.get("0000", 0.0) > 1.0 - 1e-9
    noisy_state = pauli_operator(5, "XIIII") @ code_state
    syndrome_x = five_qubit_syndrome_probabilities(noisy_state)
    assert max(syndrome_x, key=syndrome_x.get) != "0000"
    assert max(syndrome_x.values()) > 1.0 - 1e-9
    assert five_qubit_syndrome_circuit().n_qubits == 9
    # Five-qubit code corrects every single-qubit Pauli error and has a
    # positive logical error rate for p > 0.
    assert five_qubit_logical_pauli_benchmark(0.0, "depolarizing")["logical_error_rate"] == 0.0
    row = five_qubit_logical_pauli_benchmark(0.01, "depolarizing")
    assert 0.0 < row["logical_error_rate"] < 0.01


def test_cp_divisibility_and_blp_trace_distance():
    markovian = [amplitude_damping(1.0 - math.exp(-0.2 * t)) for t in (0.0, 0.5, 1.0, 2.0)]
    assert is_cp_divisible(markovian) is True
    blp_markov = blp_trace_distance(markovian, density_from_bloch((0, 0, 1)), density_from_bloch((1, 0, 0)))
    assert blp_markov["blp_measure"] < 1e-10 and not blp_markov["non_markovian_backflow"]
    nonmarkovian = [identity_channel(), phase_damping(0.5), identity_channel()]
    assert is_cp_divisible(nonmarkovian) is False
    blp_non = blp_trace_distance(nonmarkovian, density_from_bloch((1, 0, 0)), density_from_bloch((-1, 0, 0)))
    assert blp_non["blp_measure"] > 0.1 and blp_non["non_markovian_backflow"] is True


def test_project_b_cp_moment_bridge_and_b4z_artifact():
    rng = np.random.default_rng(3)
    a = rng.normal(size=(2, 2))
    s0 = a @ a.T
    b = rng.normal(size=(2, 2))
    s1 = b @ b.T
    values = np.array([[1.0, 0.5], [0.8, 0.2]])
    k = spectral_moment_matrix([s0, s1], values)
    assert np.allclose(k, np.kron(np.outer(values[:, 0], values[:, 0]), s0) + np.kron(np.outer(values[:, 1], values[:, 1]), s1))
    # A scalar PSD kernel produces a CP moment matrix.
    def scalar_kernel(t):
        return np.array([[math.exp(-t)]])
    kk = moment_matrix_from_kernel(scalar_kernel, [0.0, 1.0, 2.0])
    assert cp_screen(kk)["status"] == "cp"
    # The exact B4z artifact is recognized as non-CP by its copositive witness.
    data = json.loads((ROOT / "results" / "project_b" / "b4w_r2_counterexample.json").read_text(encoding="utf-8"))
    k_b4z = np.array([[float(Fraction(x)) for x in row] for row in data["K"]])
    c_b4z = np.array([[float(Fraction(x)) for x in row] for row in data["C_shift"]])
    screen = cp_screen(k_b4z, copositive_witness=c_b4z)
    assert screen["status"] == "not_cp"
    assert screen["witness_value"] < 0.0


def test_wp1_projected_kernel_scan_artifact():
    path = ROOT / "results" / "quantum" / "process_moment_scan.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["n_trials"] >= 1000
    assert data["hypothesis_H1a_found"] is False
    assert data["stats"]["negative_witness"] == 0
    assert data["stats"]["dn"] > 0
    assert data["best"]["best_normalized_value"] > 0.0
    assert data["n_witnesses"] >= 100


def test_wp2_logical_channel_tomography_and_qec_atlas():
    state0, state1 = five_qubit_logical_basis()
    assert abs(np.vdot(state0, state0) - 1.0) < 1e-12
    assert abs(np.vdot(state1, state1) - 1.0) < 1e-12
    assert abs(np.vdot(state0, state1)) < 1e-12
    # Logical X maps |0_L> to |1_L> up to phase.
    x_logical = pauli_operator(5, "XXXXX")
    assert abs(abs(np.vdot(state1, x_logical @ state0)) - 1.0) < 1e-12

    ident = five_qubit_logical_channel_tomography(identity_channel(2))
    assert abs(ident["logical_entanglement_fidelity"] - 1.0) < 1e-12
    assert ident["leakage_probability"] < 1e-12

    # Dense density-matrix logical fidelity agrees with the exact Pauli table.
    for noise, factory in (
        ("depolarizing", depolarizing_channel),
        ("bit_flip", bit_flip),
        ("phase_flip", phase_flip),
    ):
        p = 0.02
        tom = five_qubit_logical_channel_tomography(factory(p))
        pauli = five_qubit_logical_pauli_benchmark(p, noise)
        assert abs(tom["logical_entanglement_fidelity"] - (1.0 - pauli["logical_error_rate"])) < 1e-9
        assert tom["leakage_probability"] < 1e-12

    # Amplitude damping is not a Pauli channel and lowers logical fidelity.
    ad = five_qubit_logical_channel_tomography(amplitude_damping(0.1))
    assert 0.9 < ad["logical_entanglement_fidelity"] < 1.0

    rep = repetition3_logical_channel_tomography(bit_flip(0.05))
    analytic = repetition_code_3_bitflip_benchmark(0.05)["logical_fidelity_0"]
    assert abs(rep["logical_entanglement_fidelity"] - analytic) < 1e-9

    atlas_path = ROOT / "results" / "quantum" / "qec_benchmarks.json"
    atlas = json.loads(atlas_path.read_text(encoding="utf-8"))
    assert len(atlas["five_qubit"]) == 12
    assert len(atlas["repetition3"]) == 8
    assert atlas["all_pauli_rows_consistent"] is True
    assert atlas["all_repetition_rows_consistent"] is True
    assert len(atlas["surface_code_d3"]["code_capacity"]) == 15


def test_surface_code_d3_exact_certificate_and_code_capacity():
    summary = surface_code_d3_summary()
    assert summary["n_data"] == 9
    assert summary["commute_ok"] is True
    assert summary["logical_commute_and_anticommute_ok"] is True
    assert summary["generator_rank"] == 8
    assert summary["code_dimension"] == 1
    assert summary["stabilizer_group_size"] == 256
    assert summary["normalizer_group_size"] == 1024
    assert summary["x_stabilizer_weights"] == [4, 4, 2, 2]
    assert summary["z_stabilizer_weights"] == [4, 4, 2, 2]
    assert summary["no_weight_1_or_2_logical"] is True
    assert summary["distance"] == 3

    zero = surface_code_d3_code_capacity(0.0, "depolarizing")
    assert zero["logical_error_rate"] == 0.0
    for model in ("depolarizing", "bit_flip", "phase_flip"):
        a = surface_code_d3_code_capacity(0.001, model)
        b = surface_code_d3_code_capacity(0.01, model)
        assert 0.0 < a["logical_error_rate"] < b["logical_error_rate"]
    # Bit-flip and phase-flip are symmetric for this self-dual patch.
    bf = surface_code_d3_code_capacity(0.01, "bit_flip")
    pf = surface_code_d3_code_capacity(0.01, "phase_flip")
    assert abs(bf["logical_error_rate"] - pf["logical_error_rate"]) < 1e-15
    # Leading order: 18 pairs in logical rows/columns -> 18 p^2 + O(p^3).
    small = surface_code_d3_code_capacity(0.001, "bit_flip")
    assert abs(small["logical_error_rate"] / (0.001**2) - 18.0) < 0.2


def test_wp3_observed_entropy_budget_coherence_and_gibbs_chain():
    model = thermal_qubit_model(1.0, 1.0, 0.3)
    sigma = model.steady_state()
    basis = energy_basis(model.hamiltonian)[1]

    coherent = observed_entropy_budget(
        model, density_from_bloch((0.6, 0.0, 0.5)), [0.0, 0.5, 2.0], steady_state=sigma
    )
    assert coherent["pinching_commutes_with_generator"] is True
    assert coherent["stationary_diagonal"] is True
    assert coherent["residual_budgets_nonnegative"] is True
    assert coherent["visibility_in_unit_interval"] is True
    c0 = coherent["records"][0]["coherence_residual"]
    for row, t in zip(coherent["records"], [0.0, 0.5, 2.0]):
        rho = model.propagate(density_from_bloch((0.6, 0.0, 0.5)), t)
        coherence = relative_entropy_of_coherence(rho, basis)
        assert abs(row["coherence_residual"] - coherence) < 1e-9
        assert abs(row["residual_budget"] - (c0 - coherence)) < 1e-9
        assert row["total_entropy_production_rate"] > -1e-9
    assert all(0.0 < row["visibility"] < 1.0 for row in coherent["records"][1:])
    # p=1.0 at t=2 is small, but the residual budget is strictly positive.
    assert coherent["records"][-1]["residual_budget"] > 0.1

    diagonal = observed_entropy_budget(
        model, density_from_bloch((0.0, 0.0, -0.5)), [0.0, 0.5, 2.0], steady_state=sigma
    )
    assert all(abs(row["coherence_residual"]) < 1e-9 for row in diagonal["records"])
    assert all(abs(row["visibility"] - 1.0) < 1e-9 for row in diagonal["records"][1:])

    # Three-level Gibbs sampler: stationary state is exactly Gibbs and the
    # coherent initial state shows hidden (coherence) entropy budget.
    chain = thermal_chain_model([0.0, 1.0, 2.0], 1.0, 0.2)
    sigma_chain = chain.steady_state()
    gibbs = gibbs_state(chain.hamiltonian, 1.0)
    assert np.max(np.abs(sigma_chain - gibbs)) < 1e-12
    assert chain.is_stationary(sigma_chain)
    rng = np.random.default_rng(2027)
    psi = rng.normal(size=3) + 1j * rng.normal(size=3)
    psi = psi / np.linalg.norm(psi)
    chain_budget = observed_entropy_budget(
        chain, np.outer(psi, psi.conj()), [0.0, 0.5, 2.0], steady_state=sigma_chain
    )
    assert chain_budget["residual_budgets_nonnegative"] is True
    assert chain_budget["visibility_in_unit_interval"] is True
    assert all(0.0 < row["visibility"] < 1.0 for row in chain_budget["records"][1:])

    path = ROOT / "results" / "quantum" / "thermo_benchmarks.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert all(data["checks"].values())
    assert data["thermal_qubit"]["diagonal_excited"]["records"][3]["visibility"] > 1.0 - 1e-9
    assert data["thermal_chain_3level"]["pure_coherent"]["gibbs_fidelities"][-1] > 0.95
    payload = quantum_thermo_benchmark()
    assert all(payload["checks"].values())


def test_wp3_population_and_gns_detailed_balance_diagnostics():
    qubit = detailed_balance_summary(thermal_qubit_model(1.0, 1.0, 0.3))
    pop = qubit["population_detailed_balance"]
    assert pop["detailed_balance"] is True
    assert pop["detailed_balance_defect_abs"] < 1e-12
    assert pop["stationary_residual"] < 1e-12
    assert pop["offdiagonal_generation_leak"] < 1e-12
    # Honest negative diagnostic: the coherent thermal qubit Davies-type
    # generator has nonzero GNS defect, even though populations satisfy DB.
    gns = qubit["gns_detailed_balance"]
    assert gns["gns_defect_abs"] > 0.1
    assert gns["gns_defect_rel"] > 0.1
    assert gns["gns_metric_min_eigenvalue"] > 0.0

    # Pure dephasing is GNS-self-adjoint; the defect vanishes.
    deph = detailed_balance_summary(dephasing_model(0.3))["gns_detailed_balance"]
    assert deph["gns_defect_abs"] < 1e-10
    assert deph["gns_detailed_balance"] is True

    chain = detailed_balance_summary(thermal_chain_model([0.0, 1.0, 2.0], 1.0, 0.2))
    assert chain["population_detailed_balance"]["detailed_balance"] is True
    assert chain["population_detailed_balance"]["detailed_balance_defect_abs"] < 1e-12
    assert chain["gns_detailed_balance"]["gns_defect_abs"] > 0.1


def test_wp4_cptp_projection_coherent_information_and_tomography():
    rng = np.random.default_rng(7)
    probe = np.array([[0.3, 0.1 + 0.2j], [0.1 - 0.2j, 0.7]])
    # Exact Pauli transfer matrix round trip.
    for channel in (identity_channel(2), amplitude_damping(0.2), depolarizing_channel(0.05)):
        transfer = channel.pauli_transfer_matrix()
        restored = channel_from_pauli_transfer_matrix(transfer)
        assert np.max(np.abs(channel.act(probe) - restored.act(probe))) < 1e-12

    # Choi marginals: amplitude damping is TP (TP marginal I) but not unital.
    ad_choi = amplitude_damping(0.2).choi()
    assert np.linalg.norm(choi_tp_marginal(ad_choi, 2) - np.eye(2)) < 1e-12
    assert np.linalg.norm(choi_unital_marginal(ad_choi, 2) - np.eye(2)) > 0.1

    # Corrupted Choi matrix is projected back to the CPTP set.
    corrupt = depolarizing_channel(0.1).choi() + 0.05 * (
        rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    )
    corrupt = 0.5 * (corrupt + corrupt.conj().T)
    projected, info = project_choi_to_cptp(corrupt, 2)
    assert info["converged"] is True
    diag = choi_diagnostics(projected, 2)
    assert diag["cp"] and diag["tp"]
    assert diag["cp_error"] < 1e-9 and diag["tp_error"] < 1e-9
    assert np.min(np.linalg.eigvalsh(projected)) > -1e-9

    # Projecting a valid channel preserves it (up to numerical tolerance).
    chan_proj, chan_info = project_channel_to_cptp(amplitude_damping(0.2))
    assert chan_info["converged"] is True
    assert choi_process_fidelity(chan_proj.choi(), amplitude_damping(0.2).choi(), 2) > 1.0 - 1e-9

    # Coherent information: identity on I/2 is 1 bit; pure inputs have zero
    # coherent information; depolarizing p=0.1 gives a positive value < 1.
    half = np.eye(2, dtype=complex) / 2.0
    assert abs(coherent_information(identity_channel(2), half) - 1.0) < 1e-9
    assert abs(coherent_information(depolarizing_channel(0.0), half) - 1.0) < 1e-9
    dep = coherent_information(depolarizing_channel(0.1), half)
    assert 0.4 < dep < 0.6
    pure = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=complex)
    assert abs(coherent_information(amplitude_damping(0.2), pure)) < 1e-9

    # Finite-shot tomography: raw linear inversion is typically non-CP at low
    # shots, while CPTP projection yields a valid channel and converges with shots.
    channel = depolarizing_channel(0.05)
    result = qubit_process_tomography(channel, 500, np.random.default_rng(11))
    assert result["raw_diagnostics"]["cp"] is False
    assert result["projected_cptp_diagnostics"]["cp"] is True
    assert result["projected_cptp_diagnostics"]["tp"] is True
    assert 0.8 < result["process_fidelity"] <= 1.0

    path = ROOT / "results" / "quantum" / "tomography_robustness.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert all(data["checks"].values())
    dep_rows = data["channels"]["depolarizing_0.05"]["shots"]
    assert dep_rows[-1]["mean_process_fidelity"] > dep_rows[0]["mean_process_fidelity"]
    assert dep_rows[0]["raw_cp_fraction"] < 0.5
    assert all(row["projected_cptp_fraction"] == 1.0 for row in dep_rows)
    for name, entry in data["channels"].items():
        assert abs(entry["coherent_information_profile"]["I/2"]) >= 0.0

    # CPTP projection is dimension-generic: verify on a corrupted qutrit channel.
    qutrit = depolarizing_channel(0.2, dim=3)
    qutrit_diag = choi_diagnostics(qutrit.choi(), 3)
    assert qutrit_diag["cp"] and qutrit_diag["tp"]
    corrupt_qutrit = qutrit.choi() + 0.02 * (
        rng.normal(size=(9, 9)) + 1j * rng.normal(size=(9, 9))
    )
    corrupt_qutrit = 0.5 * (corrupt_qutrit + corrupt_qutrit.conj().T)
    proj_qutrit, info_qutrit = project_choi_to_cptp(corrupt_qutrit, 3)
    assert info_qutrit["converged"] is True
    diag_qutrit = choi_diagnostics(proj_qutrit, 3)
    assert diag_qutrit["cp"] and diag_qutrit["tp"]
    assert diag_qutrit["tp_error"] < 1e-9
    assert choi_process_fidelity(proj_qutrit, qutrit.choi(), 3) > 0.9


def test_wp2_nonmarkovian_telegraph_dephasing_and_logical_revival():
    lam, coupling = 0.2, 1.0
    assert abs(telegraph_coherence(0.0, lam, coupling) - 1.0) < 1e-12
    # Short-time expansion C(t) = 1 - g^2 t^2 / 2 + O(t^3).
    t = 1e-3
    assert abs(telegraph_coherence(t, lam, coupling) - (1.0 - 0.5 * coupling**2 * t**2)) < 1e-8
    # The channel is CPTP at every sampled time (both positive and negative C).
    for time in (0.0, 0.5, 2.0, 3.0, 6.0):
        ch = telegraph_dephasing_channel(time, lam, coupling)
        assert ch.is_cp() and ch.is_tp()
        assert abs(ch.pauli_transfer_matrix()[1, 1] - telegraph_coherence(time, lam, coupling)) < 1e-8

    path = ROOT / "results" / "quantum" / "nonmarkov_qec.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert all(data["checks"].values())
    assert data["cp_divisible"] is False
    assert data["blp"]["blp_measure"] > 0.5
    assert len(data["positive_increment_indices"]) > 0
    by_time = {row["time"]: row for row in data["key_points"]}
    assert by_time[6.0]["five_qubit_logical_fidelity"] > by_time[3.0]["five_qubit_logical_fidelity"] + 0.1
    assert by_time[3.0]["coherence_factor"] < 0.0 < by_time[6.0]["coherence_factor"]


def test_wp2_circuit_level_surface_code_pauli_frame_benchmark():
    ops = build_memory_circuit(3)
    assert len(ops) == 144
    model = MemoryFaultModel(3)
    counts = model.fault_counts()
    assert counts["elementary_faults"] == 1248
    assert counts["cx_pair"] == 1080
    assert counts["measure_flip"] == 24
    assert len(model.single_counts) > 150
    assert len(model.pair_counts) > 5000

    noiseless = sample_memory_shots(model, 0.0, 10, np.random.default_rng(0))
    assert noiseless["logical_error_count"] == 0
    assert noiseless["mean_detector_weight"] == 0.0

    # Every single elementary fault is corrected by the weighted lookup.
    misdecoded = 0
    for fault, (syndrome, logical) in zip(model.faults, model.fault_signatures):
        if logical ^ model.decode(syndrome):
            misdecoded += 1
    assert misdecoded == 0

    noisy_low = sample_memory_shots(model, 0.002, 500, np.random.default_rng(1))
    noisy_high = sample_memory_shots(model, 0.02, 500, np.random.default_rng(2))
    assert 0.0 <= noisy_low["logical_error_rate"] < noisy_high["logical_error_rate"]

    path = ROOT / "results" / "quantum" / "circuit_level_surface_code.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert all(data["checks_status"].values())
    assert data["single_fault_stats"]["misdecoded_single_faults"] == 0
    assert data["single_fault_stats"]["leading_order_p_failure_coefficient"] == 0.0
    rows = data["rows"]
    assert rows[-1]["logical_error_rate"] > rows[0]["logical_error_rate"]
    assert len(rows) == 6
    assert data["noise_model"]["idle_errors"] is False


def test_wp2_correlated_collective_telegraph_dephasing():
    lam, g = 0.2, 0.2
    factors = collective_telegraph_factor_matrix(5, 4.0, lam, g)
    assert factors.shape == (32, 32)
    assert np.min(np.linalg.eigvalsh(0.5 * (factors + factors.T))) > -1e-9
    rep4 = collective_telegraph_repetition3_logical_fidelity(4.0, lam, g)
    rep6 = collective_telegraph_repetition3_logical_fidelity(6.0, lam, g)
    assert rep4["coherence_factor"] < 0.0 < abs(rep6["coherence_factor"])
    assert rep6["logical_entanglement_fidelity"] > rep4["logical_entanglement_fidelity"] + 0.01
    five0 = collective_telegraph_5q_logical_fidelity(0.0, lam, g)
    assert abs(five0["logical_entanglement_fidelity"] - 1.0) < 1e-12
    five8 = collective_telegraph_5q_logical_fidelity(8.0, lam, g)
    assert 0.5 < five8["logical_entanglement_fidelity"] < 0.8

    path = ROOT / "results" / "quantum" / "correlated_nonmarkov_qec.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert all(data["checks"].values())
    by_time = {row["time"]: row for row in data["rows"]}
    assert by_time[6.0]["repetition3_logical_fidelity"] > by_time[4.0]["repetition3_logical_fidelity"] + 0.01
    assert by_time[8.0]["five_qubit_logical_fidelity"] < 0.7


def test_wp3_two_bath_thermal_bridge_currents_and_entropy():
    energies, betas, gamma = [0.0, 1.0, 2.0], [2.0, 0.5], 0.2
    rows = {}
    for drive in (0.0, 0.3, 0.6):
        model, bath_indices = two_bath_chain_model(energies, betas, gamma, drive=drive)
        rho = model.steady_state()
        assert model.is_stationary(rho)
        currents = heat_currents(model, bath_indices, rho)
        assert abs(currents["total_current"]) < 1e-9
        j_cold, j_hot = currents["currents_into_system"]
        entropy = -(betas[0] * j_cold + betas[1] * j_hot)
        assert entropy >= -1e-10
        rows[drive] = (j_cold, rho, entropy)
    assert abs(rows[0.0][0]) < 1e-10
    assert abs(rows[0.6][0]) > abs(rows[0.3][0]) + 1e-3
    coh0 = float(np.sum(np.abs(rows[0.0][1])) - np.sum(np.abs(np.diag(rows[0.0][1]))))
    coh6 = float(np.sum(np.abs(rows[0.6][1])) - np.sum(np.abs(np.diag(rows[0.6][1]))))
    assert abs(coh0) < 1e-10 and coh6 > 1e-3

    path = ROOT / "results" / "quantum" / "thermal_bridge.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert all(data["checks"].values())
    assert data["rows"][-1]["drive"] == 0.6
    assert data["rows"][-1]["coherence_l1"] > 0.2
    assert data["rows"][-1]["entropy_production_rate"] > 0.0


def test_wp1_extended_projected_kernel_scan_artifact():
    path = ROOT / "results" / "quantum" / "process_moment_scan_large.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["n_trials"] == 3000
    assert data["dims"] == [2, 3, 4, 5]
    assert data["hypothesis_H1a_found"] is False
    assert data["stats"]["negative_witness"] == 0
    assert data["stats"]["dn"] == 1207
    assert data["stats"]["not_psd"] == 1793
    assert data["stats"]["total"] == 3000
    assert data["best"]["best_normalized_value"] > 0.0


def test_wp1_bigbank_vectorized_scan_artifact():
    from stochforge.quantum.process import scan_witnesses_batch

    path = ROOT / "results" / "quantum" / "process_moment_scan_bigbank.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["n_trials"] == 1000
    assert data["n_witnesses"] == 3057
    assert data["stats"]["dn"] == 465
    assert data["stats"]["negative_witness"] == 0
    assert data["hypothesis_H1a_found"] is False
    assert data["best"]["best_normalized_value"] > 0.0
    assert data["best"]["trial"] == 777
    # Vectorized batch evaluation agrees with the scalar witness scan.
    from stochforge.quantum.process import witness_bank, scan_witnesses
    import numpy as _np

    witnesses = witness_bank(8, n_random=5, seed=2027)
    matrices = [
        _np.eye(8) + 0.05 * _np.ones((8, 8)),
        2.0 * _np.eye(8),
    ]
    batch = scan_witnesses_batch(matrices, witnesses)
    scalar = [scan_witnesses(m, witnesses)[0] for m in matrices]
    assert _np.allclose(batch["best_values"], scalar)


def test_wp1_derivative_free_optimization_artifacts():
    from stochforge.quantum.optimize import pilot_dim2_trial_parameters
    from stochforge.quantum.process import witness_bank, scan_witnesses
    from stochforge.quantum.optimize import _dim2_kernel_and_screen

    base = pilot_dim2_trial_parameters(seed=2027, trial_index=777)
    assert base.shape == (13,)
    times = (0.5, 1.5, 2.5, 3.5)
    sums = sorted({0.0} | {round(ti + tj, 12) for ti in times for tj in times})
    idx = np.zeros((4, 4), dtype=int)
    for i in range(4):
        for j in range(4):
            idx[i, j] = sums.index(round(times[i] + times[j], 12))
    matrix = _dim2_kernel_and_screen(base, times, sums, idx)
    value, name = scan_witnesses(matrix, witness_bank(8, n_random=120, seed=2028))
    assert abs(value - 0.005671584236225482) < 1e-9
    assert name == "randTF127"

    dim2 = json.loads((ROOT / "results" / "quantum" / "process_moment_optimize_dim2.json").read_text(encoding="utf-8"))
    assert dim2["found_negative_feasible_witness"] is False
    assert dim2["best_feasible"]["feasible_dn"] is True
    assert 0.0 < dim2["best_feasible"]["witness_value"] < dim2["base_witness_value"]
    assert dim2["best_feasible"]["witness_name"].startswith("Horn")
    assert abs(dim2["best_feasible"]["witness_value"] - 0.004563384393688018) < 1e-12

    dim3 = json.loads((ROOT / "results" / "quantum" / "process_moment_optimize.json").read_text(encoding="utf-8"))
    assert dim3["found_negative_feasible_witness"] is False
    assert dim3["n_restarts"] == 10
    assert dim3["best_feasible"] is None
    assert dim3["best_overall"]["witness_value"] > 0.0
    assert dim3["best_overall"]["feasible_dn"] is False


def test_wp4_general_dimension_qutrit_process_tomography():
    for dim in (2, 3):
        basis = orthonormal_hermitian_basis(dim)
        assert len(basis) == dim * dim
        for i in range(len(basis)):
            for j in range(len(basis)):
                expected = 1.0 if i == j else 0.0
                assert abs(np.trace(basis[i].conj().T @ basis[j]) - expected) < 1e-12
        probes = tomography_probe_states(dim)
        assert len(probes) == dim * dim
        rmat = np.array([[np.real(np.trace(basis[j] @ rho)) for _, rho in probes] for j in range(len(basis))])
        assert np.linalg.matrix_rank(rmat) == dim * dim

    qutrit = depolarizing_channel(0.2, dim=3)
    estimate = estimate_ptm_linear_inversion_general(qutrit, None, np.random.default_rng(0))
    raw_diag = choi_diagnostics(estimate["choi_raw"], 3, tol=1e-9)
    assert raw_diag["cp"] and raw_diag["tp"]
    assert choi_process_fidelity(estimate["choi_raw"], qutrit.choi(), 3) > 1.0 - 1e-10

    sampled = process_tomography(qutrit, 200, np.random.default_rng(1))
    assert sampled["dim"] == 3
    assert sampled["raw_diagnostics"]["cp"] is False
    assert sampled["projected_cptp_diagnostics"]["cp"] is True
    assert sampled["projected_cptp_diagnostics"]["tp"] is True
    assert 0.7 < sampled["process_fidelity"] < 1.0

    path = ROOT / "results" / "quantum" / "qutrit_tomography.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["dim"] == 3
    assert all(data["checks"].values())
    dep = data["channels"]["depolarizing_0.2_3"]["shots"]
    assert dep[-1]["mean_process_fidelity"] > dep[0]["mean_process_fidelity"]
    assert dep[0]["raw_cp_fraction"] == 0.0
    assert all(row["projected_cptp_fraction"] == 1.0 for row in dep)
    assert len(data["channels"]) == 4


def test_wp2_circuit_level_idle_noise_surface_code_benchmark():
    ops, layers = build_layered_memory_circuit(3)
    assert len(ops) == 144
    assert len(layers) == 24
    assert all(layer["idle_qubits"] for layer in layers)

    model = MemoryFaultModel(3, idle_noise=True)
    counts = model.fault_counts()
    assert counts["elementary_faults"] == 1878
    assert counts["idle_pauli"] == 630
    assert counts["cx_pair"] == 1080
    assert counts["measure_flip"] == 24
    assert len(model.pair_counts) > 20000
    noiseless = sample_memory_shots(model, 0.0, 10, np.random.default_rng(0))
    assert noiseless["logical_error_count"] == 0
    misdecoded = sum(
        1
        for fault, (syndrome, logical) in zip(model.faults, model.fault_signatures)
        if logical ^ model.decode(syndrome)
    )
    assert misdecoded == 0

    path = ROOT / "results" / "quantum" / "circuit_level_idle.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert all(data["checks"].values())
    assert data["single_fault_stats"]["idle"]["elementary_faults"] == 1878
    assert data["single_fault_stats"]["idle"]["leading_order_p_failure_coefficient"] == 0.0
    assert data["single_fault_stats"]["idle"]["zero_syndrome_logical_single_faults"] == 0
    rows = data["rows"]
    assert len(rows) == 5
    assert rows[-1]["idle_logical_error_rate"] > rows[-1]["no_idle_logical_error_rate"] + 0.1
    assert rows[0]["idle_logical_error_rate"] >= rows[0]["no_idle_logical_error_rate"]


def test_formal_theorems_exact_closed_forms_and_leading_coefficients():
    counts = surface_code_d3_failure_counts()
    assert counts["bit_flip_or_phase_flip"] == [0, 0, 18, 56, 57, 69, 28, 18, 9, 1]
    assert counts["canonical_depolarizing"] == [0, 0, 132, 1592, 7692, 23424, 46716, 58104, 43380, 15568]

    # Theorem 1: closed-form bit/phase-flip polynomial vs exact enumeration.
    for p in (0.0, 0.001, 0.01, 0.05, 0.2, 0.3, 0.5):
        for model in ("bit_flip", "phase_flip"):
            closed = surface_code_d3_closed_form_failure_rate(p, model)
            exact = surface_code_d3_code_capacity(p, model)["logical_error_rate"]
            assert abs(closed - exact) < 1e-12
    # Complement symmetry of the optimal decoder above p=1/2.
    for p in (0.6, 0.8, 0.9):
        optimal = surface_code_d3_code_capacity(p, "bit_flip")["logical_error_rate"]
        complement = surface_code_d3_closed_form_failure_rate(1.0 - p, "bit_flip")
        assert abs(optimal - complement) < 1e-12
    # Leading coefficients from the exact weight enumerators.
    small = 1e-5
    assert abs(surface_code_d3_closed_form_failure_rate(small, "bit_flip") / small**2 - 18.0) < 0.1
    assert abs(surface_code_d3_closed_form_failure_rate(small, "depolarizing") / small**2 - 8.25) < 0.1
    assert abs(33.0 / 4.0 - 8.25) < 1e-15

    # Theorem 2: exact first- and second-order circuit-level coefficients.
    base = exact_leading_failure_coefficient(MemoryFaultModel(3, idle_noise=False), scale=15)
    idle = exact_leading_failure_coefficient(MemoryFaultModel(3, idle_noise=True), scale=15)
    assert base["c1_numerator"] == 0 and idle["c1_numerator"] == 0
    assert base["c2_exact"] == "43867/225"
    assert idle["c2_exact"] == "529292/225"
    assert base["elementary_faults"] == 1248
    assert idle["elementary_faults"] == 1878
    assert base["failing_distinct_slot_pairs"] == 42207
    assert idle["failing_distinct_slot_pairs"] == 92916
    base_art = json.loads((ROOT / "results" / "quantum" / "circuit_level_surface_code.json").read_text(encoding="utf-8"))
    idle_art = json.loads((ROOT / "results" / "quantum" / "circuit_level_idle.json").read_text(encoding="utf-8"))
    assert base_art["exact_leading_order"]["c2_exact"] == "43867/225"
    assert idle_art["single_fault_stats"]["idle"]["exact_leading_order"]["c2_exact"] == "529292/225"
    qec_art = json.loads((ROOT / "results" / "quantum" / "qec_benchmarks.json").read_text(encoding="utf-8"))
    closed_rows = qec_art["surface_code_d3"]["closed_form_vs_enumeration"]
    assert len(closed_rows) == 10 and all(row["consistent"] for row in closed_rows)
    assert qec_art["surface_code_d3"]["failure_weight_enumerators"]["bit_flip_or_phase_flip"][2] == 18

    # Theorem 4: repetition-code coherence factor is exactly C_t(g sum alpha).
    lam, g = 0.2, 0.2
    for t in (0.0, 2.0, 4.0, 6.0):
        rep = collective_telegraph_repetition3_logical_fidelity(t, lam, g)
        c_l = telegraph_coherence(t, lam, g * 3.0)
        assert abs(rep["coherence_factor"] - c_l) < 1e-12
        assert abs(rep["logical_entanglement_fidelity"] - (1.0 + c_l**2) / 2.0) < 1e-12


def test_quantum_lab_summary_and_http_endpoints():
    import threading
    import urllib.request

    from stochforge.lab.quantum import quantum_artifact, quantum_summary
    from stochforge.lab.server import create_server

    summary = quantum_summary()
    assert summary["available"] is True
    assert summary["all_checks_true"] is True
    assert summary["checks_total"] >= 15
    assert all(info["available"] for info in summary["artifacts"].values())
    assert summary["artifacts"]["process_moment_scan"]["highlights"]["negative_witnesses"] == 0
    assert summary["artifacts"]["qec_benchmarks"]["highlights"]["surface_code_distance"] == 3
    with pytest.raises(KeyError):
        quantum_artifact("does_not_exist")
    assert "records" in quantum_artifact("thermo_benchmarks") or "thermal_qubit" in quantum_artifact("thermo_benchmarks")

    server = create_server("127.0.0.1", 0)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/quantum/summary", timeout=10) as fh:
            remote = json.loads(fh.read().decode("utf-8"))
        assert remote["all_checks_true"] is True
        assert remote["artifacts"]["nonmarkov_qec"]["highlights"]["cp_divisible"] is False
        with urllib.request.urlopen(
            f"http://127.0.0.1:{port}/api/quantum/artifact/nonmarkov_qec", timeout=10
        ) as fh:
            artifact = json.loads(fh.read().decode("utf-8"))
        assert artifact["name"] == "nonmarkov_qec"
        assert artifact["artifact"]["blp"]["blp_measure"] > 0.5
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/", timeout=10) as fh:
            html = fh.read().decode("utf-8")
        assert 'data-tab="quantum"' in html and "/api/quantum/summary" in html
        try:
            urllib.request.urlopen(f"http://127.0.0.1:{port}/api/quantum/artifact/nope", timeout=10)
            raise AssertionError("expected HTTP 404")
        except urllib.error.HTTPError as exc:
            assert exc.code == 404
    finally:
        server.shutdown()
        server.server_close()


def test_qiskit_crosscheck_artifact():
    path = ROOT / "results" / "quantum" / "qiskit_crosscheck.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["available"]:
        assert data["all_ok"] is True
        assert len(data["statevector_circuits"]) == 5
        assert len(data["noisy_channels"]) == 3
        from stochforge.quantum.validation import qiskit_crosscheck

        assert qiskit_crosscheck()["all_ok"] is True
    else:
        assert data["all_ok"] is None


def test_quantum_benchmark_artifact_and_qiskit_bridge():
    path = ROOT / "results" / "quantum" / "quantum_benchmark.json"
    assert path.exists()
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["qiskit"]["available"] in (True, False)
    assert len(data["channels"]) >= 7
    assert all(row["cp"] and row["tp"] for row in data["channels"])
    assert data["five_qubit_code"]["code_dimension"] == 2
    assert data["thermal_model"]["steady_fidelity_to_gibbs"] > 0.999999
    assert data["non_markovianity"]["markovian_path"]["cp_divisible"] is True
    assert data["non_markovianity"]["nonmarkovian_path"]["cp_divisible"] is False
    assert len(data["five_qubit_logical"]) == 12
    payload = run_all()
    assert payload["qiskit"]["available"] == qiskit_status()["available"]
    if qiskit_status()["available"]:
        qc = bell_circuit().to_qiskit()
        assert qc.num_qubits == 2 and qc.count_ops().get("cx", 0) == 1
        roundtrip = QuantumCircuit.from_qiskit(qc)
        assert np.allclose(roundtrip.statevector(), bell_circuit().statevector(), atol=1e-10)

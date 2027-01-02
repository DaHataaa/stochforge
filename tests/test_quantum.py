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
    blp_trace_distance,
    bloch_vector,
    channel_from_choi,
    channel_table,
    cp_screen,
    dephasing_model,
    depolarizing_channel,
    density_from_bloch,
    fidelity,
    five_qubit_code_projector,
    five_qubit_code_summary,
    five_qubit_logical_pauli_benchmark,
    five_qubit_syndrome_circuit,
    five_qubit_syndrome_probabilities,
    ghz_circuit,
    gibbs_state,
    identity_channel,
    is_cp_divisible,
    kernel_diagnostic,
    liouvillian,
    lindblad_rhs,
    moment_matrix_from_kernel,
    negativity,
    partial_trace,
    pauli_channel,
    pauli_operator,
    phase_damping,
    phase_flip,
    purity,
    qiskit_status,
    quantum_relative_entropy,
    repetition_code_3_bitflip_benchmark,
    run_all,
    spectral_moment_matrix,
    thermal_model_benchmark,
    thermal_qubit_model,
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

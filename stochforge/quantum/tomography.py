"""WP4: CPTP projection, coherent information and finite-shot qubit tomography.

Choi convention in this package: ``J = sum_k |K_k>><<K_k|`` with column-stacking
vectorization ``vec(K) = K.reshape(-1, order="F")``.  In this convention the
completely-positive condition is ``J >= 0`` and the trace-preserving condition
is ``I`` for the marginal

    M_ij = sum_a J[a*d + i, a*d + j]     (``choi_tp_marginal``).

The Smolin-Gambetta-Smith alternating projection onto the PSD cone and the
affine TP subspace is used for CPTP projection.  All qubit process tomography
uses linear inversion in the Pauli basis followed by CPTP projection.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from .channels import (
    QuantumChannel,
    channel_from_choi,
    choi_from_kraus,
    identity_channel,
)
from .linalg import (
    I2,
    X,
    Y,
    Z,
    fidelity,
    matrix_to_vector,
    quantum_relative_entropy,
    trace_distance,
    von_neumann_entropy,
)

_PAULI = (I2, X, Y, Z)


def hermitian_part(matrix: np.ndarray) -> np.ndarray:
    matrix = np.asarray(matrix, dtype=complex)
    return 0.5 * (matrix + matrix.conj().T)


def choi_tp_marginal(choi: np.ndarray, dim: int) -> np.ndarray:
    """Return ``M_ij = sum_a J[i*d + a, j*d + a]`` (equals I for TP maps)."""
    choi = np.asarray(choi, dtype=complex)
    d = int(dim)
    out = np.zeros((d, d), dtype=complex)
    for i in range(d):
        for j in range(d):
            out[i, j] = sum(choi[i * d + a, j * d + a] for a in range(d))
    return out


def choi_unital_marginal(choi: np.ndarray, dim: int) -> np.ndarray:
    """Return ``N_ab = sum_i J[i*d + a, i*d + b]`` (equals I for unital maps)."""
    choi = np.asarray(choi, dtype=complex)
    d = int(dim)
    out = np.zeros((d, d), dtype=complex)
    for a in range(d):
        for b in range(d):
            out[a, b] = sum(choi[i * d + a, i * d + b] for i in range(d))
    return out


def choi_dimension(choi: np.ndarray) -> int:
    choi = np.asarray(choi, dtype=complex)
    if choi.ndim != 2 or choi.shape[0] != choi.shape[1]:
        raise ValueError("Choi matrix must be square")
    dim = int(round(np.sqrt(choi.shape[0])))
    if dim * dim != choi.shape[0]:
        raise ValueError("Choi matrix dimension must be a perfect square")
    return dim


def choi_diagnostics(choi: np.ndarray, dim: int | None = None, tol: float = 1e-9) -> dict[str, Any]:
    choi = np.asarray(choi, dtype=complex)
    d = choi_dimension(choi) if dim is None else int(dim)
    herm = hermitian_part(choi)
    vals = np.linalg.eigvalsh(herm)
    cp_error = float(max(0.0, -float(np.min(vals))))
    tp_error = float(np.linalg.norm(choi_tp_marginal(choi, d) - np.eye(d), "fro"))
    unital_error = float(np.linalg.norm(choi_unital_marginal(choi, d) - np.eye(d), "fro"))
    return {
        "dim": d,
        "cp": bool(cp_error <= tol),
        "tp": bool(tp_error <= tol),
        "unital": bool(unital_error <= tol),
        "min_eigenvalue": float(np.min(vals)),
        "cp_error": cp_error,
        "tp_error": tp_error,
        "unital_error": unital_error,
        "hermiticity_error": float(np.linalg.norm(choi - choi.conj().T, "fro")),
    }


def project_choi_to_cp(choi: np.ndarray, tol: float = 0.0) -> np.ndarray:
    """Project a Hermitian matrix onto the PSD cone by eigenvalue clipping."""
    herm = hermitian_part(choi)
    vals, vecs = np.linalg.eigh(herm)
    vals = np.maximum(vals, float(tol))
    return (vecs * vals) @ vecs.conj().T


def project_choi_to_cptp(
    choi: np.ndarray,
    dim: int | None = None,
    tol: float = 1e-12,
    max_iter: int = 2000,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Smolin-Gambetta-Smith alternating projection onto the CPTP set."""
    d = choi_dimension(choi) if dim is None else int(dim)
    original = hermitian_part(choi)
    j_mat = original.copy()
    ident = np.eye(d, dtype=complex)
    converged = False
    iterations = 0
    for iteration in range(1, int(max_iter) + 1):
        iterations = iteration
        j_mat = project_choi_to_cp(j_mat)
        tp_marginal = choi_tp_marginal(j_mat, d)
        tp_error = float(np.linalg.norm(tp_marginal - ident, "fro"))
        if tp_error <= tol:
            vals = np.linalg.eigvalsh(hermitian_part(j_mat))
            if float(max(0.0, -float(np.min(vals)))) <= tol * max(1.0, float(np.max(np.abs(vals)))):
                converged = True
                break
        correction = np.kron(tp_marginal - ident, ident / d)
        j_mat = hermitian_part(j_mat - correction)
    # Final PSD step keeps the result a legitimate Choi matrix; report the TP
    # residual after the final PSD projection.
    j_mat = project_choi_to_cp(j_mat)
    diag = choi_diagnostics(j_mat, d, tol=tol)
    info = {
        "iterations": iterations,
        "converged": bool(converged or (diag["cp"] and diag["tp"])),
        "raw_min_eigenvalue": float(np.min(np.linalg.eigvalsh(original))),
        "raw_tp_error": float(np.linalg.norm(choi_tp_marginal(original, d) - ident, "fro")),
        "projection_distance_frobenius": float(np.linalg.norm(j_mat - original, "fro")),
        "final_min_eigenvalue": diag["min_eigenvalue"],
        "final_tp_error": diag["tp_error"],
        "final_cp": diag["cp"],
        "final_tp": diag["tp"],
        "tol": float(tol),
    }
    return j_mat, info


def choi_process_fidelity(choi_a: np.ndarray, choi_b: np.ndarray, dim: int) -> float:
    """Uhlmann fidelity between normalized Choi states ``J_a/d`` and ``J_b/d``."""
    a = hermitian_part(choi_a) / float(dim)
    b = hermitian_part(choi_b) / float(dim)
    return float(fidelity(a, b))


def normalized_choi_trace_distance(choi_a: np.ndarray, choi_b: np.ndarray, dim: int) -> float:
    """Trace distance between normalized Choi states ``J/d``."""
    diff = hermitian_part(np.asarray(choi_a, dtype=complex) - np.asarray(choi_b, dtype=complex))
    vals = np.linalg.eigvalsh(diff)
    return float(0.5 * np.sum(np.abs(vals)) / float(dim))


def project_channel_to_cptp(
    channel: QuantumChannel,
    tol: float = 1e-12,
    max_iter: int = 2000,
) -> tuple[QuantumChannel, dict[str, Any]]:
    choi, info = project_choi_to_cptp(channel.choi(), channel.dim, tol=tol, max_iter=max_iter)
    return channel_from_choi(choi), info


def pauli_transfer_matrix_from_channel(channel: QuantumChannel) -> np.ndarray:
    """Pauli transfer matrix for a qubit channel (rows/cols I,X,Y,Z)."""
    if channel.dim != 2:
        raise ValueError("Pauli transfer matrix is implemented for qubits (dim=2)")
    out = np.zeros((4, 4), dtype=float)
    for i, pi in enumerate(_PAULI):
        for j, pj in enumerate(_PAULI):
            out[i, j] = float(np.real(0.5 * np.trace(pi @ channel.act(pj))))
    return out


def superoperator_from_pauli_transfer_matrix(transfer: np.ndarray) -> np.ndarray:
    """Compute the column-stacking superoperator of a qubit PTM."""
    transfer = np.asarray(transfer, dtype=float)
    if transfer.shape != (4, 4):
        raise ValueError("transfer matrix must have shape (4, 4)")
    basis_mats = [I2, X, Y, Z]
    superop = np.zeros((4, 4), dtype=complex)
    for a in range(2):
        for b in range(2):
            e_ab = np.zeros((2, 2), dtype=complex)
            e_ab[a, b] = 1.0
            out = np.zeros((2, 2), dtype=complex)
            for j, pj in enumerate(basis_mats):
                coeff = np.trace(pj @ e_ab)
                for k, pk in enumerate(basis_mats):
                    out += 0.5 * coeff * transfer[k, j] * pk
            superop[:, b * 2 + a] = matrix_to_vector(out)
    return superop


def choi_from_pauli_transfer_matrix(transfer: np.ndarray) -> np.ndarray:
    """Linear-inversion Choi matrix; may be non-CP for noisy PTM data."""
    from .channels import choi_from_superoperator

    return choi_from_superoperator(superoperator_from_pauli_transfer_matrix(transfer), 2)


def channel_from_pauli_transfer_matrix(transfer: np.ndarray) -> QuantumChannel:
    """Build a qubit channel from its Pauli transfer matrix by exact inversion."""
    from .channels import channel_from_superoperator

    return channel_from_superoperator(superoperator_from_pauli_transfer_matrix(transfer), 2)


def orthonormal_hermitian_basis(dim: int) -> list[np.ndarray]:
    """Orthonormal Hermitian basis ``Tr(B_a B_b) = delta_ab`` of size d^2.

    For ``d=2`` this is ``{I, X, Y, Z} / sqrt(2)``; for higher dimensions it is
    the generalized Gell-Mann construction (normalized symmetric, antisymmetric
    and diagonal generators plus ``I/sqrt(d)``).
    """
    d = int(dim)
    if d < 2:
        raise ValueError("dim must be at least 2")
    basis: list[np.ndarray] = [np.eye(d, dtype=complex) / np.sqrt(d)]
    for j in range(d):
        for k in range(j + 1, d):
            e_jk = np.zeros((d, d), dtype=complex)
            e_jk[j, k] = 1.0
            e_kj = e_jk.conj().T
            basis.append((e_jk + e_kj) / np.sqrt(2.0))
            basis.append((-1.0j * (e_jk - e_kj)) / np.sqrt(2.0))
    for ell in range(1, d):
        diagonal = np.zeros((d, d), dtype=complex)
        for j in range(ell):
            diagonal[j, j] = 1.0
        diagonal[ell, ell] = -float(ell)
        basis.append(diagonal / np.sqrt(float(ell * (ell + 1))))
    return basis


def tomography_probe_states(dim: int) -> list[tuple[str, np.ndarray]]:
    """Return ``d^2`` pure probe states spanning Hermitian operators."""
    d = int(dim)
    if d < 2:
        raise ValueError("dim must be at least 2")
    states: list[tuple[str, np.ndarray]] = []
    for k in range(d):
        ket = np.zeros(d, dtype=complex)
        ket[k] = 1.0
        states.append((f"e{k}", np.outer(ket, ket.conj())))
    for j in range(d):
        for k in range(j + 1, d):
            for name, phase in (("+", 1.0), ("+i", 1.0j)):
                ket = np.zeros(d, dtype=complex)
                ket[j] = 1.0 / np.sqrt(2.0)
                ket[k] = phase / np.sqrt(2.0)
                states.append((f"{name}_{j}_{k}", np.outer(ket, ket.conj())))
    return states


def _sample_hermitian_expectation(
    rho: np.ndarray,
    observable: np.ndarray,
    shots: int,
    rng: np.random.Generator,
) -> float:
    rho = hermitian_part(rho)
    observable = hermitian_part(observable)
    vals, vecs = np.linalg.eigh(observable)
    probabilities = np.real(np.diag(vecs.conj().T @ rho @ vecs))
    probabilities = np.maximum(probabilities, 0.0)
    total = float(np.sum(probabilities))
    if total <= 0:
        return 0.0
    probabilities = probabilities / total
    counts = rng.multinomial(int(shots), probabilities)
    return float(np.sum(counts * vals) / float(shots))


def estimate_ptm_linear_inversion_general(
    channel: QuantumChannel,
    shots: int | None,
    rng: np.random.Generator,
) -> dict[str, Any]:
    """General-dimension process tomography by linear inversion in a Hermitian basis.

    If ``shots`` is ``None`` exact expectation values are used (noiseless
    consistency check); otherwise each output-state basis expectation is
    estimated from ``shots`` projective samples.
    """
    d = channel.dim
    basis = orthonormal_hermitian_basis(d)
    inputs = tomography_probe_states(d)
    n_basis = len(basis)
    if len(inputs) != n_basis:
        raise RuntimeError("probe states must span the Hermitian operator space")
    rmat = np.zeros((n_basis, n_basis), dtype=float)
    smat = np.zeros((n_basis, n_basis), dtype=float)
    for col, (_, rho_in) in enumerate(inputs):
        out = channel.act(rho_in)
        for row, operator in enumerate(basis):
            rmat[row, col] = float(np.real(np.trace(operator @ rho_in)))
            if row == 0:
                smat[row, col] = float(np.real(np.trace(operator @ out)))
            elif shots is None:
                smat[row, col] = float(np.real(np.trace(operator @ out)))
            else:
                smat[row, col] = _sample_hermitian_expectation(out, operator, int(shots), rng)
    transfer = smat @ np.linalg.inv(rmat)
    # Build the raw superoperator from E(B_j) = sum_k T_{k j} B_k.
    superop = np.zeros((d * d, d * d), dtype=complex)
    for a in range(d):
        for b in range(d):
            e_ab = np.zeros((d, d), dtype=complex)
            e_ab[a, b] = 1.0
            coeffs = [np.trace(operator @ e_ab) for operator in basis]
            out = np.zeros((d, d), dtype=complex)
            for j in range(n_basis):
                if abs(coeffs[j]) <= 1e-15:
                    continue
                for k in range(n_basis):
                    out += coeffs[j] * transfer[k, j] * basis[k]
            superop[:, b * d + a] = matrix_to_vector(out)
    from .channels import choi_from_superoperator

    choi_raw = choi_from_superoperator(superop, d)
    return {"transfer": transfer, "choi_raw": choi_raw, "dim": d, "basis": basis, "inputs": inputs}


def process_tomography(
    channel: QuantumChannel,
    shots: int | None,
    rng: np.random.Generator,
    project: bool = True,
    tol: float = 1e-10,
) -> dict[str, Any]:
    """Finite-shot process tomography for a channel of arbitrary dimension."""
    estimate = estimate_ptm_linear_inversion_general(channel, shots, rng)
    d = int(estimate["dim"])
    transfer = estimate["transfer"]
    choi_raw = estimate["choi_raw"]
    raw_diag = choi_diagnostics(choi_raw, d, tol=1e-9)
    if project:
        choi_proj, proj_info = project_choi_to_cptp(choi_raw, d, tol=tol)
        proj_channel = channel_from_choi(choi_proj)
    else:
        choi_proj = choi_raw
        proj_info = {"converged": False, "iterations": 0}
        proj_channel = channel_from_choi(choi_proj)
    reference_choi = channel.choi()
    return {
        "dim": d,
        "transfer_estimate": transfer,
        "choi_raw": choi_raw,
        "raw_diagnostics": raw_diag,
        "projection_info": proj_info,
        "choi_projected": choi_proj,
        "projected_channel": proj_channel,
        "projected_cptp_diagnostics": choi_diagnostics(choi_proj, d, tol=1e-8),
        "process_fidelity": choi_process_fidelity(choi_proj, reference_choi, d),
        "choi_trace_distance": normalized_choi_trace_distance(choi_proj, reference_choi, d),
        "raw_choi_trace_real": float(np.real(np.trace(choi_raw))),
    }


def tomography_input_states() -> list[tuple[str, np.ndarray]]:
    """Four linearly independent qubit input states spanning Hermitian operators."""
    ket0 = np.array([1.0, 0.0], dtype=complex)
    ket1 = np.array([0.0, 1.0], dtype=complex)
    ketp = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2.0)
    keti = np.array([1.0, 1.0j], dtype=complex) / np.sqrt(2.0)
    out = []
    for name, ket in (("0", ket0), ("1", ket1), ("+", ketp), ("+i", keti)):
        out.append((name, np.outer(ket, ket.conj())))
    return out


def _sample_pauli_expectation(rho: np.ndarray, pauli: np.ndarray, shots: int, rng: np.random.Generator) -> float:
    rho = 0.5 * (rho + rho.conj().T)
    expectation = float(np.real(np.trace(rho @ pauli)))
    expectation = float(np.clip(expectation, -1.0, 1.0))
    p_plus = 0.5 * (1.0 + expectation)
    n_plus = int(rng.binomial(int(shots), p_plus))
    return (2.0 * n_plus / float(shots)) - 1.0


def _density_from_bloch_estimates(x: float, y: float, z: float) -> np.ndarray:
    return 0.5 * (I2 + x * X + y * Y + z * Z)


def estimate_ptm_linear_inversion(
    channel: QuantumChannel,
    shots: int,
    rng: np.random.Generator,
) -> dict[str, Any]:
    """Finite-shot qubit process tomography via linear inversion in Pauli basis."""
    if channel.dim != 2:
        raise ValueError("this tomography routine is implemented for qubits (dim=2)")
    if shots <= 0:
        raise ValueError("shots must be positive")
    inputs = tomography_input_states()
    # R_{j,i} = Tr(rho_i P_j), S_{k,i} = estimated Tr(output_i P_k)
    rmat = np.zeros((4, 4), dtype=float)
    smat = np.zeros((4, 4), dtype=float)
    for col, (_, rho_in) in enumerate(inputs):
        out = channel.act(rho_in)
        for row, p in enumerate(_PAULI):
            rmat[row, col] = float(np.real(np.trace(rho_in @ p)))
            if row > 0:
                smat[row, col] = _sample_pauli_expectation(out, p, shots, rng)
            else:
                smat[row, col] = 1.0
    transfer = smat @ np.linalg.inv(rmat)
    choi_raw = choi_from_pauli_transfer_matrix(transfer)
    return {"transfer": transfer, "choi_raw": choi_raw}


def qubit_process_tomography(
    channel: QuantumChannel,
    shots: int,
    rng: np.random.Generator,
    project: bool = True,
    tol: float = 1e-10,
) -> dict[str, Any]:
    """Finite-shot qubit process tomography with optional CPTP projection."""
    estimate = estimate_ptm_linear_inversion(channel, shots, rng)
    transfer = estimate["transfer"]
    choi_raw = estimate["choi_raw"]
    raw_diag = choi_diagnostics(choi_raw, 2, tol=1e-9)
    if project:
        choi_proj, proj_info = project_choi_to_cptp(choi_raw, 2, tol=tol)
        proj_channel = channel_from_choi(choi_proj)
    else:
        choi_proj = choi_raw
        proj_info = {"converged": False, "iterations": 0}
        proj_channel = channel_from_choi(choi_proj)
    reference_choi = channel.choi()
    return {
        "transfer_estimate": transfer,
        "choi_raw": choi_raw,
        "raw_diagnostics": raw_diag,
        "projection_info": proj_info,
        "choi_projected": choi_proj,
        "projected_channel": proj_channel,
        "projected_cptp_diagnostics": choi_diagnostics(choi_proj, 2, tol=1e-8),
        "process_fidelity": choi_process_fidelity(choi_proj, reference_choi, 2),
        "choi_trace_distance": normalized_choi_trace_distance(choi_proj, reference_choi, 2),
        "raw_choi_trace_real": float(np.real(np.trace(choi_raw))),
        "raw_linear_overlap": float(np.real(np.trace(hermitian_part(choi_raw) @ reference_choi)) / 4.0),
        "projected_entanglement_fidelity_identity": float(proj_channel.entanglement_fidelity()),
    }


def coherent_information(channel: QuantumChannel, rho: np.ndarray) -> float:
    """Coherent information ``S(E(rho)) - S((I x E)(|psi><psi|))`` in bits.

    ``|psi>`` is a purification of ``rho`` on a reference system of the same
    dimension.  The entropies use ``von_neumann_entropy`` (base 2 by default in
    ``linalg``), matching the convention of the rest of the toolkit.
    """
    rho = np.asarray(rho, dtype=complex)
    d = channel.dim
    if rho.shape != (d, d):
        raise ValueError("rho shape does not match channel dimension")
    rho = hermitian_part(rho)
    vals, vecs = np.linalg.eigh(rho)
    vals = np.maximum(vals, 0.0)
    vals = vals / np.sum(vals) if np.sum(vals) > 0 else vals
    # Purification sum_i sqrt(p_i) |v_i>_R |v_i>_S; vec ordering R x S.
    psi = np.zeros(d * d, dtype=complex)
    for i in range(d):
        v = vecs[:, i]
        psi += np.sqrt(vals[i]) * np.kron(v, v)
    rho_rs = np.outer(psi, psi.conj())
    # Apply channel to the second (S) subsystem only.
    dim = d * d
    out_rs = np.zeros((dim, dim), dtype=complex)
    for k in channel.kraus_ops:
        ik = np.kron(np.eye(d, dtype=complex), k)
        out_rs += ik @ rho_rs @ ik.conj().T
    s_order = channel.act(rho)
    return float(von_neumann_entropy(s_order) - von_neumann_entropy(out_rs))


def coherent_information_profile(channel: QuantumChannel) -> dict[str, float]:
    """Coherent information on representative qubit inputs (mixed and pure)."""
    if channel.dim != 2:
        raise ValueError("profile is implemented for qubit channels")
    states = {"I/2": np.eye(2, dtype=complex) / 2.0}
    for name, axis in (("X", X), ("Y", Y), ("Z", Z)):
        for sign in (1.0, -1.0):
            states[f"{name}{'+' if sign > 0 else '-'}"] = 0.5 * (
                np.eye(2, dtype=complex) + sign * axis
            )
    return {name: coherent_information(channel, rho) for name, rho in states.items()}

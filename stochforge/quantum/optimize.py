"""WP1: derivative-free optimization search for a negative projected-kernel witness.

Structured 3-level family: Hermitian Hamiltonian expanded in the 8 Gell-Mann
matrices, three Kossakowski-mixed lowering jumps built from a lower-triangular
Gram factor, and two orthogonal rank-1 ports drawn from a random unitary per
restart.  ``scipy.optimize.differential_evolution`` minimizes the minimum
copositive witness value plus a strong penalty for violating the
doubly-nonnegative (PSD + entrywise nonnegative) moment-matrix conditions.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
from scipy.optimize import differential_evolution

from .linalg import matrix_to_vector, random_unitary, vector_to_matrix
from .lindblad import LindbladModel
from .process import (
    _random_basis_projectors,
    _random_model,
    scan_witnesses,
    witness_bank,
    witness_tensor,
)

_I = np.eye(3, dtype=complex)
_GELL_MANN = [
    np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
    np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
    np.diag([1.0, -1.0, 0.0]).astype(complex),
    np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
    np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
    np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
    np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
    np.diag([1.0, 1.0, -2.0]).astype(complex) / np.sqrt(3.0),
]
_LOWERING = []
for _i, _j in ((0, 1), (1, 2), (0, 2)):
    _op = np.zeros((3, 3), dtype=complex)
    _op[_i, _j] = 1.0
    _LOWERING.append(_op)


def _build_model(theta: Sequence[float]) -> LindbladModel:
    theta = np.asarray(theta, dtype=float)
    hamiltonian = sum(theta[k] * _GELL_MANN[k] for k in range(8)) * 0.5
    gram = np.zeros((3, 3), dtype=float)
    index = 8
    for i in range(3):
        for j in range(i + 1):
            gram[i, j] = theta[index]
            index += 1
    jumps: list[np.ndarray] = []
    for col in range(3):
        op = sum(gram[row, col] * _LOWERING[row] for row in range(3))
        jumps.append(op)
    return LindbladModel(hamiltonian, jumps, [1.0, 1.0, 1.0])


def _moment_matrix_from_model(
    model: LindbladModel,
    ports: Sequence[np.ndarray],
    times: Sequence[float],
) -> np.ndarray:
    liouvillian = model.liouvillian()
    vals, vecs = np.linalg.eig(liouvillian)
    vinv = np.linalg.inv(vecs)
    vectors = [matrix_to_vector(rho) for rho in ports]
    unique_times = sorted({round(float(t), 12) for t in [0.0] + [float(t) for t in times] + [
        float(ti) + float(tj) for ti in times for tj in times
    ]})
    blocks: dict[float, np.ndarray] = {}
    for t in unique_times:
        factors = np.exp(vals * t)
        evolved = [vector_to_matrix(vecs @ (factors * (vinv @ v)), 3) for v in vectors]
        h = np.array(
            [[float(np.real(np.trace(ports[b] @ evolved[a]))) for b in range(2)] for a in range(2)]
        )
        h = np.maximum(h, 0.0)
        m = np.zeros((2, 2), dtype=float)
        m[0, 0] = max(float(h[0, 0]), 0.0)
        m[1, 1] = max(float(h[1, 1]), 0.0)
        off = np.sqrt(max(float(h[0, 1] * h[1, 0]), 0.0))
        m[0, 1] = m[1, 0] = off
        blocks[t] = m
    n = len(times)
    out = np.zeros((2 * n, 2 * n), dtype=float)
    for i, ti in enumerate(times):
        for j, tj in enumerate(times):
            key = round(float(ti) + float(tj), 12)
            out[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = blocks[key]
    return out


def optimize_h1a_witness(
    n_restarts: int = 8,
    maxiter: int = 40,
    popsize: int = 8,
    seed: int = 2027,
    times: Sequence[float] = (0.5, 1.5, 2.5, 3.5),
    n_witnesses: int = 80,
    penalty: float = 200.0,
) -> dict[str, Any]:
    """Run multi-restart differential evolution and return the best candidates."""
    rng = np.random.default_rng(seed)
    witnesses = witness_bank(8, n_random=n_witnesses, seed=seed + 3)
    times = tuple(float(t) for t in times)
    bounds = [(-2.5, 2.5)] * 8 + [(-2.0, 2.0)] * 6
    restarts: list[dict[str, Any]] = []
    best_feasible: dict[str, Any] | None = None
    best_overall: dict[str, Any] | None = None

    for restart in range(int(n_restarts)):
        unitary = random_unitary(3, rng)
        ports = [np.outer(unitary[:, 0], unitary[:, 0].conj()), np.outer(unitary[:, 1], unitary[:, 1].conj())]

        def objective(theta: np.ndarray) -> float:
            try:
                model = _build_model(theta)
                matrix = _moment_matrix_from_model(model, ports, times)
            except Exception:
                return 1e3
            eigmin = float(np.linalg.eigvalsh(0.5 * (matrix + matrix.T))[0])
            mine = float(np.min(matrix))
            violation = max(0.0, -eigmin) + max(0.0, -mine)
            value, _ = scan_witnesses(matrix, witnesses)
            return float(value + penalty * violation)

        result = differential_evolution(
            objective,
            bounds,
            seed=int(rng.integers(0, 2**31 - 1)),
            maxiter=int(maxiter),
            popsize=int(popsize),
            tol=1e-6,
            polish=False,
            workers=1,
            updating="immediate",
        )
        model = _build_model(result.x)
        matrix = _moment_matrix_from_model(model, ports, times)
        eigmin = float(np.linalg.eigvalsh(0.5 * (matrix + matrix.T))[0])
        mine = float(np.min(matrix))
        value, witness_name = scan_witnesses(matrix, witnesses)
        feasible = bool(eigmin >= -1e-8 and mine >= -1e-8)
        record = {
            "restart": restart,
            "objective": float(result.fun),
            "nfev": int(result.nfev),
            "witness_value": float(value),
            "witness_name": witness_name,
            "min_eigenvalue": eigmin,
            "min_entry": mine,
            "feasible_dn": feasible,
            "theta": [float(x) for x in result.x],
        }
        restarts.append(record)
        if feasible and (best_feasible is None or value < best_feasible["witness_value"]):
            best_feasible = record
        if best_overall is None or value < best_overall["witness_value"]:
            best_overall = record
        print(
            "restart",
            restart,
            "obj",
            round(float(result.fun), 6),
            "wit",
            round(value, 6),
            witness_name,
            "feasible",
            feasible,
            "eigmin",
            round(eigmin, 6),
            flush=True,
        )

    found = bool(best_feasible is not None and best_feasible["witness_value"] < -1e-8)
    return {
        "description": (
            "WP1 derivative-free optimization over a structured 3-level Lindblad "
            "family (8 Gell-Mann Hamiltonian parameters + 6 Kossakowski Gram "
            "parameters, random orthogonal rank-1 ports per restart)"
        ),
        "n_restarts": int(n_restarts),
        "maxiter": int(maxiter),
        "popsize": int(popsize),
        "seed": int(seed),
        "times": list(times),
        "n_witnesses": len(witnesses),
        "penalty": float(penalty),
        "restarts": restarts,
        "best_feasible": best_feasible,
        "best_overall": best_overall,
        "found_negative_feasible_witness": found,
    }


_PAULI_2 = (
    np.eye(2, dtype=complex),
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.diag([1.0, -1.0]).astype(complex),
)


def pilot_dim2_trial_parameters(seed: int = 2027, trial_index: int = 777) -> np.ndarray:
    """Recover the 13-parameter dim-2 trial that gave the pilot best kernel."""
    rng = np.random.default_rng(seed)
    times_dims = (2, 3, 4)
    model = None
    states = None
    for _ in range(int(trial_index) + 1):
        dim = int(rng.choice(list(times_dims)))
        model = _random_model(rng, dim)
        states, _ = _random_basis_projectors(rng, dim)
    if model is None or states is None or model.dim != 2:
        raise RuntimeError("pilot trial is not a two-level model")
    h0 = model.hamiltonian
    a0 = np.sqrt(model.rates[0]) * model.jump_ops[0]
    p0 = states[0]
    i2, x, y, z = _PAULI_2
    hx = float(np.real(np.trace(h0 @ x)) / 2.0)
    hy = float(np.real(np.trace(h0 @ y)) / 2.0)
    hz = float(np.real(np.trace(h0 @ z)) / 2.0)
    a_vec = [
        a0[0, 0].real, a0[0, 0].imag, a0[0, 1].real, a0[0, 1].imag,
        a0[1, 0].real, a0[1, 0].imag, a0[1, 1].real, a0[1, 1].imag,
    ]
    bx = float(np.real(np.trace(p0 @ x)))
    by = float(np.real(np.trace(p0 @ y)))
    bz = float(np.real(np.trace(p0 @ z)))
    theta = float(np.arccos(np.clip(bz, -1.0, 1.0)))
    phi = float(np.arctan2(by, bx))
    return np.array([hx, hy, hz, *a_vec, theta, phi], dtype=float)


def _dim2_kernel_and_screen(
    params: np.ndarray,
    times: Sequence[float],
    sums: Sequence[float],
    index_matrix: np.ndarray,
) -> np.ndarray:
    i2, x, y, z = _PAULI_2
    hamiltonian = params[0] * x + params[1] * y + params[2] * z
    jump = np.array(
        [
            [params[3] + 1j * params[4], params[5] + 1j * params[6]],
            [params[7] + 1j * params[8], params[9] + 1j * params[10]],
        ],
        dtype=complex,
    )
    theta = float(params[11])
    phi = float(params[12])
    projector = 0.5 * (
        i2
        + np.sin(theta) * np.cos(phi) * x
        + np.sin(theta) * np.sin(phi) * y
        + np.cos(theta) * z
    )
    complement = i2 - projector
    liouvillian = LindbladModel(hamiltonian, [jump], [1.0]).liouvillian()
    vals, vecs = np.linalg.eig(liouvillian)
    vinv = np.linalg.inv(vecs)

    def propagate(rho: np.ndarray, t: float) -> np.ndarray:
        vec = vecs @ (np.exp(vals * t) * (vinv @ matrix_to_vector(rho)))
        return vector_to_matrix(vec, 2)

    blocks = []
    for t in sums:
        evolved = [propagate(projector, t), propagate(complement, t)]
        h = np.empty((2, 2), dtype=float)
        for a in range(2):
            h[a, 0] = float(np.real(np.trace(projector @ evolved[a])))
            h[a, 1] = float(np.real(np.trace(complement @ evolved[a])))
        h = np.maximum(h, 0.0)
        m = np.empty((2, 2), dtype=float)
        m[0, 0] = h[0, 0]
        m[1, 1] = h[1, 1]
        m[0, 1] = m[1, 0] = np.sqrt(max(float(h[0, 1] * h[1, 0]), 0.0))
        blocks.append(m)
    n = len(times)
    out = np.zeros((2 * n, 2 * n), dtype=float)
    for i in range(n):
        for j in range(n):
            out[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = blocks[int(index_matrix[i, j])]
    return out


def optimize_h1a_dim2(
    n_restarts: int = 6,
    maxiter: int = 45,
    popsize: int = 10,
    seed: int = 2027,
    times: Sequence[float] = (0.5, 1.5, 2.5, 3.5),
    n_witnesses: int = 120,
    penalty: float = 500.0,
    local_radius: float = 1.0,
) -> dict[str, Any]:
    """Refine the pilot dim-2 best kernel with DE around the trial-777 point."""
    rng = np.random.default_rng(seed)
    witnesses = witness_bank(8, n_random=n_witnesses, seed=seed + 1)
    w_tensor = witness_tensor(witnesses)
    times = tuple(float(t) for t in times)
    sums = sorted({0.0} | {round(float(ti) + float(tj), 12) for ti in times for tj in times})
    index_matrix = np.zeros((len(times), len(times)), dtype=int)
    for i in range(len(times)):
        for j in range(len(times)):
            index_matrix[i, j] = sums.index(round(float(times[i]) + float(times[j]), 12))
    base = pilot_dim2_trial_parameters(seed=seed, trial_index=777)

    def evaluate(params: np.ndarray) -> tuple[float, np.ndarray]:
        matrix = _dim2_kernel_and_screen(params, times, sums, index_matrix)
        eig_min = float(np.linalg.eigvalsh(0.5 * (matrix + matrix.T))[0])
        mine = float(np.min(matrix))
        violation = max(0.0, -eig_min) + max(0.0, -mine)
        values = np.einsum("wij,ij->w", w_tensor, matrix) / max(float(np.trace(matrix)), 1e-12)
        return float(np.min(values) + penalty * violation), matrix

    def objective(params: np.ndarray) -> float:
        try:
            return evaluate(params)[0]
        except Exception:
            return 1e3

    bounds = [(float(base[i] - local_radius), float(base[i] + local_radius)) for i in range(13)]
    restarts: list[dict[str, Any]] = []
    best_feasible: dict[str, Any] | None = None
    best_overall: dict[str, Any] | None = None
    # Restart 0 is the unoptimized pilot base point.
    candidate_params = [base]
    for restart in range(int(n_restarts)):
        result = differential_evolution(
            objective,
            bounds,
            seed=int(rng.integers(0, 2**31 - 1)),
            maxiter=int(maxiter),
            popsize=int(popsize),
            tol=1e-8,
            polish=False,
            workers=1,
            updating="immediate",
        )
        candidate_params.append(np.asarray(result.x, dtype=float))
    for restart, params in enumerate(candidate_params):
        matrix = _dim2_kernel_and_screen(params, times, sums, index_matrix)
        eig_min = float(np.linalg.eigvalsh(0.5 * (matrix + matrix.T))[0])
        mine = float(np.min(matrix))
        value, witness_name = scan_witnesses(matrix, witnesses)
        feasible = bool(eig_min >= -1e-8 and mine >= -1e-8)
        record = {
            "restart": restart,
            "witness_value": float(value),
            "witness_name": witness_name,
            "min_eigenvalue": eig_min,
            "min_entry": mine,
            "feasible_dn": feasible,
            "params": [float(x) for x in params],
        }
        restarts.append(record)
        if feasible and (best_feasible is None or value < best_feasible["witness_value"]):
            best_feasible = record
        if best_overall is None or value < best_overall["witness_value"]:
            best_overall = record
    found = bool(best_feasible is not None and best_feasible["witness_value"] < -1e-8)
    return {
        "description": (
            "WP1 differential-evolution refinement of the pilot dim-2 trial 777 "
            "kernel (3 Hamiltonian + 8 jump + 2 port parameters) with DN penalty"
        ),
        "n_restarts": int(n_restarts),
        "maxiter": int(maxiter),
        "popsize": int(popsize),
        "seed": int(seed),
        "times": list(times),
        "n_witnesses": len(witnesses),
        "penalty": float(penalty),
        "local_radius": float(local_radius),
        "base_witness_value": restarts[0]["witness_value"],
        "base_witness_name": restarts[0]["witness_name"],
        "restarts": restarts,
        "best_feasible": best_feasible,
        "best_overall": best_overall,
        "found_negative_feasible_witness": found,
    }

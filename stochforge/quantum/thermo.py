"""Quantum thermodynamic diagnostics for Lindblad semigroups.

The module provides exact finite-time relative-entropy budgets between the
full quantum state and its energy-basis (or arbitrary-basis) pinching, the
resulting observed/hidden split and visibility, plus population and GNS
detailed-balance diagnostics.  All relative entropies and rates in this module
are in natural units (nats).

Definitions
-----------
For a Lindblad semigroup ``rho_t = exp(t L)(rho_0)`` with stationary state
``sigma`` and a CPTP pinching ``P`` in an orthonormal basis:

* total relative entropy: ``D(rho_t || sigma)``;
* observed relative entropy: ``D(P rho_t || P sigma)``;
* coherence residual: ``C(t) = D(rho_t || sigma) - D(P rho_t || P sigma)``;
* finite-time budgets from ``0`` to ``T``: the decrease of the corresponding
  relative entropies.

If ``sigma`` is diagonal in the pinching basis and ``P`` commutes with the
semigroup, then ``C(t) = D(rho_t || P rho_t)`` is the relative entropy of
coherence and the residual budget equals ``C(0) - C(T) >= 0`` by monotonicity
of the relative entropy of coherence under incoherent CPTP maps.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from .linalg import dagger, quantum_relative_entropy
from .lindblad import LindbladModel


def energy_basis(hamiltonian: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(energies, eigenvectors)`` with eigenvectors as columns."""
    h = 0.5 * (np.asarray(hamiltonian, dtype=complex) + np.asarray(hamiltonian, dtype=complex).conj().T)
    vals, vecs = np.linalg.eigh(h)
    order = np.argsort(vals)
    return vals[order], vecs[:, order]


def relative_entropy_nats(rho: np.ndarray, sigma: np.ndarray) -> float:
    return float(quantum_relative_entropy(rho, sigma, base=np.e))


def classical_relative_entropy(p: Sequence[float], q: Sequence[float], tol: float = 1e-15) -> float:
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    mask = p > tol
    if np.any(q[mask] <= tol):
        return float("inf")
    return float(np.sum(p[mask] * np.log(p[mask] / q[mask])))


def pinch_operator(rho: np.ndarray, basis: np.ndarray | None = None) -> np.ndarray:
    """Pinch ``rho`` to the diagonal in the basis given by columns of ``basis``."""
    rho = np.asarray(rho, dtype=complex)
    if basis is None:
        return np.diag(np.diag(rho)).astype(complex)
    basis = np.asarray(basis, dtype=complex)
    if basis.shape != rho.shape:
        raise ValueError("basis must have the same shape as rho")
    diag = np.diag(basis.conj().T @ rho @ basis)
    return basis @ np.diag(diag) @ basis.conj().T


def basis_diagonal(rho: np.ndarray, basis: np.ndarray | None = None) -> np.ndarray:
    rho = np.asarray(rho, dtype=complex)
    if basis is None:
        return np.real(np.diag(rho)).astype(float)
    basis = np.asarray(basis, dtype=complex)
    return np.real(np.diag(basis.conj().T @ rho @ basis)).astype(float)


def relative_entropy_of_coherence(rho: np.ndarray, basis: np.ndarray | None = None) -> float:
    """Relative entropy of coherence ``D(rho || P rho)`` in nats."""
    rho = np.asarray(rho, dtype=complex)
    pinched = pinch_operator(rho, basis)
    return relative_entropy_nats(rho, pinched)


def heisenberg_rhs(model: LindbladModel, operator: np.ndarray) -> np.ndarray:
    """Heisenberg-picture adjoint ``L^*(X)``: ``Tr(X L(rho)) = Tr(L^*(X) rho)``."""
    x = np.asarray(operator, dtype=complex)
    h = model.hamiltonian / model.hbar
    out = 1.0j * (h @ x - x @ h)
    for rate, op in zip(model.rates, model.jump_ops):
        op_dag = dagger(op)
        op_dag_op = op_dag @ op
        out = out + float(rate) * (
            op_dag @ x @ op - 0.5 * (op_dag_op @ x + x @ op_dag_op)
        )
    return out


def _matrix_units(dim: int) -> list[np.ndarray]:
    units: list[np.ndarray] = []
    for i in range(dim):
        for j in range(dim):
            e = np.zeros((dim, dim), dtype=complex)
            e[i, j] = 1.0
            units.append(e)
    return units


def pinching_commutator(model: LindbladModel, basis: np.ndarray | None = None, tol: float = 1e-9) -> dict[str, Any]:
    """Check whether the pinching commutes with the Lindblad generator.

    The check is exact on the operator basis of matrix units: it evaluates
    ``P L (E_ij) - L P (E_ij)`` for every matrix unit.
    """
    if basis is None:
        _, basis = energy_basis(model.hamiltonian)
    dim = model.dim
    worst = 0.0
    for unit in _matrix_units(dim):
        left = pinch_operator(model.rhs(unit), basis)
        right = model.rhs(pinch_operator(unit, basis))
        worst = max(worst, float(np.linalg.norm(left - right, "fro")))
    return {"max_commutator_frobenius": worst, "commutes": bool(worst <= tol), "tol": float(tol)}


def stationary_in_basis(model: LindbladModel, basis: np.ndarray | None = None, tol: float = 1e-9) -> dict[str, Any]:
    sigma = model.steady_state()
    if basis is None:
        _, basis = energy_basis(model.hamiltonian)
    off = sigma - pinch_operator(sigma, basis)
    norm = float(np.linalg.norm(off, "fro"))
    return {"stationary_offdiagonal_frobenius": norm, "is_diagonal_in_basis": bool(norm <= tol), "tol": float(tol)}


def observed_entropy_budget(
    model: LindbladModel,
    rho0: np.ndarray,
    times: Sequence[float],
    basis: np.ndarray | None = None,
    steady_state: np.ndarray | None = None,
    tol: float = 1e-9,
) -> dict[str, Any]:
    """Finite-time total/observed/coherence entropy budgets for a trajectory."""
    if basis is None:
        _, basis = energy_basis(model.hamiltonian)
    sigma = model.steady_state() if steady_state is None else np.asarray(steady_state, dtype=complex)
    times = [float(t) for t in times]
    if not times:
        raise ValueError("times must be nonempty")
    p_sigma = basis_diagonal(sigma, basis)
    if np.any(p_sigma <= 1e-15):
        raise ValueError("stationary state must have positive diagonal in the pinching basis")
    records: list[dict[str, Any]] = []
    for t in times:
        rho = model.propagate(rho0, t)
        p = basis_diagonal(rho, basis)
        total = relative_entropy_nats(rho, sigma)
        observed = classical_relative_entropy(p, p_sigma)
        coherence = total - observed
        rhs = model.rhs(rho)
        dp = basis_diagonal(rhs, basis)
        mask = p > 1e-15
        observed_rate = float(-np.sum(dp[mask] * np.log(p[mask] / p_sigma[mask])))
        total_rate = float(model.spohn_entropy_production(rho, sigma))
        records.append({
            "time": t,
            "total_relative_entropy": total,
            "observed_relative_entropy": observed,
            "coherence_residual": coherence,
            "total_entropy_production_rate": total_rate,
            "observed_population_rate": observed_rate,
            "rate_difference": total_rate - observed_rate,
        })
    first = records[0]
    for row in records:
        row["total_budget"] = first["total_relative_entropy"] - row["total_relative_entropy"]
        row["observed_budget"] = first["observed_relative_entropy"] - row["observed_relative_entropy"]
        row["residual_budget"] = row["total_budget"] - row["observed_budget"]
        row["coherence_budget_check"] = first["coherence_residual"] - row["coherence_residual"]
        row["visibility"] = (
            row["observed_budget"] / row["total_budget"]
            if row["total_budget"] > tol
            else 0.0
        )
    residual_budgets = [row["residual_budget"] for row in records[1:]]
    visibilities = [row["visibility"] for row in records[1:] if row["total_budget"] > tol]
    commutation = pinching_commutator(model, basis)
    stationary = stationary_in_basis(model, basis)
    return {
        "times": times,
        "basis_is_energy_eigenbasis": bool(
            np.allclose(basis.conj().T @ model.hamiltonian @ basis, np.diag(energy_basis(model.hamiltonian)[0]), atol=1e-8)
        ),
        "records": records,
        "residual_budgets_nonnegative": bool(all(v >= -tol for v in residual_budgets)),
        "visibility_in_unit_interval": bool(all(-tol <= v <= 1.0 + tol for v in visibilities)),
        "pinching_commutes_with_generator": commutation["commutes"],
        "stationary_diagonal": stationary["is_diagonal_in_basis"],
        "pinching_commutation": commutation,
        "stationary_basis_check": stationary,
    }


def population_detailed_balance(
    model: LindbladModel,
    basis: np.ndarray | None = None,
    steady_state: np.ndarray | None = None,
) -> dict[str, Any]:
    """Classical detailed balance of the population Markov generator in a basis."""
    if basis is None:
        _, basis = energy_basis(model.hamiltonian)
    sigma = model.steady_state() if steady_state is None else np.asarray(steady_state, dtype=complex)
    dim = model.dim
    p_eq = basis_diagonal(sigma, basis)
    q = np.zeros((dim, dim), dtype=float)
    offdiag_leak = 0.0
    for k in range(dim):
        rho_k = np.outer(basis[:, k], basis[:, k].conj())
        rhs = model.rhs(rho_k)
        q[:, k] = basis_diagonal(rhs, basis)
        leak = rhs - pinch_operator(rhs, basis)
        offdiag_leak = max(offdiag_leak, float(np.linalg.norm(leak, "fro")))
    # Detailed balance: p_i Q_{j i} = p_j Q_{i j} for all i, j.
    defect = 0.0
    scale = 0.0
    for i in range(dim):
        for j in range(dim):
            lhs = p_eq[i] * q[j, i]
            rhs_val = p_eq[j] * q[i, j]
            defect = max(defect, abs(lhs - rhs_val))
            scale = max(scale, abs(lhs), abs(rhs_val))
    stationarity = float(np.max(np.abs(q @ p_eq)))
    return {
        "generator": q.tolist(),
        "p_eq": p_eq.tolist(),
        "stationary_residual": stationarity,
        "detailed_balance_defect_abs": float(defect),
        "detailed_balance_defect_rel": float(defect / scale) if scale > 1e-15 else 0.0,
        "detailed_balance": bool(defect <= 1e-9),
        "offdiagonal_generation_leak": float(offdiag_leak),
    }


def gns_detailed_balance_defect(
    model: LindbladModel,
    steady_state: np.ndarray | None = None,
) -> dict[str, Any]:
    """GNS detailed-balance defect of the Heisenberg generator.

    Uses the GNS inner product ``<A, B>_sigma = Tr(sigma A^dagger B)``.  The
    defect is ``||G M - M^dagger G||_F`` where ``M`` is the matrix of ``L^*``
    in the Hilbert-Schmidt orthonormal basis of matrix units and
    ``G_ab = <F_a, F_b>_sigma``.  A vanishing defect is equivalent to
    self-adjointness of ``L^*`` with respect to the GNS inner product.
    """
    sigma = model.steady_state() if steady_state is None else np.asarray(steady_state, dtype=complex)
    units = _matrix_units(model.dim)
    dim = len(units)
    g = np.zeros((dim, dim), dtype=complex)
    m = np.zeros((dim, dim), dtype=complex)
    for a, fa in enumerate(units):
        for b, fb in enumerate(units):
            g[a, b] = np.trace(sigma @ fa.conj().T @ fb)
            m[a, b] = np.trace(fa.conj().T @ heisenberg_rhs(model, fb))
    left = g @ m
    right = m.conj().T @ g
    absolute = float(np.linalg.norm(left - right, "fro"))
    scale = max(float(np.linalg.norm(left, "fro")), float(np.linalg.norm(right, "fro")), 1e-15)
    return {
        "gns_defect_abs": absolute,
        "gns_defect_rel": absolute / scale,
        "gns_detailed_balance": bool(absolute <= 1e-8 * max(scale, 1.0)),
        "gns_metric_min_eigenvalue": float(np.min(np.linalg.eigvalsh(0.5 * (g + g.conj().T)))),
    }


def heat_currents(
    model: LindbladModel,
    bath_indices: Sequence[int],
    rho: np.ndarray | None = None,
) -> dict[str, Any]:
    """Energy currents into the system from each thermal bath.

    For a jump ``A`` with rate ``r`` the contribution is
    ``r Tr[(A^dagger H A - 1/2 {A^dagger A, H}) rho]``.  Positive current means
    energy flows from the bath into the system.
    """
    if len(bath_indices) != len(model.jump_ops):
        raise ValueError("bath_indices must match jump_ops")
    state = model.steady_state() if rho is None else np.asarray(rho, dtype=complex)
    h = model.hamiltonian / model.hbar
    n_baths = int(max(bath_indices)) + 1 if bath_indices else 0
    currents = [0.0] * n_baths
    for rate, op, bath in zip(model.rates, model.jump_ops, bath_indices):
        op_dag = dagger(op)
        op_dag_op = op_dag @ op
        dissipator = op_dag @ h @ op - 0.5 * (op_dag_op @ h + h @ op_dag_op)
        currents[int(bath)] += float(rate) * float(np.real(np.trace(dissipator @ state)))
    return {
        "currents_into_system": currents,
        "total_current": float(sum(currents)),
        "state_energy": float(np.real(np.trace(h @ state))),
    }


def detailed_balance_summary(
    model: LindbladModel,
    basis: np.ndarray | None = None,
) -> dict[str, Any]:
    sigma = model.steady_state()
    if basis is None:
        _, basis = energy_basis(model.hamiltonian)
    return {
        "population_detailed_balance": population_detailed_balance(model, basis, sigma),
        "gns_detailed_balance": gns_detailed_balance_defect(model, sigma),
    }

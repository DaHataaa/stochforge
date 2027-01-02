"""Lindblad master equations and quantum thermodynamic diagnostics.

The superoperator uses column-stacking vectorization, so that
``vec(A @ rho @ B) = (B.T kron A) vec(rho)``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
from scipy.linalg import expm, null_space

from .linalg import (
    I2,
    X,
    Y,
    Z,
    dagger,
    is_hermitian,
    is_psd,
    matrix_log_psd,
    matrix_to_vector,
    matrix_power_psd,
    partial_trace,
    quantum_relative_entropy,
    vector_to_matrix,
    von_neumann_entropy,
)


def lindblad_rhs(
    rho: np.ndarray,
    hamiltonian: np.ndarray,
    jump_ops: Sequence[np.ndarray],
    rates: Sequence[float] | None = None,
) -> np.ndarray:
    rho = np.asarray(rho, dtype=complex)
    hamiltonian = np.asarray(hamiltonian, dtype=complex)
    if rates is None:
        rates = [1.0] * len(jump_ops)
    if len(rates) != len(jump_ops):
        raise ValueError("rates and jump_ops must have equal length")
    out = -1.0j * (hamiltonian @ rho - rho @ hamiltonian)
    for rate, op in zip(rates, jump_ops):
        op = np.asarray(op, dtype=complex)
        op_dag_op = dagger(op) @ op
        out += float(rate) * (
            op @ rho @ dagger(op)
            - 0.5 * (op_dag_op @ rho + rho @ op_dag_op)
        )
    return out


def liouvillian(
    hamiltonian: np.ndarray,
    jump_ops: Sequence[np.ndarray],
    rates: Sequence[float] | None = None,
) -> np.ndarray:
    hamiltonian = np.asarray(hamiltonian, dtype=complex)
    if hamiltonian.ndim != 2 or hamiltonian.shape[0] != hamiltonian.shape[1]:
        raise ValueError("hamiltonian must be square")
    dim = hamiltonian.shape[0]
    ident = np.eye(dim, dtype=complex)
    if rates is None:
        rates = [1.0] * len(jump_ops)
    if len(rates) != len(jump_ops):
        raise ValueError("rates and jump_ops must have equal length")
    superop = -1.0j * (np.kron(ident, hamiltonian) - np.kron(hamiltonian.T, ident))
    for rate, op in zip(rates, jump_ops):
        op = np.asarray(op, dtype=complex)
        if op.shape != (dim, dim):
            raise ValueError("jump operators must match the Hamiltonian dimension")
        op_dag_op = dagger(op) @ op
        superop += float(rate) * (
            np.kron(op.conj(), op)
            - 0.5 * np.kron(ident, op_dag_op)
            - 0.5 * np.kron(op_dag_op.T, ident)
        )
    return superop


def gibbs_state(hamiltonian: np.ndarray, beta: float) -> np.ndarray:
    hamiltonian = 0.5 * (np.asarray(hamiltonian, dtype=complex) + np.asarray(hamiltonian, dtype=complex).conj().T)
    beta = float(beta)
    vals, vecs = np.linalg.eigh(hamiltonian)
    weights = np.exp(-beta * (vals - np.min(vals)))
    rho = (vecs * weights) @ vecs.conj().T
    return rho / np.trace(rho)


@dataclass
class LindbladModel:
    hamiltonian: np.ndarray
    jump_ops: tuple[np.ndarray, ...]
    rates: tuple[float, ...]
    hbar: float = 1.0

    def __init__(
        self,
        hamiltonian: np.ndarray,
        jump_ops: Sequence[np.ndarray] = (),
        rates: Sequence[float] | None = None,
        hbar: float = 1.0,
    ):
        h = np.asarray(hamiltonian, dtype=complex)
        if h.ndim != 2 or h.shape[0] != h.shape[1] or not is_hermitian(h):
            raise ValueError("hamiltonian must be Hermitian and square")
        ops = tuple(np.asarray(op, dtype=complex) for op in jump_ops)
        if any(op.shape != h.shape for op in ops):
            raise ValueError("jump operators must have the same shape as the Hamiltonian")
        if rates is None:
            rates = (1.0,) * len(ops)
        rates = tuple(float(r) for r in rates)
        if len(rates) != len(ops) or any(r < 0.0 for r in rates):
            raise ValueError("rates must be nonnegative and match jump_ops")
        self.hamiltonian = h
        self.jump_ops = ops
        self.rates = rates
        self.hbar = float(hbar)

    @property
    def dim(self) -> int:
        return int(self.hamiltonian.shape[0])

    def liouvillian(self) -> np.ndarray:
        # Our Liouvillian implementation uses hbar=1; rescaling the Hamiltonian
        # by 1/hbar would change the coherent part only.  Keep the exact hbar
        # convention by dividing the Hamiltonian inside the generator.
        return liouvillian(self.hamiltonian / self.hbar, self.jump_ops, self.rates)

    def rhs(self, rho: np.ndarray) -> np.ndarray:
        return lindblad_rhs(rho, self.hamiltonian / self.hbar, self.jump_ops, self.rates)

    def propagate(self, rho0: np.ndarray, t: float) -> np.ndarray:
        d = self.dim
        v0 = matrix_to_vector(rho0)
        vt = expm(self.liouvillian() * float(t)) @ v0
        return vector_to_matrix(vt, d)

    def propagate_series(self, rho0: np.ndarray, times: Sequence[float]) -> list[np.ndarray]:
        return [self.propagate(rho0, float(t)) for t in times]

    def steady_state(self, tol: float = 1e-10) -> np.ndarray:
        """A Hermitian PSD stationary state of the semigroup.

        For a unique steady state this is the normalized null vector of the
        Liouvillian.  If the null space is degenerate, the equal mixture of an
        orthonormal null-space basis is returned.
        """
        lmat = self.liouvillian()
        ns = null_space(lmat, rcond=1e-10)
        if ns.shape[1] == 0:
            raise ValueError("the Liouvillian has no stationary state")
        d = self.dim
        rho = np.zeros((d, d), dtype=complex)
        count = 0
        for col in ns.T:
            cand = vector_to_matrix(col, d)
            # Keep only Hermitian candidates; general stationary states of a
            # Hermiticity-preserving generator can be combined into a
            # Hermitian one.  We use the Hermitian part and project to PSD.
            herm = 0.5 * (cand + cand.conj().T)
            herm = 0.5 * (herm + herm.conj().T)
            if np.linalg.norm(herm) > tol:
                rho += herm
                count += 1
        if count == 0:
            raise ValueError("could not extract a Hermitian stationary state")
        rho = 0.5 * (rho + rho.conj().T)
        if np.real(np.trace(rho)) < 0.0:
            rho = -rho
        vals, vecs = np.linalg.eigh(rho)
        vals = np.maximum(vals, 0.0)
        rho = (vecs * vals) @ vecs.conj().T
        trace = np.real(np.trace(rho))
        if trace <= tol:
            raise ValueError("stationary state has zero trace after PSD projection")
        return rho / trace

    def is_stationary(self, rho: np.ndarray, tol: float = 1e-8) -> bool:
        return bool(np.linalg.norm(self.rhs(rho), "fro") <= tol)

    def spohn_entropy_production(self, rho: np.ndarray, steady_state: np.ndarray | None = None) -> float:
        """Spohn entropy production rate -Tr[(L rho)(log rho - log rho_ss)]."""
        sigma = self.steady_state() if steady_state is None else np.asarray(steady_state, dtype=complex)
        rho = np.asarray(rho, dtype=complex)
        rhs = self.rhs(rho)
        ln_rho = matrix_log_psd(rho)
        ln_sigma = matrix_log_psd(sigma)
        return float(np.real(-np.trace(rhs @ (ln_rho - ln_sigma))))

    def relative_entropy_rate(self, rho: np.ndarray, steady_state: np.ndarray | None = None) -> float:
        sigma = self.steady_state() if steady_state is None else np.asarray(steady_state, dtype=complex)
        return float(np.real(-self.spohn_entropy_production(rho, sigma)))

    def coherence(self, rho: np.ndarray) -> float:
        from .linalg import l1_coherence

        return l1_coherence(rho)

    def summary(self, rho: np.ndarray, steady_state: np.ndarray | None = None) -> dict[str, float | bool]:
        sigma = self.steady_state() if steady_state is None else np.asarray(steady_state, dtype=complex)
        return {
            "dim": self.dim,
            "stationary": self.is_stationary(rho),
            "entropy": von_neumann_entropy(rho),
            "steady_entropy": von_neumann_entropy(sigma),
            "relative_entropy": quantum_relative_entropy(rho, sigma),
            "spohn_entropy_production": self.spohn_entropy_production(rho, sigma),
            "trace": float(np.real(np.trace(rho))),
        }


def amplitude_damping_model(gamma: float) -> LindbladModel:
    if gamma < 0.0:
        raise ValueError("gamma must be nonnegative")
    sigma_minus = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    return LindbladModel(np.zeros((2, 2), dtype=complex), [sigma_minus], [gamma])


def dephasing_model(gamma: float) -> LindbladModel:
    if gamma < 0.0:
        raise ValueError("gamma must be nonnegative")
    return LindbladModel(np.zeros((2, 2), dtype=complex), [Z], [gamma])


def thermal_qubit_model(omega: float, beta: float, gamma: float) -> LindbladModel:
    """Davies-type single-qubit thermalization model.

    The two jumps are sigma_- and sigma_+ with rates proportional to
    ``1 + n`` and ``n`` (n = 1/(e^{beta omega}-1)); the steady state is the
    Gibbs state at inverse temperature beta.  The overall scale is gamma.
    """
    if omega <= 0.0 or gamma < 0.0:
        raise ValueError("omega must be positive and gamma nonnegative")
    x = beta * omega
    nbar = 1.0 / np.expm1(x) if x > 1e-12 else float("inf")
    if not np.isfinite(nbar):
        nbar = 1.0 / x
    # With H = -omega Z / 2 the state |0> is the lower-energy state, so
    # sigma_- (|1> -> |0>) has the larger thermal rate 1 + n.
    hamiltonian = -0.5 * omega * Z
    sigma_minus = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    sigma_plus = dagger(sigma_minus)
    return LindbladModel(
        hamiltonian,
        [sigma_minus, sigma_plus],
        [gamma * (1.0 + nbar), gamma * nbar],
    )


def thermal_chain_model(
    energies: Sequence[float],
    beta: float,
    gamma: float,
) -> LindbladModel:
    """Davies-type nearest-neighbor thermalization model on a level ladder.

    ``energies`` are sorted internally in nondecreasing order.  For every
    adjacent pair ``(i, i+1)`` with gap ``omega = E[i+1] - E[i] > 0`` the jump
    operators ``|i><i+1|`` (downward) and ``|i+1><i|`` (upward) have rates
    ``gamma * (1 + n(omega))`` and ``gamma * n(omega)`` respectively, with
    ``n(omega) = 1 / (exp(beta * omega) - 1)``.  The unique stationary state
    is the Gibbs state ``exp(-beta H) / Z``.  At ``beta = 0`` the rates are
    equal to ``gamma`` in both directions.
    """
    levels = np.sort(np.asarray(energies, dtype=float))
    if levels.ndim != 1 or levels.size < 2:
        raise ValueError("energies must be a one-dimensional sequence with at least two levels")
    if np.any(np.diff(levels) <= 0.0):
        raise ValueError("energies must be distinct")
    if beta < 0.0 or gamma < 0.0:
        raise ValueError("beta and gamma must be nonnegative")
    dim = int(levels.size)
    hamiltonian = np.diag(levels).astype(complex)
    jumps: list[np.ndarray] = []
    rates: list[float] = []
    for i in range(dim - 1):
        omega = float(levels[i + 1] - levels[i])
        downward = np.zeros((dim, dim), dtype=complex)
        downward[i, i + 1] = 1.0
        upward = downward.conj().T
        if beta == 0.0:
            down_rate = up_rate = float(gamma)
        else:
            x = beta * omega
            nbar = 1.0 / np.expm1(x)
            down_rate = float(gamma * (1.0 + nbar))
            up_rate = float(gamma * nbar)
        jumps.extend([downward, upward])
        rates.extend([down_rate, up_rate])
    return LindbladModel(hamiltonian, jumps, rates)


def two_bath_chain_model(
    energies: Sequence[float],
    betas: Sequence[float],
    gamma: float,
    drive: float = 0.0,
) -> tuple[LindbladModel, list[int]]:
    """Three-level ladder with one thermal bath per adjacent transition.

    ``betas`` has length ``d - 1``; transition ``k <-> k+1`` is coupled to a
    bath at inverse temperature ``betas[k]`` with the same KMS rates as
    :func:`thermal_chain_model`.  An optional real coherent drive couples the
    lowest and highest levels with matrix element ``drive``.  Returns the
    model and the bath index of each jump operator.
    """
    levels = np.sort(np.asarray(energies, dtype=float))
    betas = np.asarray(betas, dtype=float)
    if levels.ndim != 1 or levels.size < 2 or np.any(np.diff(levels) <= 0.0):
        raise ValueError("energies must be distinct and sorted")
    if betas.shape != (levels.size - 1,) or np.any(betas < 0.0):
        raise ValueError("betas must be nonnegative with length len(energies)-1")
    if gamma < 0.0:
        raise ValueError("gamma must be nonnegative")
    dim = int(levels.size)
    hamiltonian = np.diag(levels).astype(complex)
    if dim >= 2 and drive != 0.0:
        hamiltonian[0, dim - 1] += float(drive)
        hamiltonian[dim - 1, 0] += float(drive)
    jumps: list[np.ndarray] = []
    rates: list[float] = []
    bath_indices: list[int] = []
    for k in range(dim - 1):
        omega = float(levels[k + 1] - levels[k])
        downward = np.zeros((dim, dim), dtype=complex)
        downward[k, k + 1] = 1.0
        upward = downward.conj().T
        if betas[k] == 0.0:
            down_rate = up_rate = float(gamma)
        else:
            nbar = 1.0 / np.expm1(float(betas[k]) * omega)
            down_rate = float(gamma * (1.0 + nbar))
            up_rate = float(gamma * nbar)
        jumps.extend([downward, upward])
        rates.extend([down_rate, up_rate])
        bath_indices.extend([k, k])
    return LindbladModel(hamiltonian, jumps, rates), bath_indices


def quantum_fidelity_of_evolution(model: LindbladModel, rho0: np.ndarray, t: float) -> float:
    from .linalg import fidelity

    ideal = expm(-1.0j * (model.hamiltonian / model.hbar) * t) @ rho0 @ expm(
        1.0j * (model.hamiltonian / model.hbar) * t
    )
    return fidelity(model.propagate(rho0, t), ideal)

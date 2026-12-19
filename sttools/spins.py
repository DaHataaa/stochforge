"""Many-body classical spin chains: sparse Glauber generator and local Mpemba.

The state space of an ``N``-spin chain has dimension ``2**N``.  Generators are
built as sparse CSR matrices (``O(N 2**N)`` non-zeros), so chains up to
``N ~ 14`` can be diagonalised with Lanczos iteration without ever forming a
dense matrix.

Model
-----
``H(s) = -J sum_i s_i s_{i+1} - h sum_i s_i`` (open or periodic boundaries),
with single-spin heat-bath (Glauber) or Metropolis flip rates at temperature
``T``.  The dynamics satisfies detailed balance with respect to the Gibbs
distribution ``pi(s) proportional to exp(-H(s) / T)``.

For a reversible generator the symmetrised operator
``S = D^{1/2} W D^{-1/2}`` (``D = diag(pi)``) is symmetric and negative
semidefinite.  Its orthonormal eigenvectors ``u_k`` give the probability modes
``w_k = sqrt(pi) * u_k`` and the mode coefficients of an initial distribution
``p0`` are ``c_k = u_k . (p0 / sqrt(pi))``.  Expectation values of a diagonal
observable ``O`` relax as

    <O>(t) = <O>_eq + sum_{k >= 1} c_k (u_k . (sqrt(pi) * O)) exp(lambda_k t).

"Local Mpemba" is diagnosed from this observable relaxation: the initially
farther preparation (``T_hot``) crosses the closer one (``T_cold``) at some
``t* > 0``.  Strong local Mpemba relaxation means that the slowest mode with a
non-zero overlap with the observable is suppressed in the hot preparation.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional, Union

import numpy as np
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh, expm_multiply

from .markov import validate_generator
from .networks import gibbs_distribution


# ---------------------------------------------------------------------------
# State space, Hamiltonian, observables
# ---------------------------------------------------------------------------
def spin_states(N: int) -> tuple[np.ndarray, np.ndarray]:
    """Return state indices ``0..2**N-1`` and spins ``(2**N, N)`` of +/-1."""
    if N < 1:
        raise ValueError("N must be at least 1.")
    states = np.arange(1 << N, dtype=np.int64)
    bits = ((states[:, None] >> np.arange(N, dtype=np.int64)) & 1).astype(np.int8)
    spins = (2 * bits - 1).astype(np.int8)
    return states, spins


def ising_energies(
    N: int, J: float = 1.0, h: float = 0.0, periodic: bool = False
) -> np.ndarray:
    """Energies of all ``2**N`` spin configurations (index = bitmask)."""
    _, spins = spin_states(N)
    s = spins.astype(np.float64)
    if periodic:
        bonds = np.sum(s * np.roll(s, -1, axis=1), axis=1)
    else:
        bonds = np.sum(s[:, :-1] * s[:, 1:], axis=1) if N > 1 else np.zeros(s.shape[0])
    E = -J * bonds - h * np.sum(s, axis=1)
    return E


def ising_gibbs(
    N: int,
    T: float,
    J: float = 1.0,
    h: float = 0.0,
    periodic: bool = False,
    energies: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Gibbs distribution of the Ising chain at temperature ``T``."""
    if T <= 0:
        raise ValueError("Temperature must be positive.")
    if energies is None:
        energies = ising_energies(N, J=J, h=h, periodic=periodic)
    return gibbs_distribution(energies, 1.0 / T)


def local_observable(
    N: int,
    kind: str = "magnetization",
    J: float = 1.0,
    h: float = 0.0,
    periodic: bool = False,
) -> np.ndarray:
    """Diagonal observable values for all ``2**N`` states.

    ``kind`` may be ``"magnetization"`` (mean spin), ``"total_magnetization"``,
    ``"energy"``, ``"correlation"`` (mean nearest-neighbour product) or
    ``"domain_wall"`` (fraction of unsatisfied bonds).
    """
    _, spins = spin_states(N)
    s = spins.astype(np.float64)
    kind = kind.lower()
    if kind == "magnetization":
        return s.mean(axis=1)
    if kind == "total_magnetization":
        return s.sum(axis=1)
    if kind == "energy":
        return ising_energies(N, J=J, h=h, periodic=periodic)
    if kind == "correlation":
        if periodic:
            return np.mean(s * np.roll(s, -1, axis=1), axis=1)
        if N < 2:
            return np.ones(s.shape[0])
        return np.mean(s[:, :-1] * s[:, 1:], axis=1)
    if kind == "domain_wall":
        if periodic:
            bonds = s * np.roll(s, -1, axis=1)
        elif N >= 2:
            bonds = s[:, :-1] * s[:, 1:]
        else:
            return np.zeros(s.shape[0])
        return np.mean(bonds < 0.0, axis=1)
    raise ValueError(f"Unknown local observable kind {kind!r}.")


# ---------------------------------------------------------------------------
# Sparse generator
# ---------------------------------------------------------------------------
def _logistic_stable(x: np.ndarray) -> np.ndarray:
    """Numerically stable ``1 / (1 + exp(x))``."""
    out = np.empty_like(x, dtype=np.float64)
    pos = x >= 0.0
    e = np.exp(-x[pos])
    out[pos] = e / (1.0 + e)
    out[~pos] = 1.0 / (1.0 + np.exp(x[~pos]))
    return out


def ising_generator(
    N: int,
    T: float,
    J: float = 1.0,
    h: float = 0.0,
    periodic: bool = False,
    rate: str = "glauber",
) -> sp.csr_matrix:
    """Sparse CTMC generator of single-spin-flip Glauber/Metropolis dynamics.

    ``rate="glauber"`` uses heat-bath flip probabilities
    ``1 / (1 + exp(beta * dE))`` with unit attempt rate per spin;
    ``rate="metropolis"`` uses ``min(1, exp(-beta * dE))``.
    """
    if T <= 0:
        raise ValueError("Temperature must be positive.")
    states, spins_i = spin_states(N)
    M = states.size
    s = spins_i.astype(np.float64)
    if periodic and N > 1:
        left = np.roll(s, 1, axis=1)
        right = np.roll(s, -1, axis=1)
    else:
        # Open boundaries; for N = 1 periodic the self-coupling is a constant
        # energy offset and must not enter the local field.
        left = np.zeros_like(s)
        right = np.zeros_like(s)
        if N > 1:
            left[:, 1:] = s[:, :-1]
            right[:, :-1] = s[:, 1:]
    local = J * (left + right) + h
    dE = 2.0 * s * local
    beta = 1.0 / T
    kind = rate.lower()
    if kind in ("glauber", "heatbath", "heat_bath"):
        rates = _logistic_stable(beta * dE)
    elif kind == "metropolis":
        arg = beta * dE
        rates = np.ones_like(arg)
        pos = arg > 0.0
        rates[pos] = np.exp(-np.clip(arg[pos], 0.0, 700.0))
    else:
        raise ValueError(f"Unknown rate kind {rate!r}.")

    masks = (np.int64(1) << np.arange(N, dtype=np.int64))[None, :]
    rows = np.repeat(states, N)
    cols = (states[:, None] ^ masks).ravel()
    vals = rates.ravel()
    nz = vals > 0.0
    W_off = sp.coo_matrix((vals[nz], (rows[nz], cols[nz])), shape=(M, M)).tocsr()
    diag = -np.asarray(W_off.sum(axis=1)).ravel()
    W = (W_off + sp.diags(diag, format="csr")).tocsr()
    return W


# ---------------------------------------------------------------------------
# Sparse spectral modes of a reversible generator
# ---------------------------------------------------------------------------
@dataclass
class SparseSpectralModes:
    """Leading eigenpairs of the symmetrised generator ``D^{1/2} W D^{-1/2}``."""

    eigenvalues: np.ndarray          # descending, eigenvalues[0] ~ 0
    eigenvectors: np.ndarray         # (M, k) orthonormal Euclidean columns
    pi: np.ndarray                   # stationary distribution (M,)
    reversible: bool = True

    def coefficients(self, p0) -> np.ndarray:
        """``c_k = u_k . (p0 / sqrt(pi))``."""
        p0 = np.asarray(p0, dtype=float)
        return self.eigenvectors.T @ (p0 / np.sqrt(self.pi))

    def observable_overlaps(self, obs) -> np.ndarray:
        """``O_k = u_k . (sqrt(pi) * O)``."""
        obs = np.asarray(obs, dtype=float)
        return self.eigenvectors.T @ (np.sqrt(self.pi) * obs)

    def observable_expectation(self, p0, obs, t: Union[float, np.ndarray]):
        """Relaxation of ``<O>(t)`` from initial distribution ``p0``."""
        obs = np.asarray(obs, dtype=float)
        eq = float(self.pi @ obs)
        c = self.coefficients(p0)
        o = self.observable_overlaps(obs)
        amp = c[1:] * o[1:]
        ev = self.eigenvalues[1:]
        if np.ndim(t) == 0:
            return float(eq + np.sum(amp * np.exp(ev * float(t))))
        tt = np.atleast_1d(np.asarray(t, dtype=float))
        vals = eq + np.exp(np.outer(tt, ev)) @ amp
        return np.asarray(vals, dtype=float)


def _stationary_for_generator(W: sp.csr_matrix, pi: Optional[np.ndarray] = None) -> np.ndarray:
    if pi is not None:
        return np.asarray(pi, dtype=float)
    n = W.shape[0]
    if n <= 512:
        from .markov import stationary_distribution

        return stationary_distribution(W.toarray())
    # For large sparse generators compute the stationary left eigenvector of W
    # as the right eigenvector of W.T for eigenvalue 0 via ARPACK.
    from scipy.sparse.linalg import eigs

    vals, vecs = eigs(W.T.astype(float), k=1, which="LR", tol=1e-12, maxiter=5000)
    v = np.real(vecs[:, 0])
    if np.sum(v) < 0.0:
        v = -v
    v = np.clip(v, 0.0, None)
    s = v.sum()
    if s <= 0.0 or not np.isfinite(s):
        raise ValueError("Could not determine the stationary distribution.")
    return v / s


def sparse_spectral_modes(
    W,
    pi: Optional[np.ndarray] = None,
    k: int = 10,
    tol: float = 1e-10,
) -> SparseSpectralModes:
    """Compute the ``k`` slowest eigenpairs of a reversible sparse generator.

    For small/moderate state spaces (``M <= 1024``) a dense symmetric
    eigendecomposition is used and the complete spectrum is returned (``k`` is
    ignored); otherwise
    Lanczos iteration (``eigsh``, ``which='LA'``) computes the ``k`` slowest
    eigenpairs of the symmetrised operator.
    """
    if sp.issparse(W):
        Wc = W.tocsr().astype(float)
    else:
        Wc = sp.csr_matrix(np.asarray(W, dtype=float))
    M = Wc.shape[0]
    if pi is None:
        pi = _stationary_for_generator(Wc)
    pi = np.asarray(pi, dtype=float)
    if pi.shape != (M,):
        raise ValueError("pi has incompatible shape.")
    total = float(pi.sum())
    if not (np.isfinite(total) and total > 0.0) or np.any(pi <= 0.0):
        raise ValueError(
            "Stationary distribution must be strictly positive for sparse spectral modes."
        )
    pi = pi / total
    sq = np.sqrt(pi)
    invsq = np.where(sq > 0.0, 1.0 / np.where(sq > 0.0, sq, 1.0), 0.0)
    S = sp.diags(sq) @ Wc @ sp.diags(invsq)
    S = 0.5 * (S + S.T)
    S = S.tocsr()
    kk = int(min(max(1, k), M))
    if M <= 1024 or kk >= M - 1:
        # Small/moderate state spaces: return the complete spectrum (k is ignored).
        kk = M
        Sd = S.toarray()
        vals, vecs = np.linalg.eigh(Sd)
        order = np.argsort(vals)[::-1]
        vals = vals[order]
        vecs = vecs[:, order]
    else:
        vals, vecs = eigsh(S, k=kk, which="LA", tol=tol)
        order = np.argsort(vals)[::-1]
        vals = vals[order]
        vecs = vecs[:, order]
    vals = np.asarray(vals, dtype=float)
    scale_vals = max(1.0, float(np.max(np.abs(vals)))) if vals.size else 1.0
    if vals.size and abs(vals[0]) < 1e-8 * scale_vals:
        vals[0] = 0.0
    # Fix the sign of the stationary eigenvector to sqrt(pi).
    if vals.size and vals[0] == 0.0:
        if float(vecs[:, 0] @ sq) < 0.0:
            vecs[:, 0] *= -1.0
    return SparseSpectralModes(vals, np.asarray(vecs, dtype=float), pi, reversible=True)


# ---------------------------------------------------------------------------
# Local Mpemba diagnostics
# ---------------------------------------------------------------------------
def analyze_local_mpemba(
    N: int,
    T_bath: float,
    T_hot: float,
    T_cold: float,
    J: float = 1.0,
    h: float = 0.0,
    periodic: bool = False,
    observable: Union[str, np.ndarray, Callable[[np.ndarray], np.ndarray]] = "magnetization",
    rate: str = "glauber",
    k_modes: int = 24,
    tol: float = 1e-8,
    t_max: Optional[float] = None,
    n_grid: int = 400,
    exact_refine: bool = True,
) -> dict:
    """Analyse Mpemba relaxation of a local observable in the Ising chain.

    Compares relaxation from the Gibbs state at ``T_hot`` (expected to start
    farther from the ``T_bath`` equilibrium in the chosen observable) and at
    ``T_cold``.  Returns a dictionary with the generator, spectra, mode
    amplitudes, relaxation curves, crossing time and Mpemba flags.

    For ``2**N <= 1024`` the complete spectrum is used and the relaxation
    curves are exact.  For larger chains the curves use ``k_modes`` slowest
    modes; when ``exact_refine`` is true the crossing bracket is verified and
    refined with direct sparse matrix-exponential evolution.
    """
    energies = ising_energies(N, J=J, h=h, periodic=periodic)
    W = ising_generator(N, T_bath, J=J, h=h, periodic=periodic, rate=rate)
    pi = ising_gibbs(N, T_bath, J=J, h=h, periodic=periodic, energies=energies)
    p_hot = ising_gibbs(N, T_hot, J=J, h=h, periodic=periodic, energies=energies)
    p_cold = ising_gibbs(N, T_cold, J=J, h=h, periodic=periodic, energies=energies)

    if T_bath <= 0 or T_hot <= 0 or T_cold <= 0:
        raise ValueError("All temperatures must be positive.")
    if isinstance(observable, str):
        obs = local_observable(N, observable, J=J, h=h, periodic=periodic)
        obs_name = observable
    elif callable(observable):
        _, spins = spin_states(N)
        obs = np.asarray(observable(spins.astype(float)), dtype=float)
        obs_name = getattr(observable, "__name__", "custom")
    else:
        obs = np.asarray(observable, dtype=float)
        obs_name = "custom"
    if obs.shape != (1 << N,):
        raise ValueError("observable array must have shape (2**N,).")

    M_states = 1 << N
    k_eff = int(min(max(int(k_modes), 2), max(1, M_states - 1))) if M_states > 2 else 2
    modes = sparse_spectral_modes(W, pi=pi, k=k_eff)
    ev = modes.eigenvalues
    u = modes.eigenvectors
    o_k = modes.observable_overlaps(obs)
    # Overlaps that vanish by symmetry are numerically ~1e-15; zero them so
    # that their slow exponential tails cannot masquerade as a late crossing.
    o_scale = max(1.0, float(np.max(np.abs(o_k))))
    o_k_eff = np.where(np.abs(o_k) <= 1e-10 * o_scale, 0.0, o_k)
    c_hot = modes.coefficients(p_hot)
    c_cold = modes.coefficients(p_cold)
    amp_hot = c_hot * o_k_eff
    amp_cold = c_cold * o_k_eff
    amp_hot[0] = 0.0
    amp_cold[0] = 0.0
    o_eq = float(pi @ obs)

    # Deviation from equilibrium as an exponential sum over the computed modes.
    def _delta(t, amp):
        tt = np.atleast_1d(np.asarray(t, dtype=float))
        if ev.size <= 1:
            return np.zeros_like(tt)
        return np.exp(np.outer(tt, ev[1:])) @ amp[1:]

    # Exact initial distances directly from the preparations (avoid truncation
    # bias from modes beyond k_modes).
    d_hot_0 = float(abs(float(obs @ p_hot) - o_eq))
    d_cold_0 = float(abs(float(obs @ p_cold) - o_eq))
    initial_ordered = bool(d_hot_0 > d_cold_0 + tol)

    # Non-stationary modes that actually contribute to the observable.
    active = [k for k in range(1, len(ev)) if o_k_eff[k] != 0.0]
    leading_obs_mode = active[0] if active else (1 if len(ev) > 1 else None)

    strong_relaxation = False
    slow_overlap_hot = slow_overlap_cold = 0.0
    if leading_obs_mode is not None:
        slow_overlap_hot = float(abs(amp_hot[leading_obs_mode]))
        slow_overlap_cold = float(abs(amp_cold[leading_obs_mode]))
        strong_relaxation = bool(slow_overlap_hot <= tol and slow_overlap_cold > tol)

    # Time grid: geometric plus linear near 0.
    if len(ev) >= 2:
        gaps = -ev[1:].real
        pos = gaps[gaps > 1e-14]
        gap1 = float(np.min(pos)) if pos.size else 1.0
    else:
        gap1 = 1.0
    if t_max is None:
        t_max = 60.0 / max(gap1, 1e-12)
    t_max = float(t_max)
    t_geo = np.geomspace(max(t_max * 1e-10, 1e-15), t_max, int(n_grid))
    t_lin = np.linspace(0.0, min(t_max, 12.0 / max(gap1, 1e-12)), 200)
    t_grid = np.unique(np.concatenate(([0.0], t_geo, t_lin)))
    dh = np.abs(_delta(t_grid, amp_hot))
    dc = np.abs(_delta(t_grid, amp_cold))
    dh[0] = d_hot_0
    dc[0] = d_cold_0

    def g(t):
        return float(abs(_delta(t, amp_hot)[0]) - abs(_delta(t, amp_cold)[0]))

    f = dh - dc
    crossing = None
    crossing_bracket = None
    floor = 1e-280
    for i in range(len(t_grid) - 1):
        if not (np.isfinite(dh[i]) and np.isfinite(dc[i])):
            break
        if dh[i] < floor and dc[i] < floor:
            break
        if dh[i + 1] < floor and dc[i + 1] < floor:
            break
        if f[i] > 0.0 and f[i + 1] <= 0.0:
            a, b = float(t_grid[i]), float(t_grid[i + 1])
            crossing_bracket = (a, b)
            if f[i + 1] == 0.0:
                crossing = b
            else:
                try:
                    crossing = float(
                        brentq(g, a, b, xtol=1e-14 * max(1.0, b), rtol=1e-12, maxiter=200)
                    )
                except ValueError:
                    crossing = 0.5 * (a + b)
            break

    if crossing_bracket is not None and exact_refine and M_states > 1024 and initial_ordered:
        # Verify and refine the bracket with direct sparse matrix-exponential
        # evolution (the truncated mode sum can shift the crossing slightly).
        WT = W.T.tocsr()

        def _exact_g(t: float) -> float:
            ph = expm_multiply(WT * float(t), p_hot)
            pc = expm_multiply(WT * float(t), p_cold)
            return abs(float(ph @ obs) - o_eq) - abs(float(pc @ obs) - o_eq)

        a, b = crossing_bracket
        ga, gb = _exact_g(a), _exact_g(b)
        if not (ga > 0.0 and gb <= 0.0):
            factors = (0.25, 0.5, 0.75, 1.0)
            cand = [a * fct for fct in factors] + [0.5 * (a + b), b] + [b * fct for fct in (1.25, 1.5, 2.0, 3.0)]
            cand = sorted({float(t) for t in cand if t > 0.0 and np.isfinite(t)})
            vals = [_exact_g(t) for t in cand]
            found = None
            for j in range(len(cand) - 1):
                if vals[j] > 0.0 and vals[j + 1] <= 0.0 and vals[j + 1] > floor:
                    found = (cand[j], cand[j + 1], vals[j], vals[j + 1])
                    break
            if found is not None:
                a, b, ga, gb = found
        if ga > 0.0 and gb <= 0.0 and b > a:
            if gb == 0.0:
                crossing = b
            else:
                try:
                    crossing = float(
                        brentq(_exact_g, a, b, xtol=1e-10 * max(1.0, b), rtol=1e-10, maxiter=100)
                    )
                except ValueError:
                    crossing = 0.5 * (a + b)

    if not initial_ordered:
        crossing = None
    has_mpemba = bool(initial_ordered and crossing is not None)
    strong_mpemba = bool(has_mpemba and strong_relaxation)

    return {
        "N": int(N),
        "J": float(J),
        "h": float(h),
        "periodic": bool(periodic),
        "rate": rate,
        "T_bath": float(T_bath),
        "T_hot": float(T_hot),
        "T_cold": float(T_cold),
        "observable": obs_name,
        "observable_values": obs,
        "observable_equilibrium": o_eq,
        "W": W,
        "pi": pi,
        "p_hot": p_hot,
        "p_cold": p_cold,
        "modes": modes,
        "eigenvalues": ev,
        "observable_overlaps": o_k,
        "observable_overlaps_effective": o_k_eff,
        "coefficients_hot": c_hot,
        "coefficients_cold": c_cold,
        "amplitudes_hot": amp_hot,
        "amplitudes_cold": amp_cold,
        "leading_observable_mode": leading_obs_mode,
        "slow_overlap_hot": slow_overlap_hot,
        "slow_overlap_cold": slow_overlap_cold,
        "D_hot_0": d_hot_0,
        "D_cold_0": d_cold_0,
        "initial_ordered": initial_ordered,
        "crossing_time": crossing,
        "has_mpemba": has_mpemba,
        "strong_relaxation": strong_relaxation,
        "strong_mpemba": strong_mpemba,
        "times": t_grid,
        "D_hot": dh,
        "D_cold": dc,
    }


def local_mpemba_phase(
    N: int,
    T_bath: float,
    T_hot_values,
    T_cold_values,
    **kwargs,
) -> dict:
    """Scan local Mpemba flags over a ``(T_hot, T_cold)`` grid for the chain."""
    Th = np.asarray(T_hot_values, dtype=float)
    Tc = np.asarray(T_cold_values, dtype=float)
    has = np.zeros((Th.size, Tc.size), dtype=bool)
    strong = np.zeros_like(has)
    cross = np.full((Th.size, Tc.size), np.nan)
    for i, th in enumerate(Th):
        for j, tc in enumerate(Tc):
            if tc >= th:
                continue
            r = analyze_local_mpemba(N, T_bath, float(th), float(tc), **kwargs)
            has[i, j] = r["has_mpemba"]
            strong[i, j] = r["strong_mpemba"]
            if r["crossing_time"] is not None:
                cross[i, j] = r["crossing_time"]
    return {
        "T_hot": Th,
        "T_cold": Tc,
        "has_mpemba": has,
        "strong_mpemba": strong,
        "crossing_time": cross,
    }


__all__ = [
    "spin_states",
    "ising_energies",
    "ising_gibbs",
    "local_observable",
    "ising_generator",
    "SparseSpectralModes",
    "sparse_spectral_modes",
    "analyze_local_mpemba",
    "local_mpemba_phase",
]

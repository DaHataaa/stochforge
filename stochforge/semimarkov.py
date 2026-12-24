"""Exact relative-entropy rate of a block-observed CTMC via Markov renewal.

For a deterministic observation ``mapping: microstate -> observed state`` in
which every non-singleton observed block has a *history-independent entry
distribution* from every neighbouring block (in particular, every neighbour of
a non-singleton block is a singleton), the observed jump process is a Markov
renewal process on the directed edges ``e = (previous observed, current
observed)`` of the observed transition graph.

Let ``B_b`` be the hidden states of observed block ``b`` and let ``Q_b`` be the
sub-generator ``W[B_b, B_b]`` (diagonal includes all exits from the block).
Entering block ``b`` from observed state ``a`` gives a fixed distribution
``v_{a->b}`` over ``B_b``; leaving block ``b`` to observed state ``c`` happens
with hidden exit-rate vector ``r_{b->c}``.  The density of the waiting time
``t`` and the next observed state ``c``, conditional on the edge ``(a,b)``, is

    psi_{(a,b),(b,c)}(t) = v_{a->b} exp(Q_b t) r_{b->c}.

The embedded chain on directed edges has transition matrix

    P[(a,b), (b,c)] = v_{a->b} (-Q_b)^{-1} r_{b->c}

and stationary distribution ``rho`` at jump epochs.  The mean time per observed
jump is ``m = sum_e rho_e v_{e} (-Q_b)^{-1} 1``.

Time reversal of a stationary semi-Markov process is again semi-Markov.  On
edge states, with ``rev(a,b) = (b,a)``,

    psi^R_{(a,b),(b,c)}(t)
        = (rho_{(c,b)} / rho_{(b,a)}) psi_{(c,b),(b,a)}(t).

Therefore the exact observed-path relative-entropy (KL) rate is

    R_obs = (1 / m) sum_{e -> f} rho_e
              integral_0^inf psi_{e,f}(t) log(psi_{e,f}(t)/psi^R_{e,f}(t)) dt.

By data processing, ``R_obs <= sigma(W)``.  For fully observed chains (all
blocks singletons) ``R_obs = sigma(W)`` exactly.  The waiting-time kernels here
are phase-type with blocks of size one or two in the intended blind-cycle
application; larger blocks use a shifted matrix-exponential fallback.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from .markov import stationary_distribution, validate_generator
from .observation import ObservationError, ObservationModel
from .thermodynamics import entropy_production_rate


class SemiMarkovError(ValueError):
    """Raised when the observed partition is not a supported Markov-renewal model."""


def _phase_type_blocks(W: np.ndarray, mapping: np.ndarray):
    n_obs = int(mapping.max()) + 1
    blocks = [np.flatnonzero(mapping == o) for o in range(n_obs)]
    if any(b.size == 0 for b in blocks):
        raise SemiMarkovError("every observed label must own at least one hidden state.")
    adjacency = np.zeros((n_obs, n_obs), dtype=bool)
    for a in range(n_obs):
        for b in range(n_obs):
            if a != b:
                # Validated generators have non-negative off-diagonal entries;
                # keep even extremely small (rho -> 0) reverse transitions so
                # that the observed support stays closed under reversal.
                adjacency[a, b] = bool(np.sum(W[np.ix_(blocks[a], blocks[b])]) > 0.0)
    return blocks, adjacency


def _entry_distribution(W: np.ndarray, blocks, a: int, b: int) -> np.ndarray:
    """History-independent entry distribution into block ``b`` from block ``a``."""
    idx_b = blocks[b]
    if idx_b.size == 1:
        return np.array([1.0], dtype=float)
    idx_a = blocks[a]
    rates = np.clip(W[np.ix_(idx_a, idx_b)], 0.0, None)
    rows = rates.sum(axis=1)
    active = rows > 0.0
    if not np.any(active):
        raise SemiMarkovError("adjacent observed blocks have no positive transition rate.")
    normalized = rates[active] / rows[active, None]
    ref = normalized[0]
    if normalized.shape[0] > 1 and np.max(np.abs(normalized - ref[None, :])) > 1e-9:
        raise SemiMarkovError(
            "observed partition is not Markov-renewal: entry distribution into a "
            "non-singleton block depends on the hidden state inside the source block. "
            "In particular, two adjacent non-singleton blocks are not supported."
        )
    return ref.copy()


class _PhaseTypeKernel:
    """Scalar phase-type density ``f(t) = v exp(Q t) r`` with log-density."""

    def __init__(self, v: np.ndarray, Q: np.ndarray, r: np.ndarray):
        self.v = np.asarray(v, dtype=float)
        self.Q = np.asarray(Q, dtype=float)
        self.r = np.asarray(r, dtype=float)
        self.k = self.v.size
        self.kind = "expm"
        self.lam = 0.0
        self.coef = None
        if self.k == 1:
            c = float(self.v[0] * self.r[0])
            if c > 0.0:
                self.kind = "exp"
                self.lam = float(self.Q[0, 0])
                self.coef = np.array([c])
            return
        if self.k == 2:
            eig = np.linalg.eigvals(self.Q)
            if np.max(np.abs(eig.imag)) <= 1e-10 * max(1.0, float(np.max(np.abs(eig)))):
                lam = np.sort(eig.real)[::-1]
                l1, l2 = float(lam[0]), float(lam[1])
                if abs(l1 - l2) > 1e-9 * max(1.0, abs(l1), abs(l2)):
                    P1 = (self.Q - l2 * np.eye(2)) / (l1 - l2)
                    P2 = np.eye(2) - P1
                    c1 = float(self.v @ P1 @ self.r)
                    c2 = float(self.v @ P2 @ self.r)
                    if c1 > 1e-14 * (abs(c1) + abs(c2)) or c2 <= 0.0:
                        self.kind = "eig2"
                        self.lam = (l1, l2)
                        self.coef = np.array([c1, c2])
                        return
                else:
                    N = self.Q - l1 * np.eye(2)
                    const = float(self.v @ self.r)
                    slope = float(self.v @ N @ self.r)
                    if const > 0.0 or slope > 0.0:
                        self.kind = "defective2"
                        self.lam = l1
                        self.coef = np.array([const, slope])
                        return
        # General / degenerate fallback: factor out the slowest decay rate so
        # that the remaining matrix exponential stays bounded for large t.
        ev = np.linalg.eigvals(self.Q).real
        self.lam = float(np.max(ev))
        self._shifted_Q = self.Q - self.lam * np.eye(self.k)

    def logpdf(self, t: float) -> float:
        if self.kind == "exp":
            return float(np.log(self.coef[0]) + self.lam * t)
        if self.kind == "eig2":
            l1, l2 = self.lam
            c1, c2 = float(self.coef[0]), float(self.coef[1])
            s = c1 + c2 * np.exp((l2 - l1) * t)
            if s <= 0.0:
                return float("-inf")
            return float(l1 * t + np.log(s))
        if self.kind == "defective2":
            c0, c1 = float(self.coef[0]), float(self.coef[1])
            s = c0 + c1 * t
            if s <= 0.0:
                return float("-inf")
            return float(self.lam * t + np.log(s))
        S = expm(self._shifted_Q * float(t))
        val = float(self.v @ S @ self.r)
        if val <= 0.0:
            return float("-inf")
        return float(self.lam * t + np.log(val))


def _observed_kl_rate_detail(W, mapping) -> dict:
    W = validate_generator(W)
    try:
        model = ObservationModel.from_mapping(mapping, n_micro=W.shape[0])
    except ObservationError as exc:
        raise SemiMarkovError(str(exc)) from exc
    mapping = model.mapping
    blocks, adjacency = _phase_type_blocks(W, mapping)
    n_obs = len(blocks)
    if n_obs < 2:
        sigma_hidden = entropy_production_rate(W)
        return {
            "rate": 0.0,
            "observed_jump_rate": 0.0,
            "mean_wait": 0.0,
            "edge_states": [],
            "edge_stationary": np.zeros(0),
            "n_edges": 0,
            "n_obs": n_obs,
            "sigma_hidden": sigma_hidden,
            "residual": sigma_hidden,
            "edge_kl_rate": 0.0,
            "timing_kl_rate": 0.0,
            "timing_fraction": None,
        }
    edges = [(a, b) for a in range(n_obs) for b in range(n_obs) if a != b and adjacency[a, b]]
    eidx = {e: i for i, e in enumerate(edges)}
    ne = len(edges)
    if ne == 0:
        raise SemiMarkovError("observed transition graph has no edges.")
    # Every observed state must have both an outgoing and an incoming edge.
    for o in range(n_obs):
        if not any(a == o for a, _ in edges) or not any(b == o for _, b in edges):
            raise SemiMarkovError("every observed state must be connected to another observed state.")

    entries: dict[tuple[int, int], np.ndarray] = {}
    Qs: dict[int, np.ndarray] = {}
    invQs: dict[int, np.ndarray] = {}
    for b in range(n_obs):
        idx = blocks[b]
        Q = W[np.ix_(idx, idx)]
        try:
            invQ = np.linalg.inv(-Q)
        except np.linalg.LinAlgError as exc:
            raise SemiMarkovError(
                "a non-singleton block has no exit (sub-generator is singular)."
            ) from exc
        if not np.all(np.isfinite(invQ)):
            raise SemiMarkovError("sub-generator inverse is not finite.")
        Qs[b] = Q
        invQs[b] = invQ
        for a in range(n_obs):
            if a != b and adjacency[a, b]:
                entries[(a, b)] = _entry_distribution(W, blocks, a, b)

    exits: dict[tuple[int, int], np.ndarray] = {}
    for b in range(n_obs):
        idx = blocks[b]
        for c in range(n_obs):
            if c != b and adjacency[b, c]:
                exits[(b, c)] = np.array(
                    [
                        float(np.sum(W[h, blocks[c]]))
                        for h in idx
                    ],
                    dtype=float,
                )

    P = np.zeros((ne, ne), dtype=float)
    mean_wait_edge = np.zeros(ne, dtype=float)
    ones_cache = {b: np.ones(blocks[b].size, dtype=float) for b in range(n_obs)}
    for ei, (a, b) in enumerate(edges):
        v = entries[(a, b)]
        invQ = invQs[b]
        mean_wait_edge[ei] = float(v @ invQ @ ones_cache[b])
        for c in range(n_obs):
            f = (b, c)
            if f in eidx:
                val = float(v @ invQ @ exits[(b, c)])
                P[ei, eidx[f]] = max(val, 0.0)
    row_sums = P.sum(axis=1)
    if np.any(row_sums <= 0.0) or not np.all(np.isfinite(row_sums)):
        raise SemiMarkovError("embedded observed chain has an invalid transition row.")
    if not np.allclose(row_sums, 1.0, atol=1e-8):
        raise SemiMarkovError("embedded observed chain rows do not sum to one.")
    P /= row_sums[:, None]

    A = (P.T - np.eye(ne)).astype(float)
    A[-1, :] = 1.0
    rhs = np.zeros(ne, dtype=float)
    rhs[-1] = 1.0
    try:
        rho = np.linalg.solve(A, rhs)
    except np.linalg.LinAlgError as exc:
        raise SemiMarkovError("could not solve stationary embedded distribution.") from exc
    if np.any(rho < -1e-8) or not np.all(np.isfinite(rho)):
        raise SemiMarkovError("observed embedded chain is not ergodic (negative weight).")
    rho = np.clip(rho, 0.0, None)
    s = float(rho.sum())
    if s <= 0.0:
        raise SemiMarkovError("observed embedded chain is not ergodic.")
    rho /= s
    if np.max(np.abs(rho @ P - rho)) > 1e-7:
        raise SemiMarkovError("stationary embedded distribution residual is too large.")

    mean_wait = float(rho @ mean_wait_edge)
    if not np.isfinite(mean_wait) or mean_wait <= 0.0:
        raise SemiMarkovError("mean observed waiting time is not positive.")

    total = 0.0
    edge_total = 0.0
    for ei, (a, b) in enumerate(edges):
        if rho[ei] <= 0.0:
            continue
        v = entries[(a, b)]
        Q = Qs[b]
        for c in range(n_obs):
            f = (b, c)
            if f not in eidx:
                continue
            p_ef = float(P[ei, eidx[f]])
            if p_ef <= 1e-300:
                continue
            rev_f = (c, b)
            rev_e = (b, a)
            if rev_f not in eidx or rev_e not in eidx:
                raise SemiMarkovError("observed transition graph is not closed under reversal.")
            rho_ratio = float(rho[eidx[rev_f]] / rho[eidx[rev_e]])
            if not np.isfinite(rho_ratio) or rho_ratio <= 0.0:
                continue
            # Embedded edge-chain contribution: the marginal of the joint
            # edge-and-waiting-time kernel over the waiting time t.
            p_rev = rho_ratio * float(P[eidx[rev_f], eidx[rev_e]])
            if p_rev > 0.0:
                edge_total += rho[ei] * p_ef * float(np.log(p_ef / p_rev))
            else:
                edge_total = float("inf")
            Kf = _PhaseTypeKernel(v, Q, exits[(b, c)])
            Kr = _PhaseTypeKernel(entries[(c, b)], Q, exits[(b, a)])
            log_const = float(np.log(rho_ratio))

            if Kf.kind == "exp" and Kr.kind == "exp":
                # Same block, same diagonal decay: the log-ratio is time-independent.
                log_ratio = float(np.log(Kf.coef[0]) - (np.log(rho_ratio) + np.log(Kr.coef[0])))
                total += rho[ei] * p_ef * log_ratio
                continue

            def integrand(t: float, Kf=Kf, Kr=Kr, log_const=log_const) -> float:
                lpf = Kf.logpdf(t)
                if not np.isfinite(lpf) or lpf < -745.0:
                    return 0.0
                lpr = Kr.logpdf(t) + log_const
                if lpr == float("-inf"):
                    return float("inf")
                return float(np.exp(lpf) * (lpf - lpr))

            val, _err = quad(
                integrand, 0.0, np.inf, epsabs=1e-11, epsrel=1e-10, limit=250
            )
            if not np.isfinite(val):
                total = float("inf")
                break
            total += rho[ei] * float(val)
        if not np.isfinite(total):
            break

    rate = max(0.0, float(total / mean_wait)) if np.isfinite(total) else float("inf")
    edge_rate = (
        max(0.0, float(edge_total / mean_wait)) if np.isfinite(edge_total) else float("inf")
    )
    if np.isfinite(rate) and np.isfinite(edge_rate):
        timing_rate = max(0.0, rate - edge_rate)
        timing_fraction = timing_rate / rate if rate > 1e-14 else None
    else:
        timing_rate = None
        timing_fraction = None
    sigma_hidden = entropy_production_rate(W)
    residual = sigma_hidden - rate
    return {
        "rate": rate,
        "observed_jump_rate": float(1.0 / mean_wait),
        "mean_wait": mean_wait,
        "edge_states": edges,
        "edge_stationary": rho,
        "mean_wait_by_edge": mean_wait_edge,
        "n_edges": ne,
        "n_obs": n_obs,
        "sigma_hidden": sigma_hidden,
        "residual": residual,
        "edge_kl_rate": edge_rate,
        "timing_kl_rate": timing_rate,
        "timing_fraction": timing_fraction,
    }


def semimarkov_reduction(W, mapping) -> dict:
    """Expose the finite-state Markov-renewal reduction of a block-observed CTMC.

    For a generator ``W`` and deterministic observation ``mapping`` satisfying
    the rank-one/conditional-entry renewal hypothesis, returns the blocks,
    directed edges, entry vectors ``v_{a,b}``, exit-rate vectors ``r_{b,c}``,
    sub-generators ``Q_b``, absorbed resolvents, embedded transition matrix,
    hidden stationary fluxes and edge weights. Also checks that flux weights
    ``J_e / A_obs`` coincide with the stationary distribution of the embedded
    edge chain.
    """
    W = validate_generator(W)
    try:
        model = ObservationModel.from_mapping(mapping, n_micro=W.shape[0])
    except ObservationError as exc:
        raise SemiMarkovError(str(exc)) from exc
    mapping = model.mapping
    blocks, adjacency = _phase_type_blocks(W, mapping)
    n_obs = len(blocks)
    if n_obs < 2:
        return {
            "blocks": blocks,
            "adjacency": adjacency,
            "edges": [],
            "edge_index": {},
            "entry": {},
            "exit": {},
            "Q": {},
            "invQ": {},
            "P": np.zeros((0, 0), dtype=float),
            "edge_stationary": np.zeros(0, dtype=float),
            "mean_wait_by_edge": np.zeros(0, dtype=float),
            "mean_wait": 0.0,
            "flux": {},
            "flux_weights": np.zeros(0, dtype=float),
            "observed_activity": 0.0,
            "stationary_hidden": stationary_distribution(W),
            "n_edges": 0,
            "n_obs": n_obs,
        }
    edges = [(a, b) for a in range(n_obs) for b in range(n_obs)
             if a != b and adjacency[a, b]]
    eidx = {e: i for i, e in enumerate(edges)}
    ne = len(edges)
    if ne == 0:
        raise SemiMarkovError("observed transition graph has no edges.")
    for o in range(n_obs):
        if not any(a == o for a, _ in edges) or not any(b == o for _, b in edges):
            raise SemiMarkovError(
                "every observed state must be connected to another observed state."
            )
    pi = stationary_distribution(W)
    entries: dict[tuple[int, int], np.ndarray] = {}
    exits: dict[tuple[int, int], np.ndarray] = {}
    Qs: dict[int, np.ndarray] = {}
    invQs: dict[int, np.ndarray] = {}
    for b in range(n_obs):
        idx = blocks[b]
        Q = W[np.ix_(idx, idx)]
        try:
            invQ = np.linalg.inv(-Q)
        except np.linalg.LinAlgError as exc:
            raise SemiMarkovError(
                "a non-singleton block has no exit (sub-generator is singular)."
            ) from exc
        if not np.all(np.isfinite(invQ)):
            raise SemiMarkovError("sub-generator inverse is not finite.")
        Qs[b] = Q
        invQs[b] = invQ
        for a in range(n_obs):
            if a != b and adjacency[a, b]:
                entries[(a, b)] = _entry_distribution(W, blocks, a, b)
    for b in range(n_obs):
        idx = blocks[b]
        for c in range(n_obs):
            if c != b and adjacency[b, c]:
                exits[(b, c)] = np.array(
                    [float(np.sum(W[h, blocks[c]])) for h in idx], dtype=float
                )
    P = np.zeros((ne, ne), dtype=float)
    mean_wait_edge = np.zeros(ne, dtype=float)
    ones_cache = {b: np.ones(blocks[b].size, dtype=float) for b in range(n_obs)}
    for ei, (a, b) in enumerate(edges):
        v = entries[(a, b)]
        invQ = invQs[b]
        mean_wait_edge[ei] = float(v @ invQ @ ones_cache[b])
        for c in range(n_obs):
            f = (b, c)
            if f in eidx:
                val = float(v @ invQ @ exits[(b, c)])
                P[ei, eidx[f]] = max(val, 0.0)
    row_sums = P.sum(axis=1)
    if np.any(row_sums <= 0.0) or not np.all(np.isfinite(row_sums)):
        raise SemiMarkovError("embedded observed chain has an invalid transition row.")
    if not np.allclose(row_sums, 1.0, atol=1e-8):
        raise SemiMarkovError("embedded observed chain rows do not sum to one.")
    P /= row_sums[:, None]
    A = (P.T - np.eye(ne)).astype(float)
    A[-1, :] = 1.0
    rhs = np.zeros(ne, dtype=float)
    rhs[-1] = 1.0
    try:
        rho = np.linalg.solve(A, rhs)
    except np.linalg.LinAlgError as exc:
        raise SemiMarkovError(
            "could not solve stationary embedded distribution."
        ) from exc
    if np.any(rho < -1e-8) or not np.all(np.isfinite(rho)):
        raise SemiMarkovError("observed embedded chain is not ergodic (negative weight).")
    rho = np.clip(rho, 0.0, None)
    s = float(rho.sum())
    if s <= 0.0:
        raise SemiMarkovError("observed embedded chain is not ergodic.")
    rho /= s
    if np.max(np.abs(rho @ P - rho)) > 1e-7:
        raise SemiMarkovError("stationary embedded distribution residual is too large.")
    mean_wait = float(rho @ mean_wait_edge)
    if not np.isfinite(mean_wait) or mean_wait <= 0.0:
        raise SemiMarkovError("mean observed waiting time is not positive.")
    flux: dict[tuple[int, int], float] = {}
    for a, b in edges:
        idx_a, idx_b = blocks[a], blocks[b]
        flux[(a, b)] = float(
            np.sum(pi[idx_a, None] * W[np.ix_(idx_a, idx_b)])
        )
    observed_activity = float(sum(flux.values()))
    if observed_activity <= 0.0:
        raise SemiMarkovError("observed activity must be positive.")
    flux_weights = np.array([flux[e] / observed_activity for e in edges], dtype=float)
    if np.max(np.abs(flux_weights - rho)) > 1e-6:
        raise SemiMarkovError(
            "hidden flux weights do not match the stationary embedded edge chain."
        )
    return {
        "blocks": blocks,
        "adjacency": adjacency,
        "edges": edges,
        "edge_index": eidx,
        "entry": entries,
        "exit": exits,
        "Q": Qs,
        "invQ": invQs,
        "P": P,
        "edge_stationary": rho,
        "mean_wait_by_edge": mean_wait_edge,
        "mean_wait": mean_wait,
        "flux": flux,
        "flux_weights": flux_weights,
        "observed_activity": observed_activity,
        "stationary_hidden": pi,
        "n_edges": ne,
        "n_obs": n_obs,
    }


def observed_dissipation_report(W, mapping) -> dict:
    """Numerical report for Project A: observed rate, hidden sigma, residual, visibility.

    Wraps :func:`semimarkov_reduction` and :func:`observed_kl_rate_semimarkov`.
    Returns the full rate detail plus structural fluxes, the residual
    ``sigma_hidden - R_obs``, the visibility ratio ``kappa = R_obs / sigma_hidden``
    (``None`` when ``sigma_hidden`` is infinite) and boolean sanity flags.
    """
    detail = observed_kl_rate_semimarkov(W, mapping)
    red = semimarkov_reduction(W, mapping)
    sigma = float(detail["sigma_hidden"])
    rate = float(detail["rate"])
    residual = float(detail["residual"])
    tol = 1e-7 * max(1.0, abs(sigma)) if np.isfinite(sigma) else float("inf")
    kappa = (
        float(rate / sigma)
        if np.isfinite(sigma) and sigma > 1e-12 and np.isfinite(rate)
        else None
    )
    out = dict(detail)
    out.update(
        {
            "flux": red["flux"],
            "flux_weights": red["flux_weights"],
            "observed_activity": red["observed_activity"],
            "blocks": red["blocks"],
            "entry": red["entry"],
            "exit": red["exit"],
            "visibility_kappa": kappa,
            "data_processing_ok": bool(np.isfinite(sigma) and rate <= sigma + tol),
            "residual_nonnegative": bool(residual >= -tol),
        }
    )
    return out


def observed_kl_rate_semimarkov(W, mapping) -> dict:
    """Exact long-time observed-path KL rate for a block-observed CTMC.

    Returns a dictionary with ``rate`` (the exact relative-entropy rate between
    the forward and time-reversed observed processes), ``edge_kl_rate`` (the
    jump-chain/topological part ``R_edge``), ``timing_kl_rate`` (the
    waiting-time conditional part ``R_time = R_obs - R_edge``),
    ``timing_fraction``, ``observed_jump_rate``, ``mean_wait``, ``edge_states``,
    ``edge_stationary`` and diagnostics.
    """
    return _observed_kl_rate_detail(W, mapping)


def observed_rate_decomposition(W, mapping) -> dict:
    """Return the exact observed-rate hierarchy ``R_obs = R_edge + R_time``.

    ``R_edge`` is the relative-entropy rate of the embedded directed-edge
    Markov chain (per unit time); ``R_time`` is the nonnegative conditional
    waiting-time contribution. By the timing information inequality,
    ``0 <= R_edge <= R_obs <= sigma_hidden``.
    """
    detail = observed_kl_rate_semimarkov(W, mapping)
    return {
        "R_obs": float(detail["rate"]),
        "R_edge": float(detail["edge_kl_rate"]),
        "R_time": detail["timing_kl_rate"],
        "timing_fraction": detail["timing_fraction"],
        "sigma_hidden": float(detail["sigma_hidden"]),
        "mean_wait": float(detail["mean_wait"]),
        "observed_jump_rate": float(detail["observed_jump_rate"]),
    }


def observed_kl_rate(W, mapping) -> float:
    """Convenience scalar wrapper: exact observed-path KL rate."""
    return float(observed_kl_rate_semimarkov(W, mapping)["rate"])


__all__ = [
    "SemiMarkovError",
    "observed_dissipation_report",
    "observed_kl_rate",
    "observed_kl_rate_semimarkov",
    "observed_rate_decomposition",
    "semimarkov_reduction",
]

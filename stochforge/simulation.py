"""Stochastic simulation engine: Gillespie SSA with a numba-parallel ensemble core."""

from __future__ import annotations

from typing import Optional

import numpy as np
from numba import njit, prange

from .markov import validate_generator


# ---------------------------------------------------------------------------
# Thread-safe counter-based RNG (xorshift64*) usable inside numba prange
# ---------------------------------------------------------------------------
@njit(cache=True, inline="always")
def _next_u64(state):
    x = state
    x ^= x >> np.uint64(12)
    x ^= x << np.uint64(25)
    x ^= x >> np.uint64(27)
    val = x * np.uint64(2685821657736338717)
    return x, val


@njit(cache=True, inline="always")
def _uniform(state):
    state, val = _next_u64(state)
    u = (val >> np.uint64(11)) * (1.0 / 9007199254740992.0)
    if u <= 1e-300:
        u = 0.5
    return state, u


@njit(cache=True, inline="always")
def _seed_from(base_seed, traj):
    # splitmix64-style mixing of (base_seed, traj) into a nonzero uint64 state
    z = np.uint64(base_seed) * np.uint64(0x9E3779B97F4A7C15) + np.uint64(traj + 1) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    z = z ^ (z >> np.uint64(31))
    if z == np.uint64(0):
        z = np.uint64(0x9E3779B97F4A7C15)
    return z


@njit(cache=True, inline="always")
def _choose_next(W, s, a0, u):
    r = u * a0
    cum = 0.0
    n = W.shape[0]
    jnext = -1
    last = -1
    for j in range(n):
        if j != s:
            w = W[s, j]
            if w > 0.0:
                last = j
                cum += w
                if r <= cum:
                    jnext = j
                    break
    if jnext < 0:
        # Roundoff fallback: choose the last state with positive rate.
        jnext = last if last >= 0 else s
    return jnext


@njit(cache=True)
def _gillespie_path_nb(W, x0, t_max, seed, max_jumps):
    times = np.empty(max_jumps + 2, dtype=np.float64)
    states = np.empty(max_jumps + 2, dtype=np.int64)
    times[0] = 0.0
    states[0] = x0
    k = 0
    s = x0
    t = 0.0
    state = _seed_from(seed, 0)
    while k < max_jumps:
        a0 = -W[s, s]
        if a0 <= 0.0:
            break
        state, u1 = _uniform(state)
        state, u2 = _uniform(state)
        dt = -np.log(u1) / a0
        t_new = t + dt
        if t_new >= t_max:
            break
        j = _choose_next(W, s, a0, u2)
        t = t_new
        s = j
        k += 1
        times[k] = t
        states[k] = s
    # append final point at t_max with the last state
    k += 1
    times[k] = t_max
    states[k] = s
    return times[: k + 1], states[: k + 1]


def gillespie_trajectory(
    W,
    x0: int,
    t_max: float,
    seed: int = 0,
    max_jumps: Optional[int] = None,
) -> dict:
    """Exact stochastic trajectory of a CTMC by the Gillespie algorithm.

    Returns ``{"times": ..., "states": ...}``: a piecewise-constant path, with
    the final point appended at ``t_max``.
    """
    W = validate_generator(W)
    n = W.shape[0]
    if not (0 <= int(x0) < n):
        raise ValueError("x0 must be a valid state index.")
    if t_max <= 0:
        raise ValueError("t_max must be positive.")
    if max_jumps is None:
        max_rate = float(np.max(-np.diag(W)))
        max_jumps = int(3.0 * max_rate * t_max + 1000)
        max_jumps = min(max_jumps, 5_000_000)
    if int(max_jumps) < 0:
        raise ValueError("max_jumps must be non-negative.")
    try:
        from . import native as native_mod

        if native_mod.available():
            return native_mod.gillespie_path(W, int(x0), float(t_max), int(seed), int(max_jumps))
    except Exception:
        pass
    times, states = _gillespie_path_nb(W, int(x0), float(t_max), int(seed), int(max_jumps))
    return {"times": times, "states": states}


@njit(parallel=True, cache=True)
def _ensemble_stats_nb(W, x0s, t_max, seed, d):
    n_traj = x0s.shape[0]
    n = W.shape[0]
    occ = np.zeros((n_traj, n), dtype=np.float64)
    jumps = np.zeros(n_traj, dtype=np.int64)
    current = np.zeros(n_traj, dtype=np.float64)
    final_states = np.zeros(n_traj, dtype=np.int64)
    for tr in prange(n_traj):
        state = _seed_from(seed, tr)
        s = x0s[tr]
        t = 0.0
        nj = 0
        alive = True
        while alive:
            a0 = -W[s, s]
            if a0 <= 0.0:
                occ[tr, s] += t_max - t
                alive = False
            else:
                state, u1 = _uniform(state)
                state, u2 = _uniform(state)
                dt = -np.log(u1) / a0
                t_new = t + dt
                if t_new >= t_max:
                    occ[tr, s] += t_max - t
                    alive = False
                else:
                    occ[tr, s] += dt
                    j = _choose_next(W, s, a0, u2)
                    current[tr] += d[s, j]
                    nj += 1
                    t = t_new
                    s = j
        jumps[tr] = nj
        final_states[tr] = s
    return occ / t_max, jumps, current, final_states


def _summarize_ensemble(occ, jumps, current, final_states, n, t_max, n_traj) -> dict:
    occ_mean = occ.mean(axis=0)
    # Second moment via einsum is much faster than np.var(axis=0) for large (n_traj, n).
    occ_second = np.einsum("ij,ij->j", occ, occ) / n_traj
    occ_var = np.maximum(occ_second - occ_mean * occ_mean, 0.0)
    return {
        "occupation": occ,
        "occupation_mean": occ_mean,
        "occupation_var": occ_var,
        "jumps": jumps,
        "jump_rate_mean": float(jumps.mean() / t_max),
        "current": current,
        "current_mean": float(current.mean()),
        "current_var": float(current.var()),
        "final_states": final_states,
        "final_distribution": np.bincount(final_states, minlength=n) / n_traj,
        "n_traj": int(n_traj),
        "t_max": float(t_max),
    }


def gillespie_ensemble(
    W,
    x0,
    t_max: float,
    n_traj: int = 10_000,
    seed: int = 0,
    d: Optional[np.ndarray] = None,
    n_threads: int = 0,
) -> dict:
    """Simulate many independent trajectories in parallel.

    Uses the native C DLL (Win32 threads, ``n_threads=0`` means all cores)
    when available; otherwise falls back to numba ``prange``.

    Parameters
    ----------
    W : generator (rows sum to zero).
    x0 : int or probability vector: initial state or distribution.
    t_max : observation window ``[0, t_max]``.
    n_traj : number of trajectories.
    seed : base RNG seed (each trajectory gets an independent counter-based stream).
    d : optional current-increment matrix; ``J = sum_jumps d[from, to]`` per trajectory.
    n_threads : worker threads for the native engine (0 = auto).

    Returns
    -------
    dict with raw ``occupation`` fractions (n_traj, n), ``jumps`` (int, n_traj),
    ``current`` (n_traj,), ``final_states`` (n_traj,), and their means/variances.
    """
    W = validate_generator(W)
    n = W.shape[0]
    d_arr = np.zeros((n, n), dtype=float) if d is None else np.asarray(d, dtype=float)
    if d_arr.shape != (n, n):
        raise ValueError("d has incompatible shape.")
    if t_max <= 0:
        raise ValueError("t_max must be positive.")
    if int(n_traj) <= 0:
        raise ValueError("n_traj must be positive.")
    n_traj = int(n_traj)
    rng = np.random.default_rng(seed)
    if np.ndim(x0) == 0:
        i0 = int(x0)
        if not (0 <= i0 < n):
            raise ValueError("x0 must be a valid state index.")
        x0s = np.full(n_traj, i0, dtype=np.int64)
    else:
        p0 = np.asarray(x0, dtype=float)
        if p0.shape != (n,) or not np.all(np.isfinite(p0)) or np.any(p0 < 0.0) or p0.sum() <= 0.0:
            raise ValueError("x0 vector must be a non-negative distribution of length n.")
        p0 = p0 / p0.sum()
        x0s = rng.choice(n, size=n_traj, p=p0).astype(np.int64)

    native_used = False
    try:
        from . import native as native_mod

        if native_mod.available():
            raw = native_mod.gillespie_ensemble(
                W, x0s, float(t_max), int(seed), d_arr, n_threads=int(n_threads)
            )
            occ, jumps, current, final_states = (
                raw["occupation"], raw["jumps"], raw["current"], raw["final_states"]
            )
            native_used = True
    except Exception:
        native_used = False
    if not native_used:
        occ, jumps, current, final_states = _ensemble_stats_nb(
            W, x0s, float(t_max), int(seed), d_arr
        )
    out = _summarize_ensemble(occ, jumps, current, final_states, n, t_max, n_traj)
    out["native"] = native_used
    return out


@njit(parallel=True, cache=True)
def _first_passage_nb(W, x0s, target_mask, t_max, seed):
    n_traj = x0s.shape[0]
    tau = np.full(n_traj, np.nan, dtype=np.float64)
    hit = np.zeros(n_traj, dtype=np.bool_)
    for tr in prange(n_traj):
        state = _seed_from(seed, tr)
        s = x0s[tr]
        t = 0.0
        if target_mask[s]:
            tau[tr] = 0.0
            hit[tr] = True
        else:
            alive = True
            while alive:
                a0 = -W[s, s]
                if a0 <= 0.0:
                    alive = False
                else:
                    state, u1 = _uniform(state)
                    state, u2 = _uniform(state)
                    dt = -np.log(u1) / a0
                    t_new = t + dt
                    if t_new > t_max:
                        alive = False
                    else:
                        j = _choose_next(W, s, a0, u2)
                        t = t_new
                        s = j
                        if target_mask[s]:
                            tau[tr] = t
                            hit[tr] = True
                            alive = False
    return tau, hit


def first_passage_ensemble(
    W,
    x0,
    target,
    t_max: float,
    n_traj: int = 10_000,
    seed: int = 0,
    n_threads: int = 0,
) -> dict:
    """First-passage times into a target set of states (native threads or numba)."""
    W = validate_generator(W)
    n = W.shape[0]
    target = np.atleast_1d(np.asarray(target, dtype=int)).ravel()
    if target.size == 0:
        raise ValueError("target set must not be empty.")
    if np.any((target < 0) | (target >= n)):
        raise ValueError("target state index out of range.")
    mask = np.zeros(n, dtype=np.bool_)
    mask[target] = True
    if t_max < 0:
        raise ValueError("t_max must be non-negative.")
    if int(n_traj) <= 0:
        raise ValueError("n_traj must be positive.")
    n_traj = int(n_traj)
    rng = np.random.default_rng(seed)
    if np.ndim(x0) == 0:
        i0 = int(x0)
        if not (0 <= i0 < n):
            raise ValueError("x0 must be a valid state index.")
        x0s = np.full(n_traj, i0, dtype=np.int64)
    else:
        p0 = np.asarray(x0, dtype=float)
        if p0.shape != (n,) or not np.all(np.isfinite(p0)) or np.any(p0 < 0.0) or p0.sum() <= 0.0:
            raise ValueError("x0 vector must be a non-negative distribution of length n.")
        p0 = p0 / p0.sum()
        x0s = rng.choice(n, size=n_traj, p=p0).astype(np.int64)

    native_used = False
    tau = hit = None
    try:
        from . import native as native_mod

        if native_mod.available():
            raw = native_mod.first_passage_ensemble(
                W, x0s, mask, float(t_max), int(seed), n_threads=int(n_threads)
            )
            tau, hit = raw["tau"], raw["hit"]
            native_used = True
    except Exception:
        native_used = False
    if not native_used:
        tau, hit = _first_passage_nb(W, x0s, mask, float(t_max), int(seed))
    valid = tau[hit]
    return {
        "tau": tau,
        "hit": hit,
        "hit_fraction": float(hit.mean()),
        "mean_time": float(valid.mean()) if valid.size else float("nan"),
        "std_time": float(valid.std()) if valid.size else float("nan"),
        "median_time": float(np.median(valid)) if valid.size else float("nan"),
        "t_max": float(t_max),
        "n_traj": int(n_traj),
        "native": native_used,
    }

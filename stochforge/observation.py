"""Partial-observation models and observed-path utilities.

Conventions
-----------
* Microstate space has ``n_micro`` states, observed space ``n_obs`` states.
* ``ObservationModel.emission[o, i] = P(observe o | microstate i)`` has shape
  ``(n_obs, n_micro)`` and columns summing to one.  For deterministic
  observations it is a 0/1 matrix with exactly one 1 per column.
* Observed marginal of a microstate distribution ``p`` is ``emission @ p``.
* A *strongly lumpable* deterministic observation turns a micro-CTMC ``W`` into
  an exact Markov chain on the observed states:
  ``sum_{j in block b} W[i, j]`` is independent of ``i`` in block ``a``.
  For non-lumpable observations the observed process is generally non-Markov;
  :func:`coarse_grained_generator` returns only a stationary-weighted average.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from .markov import stationary_distribution, validate_generator


class ObservationError(ValueError):
    """Raised for invalid observation models or non-lumpable requests."""


def _as_mapping(mapping, n_micro: Optional[int] = None) -> tuple[np.ndarray, int]:
    m = np.asarray(mapping)
    if m.ndim != 1 or m.size == 0:
        raise ObservationError("mapping must be a non-empty 1-D array.")
    if not np.issubdtype(m.dtype, np.integer):
        if np.all(np.equal(np.mod(m, 1), 0)):
            m = m.astype(np.int64)
        else:
            raise ObservationError("mapping must contain integer labels.")
    m = m.astype(np.int64, copy=True)
    if n_micro is not None and m.size != int(n_micro):
        raise ObservationError("mapping length does not match n_micro.")
    if np.any(m < 0):
        raise ObservationError("mapping labels must be non-negative.")
    uniq = np.unique(m)
    if uniq.size == 0 or uniq[0] != 0 or uniq[-1] != uniq.size - 1 or np.any(np.diff(uniq) != 1):
        raise ObservationError("mapping labels must be contiguous 0..n_obs-1 and all used.")
    return m, int(uniq.size)


@dataclass(frozen=True)
class ObservationModel:
    """Observation channel from microstates to observed states."""

    emission: np.ndarray  # (n_obs, n_micro)

    def __post_init__(self) -> None:
        E = np.array(self.emission, dtype=float, copy=True)
        if E.ndim != 2 or E.shape[0] == 0 or E.shape[1] == 0:
            raise ObservationError("emission must be a non-empty 2-D array (n_obs, n_micro).")
        if not np.all(np.isfinite(E)):
            raise ObservationError("emission probabilities must be finite.")
        if np.any(E < -1e-12):
            raise ObservationError("emission probabilities must be non-negative.")
        E = np.clip(E, 0.0, None)
        col = E.sum(axis=0)
        if not np.allclose(col, 1.0, atol=1e-8):
            raise ObservationError("columns of emission must sum to one (one outcome per microstate).")
        E /= col[None, :]
        E.setflags(write=False)
        object.__setattr__(self, "emission", E)

    # ------------------------------------------------------------------
    # constructors
    # ------------------------------------------------------------------
    @classmethod
    def from_mapping(cls, mapping, n_micro: Optional[int] = None) -> "ObservationModel":
        """Deterministic observation given microstate -> observed-label array."""
        m, n_obs = _as_mapping(mapping, n_micro)
        E = np.zeros((n_obs, m.size), dtype=float)
        E[m, np.arange(m.size)] = 1.0
        return cls(E)

    @classmethod
    def from_emission(cls, emission) -> "ObservationModel":
        return cls(np.asarray(emission, dtype=float))

    @classmethod
    def trivial(cls, n: int) -> "ObservationModel":
        """Fully observed chain (identity channel)."""
        if n <= 0:
            raise ObservationError("n must be positive.")
        return cls.from_mapping(np.arange(n))

    # ------------------------------------------------------------------
    # basic properties and maps
    # ------------------------------------------------------------------
    @property
    def n_obs(self) -> int:
        return int(self.emission.shape[0])

    @property
    def n_micro(self) -> int:
        return int(self.emission.shape[1])

    @property
    def is_deterministic(self) -> bool:
        E = self.emission
        return bool(np.all((E == 0.0) | (E == 1.0)) and np.all(E.sum(axis=0) == 1.0))

    @property
    def mapping(self) -> np.ndarray:
        """Microstate -> observed label for deterministic channels."""
        if not self.is_deterministic:
            raise ObservationError("mapping is defined only for deterministic observations.")
        out = np.argmax(self.emission, axis=0).astype(np.int64)
        out.setflags(write=False)
        return out

    def copy(self) -> "ObservationModel":
        return ObservationModel(self.emission.copy())

    def project_states(self, micro_states) -> np.ndarray:
        """Deterministic projection of an integer microstate (array)."""
        if not self.is_deterministic:
            raise ObservationError("project_states requires a deterministic observation.")
        arr = np.asarray(micro_states, dtype=np.int64)
        if np.any(arr < 0) or np.any(arr >= self.n_micro):
            raise ObservationError("microstate index out of range.")
        return self.mapping[arr]

    def sample_observed_micro(self, micro_states, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Sample observed labels for an array of microstates (with the channel)."""
        arr = np.asarray(micro_states, dtype=np.int64)
        if np.any(arr < 0) or np.any(arr >= self.n_micro):
            raise ObservationError("microstate index out of range.")
        if self.is_deterministic:
            return self.mapping[arr]
        rng = np.random.default_rng() if rng is None else rng
        flat = arr.ravel()
        u = rng.random(flat.size)
        cdf = np.cumsum(self.emission[:, flat], axis=0)
        # first observed label whose cumulative probability is strictly above u
        # (strict > avoids selecting a zero-probability label when u == 0)
        obs = np.argmax(cdf > u[None, :], axis=0).astype(np.int64)
        return obs.reshape(arr.shape)

    def project_distribution(self, p) -> np.ndarray:
        """Observed marginal ``emission @ p`` of a microstate distribution."""
        p = np.asarray(p, dtype=float)
        if p.ndim != 1 or p.shape[0] != self.n_micro:
            raise ObservationError("p must be a vector of length n_micro.")
        q = self.emission @ p
        q = np.clip(q, 0.0, None)
        s = q.sum()
        if not (np.isfinite(s) and s > 0.0):
            raise ObservationError("projected distribution has zero or non-finite mass.")
        return q / s

    def project_distributions(self, P) -> np.ndarray:
        """Project rows of a ``(k, n_micro)`` array of distributions."""
        P = np.asarray(P, dtype=float)
        if P.ndim != 2 or P.shape[1] != self.n_micro:
            raise ObservationError("P must have shape (k, n_micro).")
        Q = P @ self.emission.T
        Q = np.clip(Q, 0.0, None)
        Q /= Q.sum(axis=1, keepdims=True)
        return Q

    def posterior_given_obs(self, p, observed: int) -> np.ndarray:
        """Microstate posterior ``P(i | observed)`` given prior ``p``."""
        p = np.asarray(p, dtype=float)
        if p.shape != (self.n_micro,):
            raise ObservationError("p must be a vector of length n_micro.")
        o = int(observed)
        if not (0 <= o < self.n_obs):
            raise ObservationError("observed index out of range.")
        w = self.emission[o] * p
        s = float(w.sum())
        if s <= 0.0 or not np.isfinite(s):
            raise ObservationError("observation has zero probability under p.")
        return w / s

    def then(self, outer: "ObservationModel") -> "ObservationModel":
        """Compose with a channel taking this model's observed states as microstates."""
        if not isinstance(outer, ObservationModel):
            raise ObservationError("outer must be an ObservationModel.")
        if outer.n_micro != self.n_obs:
            raise ObservationError("outer.n_micro must equal self.n_obs.")
        return ObservationModel(outer.emission @ self.emission)


# ---------------------------------------------------------------------------
# Lumpability and coarse-grained generators
# ---------------------------------------------------------------------------
def _require_deterministic(model: ObservationModel) -> np.ndarray:
    if not isinstance(model, ObservationModel):
        raise ObservationError("model must be an ObservationModel.")
    if not model.is_deterministic:
        raise ObservationError("lumpability is implemented for deterministic observations.")
    return model.mapping


def block_rate_matrix(W, model: ObservationModel) -> np.ndarray:
    """Return ``B[i, b] = sum_{j in block b} W[i, j]`` of shape ``(n_micro, n_obs)``."""
    W = validate_generator(W)
    mapping = _require_deterministic(model)
    if W.shape[0] != model.n_micro:
        raise ObservationError("W size does not match model.n_micro.")
    B = np.zeros((model.n_micro, model.n_obs), dtype=float)
    for o in range(model.n_obs):
        idx = np.flatnonzero(mapping == o)
        if idx.size:
            B[:, o] = W[:, idx].sum(axis=1)
    return B


def lumpability_error(W, model: ObservationModel) -> float:
    """Maximum deviation of block-out-rates from being constant inside each block.

    Zero means the deterministic observation is strongly lumpable.
    """
    W = validate_generator(W)
    mapping = _require_deterministic(model)
    if W.shape[0] != model.n_micro:
        raise ObservationError("W size does not match model.n_micro.")
    B = block_rate_matrix(W, model)
    err = 0.0
    for o in range(model.n_obs):
        idx = np.flatnonzero(mapping == o)
        if idx.size <= 1:
            continue
        spread = np.max(B[idx, :], axis=0) - np.min(B[idx, :], axis=0)
        err = max(err, float(np.max(spread)) if spread.size else 0.0)
    return err


def is_strongly_lumpable(W, model: ObservationModel, tol: float = 1e-10) -> bool:
    W = validate_generator(W)
    scale = max(1.0, float(np.max(np.abs(W))))
    return bool(lumpability_error(W, model) <= tol * scale)


def lumped_generator(W, model: ObservationModel, tol: float = 1e-9) -> np.ndarray:
    """Exact generator on observed blocks if the observation is strongly lumpable.

    Raises :class:`ObservationError` otherwise; see :func:`coarse_grained_generator`
    for a (non-exact) stationary-weighted average.
    """
    W = validate_generator(W)
    mapping = _require_deterministic(model)
    if W.shape[0] != model.n_micro:
        raise ObservationError("W size does not match model.n_micro.")
    B = block_rate_matrix(W, model)
    scale = max(1.0, float(np.max(np.abs(W))))
    for o in range(model.n_obs):
        idx = np.flatnonzero(mapping == o)
        if idx.size == 0:
            raise ObservationError("empty observed block.")
        ref = B[idx[0], :]
        if np.max(np.abs(B[idx, :] - ref[None, :])) > tol * scale:
            raise ObservationError("Chain is not strongly lumpable for this observation model.")
    W_obs = np.empty((model.n_obs, model.n_obs), dtype=float)
    for o in range(model.n_obs):
        idx = np.flatnonzero(mapping == o)
        W_obs[o, :] = B[idx[0], :]
    # Off-diagonal rates must be non-negative; the diagonal is fixed by row sums.
    off = ~np.eye(model.n_obs, dtype=bool)
    np.fill_diagonal(W_obs, 0.0)
    if np.any(W_obs[off] < -1e-10 * scale):
        raise ObservationError("Negative observed rates after lumping.")
    W_obs[off] = np.clip(W_obs[off], 0.0, None)
    np.fill_diagonal(W_obs, -W_obs.sum(axis=1))
    return W_obs


def coarse_grained_generator(
    W, model: ObservationModel, pi: Optional[np.ndarray] = None
) -> np.ndarray:
    """Stationary-weighted averaged generator on observed blocks.

    For strongly lumpable observations it equals :func:`lumped_generator`.
    Otherwise it is only an effective Markov approximation and is *not* an exact
    generator of the observed non-Markov process.
    """
    W = validate_generator(W)
    mapping = _require_deterministic(model)
    n = W.shape[0]
    if n != model.n_micro:
        raise ObservationError("W size does not match model.n_micro.")
    if pi is None:
        pi = stationary_distribution(W)
    pi = np.asarray(pi, dtype=float)
    if pi.shape != (n,):
        raise ObservationError("pi has incompatible shape.")
    B = block_rate_matrix(W, model)
    W_obs = np.zeros((model.n_obs, model.n_obs), dtype=float)
    for o in range(model.n_obs):
        idx = np.flatnonzero(mapping == o)
        mass = float(pi[idx].sum())
        if mass <= 0.0:
            # empty/zero-mass block: keep zero row (may be non-ergodic numerically)
            continue
        W_obs[o, :] = (pi[idx] @ B[idx, :]) / mass
    np.fill_diagonal(W_obs, 0.0)
    W_obs = np.clip(W_obs, 0.0, None)
    np.fill_diagonal(W_obs, -W_obs.sum(axis=1))
    return W_obs


def projected_stationary(
    W, model: ObservationModel, pi: Optional[np.ndarray] = None
) -> np.ndarray:
    """Stationary distribution of the observed marginal."""
    W = validate_generator(W)
    if pi is None:
        pi = stationary_distribution(W)
    return model.project_distribution(pi)


# ---------------------------------------------------------------------------
# Observed trajectories and waiting times
# ---------------------------------------------------------------------------
def compress_path(times, states, model: Optional[ObservationModel] = None) -> dict:
    """Project a piecewise-constant microstate path and merge equal observations.

    Parameters
    ----------
    times : increasing array of jump times, with the last entry being the end
        of the observation window.
    states : microstate indices (array of length ``len(times)``).
    model : observation model; if ``None`` the states are assumed observed.

    Returns
    -------
    dict with:
        ``states``      observed state at each observed change;
        ``times``       time of each observed change (first entry is times[0]);
        ``durations``   time spent in each observed state until next change/end;
        ``counts``      ``(n_obs, n_obs)`` matrix of observed transitions;
        ``n_obs``       number of observed states (if known) or model.n_obs;
        ``t_end``       last time.
    """
    times = np.asarray(times, dtype=float)
    states = np.asarray(states, dtype=np.int64)
    if times.ndim != 1 or states.ndim != 1 or times.size != states.size or times.size == 0:
        raise ObservationError("times and states must be non-empty 1-D arrays of equal length.")
    if np.any(np.diff(times) < -1e-15):
        raise ObservationError("times must be non-decreasing.")
    if model is not None:
        if not isinstance(model, ObservationModel):
            raise ObservationError("model must be an ObservationModel.")
        if not model.is_deterministic:
            raise ObservationError("compress_path requires a deterministic observation model.")
        obs = model.project_states(states)
        n_obs = model.n_obs
    else:
        obs = states
        if np.any(obs < 0):
            raise ObservationError("observed states must be non-negative.")
        n_obs = int(np.max(obs)) + 1
    # indices where the observed state changes (including the first point)
    change = np.empty(obs.size, dtype=bool)
    change[0] = True
    change[1:] = obs[1:] != obs[:-1]
    idx = np.flatnonzero(change)
    st = obs[idx].astype(np.int64)
    tt = times[idx].astype(float)
    t_end = float(times[-1])
    ends = np.empty_like(tt)
    ends[:-1] = tt[1:]
    ends[-1] = t_end
    durations = ends - tt
    counts = np.zeros((n_obs, n_obs), dtype=np.int64)
    if st.size > 1:
        np.add.at(counts, (st[:-1], st[1:]), 1)
    return {
        "states": st,
        "times": tt,
        "durations": durations,
        "counts": counts,
        "n_obs": int(n_obs),
        "t_end": t_end,
    }


def waiting_times(compressed: dict, include_censored: bool = False) -> dict:
    """Waiting times of observed sojourns grouped by the observed transition.

    Each completed sojourn ``(a, duration)`` followed by a transition to ``b``
    contributes ``duration`` to ``result[(a, b)]``.  With ``include_censored``
    the final sojourn(s) (no subsequent transition) are stored under
    ``result[("censored", a)]``.
    """
    st = np.asarray(compressed["states"], dtype=np.int64)
    dur = np.asarray(compressed["durations"], dtype=float)
    if st.shape != dur.shape or st.ndim != 1:
        raise ObservationError("compressed must contain 1-D states and durations of equal length.")
    out: dict = {}
    if st.size == 0:
        return out
    for k in range(st.size - 1):
        key = (int(st[k]), int(st[k + 1]))
        out.setdefault(key, []).append(float(dur[k]))
    if include_censored:
        out.setdefault(("censored", int(st[-1])), []).append(float(dur[-1]))
    return {k: np.asarray(v, dtype=float) for k, v in out.items()}


def observed_transition_list(compressed: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(from_states, to_states, jump_times)`` of observed transitions."""
    st = np.asarray(compressed["states"], dtype=np.int64)
    tt = np.asarray(compressed["times"], dtype=float)
    if st.size <= 1:
        return st[:0], st[:0], tt[:0]
    return st[:-1], st[1:], tt[1:]


def empirical_occupation(compressed: dict, n_obs: Optional[int] = None) -> np.ndarray:
    """Fraction of time spent in each observed state over the sampled window."""
    st = np.asarray(compressed["states"], dtype=np.int64)
    dur = np.asarray(compressed["durations"], dtype=float)
    if n_obs is None:
        n_obs = int(compressed.get("n_obs", int(st.max()) + 1 if st.size else 0))
    out = np.zeros(int(n_obs), dtype=float)
    if st.size:
        np.add.at(out, st, dur)
    total = float(dur.sum())
    if total <= 0.0:
        raise ObservationError("observation window has zero duration.")
    return out / total


def simulate_observation(
    W,
    model: ObservationModel,
    x0: int,
    t_max: float,
    seed: int = 0,
    max_jumps: Optional[int] = None,
) -> dict:
    """Simulate a micro-CTMC path and return raw + compressed observed paths."""
    from .simulation import gillespie_trajectory

    W = validate_generator(W)
    if W.shape[0] != model.n_micro:
        raise ObservationError("W size does not match model.n_micro.")
    raw = gillespie_trajectory(W, int(x0), float(t_max), seed=int(seed), max_jumps=max_jumps)
    obs_raw = model.sample_observed_micro(raw["states"], rng=np.random.default_rng(int(seed) + 104729))
    comp = compress_path(raw["times"], obs_raw)
    return {
        "times": raw["times"],
        "micro_states": raw["states"],
        "observed_states": obs_raw,
        "compressed": comp,
        "model": model,
        "t_max": float(t_max),
    }


__all__ = [
    "ObservationError",
    "ObservationModel",
    "block_rate_matrix",
    "lumpability_error",
    "is_strongly_lumpable",
    "lumped_generator",
    "coarse_grained_generator",
    "projected_stationary",
    "compress_path",
    "waiting_times",
    "observed_transition_list",
    "empirical_occupation",
    "simulate_observation",
]

"""Hidden Markov models (discrete time): forward, forward-backward, sampling.

Convention
----------
* ``P[i, j] = P(hidden_{t+1} = j | hidden_t = i)`` -- row-stochastic ``(n, n)``.
* ``E[o, i] = P(observation = o | hidden = i)`` -- ``(n_obs, n_hidden)`` with
  columns summing to one.  This is the same layout as
  :attr:`stochforge.observation.ObservationModel.emission`.
* ``pi`` is the initial hidden distribution (row vector).
* Scaled forward variables ``alpha[t]`` are the filtering distributions
  ``P(hidden_t | observations_{0..t})``; ``scales[t]`` are their normalisation
  constants, so ``log_likelihood = sum(log(scales))``.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

from .discrete import validate_transition_matrix


class HiddenMarkovError(ValueError):
    """Raised for invalid HMM inputs."""


def validate_emission(E, n_hidden: int) -> np.ndarray:
    """Validate emission matrix ``E[o, i]`` of shape ``(n_obs, n_hidden)``."""
    E = np.array(E, dtype=float, copy=True)
    if E.ndim != 2 or E.shape[1] != int(n_hidden) or E.shape[0] == 0:
        raise HiddenMarkovError("E must have shape (n_obs, n_hidden).")
    if not np.all(np.isfinite(E)) or np.any(E < -1e-12):
        raise HiddenMarkovError("Emission probabilities must be finite and non-negative.")
    E = np.clip(E, 0.0, None)
    col = E.sum(axis=0)
    if not np.allclose(col, 1.0, atol=1e-8):
        raise HiddenMarkovError("Columns of E must sum to one for every hidden state.")
    E /= col[None, :]
    return E


def validate_initial(pi, n_hidden: int) -> np.ndarray:
    pi = np.asarray(pi, dtype=float)
    if pi.ndim != 1 or pi.shape[0] != int(n_hidden):
        raise HiddenMarkovError("pi must be a vector of length n_hidden.")
    if not np.all(np.isfinite(pi)) or np.any(pi < -1e-12):
        raise HiddenMarkovError("Initial distribution must be finite and non-negative.")
    pi = np.clip(pi, 0.0, None)
    s = float(pi.sum())
    if s <= 0.0:
        raise HiddenMarkovError("Initial distribution has zero mass.")
    return pi / s


def validate_observations(observations, n_obs: int) -> np.ndarray:
    obs = np.asarray(observations)
    if obs.ndim != 1:
        raise HiddenMarkovError("observations must be a 1-D integer sequence.")
    if obs.size == 0:
        return np.zeros(0, dtype=np.int64)
    if not np.issubdtype(obs.dtype, np.integer):
        if np.all(np.equal(np.mod(obs, 1), 0)):
            obs = obs.astype(np.int64)
        else:
            raise HiddenMarkovError("observations must be integers.")
    obs = obs.astype(np.int64, copy=False)
    if np.any(obs < 0) or np.any(obs >= int(n_obs)):
        raise HiddenMarkovError("observation index out of range.")
    return obs


def hmm_forward(P, E, pi, observations) -> dict:
    """Scaled forward algorithm for one observation sequence.

    Returns ``{"log_likelihood", "alpha", "scales", "n_hidden", "n_obs"}``.
    """
    P = validate_transition_matrix(P)
    n = P.shape[0]
    E = validate_emission(E, n)
    pi = validate_initial(pi, n)
    obs = validate_observations(observations, E.shape[0])
    T = obs.size
    alpha_out = np.zeros((T, n), dtype=float)
    scales = np.zeros(T, dtype=float)
    if T == 0:
        return {
            "log_likelihood": 0.0,
            "alpha": alpha_out,
            "scales": scales,
            "n_hidden": n,
            "n_obs": int(E.shape[0]),
        }
    # t = 0: emission from the initial hidden distribution (no transition yet)
    alpha = pi * E[obs[0]]
    c = float(alpha.sum())
    if not np.isfinite(c) or c <= 0.0:
        return {
            "log_likelihood": float("-inf"),
            "alpha": alpha_out[:0],
            "scales": scales[:0],
            "n_hidden": n,
            "n_obs": int(E.shape[0]),
        }
    alpha /= c
    loglik = float(np.log(c))
    alpha_out[0] = alpha
    scales[0] = c
    for t in range(1, T):
        pred = alpha @ P
        alpha = pred * E[obs[t]]
        c = float(alpha.sum())
        if not np.isfinite(c) or c <= 0.0:
            return {
                "log_likelihood": float("-inf"),
                "alpha": alpha_out[:t],
                "scales": scales[:t],
                "n_hidden": n,
                "n_obs": int(E.shape[0]),
            }
        alpha /= c
        loglik += float(np.log(c))
        alpha_out[t] = alpha
        scales[t] = c
    return {
        "log_likelihood": float(loglik),
        "alpha": alpha_out,
        "scales": scales,
        "n_hidden": n,
        "n_obs": int(E.shape[0]),
    }


def hmm_backward(P, E, observations, scales) -> np.ndarray:
    """Scaled backward variables consistent with :func:`hmm_forward` scales."""
    P = validate_transition_matrix(P)
    n = P.shape[0]
    E = validate_emission(E, n)
    obs = validate_observations(observations, E.shape[0])
    scales = np.asarray(scales, dtype=float)
    T = obs.size
    if scales.shape != (T,):
        raise HiddenMarkovError("scales must have length equal to the observation sequence.")
    beta_out = np.zeros((T, n), dtype=float)
    if T == 0:
        return beta_out
    beta = np.ones(n, dtype=float)
    beta_out[T - 1] = beta
    for t in range(T - 2, -1, -1):
        c_next = scales[t + 1]
        if not np.isfinite(c_next) or c_next <= 0.0:
            raise HiddenMarkovError("invalid scaling constant in backward pass.")
        beta = (P @ (E[obs[t + 1]] * beta)) / c_next
        beta_out[t] = beta
    return beta_out


def hmm_forward_backward(P, E, pi, observations) -> dict:
    """Forward-backward smoother: filtering, smoothing and posterior marginals."""
    fwd = hmm_forward(P, E, pi, observations)
    alpha = fwd["alpha"]
    scales = fwd["scales"]
    if fwd["log_likelihood"] == float("-inf"):
        return {
            "log_likelihood": float("-inf"),
            "alpha": alpha,
            "beta": np.zeros_like(alpha),
            "gamma": np.zeros_like(alpha),
            "scales": scales,
        }
    beta = hmm_backward(P, E, observations, scales)
    gamma = alpha * beta
    row = gamma.sum(axis=1)
    if np.any(row <= 0.0) or not np.all(np.isfinite(row)):
        raise HiddenMarkovError("posterior normalisation failed.")
    gamma = gamma / row[:, None]
    return {
        "log_likelihood": fwd["log_likelihood"],
        "alpha": alpha,
        "beta": beta,
        "gamma": gamma,
        "scales": scales,
    }


def hmm_sample(P, E, pi, n_steps: int, seed: int = 0) -> dict:
    """Sample a hidden path and observations from the HMM."""
    P = validate_transition_matrix(P)
    n = P.shape[0]
    E = validate_emission(E, n)
    pi = validate_initial(pi, n)
    if int(n_steps) < 0:
        raise HiddenMarkovError("n_steps must be non-negative.")
    rng = np.random.default_rng(int(seed))
    T = int(n_steps)
    hidden = np.empty(T, dtype=np.int64)
    obs = np.empty(T, dtype=np.int64)
    if T == 0:
        return {"hidden": hidden, "observations": obs, "log_likelihood": 0.0}
    hidden[0] = int(rng.choice(n, p=pi))
    for t in range(1, T):
        hidden[t] = int(rng.choice(n, p=P[hidden[t - 1]]))
    cdf = np.cumsum(E, axis=0)
    u = rng.random(T)
    for t in range(T):
        obs[t] = int(np.argmax(cdf[:, hidden[t]] > u[t]))
    return {"hidden": hidden, "observations": obs, "log_likelihood": 0.0}


def hmm_forward_batch(
    P,
    E,
    pi,
    sequences: Sequence[Sequence[int]],
    use_native: bool = True,
    n_threads: int = 0,
) -> dict:
    """Log-likelihoods of many observation sequences.

    Uses the native C/OpenMP-style Win32-thread kernel when the DLL is
    available and ``use_native`` is true; otherwise falls back to the Python
    forward algorithm.
    """
    P = validate_transition_matrix(P)
    n = P.shape[0]
    E = validate_emission(E, n)
    pi = validate_initial(pi, n)
    n_obs = int(E.shape[0])
    seqs = [validate_observations(s, n_obs) for s in sequences]
    native_used = False
    loglik = None
    if use_native:
        try:
            from . import native as native_mod

            if native_mod.available():
                loglik = native_mod.hmm_forward_batch(
                    P, E, pi, seqs, n_threads=int(n_threads)
                )
                native_used = True
        except Exception:
            native_used = False
    if not native_used:
        loglik = np.array(
            [hmm_forward(P, E, pi, s)["log_likelihood"] for s in seqs], dtype=float
        )
    return {
        "log_likelihood": np.asarray(loglik, dtype=float),
        "native": native_used,
        "n_sequences": len(seqs),
    }


__all__ = [
    "HiddenMarkovError",
    "validate_emission",
    "validate_initial",
    "validate_observations",
    "hmm_forward",
    "hmm_backward",
    "hmm_forward_backward",
    "hmm_sample",
    "hmm_forward_batch",
]

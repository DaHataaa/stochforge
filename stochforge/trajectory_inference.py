"""Observed-trajectory irreversibility bounds for hidden Markov models.

For a stationary hidden Markov model with transition matrix ``P``, emission
matrix ``E[o, i] = P(obs=o | hidden=i)`` and stationary hidden distribution
``pi`` the time-reversed hidden chain has

    P^R[i, j] = pi[j] * P[j, i] / pi[i].

For an observed sequence ``o_{1:T}`` let

    R(o) = log P_fwd(o) - log P_rev(o),

where ``P_rev`` is the likelihood under the time-reversed HMM with the same
emission matrix.  By the data-processing inequality

    E[R(o)] / (T - 1) <= sigma_hidden(P),

where ``sigma_hidden(P)`` is the hidden entropy production per step
(:func:`stochforge.discrete.dtmc_entropy_production`).  The finite-T ratio is
therefore an unbiased-type estimator of a guaranteed lower bound; a one-sided
bootstrap quantile gives a lower confidence bound suitable for inference.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np

from .discrete import dtmc_stationary, validate_transition_matrix
from .hidden import (
    HiddenMarkovError,
    hmm_forward_batch,
    validate_emission,
    validate_initial,
    validate_observations,
)
from .markov import MarkovChainError


class TrajectoryInferenceError(ValueError):
    """Raised for invalid HMM/observation inputs to trajectory inference."""


def _stationary_or_raise(P):
    try:
        return dtmc_stationary(P)
    except (MarkovChainError, ValueError) as exc:
        raise TrajectoryInferenceError("could not determine a unique stationary distribution.") from exc


def _prepare_hmm(P, E, pi=None, require_stationary: bool = True):
    try:
        P = validate_transition_matrix(P)
        n = P.shape[0]
        E = validate_emission(E, n)
        if pi is None:
            pi = _stationary_or_raise(P)
        else:
            pi = validate_initial(pi, n)
    except TrajectoryInferenceError:
        raise
    except (HiddenMarkovError, MarkovChainError, ValueError) as exc:
        raise TrajectoryInferenceError(str(exc)) from exc
    if require_stationary:
        if not np.allclose(pi @ P, pi, atol=1e-8, rtol=1e-7):
            raise TrajectoryInferenceError(
                "pi must be stationary for the hidden transition matrix P "
                "to define the time-reversed process."
            )
        if np.any(pi <= 0.0):
            raise TrajectoryInferenceError(
                "The stationary hidden distribution must be strictly positive."
            )
    return P, E, pi


def reverse_markov_chain(P, pi=None) -> dict:
    """Time-reversed hidden transition matrix and stationary distribution.

    Returns ``{"P_rev", "P", "pi"}``.  The emission matrix is unchanged under
    time reversal (observations are emitted at sites, not on transitions).
    """
    P = validate_transition_matrix(P)
    n = P.shape[0]
    if pi is None:
        pi = _stationary_or_raise(P)
    else:
        pi = validate_initial(pi, n)
        if not np.allclose(pi @ P, pi, atol=1e-8, rtol=1e-7):
            raise TrajectoryInferenceError("pi must be stationary for P.")
    if np.any(pi <= 0.0):
        raise TrajectoryInferenceError("pi must be strictly positive for time reversal.")
    P_rev = (pi[None, :] * P.T) / pi[:, None]
    # Symmetric numerical hygiene.
    P_rev = np.clip(P_rev, 0.0, None)
    P_rev /= P_rev.sum(axis=1, keepdims=True)
    return {"P_rev": P_rev, "P": P, "pi": pi}


def deterministic_emission(mapping, n_hidden: Optional[int] = None) -> np.ndarray:
    """One-hot emission matrix ``E[o, i]`` from a hidden->observed mapping."""
    m = np.asarray(mapping)
    if m.ndim != 1 or m.size == 0:
        raise TrajectoryInferenceError("mapping must be a non-empty 1-D integer array.")
    if n_hidden is not None and m.size != int(n_hidden):
        raise TrajectoryInferenceError("mapping length must equal n_hidden.")
    if not np.issubdtype(m.dtype, np.integer):
        if not np.all(np.equal(np.mod(m, 1), 0)):
            raise TrajectoryInferenceError("mapping must contain integers.")
        m = m.astype(np.int64)
    m = m.astype(np.int64, copy=False)
    if np.any(m < 0):
        raise TrajectoryInferenceError("mapping labels must be non-negative.")
    uniq = np.unique(m)
    if uniq[0] != 0 or uniq[-1] != uniq.size - 1 or np.any(np.diff(uniq) != 1):
        raise TrajectoryInferenceError("mapping labels must be contiguous 0..n_obs-1.")
    n_obs = int(uniq.size)
    E = np.zeros((n_obs, m.size), dtype=float)
    E[m, np.arange(m.size)] = 1.0
    return E


def sample_hmm_sequences(
    P,
    E,
    pi,
    T: int,
    n_sequences: int,
    seed: int = 0,
    return_hidden: bool = False,
) -> dict:
    """Vectorised sampling of ``n_sequences`` observed sequences of length ``T``.

    Returns ``{"observations": (n_sequences, T) int64}`` and, if
    ``return_hidden=True``, ``"hidden": (n_sequences, T) int64``.
    """
    P, E, pi = _prepare_hmm(P, E, pi, require_stationary=False)
    T = int(T)
    n_sequences = int(n_sequences)
    if T < 0 or n_sequences < 0:
        raise TrajectoryInferenceError("T and n_sequences must be non-negative.")
    rng = np.random.default_rng(int(seed))
    hidden = np.empty((n_sequences, T), dtype=np.int64)
    obs = np.empty((n_sequences, T), dtype=np.int64)
    if T == 0 or n_sequences == 0:
        out = {"observations": obs, "n_sequences": n_sequences, "T": T}
        if return_hidden:
            out["hidden"] = hidden
        return out
    cdf_P = np.cumsum(P, axis=1)
    cdf_P[:, -1] = 1.0
    cdf_pi = np.cumsum(pi)
    cdf_pi[-1] = 1.0
    u0 = rng.random(n_sequences)
    hidden[:, 0] = (cdf_pi[None, :] > u0[:, None]).argmax(axis=1)
    if T > 1:
        u = rng.random((n_sequences, T - 1))
        for t in range(1, T):
            rows = cdf_P[hidden[:, t - 1]]
            hidden[:, t] = (rows > u[:, t - 1][:, None]).argmax(axis=1)
    cdf_E = np.cumsum(E, axis=0)
    cdf_E[-1, :] = 1.0
    u_obs = rng.random((n_sequences, T))
    h_flat = hidden.ravel()
    u_flat = u_obs.ravel()
    # (n_sequences*T, m) may be large for very long sequences; process in blocks.
    block = 200_000
    out_flat = np.empty(h_flat.size, dtype=np.int64)
    for start in range(0, h_flat.size, block):
        stop = min(start + block, h_flat.size)
        cols = cdf_E[:, h_flat[start:stop]].T
        out_flat[start:stop] = (cols > u_flat[start:stop, None]).argmax(axis=1)
    obs = out_flat.reshape(n_sequences, T)
    out = {"observations": obs, "n_sequences": n_sequences, "T": T}
    if return_hidden:
        out["hidden"] = hidden
    return out


def observed_kl_ratios(
    P,
    E,
    pi,
    sequences: Sequence,
    use_native: bool = True,
    n_threads: int = 0,
) -> np.ndarray:
    """Per-sequence log-likelihood ratios ``log P_fwd(o) - log P_rev(o)``."""
    P, E, pi = _prepare_hmm(P, E, pi)
    rev = reverse_markov_chain(P, pi)
    P_rev = rev["P_rev"]
    seqs = [validate_observations(s, E.shape[0]) for s in sequences]
    fwd = hmm_forward_batch(P, E, pi, seqs, use_native=use_native, n_threads=n_threads)
    bwd = hmm_forward_batch(P_rev, E, pi, seqs, use_native=use_native, n_threads=n_threads)
    return np.asarray(fwd["log_likelihood"] - bwd["log_likelihood"], dtype=float)


def estimate_observed_kl_rate(
    P,
    E,
    pi=None,
    T: int = 100,
    n_sequences: int = 1000,
    seed: int = 0,
    confidence: float = 0.95,
    n_boot: int = 500,
    use_native: bool = True,
    n_threads: int = 0,
) -> dict:
    """Estimate the observed-trajectory irreversibility lower bound.

    Samples ``n_sequences`` independent observed sequences of length ``T``
    from the stationary HMM, computes per-sequence log-likelihood ratios
    between the forward and time-reversed HMM, and returns the plug-in bound
    ``mean(ratio)/(T-1)`` together with a one-sided bootstrap lower confidence
    bound (quantile ``1-confidence``) and a two-sided interval.

    The finite-T bound is guaranteed by data processing:
    ``E[ratio]/(T-1) <= sigma_hidden(P)``.
    """
    P, E, pi = _prepare_hmm(P, E, pi)
    T = int(T)
    n_sequences = int(n_sequences)
    if T < 2:
        raise TrajectoryInferenceError("T must be at least 2.")
    if n_sequences < 2:
        raise TrajectoryInferenceError("n_sequences must be at least 2.")
    if not (0.0 < float(confidence) < 1.0):
        raise TrajectoryInferenceError("confidence must lie strictly between 0 and 1.")
    if int(n_boot) < 1:
        raise TrajectoryInferenceError("n_boot must be at least 1.")
    sampled = sample_hmm_sequences(P, E, pi, T, n_sequences, seed=seed)
    seq_list = [sampled["observations"][i] for i in range(n_sequences)]
    ratios = observed_kl_ratios(P, E, pi, seq_list, use_native=use_native, n_threads=n_threads)
    if not np.all(np.isfinite(ratios)):
        n_bad = int(np.sum(~np.isfinite(ratios)))
        raise TrajectoryInferenceError(f"non-finite log-likelihood ratio for {n_bad} sequences.")
    per_step = ratios / float(T - 1)
    raw_mean = float(per_step.mean())
    estimate = max(0.0, raw_mean)
    # Percentile bootstrap of the mean ratio; rescale to per-step units.
    rng = np.random.default_rng(int(seed) + 130363)
    n = ratios.size
    boot_means = np.empty(int(n_boot), dtype=float)
    for b in range(int(n_boot)):
        idx = rng.integers(0, n, size=n)
        boot_means[b] = float(ratios[idx].mean())
    scale = float(T - 1)
    lower_conf = float(np.quantile(boot_means, 1.0 - float(confidence))) / scale
    two_low = float(np.quantile(boot_means, 0.5 * (1.0 - float(confidence)))) / scale
    two_high = float(np.quantile(boot_means, 1.0 - 0.5 * (1.0 - float(confidence)))) / scale
    lower_bound = min(max(0.0, lower_conf), estimate)
    ci_low = min(max(0.0, two_low), estimate)
    ci_high = max(two_high, estimate)
    return {
        "sigma_obs": estimate,
        "sigma_obs_raw": raw_mean,
        "lower_bound": lower_bound,
        "lower_bound_raw": lower_conf,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "mean_log_ratio": float(ratios.mean()),
        "n_sequences": n_sequences,
        "T": T,
        "confidence": float(confidence),
        "n_boot": int(n_boot),
        "ratios": ratios,
    }


def observed_link_tur_bound_dtmc(P, mapping, link) -> dict:
    """Valid discrete-time TUR lower bound from one observed link current.

    Uses the embedded-CTMC bound ``sigma >= 2 j^2 / (Var_rate + j^2)``
    returned by :func:`stochforge.discrete.dtmc_sigma_bound`.
    """
    from .discrete import dtmc_long_time_cumulants, dtmc_sigma_bound

    P = validate_transition_matrix(P)
    m = np.asarray(mapping, dtype=np.int64)
    n = P.shape[0]
    if m.shape != (n,):
        raise TrajectoryInferenceError("mapping must have length n_hidden.")
    n_obs = int(m.max()) + 1 if n else 0
    try:
        a, b = int(link[0]), int(link[1])
    except Exception as exc:  # pragma: no cover - defensive
        raise TrajectoryInferenceError("link must be a pair of observed states.") from exc
    if a == b or not (0 <= a < n_obs) or not (0 <= b < n_obs):
        raise TrajectoryInferenceError("link must be a pair of distinct valid observed states.")
    d = np.zeros((n, n), dtype=float)
    mask_a = m == a
    mask_b = m == b
    d[np.ix_(mask_a, mask_b)] = 1.0
    d[np.ix_(mask_b, mask_a)] = -1.0
    lt = dtmc_long_time_cumulants(P, d)
    mean = float(lt["mean_rate"])
    var = float(lt["variance_rate"])
    mean_tol = 1e-12 * max(1.0, float(np.max(np.abs(P))))
    if abs(mean) <= mean_tol:
        bound = 0.0
    else:
        bound = float(dtmc_sigma_bound(mean, var))
    if not np.isfinite(bound):
        bound = float("inf")
    return {
        "link": (a, b),
        "mean_rate": mean,
        "variance_rate": var,
        "sigma_bound": bound,
    }


def best_observed_link_tur_bound_dtmc(P, mapping) -> dict:
    """Maximum single-link TUR bound over all pairs of observed states."""
    P = validate_transition_matrix(P)
    m = np.asarray(mapping, dtype=np.int64)
    n_obs = int(m.max()) + 1
    best = {"sigma_bound": 0.0, "link": None, "mean_rate": 0.0, "variance_rate": 0.0}
    for a in range(n_obs):
        for b in range(a + 1, n_obs):
            res = observed_link_tur_bound_dtmc(P, m, (a, b))
            if res["sigma_bound"] > best["sigma_bound"]:
                best = res
    return best


__all__ = [
    "TrajectoryInferenceError",
    "reverse_markov_chain",
    "deterministic_emission",
    "sample_hmm_sequences",
    "observed_kl_ratios",
    "estimate_observed_kl_rate",
    "observed_link_tur_bound_dtmc",
    "best_observed_link_tur_bound_dtmc",
]

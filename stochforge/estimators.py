"""Finite-data estimators for lower bounds on entropy production.

The functions here work with samples from independent trajectories (or
independent time blocks) of equal duration ``total_time``.  They return
plug-in estimates together with percentile bootstrap confidence intervals.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

from .mtur import mtur_precision


class EstimatorError(ValueError):
    """Raised for invalid estimator inputs."""


def _validate_time(total_time: float) -> float:
    T = float(total_time)
    if not np.isfinite(T) or T <= 0.0:
        raise EstimatorError("total_time must be finite and positive.")
    return T


def _validate_confidence(confidence: float) -> float:
    c = float(confidence)
    if not (0.0 < c < 1.0):
        raise EstimatorError("confidence must lie strictly between 0 and 1.")
    return c


def _bootstrap_percentile(samples: np.ndarray, statistic, n_boot: int, seed: int, confidence: float):
    rng = np.random.default_rng(int(seed))
    n = samples.shape[0]
    vals = np.empty(int(n_boot), dtype=float)
    for b in range(int(n_boot)):
        idx = rng.integers(0, n, size=n)
        try:
            vals[b] = float(statistic(samples[idx]))
        except (ValueError, np.linalg.LinAlgError):
            vals[b] = np.nan
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return float("nan"), float("nan")
    alpha = 0.5 * (1.0 - confidence)
    lo = float(np.quantile(vals, alpha))
    hi = float(np.quantile(vals, 1.0 - alpha))
    return lo, hi


def estimate_tur_bound_from_samples(
    integrated_currents,
    total_time: float,
    confidence: float = 0.95,
    n_boot: int = 2000,
    seed: int = 0,
) -> dict:
    """Plug-in TUR lower bound from an ensemble of integrated currents ``J_i``.

    Each sample is the time-integrated current ``J_i`` over an independent
    window of equal duration ``total_time``.  The estimator uses
    ``mean_rate = mean(J)/T`` and ``variance_rate = Var(J)/T`` (sample variance,
    ``ddof=1``) and returns ``2 * mean_rate^2 / variance_rate`` together with a
    percentile bootstrap confidence interval.
    """
    T = _validate_time(total_time)
    c = _validate_confidence(confidence)
    if int(n_boot) < 1:
        raise EstimatorError("n_boot must be at least 1.")
    J = np.asarray(integrated_currents, dtype=float).ravel()
    if J.size < 2:
        raise EstimatorError("At least two integrated-current samples are required.")
    if not np.all(np.isfinite(J)):
        raise EstimatorError("integrated currents must be finite.")

    def statistic(values: np.ndarray) -> float:
        mean_rate = float(values.mean() / T)
        var_rate = float(values.var(ddof=1) / T)
        if not (var_rate > 0.0) or not np.isfinite(var_rate):
            return 0.0
        return float(2.0 * mean_rate * mean_rate / var_rate)

    bound = statistic(J)
    lo, hi = _bootstrap_percentile(J, statistic, n_boot, seed, c)
    return {
        "estimator": "TUR",
        "sigma_bound": bound,
        "ci_low": lo,
        "ci_high": hi,
        "confidence": c,
        "mean_rate": float(J.mean() / T),
        "variance_rate": float(J.var(ddof=1) / T),
        "n_samples": int(J.size),
        "total_time": T,
        "n_boot": int(n_boot),
    }


def estimate_mtur_bound_from_samples(
    integrated_current_vectors,
    total_time: float,
    confidence: float = 0.95,
    n_boot: int = 2000,
    seed: int = 0,
) -> dict:
    """Plug-in MTUR lower bound from samples of integrated current vectors.

    ``integrated_current_vectors`` has shape ``(n_samples, k)``: row ``i``
    contains the vector ``J_i`` integrated over a window of duration
    ``total_time``.  For ``k = 1`` a 1-D array is accepted.
    """
    T = _validate_time(total_time)
    c = _validate_confidence(confidence)
    if int(n_boot) < 1:
        raise EstimatorError("n_boot must be at least 1.")
    X = np.asarray(integrated_current_vectors, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    if X.ndim != 2 or X.shape[0] < 2 or X.shape[1] < 1:
        raise EstimatorError("Need at least two samples and one current component.")
    if not np.all(np.isfinite(X)):
        raise EstimatorError("integrated currents must be finite.")

    def statistic(values: np.ndarray) -> float:
        mean_rate = values.mean(axis=0) / T
        k = values.shape[1]
        if k == 1:
            cov = np.array([[values[:, 0].var(ddof=1) / T]], dtype=float)
        else:
            cov = np.cov(values, rowvar=False, ddof=1) / T
            cov = np.atleast_2d(cov)
        precision = float(mtur_precision(mean_rate, cov))
        return float(2.0 * max(precision, 0.0))

    bound = statistic(X)
    lo, hi = _bootstrap_percentile(X, statistic, n_boot, seed, c)
    return {
        "estimator": "MTUR",
        "sigma_bound": bound,
        "ci_low": lo,
        "ci_high": hi,
        "confidence": c,
        "n_samples": int(X.shape[0]),
        "n_currents": int(X.shape[1]),
        "total_time": T,
        "n_boot": int(n_boot),
    }


def integrated_current_from_compressed(compressed: dict, link) -> float:
    """Net integrated current through observed link ``(a, b)`` from counts."""
    counts = np.asarray(compressed["counts"])
    if counts.ndim != 2 or counts.shape[0] != counts.shape[1]:
        raise EstimatorError("compressed['counts'] must be a square matrix.")
    n_obs = counts.shape[0]
    try:
        a, b = int(link[0]), int(link[1])
    except Exception as exc:  # pragma: no cover - defensive
        raise EstimatorError("link must be a pair of observed-state indices.") from exc
    if a == b or not (0 <= a < n_obs) or not (0 <= b < n_obs):
        raise EstimatorError("link must be a pair of distinct valid observed states.")
    return float(counts[a, b] - counts[b, a])


def integrated_currents_from_ensemble(paths: Sequence[dict], link) -> np.ndarray:
    """Extract integrated link currents from simulated paths or compressed paths."""
    out = []
    for item in paths:
        if not isinstance(item, dict):
            raise EstimatorError("each path entry must be a dict.")
        comp = item.get("compressed", item)
        if not isinstance(comp, dict) or "counts" not in comp:
            raise EstimatorError("path entry must contain 'counts' (or a 'compressed' dict).")
        out.append(integrated_current_from_compressed(comp, link))
    return np.asarray(out, dtype=float)


__all__ = [
    "EstimatorError",
    "estimate_tur_bound_from_samples",
    "estimate_mtur_bound_from_samples",
    "integrated_current_from_compressed",
    "integrated_currents_from_ensemble",
]

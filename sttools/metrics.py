"""Distance measures between a distribution and the stationary distribution."""

from __future__ import annotations

from typing import Callable

import numpy as np


def _clean(p) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    return p


def relative_entropy(p, pi) -> float:
    """Kullback-Leibler divergence ``D(p || pi)`` (0 * ln 0 = 0)."""
    p = _clean(p)
    pi = _clean(pi)
    mask = p > 0.0
    val = np.sum(p[mask] * np.log(p[mask] / pi[mask]))
    return float(max(val, 0.0))


def l1_distance(p, pi) -> float:
    """Total variation distance up to a factor: ``sum_i |p_i - pi_i|``."""
    p = _clean(p)
    pi = _clean(pi)
    return float(np.sum(np.abs(p - pi)))


def l2_distance(p, pi) -> float:
    p = _clean(p)
    pi = _clean(pi)
    return float(np.sqrt(np.sum((p - pi) ** 2)))


def chi2_distance(p, pi) -> float:
    """Pearson chi-square divergence ``sum_i (p_i - pi_i)^2 / pi_i``."""
    p = _clean(p)
    pi = _clean(pi)
    return float(np.sum((p - pi) ** 2 / pi))


def hellinger_distance(p, pi) -> float:
    """Hellinger distance ``sqrt(1 - sum_i sqrt(p_i pi_i))``."""
    p = _clean(p)
    pi = _clean(pi)
    bc = np.sum(np.sqrt(np.maximum(p, 0.0) * pi))
    return float(np.sqrt(max(1.0 - bc, 0.0)))


def max_distance(p, pi) -> float:
    p = _clean(p)
    pi = _clean(pi)
    return float(np.max(np.abs(p - pi)))


def energy_distance(energies):
    """Return a metric ``p -> |<E>_p - <E>_pi|`` for a given energy vector."""
    E = np.asarray(energies, dtype=float)

    def _metric(p, pi) -> float:
        p = _clean(p)
        pi = _clean(pi)
        return float(abs(np.dot(E, p - pi)))

    return _metric


_METRICS: dict[str, Callable[[np.ndarray, np.ndarray], float]] = {
    "kl": relative_entropy,
    "relative_entropy": relative_entropy,
    "l1": l1_distance,
    "tv": lambda p, pi: 0.5 * l1_distance(p, pi),
    "l2": l2_distance,
    "chi2": chi2_distance,
    "hellinger": hellinger_distance,
    "max": max_distance,
}


def get_metric(metric) -> Callable[[np.ndarray, np.ndarray], float]:
    """Resolve a metric name or return a callable unchanged."""
    if callable(metric):
        return metric
    key = str(metric).lower()
    if key not in _METRICS:
        raise KeyError(f"Unknown metric {metric!r}. Available: {sorted(_METRICS)}")
    return _METRICS[key]


# ---------------------------------------------------------------------------
# Accurate evaluation from the deviation vector delta = p - pi.
# For small deviations p_i - pi_i can be far below machine precision relative
# to pi_i; computing the metric from delta directly avoids catastrophic
# cancellation and allows following relaxation down to exponentially tiny
# deviations (e.g. crossing times of strong Mpemba at D ~ 1e-180).
# ---------------------------------------------------------------------------
def relative_entropy_delta(delta, pi) -> float:
    """KL divergence evaluated as ``sum_i pi_i * phi(delta_i / pi_i)``.

    Uses ``phi(x) = (1+x) ln(1+x) - x`` (the linear term sums to zero because
    ``sum delta_i = 0``) and a Taylor series for small ``|x|``.  This avoids
    catastrophic cancellation and stays accurate for deviations ~ 1e-150.
    """
    delta = np.asarray(delta, dtype=float)
    pi = np.asarray(pi, dtype=float)
    x = delta / pi
    if np.any(x <= -1.0):
        return float("inf")
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xs = x[small]
    # phi(x) = x^2/2 - x^3/6 + x^4/12 - x^5/20 + x^6/30 - x^7/42
    out[small] = xs * xs * (
        0.5 + xs * (-1.0 / 6.0 + xs * (1.0 / 12.0 + xs * (-1.0 / 20.0 + xs * (1.0 / 30.0 - xs / 42.0))))
    )
    xb = x[~small]
    out[~small] = (1.0 + xb) * np.log1p(xb) - xb
    val = np.sum(pi * out)
    return float(max(val, 0.0))


def l1_delta(delta, pi=None) -> float:
    return float(np.sum(np.abs(np.asarray(delta, dtype=float))))


def l2_delta(delta, pi=None) -> float:
    d = np.asarray(delta, dtype=float)
    return float(np.sqrt(np.sum(d * d)))


def chi2_delta(delta, pi) -> float:
    d = np.asarray(delta, dtype=float)
    pi = np.asarray(pi, dtype=float)
    return float(np.sum(d * d / pi))


def hellinger_delta(delta, pi) -> float:
    """Accurate Hellinger distance from ``delta``: H^2 = 1/2 sum (sqrt(p)-sqrt(pi))^2."""
    d = np.asarray(delta, dtype=float)
    pi = np.asarray(pi, dtype=float)
    x = d / pi
    if np.any(x <= -1.0):
        return 1.0
    # sqrt(1+x) - 1 = expm1(0.5 * log1p(x))
    diff = np.expm1(0.5 * np.log1p(x))
    h2 = 0.5 * np.sum(pi * diff * diff)
    return float(np.sqrt(max(h2, 0.0)))


def max_delta(delta, pi=None) -> float:
    return float(np.max(np.abs(np.asarray(delta, dtype=float))))


_DELTA_METRICS: dict[str, Callable[[np.ndarray, np.ndarray], float]] = {
    "kl": relative_entropy_delta,
    "relative_entropy": relative_entropy_delta,
    "l1": l1_delta,
    "tv": lambda delta, pi: 0.5 * l1_delta(delta, pi),
    "l2": l2_delta,
    "chi2": chi2_delta,
    "hellinger": hellinger_delta,
    "max": max_delta,
}


def get_delta_metric(metric):
    """Return a metric evaluator ``f(delta, pi)`` if available, else ``None``."""
    if callable(metric):
        return None
    key = str(metric).lower()
    return _DELTA_METRICS.get(key)


# ---------------------------------------------------------------------------
# Vectorised batch versions for delta of shape (n_times, n_states)
# ---------------------------------------------------------------------------
def _kl_phi(x):
    """phi(x) = (1+x) ln(1+x) - x with a Taylor series for small |x|."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xs = x[small]
    out[small] = xs * xs * (
        0.5 + xs * (-1.0 / 6.0 + xs * (1.0 / 12.0 + xs * (-1.0 / 20.0 + xs * (1.0 / 30.0 - xs / 42.0))))
    )
    xb = x[~small]
    out[~small] = (1.0 + xb) * np.log1p(xb) - xb
    return out


def relative_entropy_delta_batch(delta, pi) -> np.ndarray:
    delta = np.asarray(delta, dtype=float)
    pi = np.asarray(pi, dtype=float)
    x = delta / pi
    bad = np.any(x <= -1.0, axis=-1)
    xc = np.clip(x, -1.0 + 1e-15, None)
    val = np.sum(pi * _kl_phi(xc), axis=-1)
    val = np.maximum(val, 0.0)
    if np.any(bad):
        val = np.where(bad, np.inf, val)
    return val


def l1_delta_batch(delta, pi=None) -> np.ndarray:
    return np.sum(np.abs(np.asarray(delta, dtype=float)), axis=-1)


def l2_delta_batch(delta, pi=None) -> np.ndarray:
    d = np.asarray(delta, dtype=float)
    return np.sqrt(np.sum(d * d, axis=-1))


def chi2_delta_batch(delta, pi) -> np.ndarray:
    d = np.asarray(delta, dtype=float)
    pi = np.asarray(pi, dtype=float)
    return np.sum(d * d / pi, axis=-1)


def hellinger_delta_batch(delta, pi) -> np.ndarray:
    d = np.asarray(delta, dtype=float)
    pi = np.asarray(pi, dtype=float)
    x = d / pi
    bad = np.any(x <= -1.0, axis=-1)
    xc = np.clip(x, -1.0 + 1e-15, None)
    diff = np.expm1(0.5 * np.log1p(xc))
    val = np.sqrt(np.maximum(0.5 * np.sum(pi * diff * diff, axis=-1), 0.0))
    if np.any(bad):
        val = np.where(bad, 1.0, val)
    return val


def max_delta_batch(delta, pi=None) -> np.ndarray:
    return np.max(np.abs(np.asarray(delta, dtype=float)), axis=-1)


_DELTA_BATCH: dict[str, Callable[[np.ndarray, np.ndarray], np.ndarray]] = {
    "kl": relative_entropy_delta_batch,
    "relative_entropy": relative_entropy_delta_batch,
    "l1": l1_delta_batch,
    "tv": lambda delta, pi: 0.5 * l1_delta_batch(delta, pi),
    "l2": l2_delta_batch,
    "chi2": chi2_delta_batch,
    "hellinger": hellinger_delta_batch,
    "max": max_delta_batch,
}


def get_delta_metric_batch(metric):
    """Return vectorised ``f(delta, pi) -> array`` for delta shape (nt, n), or None."""
    if callable(metric):
        return None
    key = str(metric).lower()
    return _DELTA_BATCH.get(key)


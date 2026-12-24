"""Current fluctuations, first passage and discrete-time chains.

This module extends the universal platform with user-defined observables:

* arbitrary jump-current increment matrices on a platform preset or custom CTMC;
* long/finite-time cumulants, SCGF curve, rate function and TUR diagnostics;
* first-passage statistics and distributions to a chosen target set;
* discrete-time Markov chains (DTMC) with stationary state, entropy production,
  current cumulants, SCGF, rate function, TUR and spectral gap.
"""

from __future__ import annotations

import time
from typing import Any

import numpy as np

from stochforge.counting import (
    current_increments,
    finite_time_current_moments,
    long_time_cumulants,
    rate_function,
    scgf,
)
from stochforge.discrete import (
    dtmc_entropy_production,
    dtmc_long_time_cumulants,
    dtmc_rate_function,
    dtmc_scgf,
    dtmc_sigma_bound,
    dtmc_stationary,
    validate_transition_matrix,
)
from stochforge.first_passage import (
    absorption_probabilities,
    committor,
    first_passage_distribution,
    first_passage_stats,
)
from stochforge.lab.platform import _jsonable, evaluate_system, get_system
from stochforge.markov import stationary_distribution, validate_generator
from stochforge.thermodynamics import entropy_production_rate, tur_ratio, tur_sigma_bound


def _source_generator(payload: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    if "W" in payload or "generator" in payload:
        raw = payload.get("W", payload.get("generator"))
        W = validate_generator(raw)
        pi = stationary_distribution(W)
        labels = payload.get("labels") or [str(i) for i in range(W.shape[0])]
        return W, pi, {"kind": "custom_ctmc", "name": "Custom CTMC", "labels": list(labels)}
    if "system" in payload:
        system_id = str(payload["system"])
        params = payload.get("params") or {}
        result = evaluate_system(
            system_id, params, include_bounds=False, include_relaxation=False
        )
        W = validate_generator(result["generator"])
        pi = np.asarray(result["stationary"], dtype=float)
        return W, pi, {
            "kind": result["system"]["kind"],
            "id": system_id,
            "name": result["system"]["name"],
            "labels": result.get("labels") or [str(i) for i in range(W.shape[0])],
            "parameters": result.get("parameters", params),
        }
    raise ValueError("payload must contain either a platform system id or a generator W")


def _parse_current(W: np.ndarray, spec: Any) -> tuple[np.ndarray, str]:
    n = W.shape[0]
    if spec is None:
        spec = {"edge": [0, 1]}
    if isinstance(spec, (list, tuple)) and len(spec) == 2 and all(
        isinstance(x, (int, float)) for x in spec
    ):
        spec = {"edge": [int(spec[0]), int(spec[1])]}
    if not isinstance(spec, dict):
        raise ValueError("current specification must be an object")
    if "edge" in spec:
        i, j = int(spec["edge"][0]), int(spec["edge"][1])
        return current_increments(n, i, j), f"edge {i}->{j}"
    if "edges" in spec:
        d = np.zeros((n, n), dtype=float)
        parts = []
        for item in spec["edges"]:
            if isinstance(item, dict):
                i, j, weight = int(item["from"]), int(item["to"]), float(item.get("weight", 1.0))
            else:
                i, j, weight = int(item[0]), int(item[1]), float(item[2]) if len(item) > 2 else 1.0
            d += weight * current_increments(n, i, j)
            parts.append(f"{weight}*({i}->{j})")
        return d, " + ".join(parts) if parts else "zero current"
    if "matrix" in spec:
        d = np.asarray(spec["matrix"], dtype=float)
        if d.shape != (n, n):
            raise ValueError(f"current matrix must have shape {(n, n)}")
        return d, "custom increment matrix"
    raise ValueError("current must specify 'edge', 'edges', or 'matrix'")


def _scgf_rate_grids(mean: float, variance: float, chi_max: float, n_chi: int) -> tuple[np.ndarray, np.ndarray, float]:
    std = float(np.sqrt(max(variance, 0.0)))
    span = max(3.0 * std, 0.5, 0.25 * abs(mean))
    j_lo = mean - span
    j_hi = mean + span
    j_values = np.linspace(j_lo, j_hi, int(n_chi))
    return j_values, np.linspace(-float(chi_max), float(chi_max), int(n_chi)), float(span)


def evaluate_current_fluctuations(payload: dict[str, Any]) -> dict[str, Any]:
    """Compute current cumulants, SCGF, rate function and TUR diagnostics."""
    t0 = time.time()
    W, pi, source = _source_generator(payload)
    n = W.shape[0]
    d, current_desc = _parse_current(W, payload.get("current"))
    sigma = float(entropy_production_rate(W, pi))
    lt = long_time_cumulants(W, d)
    mean = float(lt["mean_rate"])
    variance = float(lt["variance_rate"])
    t_obs = float(payload.get("t", 1.0))
    if t_obs < 0:
        raise ValueError("t must be nonnegative")
    ft = finite_time_current_moments(W, d, t_obs)
    chi_max = float(payload.get("chi_max", 8.0))
    n_chi = int(payload.get("n_chi", 81))
    if n_chi < 5 or n_chi > 501:
        raise ValueError("n_chi must be between 5 and 501")
    if chi_max <= 0 or chi_max > 50:
        raise ValueError("chi_max must be in (0, 50]")
    j_values, chi_values, span = _scgf_rate_grids(mean, variance, chi_max, n_chi)
    scgf_values = np.array([float(np.real(scgf(W, d, float(chi)))) for chi in chi_values])
    rate_values = np.asarray(rate_function(W, d, j_values, chi_max=max(chi_max, 12.0)), dtype=float)
    bound = None
    ratio = None
    if variance > 0.0:
        bound = tur_sigma_bound(mean, variance)
        if mean != 0.0 and np.isfinite(sigma):
            try:
                ratio = tur_ratio(sigma, mean, variance)
            except ValueError:
                ratio = None
    return _jsonable(
        {
            "source": source,
            "n_states": n,
            "stationary": pi,
            "entropy_production": sigma,
            "entropy_production_infinite": not np.isfinite(sigma),
            "current": {"description": current_desc, "matrix": d},
            "long_time": {
                "mean_rate": mean,
                "variance_rate": variance,
                "r": lt.get("r"),
            },
            "finite_time": {"t": t_obs, "mean": ft.get("mean"), "variance": ft.get("variance"), "mgf": ft.get("mgf")},
            "tur": {
                "sigma_bound": bound,
                "ratio": ratio,
                "satisfied": bool(ratio is not None and ratio >= 2.0 - 1e-8),
            },
            "scgf": {"chi": chi_values, "values": scgf_values},
            "rate_function": {"j": j_values, "I": rate_values, "j_span": span},
            "elapsed_seconds": time.time() - t0,
        }
    )


def evaluate_first_passage(payload: dict[str, Any]) -> dict[str, Any]:
    """First-passage statistics/distributions and optional committor."""
    t0 = time.time()
    W, pi, source = _source_generator(payload)
    n = W.shape[0]
    target_raw = payload.get("target", [n - 1])
    if isinstance(target_raw, (int, float)):
        target = [int(target_raw)]
    else:
        target = [int(x) for x in target_raw]
    if not target or any(x < 0 or x >= n for x in target):
        raise ValueError("target must be a nonempty list of valid state indices")
    x0 = payload.get("x0")
    if x0 is not None:
        x0 = int(x0)
        if x0 < 0 or x0 >= n:
            raise ValueError("x0 is out of range")
    stats = first_passage_stats(W, target, x0=x0)
    abs_probs = absorption_probabilities(W, target, x0=x0)
    times = payload.get("times")
    if times is None:
        times = np.linspace(0.0, 3.0, 61).tolist()
    times = [float(x) for x in times]
    if len(times) > 500:
        raise ValueError("at most 500 time points are allowed")
    x0_dist = int(stats["x0"]) if x0 is None else x0
    dist = first_passage_distribution(W, target, x0_dist, times)
    committor_result = None
    if payload.get("target_a") is not None and payload.get("target_b") is not None:
        ta = [int(x) for x in payload["target_a"]]
        tb = [int(x) for x in payload["target_b"]]
        committor_result = committor(W, ta, tb)
    return _jsonable(
        {
            "source": source,
            "n_states": n,
            "stationary": pi,
            "target": target,
            "x0": x0_dist,
            "stats": stats,
            "absorption_probabilities": abs_probs,
            "distribution": dist,
            "committor": committor_result,
            "elapsed_seconds": time.time() - t0,
        }
    )


def _dtmc_spectral(P: np.ndarray) -> dict[str, Any]:
    vals = np.linalg.eigvals(P)
    order = np.argsort(-np.abs(vals))
    vals = vals[order]
    nonunit = [v for v in vals if abs(v - 1.0) > 1e-8]
    second = max((abs(v) for v in nonunit), default=0.0)
    gap = float(max(1.0 - second, 0.0))
    return {
        "top_eigenvalues": [{"real": float(v.real), "imag": float(v.imag), "abs": float(abs(v))} for v in vals[:10]],
        "spectral_gap": gap,
        "mixing_steps_estimate": (1.0 / gap) if gap > 1e-12 else None,
    }


def evaluate_dtmc(payload: dict[str, Any]) -> dict[str, Any]:
    """Evaluate a discrete-time Markov chain with a chosen current."""
    t0 = time.time()
    P = validate_transition_matrix(payload.get("P", payload.get("transition_matrix")))
    n = P.shape[0]
    pi = dtmc_stationary(P)
    sigma = float(dtmc_entropy_production(P, pi))
    d, current_desc = _parse_current(P, payload.get("current") or {"edge": [0, 1]})
    lt = dtmc_long_time_cumulants(P, d)
    mean = float(lt["mean_rate"])
    variance = float(lt["variance_rate"])
    chi_max = float(payload.get("chi_max", 8.0))
    n_chi = int(payload.get("n_chi", 81))
    if n_chi < 5 or n_chi > 501:
        raise ValueError("n_chi must be between 5 and 501")
    if chi_max <= 0 or chi_max > 50:
        raise ValueError("chi_max must be in (0, 50]")
    j_values, chi_values, span = _scgf_rate_grids(mean, variance, chi_max, n_chi)
    scgf_values = np.array([float(np.real(dtmc_scgf(P, d, float(chi)))) for chi in chi_values])
    rate_values = np.asarray(dtmc_rate_function(P, d, j_values, chi_max=max(chi_max, 12.0)), dtype=float)
    bound = dtmc_sigma_bound(mean, variance) if variance > 0.0 else None
    ratio = None
    if bound is not None and np.isfinite(bound) and bound > 0.0 and np.isfinite(sigma):
        ratio = float(sigma / bound)
    return _jsonable(
        {
            "source": {"kind": "dtmc", "name": str(payload.get("name", "Custom DTMC"))},
            "n_states": n,
            "transition_matrix": P,
            "stationary": pi,
            "entropy_production": sigma,
            "entropy_production_infinite": not np.isfinite(sigma),
            "current": {"description": current_desc, "matrix": d},
            "long_time": {"mean_rate": mean, "variance_rate": variance, "r": lt.get("r")},
            "tur": {
                "sigma_bound": bound,
                "ratio": ratio,
                "naive_ratio": (float(sigma * variance / (mean * mean)) if mean != 0.0 and np.isfinite(sigma) else None),
                "satisfied": bool(ratio is not None and ratio >= 1.0 - 1e-8),
            },
            "spectral": _dtmc_spectral(P),
            "scgf": {"chi": chi_values, "values": scgf_values},
            "rate_function": {"j": j_values, "I": rate_values, "j_span": span},
            "elapsed_seconds": time.time() - t0,
        }
    )


__all__ = [
    "evaluate_current_fluctuations",
    "evaluate_dtmc",
    "evaluate_first_passage",
]

"""Universal stochastic-thermodynamics layer for the Research Lab.

The Project B phase-type checks remain in :mod:`stochforge.lab.diagnostics`.
This module adds a broad model catalog and unified diagnostics covering
classical CTMC networks, Project A's blind-cycle hidden Markov model,
overdamped Fokker-Planck relaxation, and many-body Ising/Glauber chains.

All routines are deterministic and local.  Numeric outputs are converted to
strict JSON (non-finite floats become ``None``).
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from typing import Any, Callable

import numpy as np

from stochforge.blind_model import BlindCycleModel
from stochforge.counting import current_increments
from stochforge.fokker import double_well, equilibrium_on_grid, fokker_planck_generator
from stochforge.inference import evaluate_bounds
from stochforge.markov import stationary_distribution, validate_generator
from stochforge.metrics import l1_distance, relative_entropy
from stochforge.mpemba import distances_from_modes, spectral_modes
from stochforge.mtur import best_current_combination, long_time_current_covariance
from stochforge.observation import (
    ObservationModel,
    is_strongly_lumpable,
    lumpability_error,
    projected_stationary,
)
from stochforge.semimarkov import observed_kl_rate_semimarkov
from stochforge.spins import analyze_local_mpemba
from stochforge.thermodynamics import entropy_production_rate, mean_activity, net_edge_currents


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, (np.floating, np.integer)):
        return _jsonable(value.item())
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, (int, str, bool)) or value is None:
        return value
    if hasattr(value, "as_dict"):
        return _jsonable(value.as_dict())
    return str(value)


def _param(name: str, default: float, *, kind: str = "float", minimum: float | None = None,
           maximum: float | None = None, step: float | None = None, description: str = "") -> dict[str, Any]:
    return {
        "name": name,
        "default": default,
        "kind": kind,
        "min": minimum,
        "max": maximum,
        "step": step,
        "description": description,
    }


def _ring_generator(n: int, affinity: float, rate: float) -> np.ndarray:
    kp = float(rate) * math.exp(float(affinity) / (2.0 * n))
    km = float(rate) * math.exp(-float(affinity) / (2.0 * n))
    W = np.zeros((n, n), dtype=float)
    for i in range(n):
        j = (i + 1) % n
        W[i, j] += kp
        W[j, i] += km
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def _two_state_generator(k12: float, k21: float) -> np.ndarray:
    W = np.array([[-float(k12), float(k12)], [float(k21), -float(k21)]], dtype=float)
    return validate_generator(W)


def _mixture_p(p0: np.ndarray, target: np.ndarray, weight: float = 0.9) -> np.ndarray:
    p = weight * np.asarray(p0, dtype=float) + (1.0 - weight) * np.asarray(target, dtype=float)
    p = np.clip(p, 1e-15, None)
    return p / p.sum()


def _build_two_state(params: dict[str, Any]) -> dict[str, Any]:
    k12 = float(params["k12"])
    k21 = float(params["k21"])
    W = _two_state_generator(k12, k21)
    pi = stationary_distribution(W)
    return {
        "W": W,
        "pi": pi,
        "mapping": None,
        "labels": ["0", "1"],
        "currents": [current_increments(2, 0, 1)],
        "p_hot": _mixture_p(np.array([0.95, 0.05]), pi),
        "p_cold": _mixture_p(np.array([0.05, 0.95]), pi),
        "metric": "kl",
        "extra": {},
    }


def _build_ring(n: int, params: dict[str, Any]) -> dict[str, Any]:
    affinity = float(params["affinity"])
    rate = float(params["rate"])
    W = _ring_generator(n, affinity, rate)
    pi = stationary_distribution(W)
    currents = [current_increments(n, i, (i + 1) % n) for i in range(n)]
    target_hot = np.zeros(n)
    target_hot[0] = 1.0
    target_cold = np.zeros(n)
    target_cold[n // 2] = 1.0
    return {
        "W": W,
        "pi": pi,
        "mapping": None,
        "labels": [str(i) for i in range(n)],
        "currents": currents,
        "p_hot": _mixture_p(target_hot, pi),
        "p_cold": _mixture_p(target_cold, pi),
        "metric": "kl",
        "extra": {"affinity": affinity, "rate": rate},
    }


def _build_three_state(params: dict[str, Any]) -> dict[str, Any]:
    return _build_ring(3, params)


def _build_four_state(params: dict[str, Any]) -> dict[str, Any]:
    return _build_ring(4, params)


def _build_blind_cycle(params: dict[str, Any]) -> dict[str, Any]:
    model = BlindCycleModel(
        k=float(params["k"]),
        a=float(params["a"]),
        b=float(params["b"]),
        c=float(params["c"]),
        d=float(params["d"]),
        e=float(params["e"]),
        g=float(params["g"]),
        rho=float(params["rho"]),
        scale=float(params["scale"]),
    )
    W = model.generator()
    pi = model.stationary()
    mapping = np.asarray(model.mapping, dtype=int)
    n_obs = int(mapping.max()) + 1
    obs_model = ObservationModel.from_mapping(mapping)
    currents = [
        current_increments(W.shape[0], a, b) for a in range(n_obs) for b in range(a + 1, n_obs)
    ]
    # Use observed-link increments where possible; they are the currents that
    # the hidden Markov model actually exposes.
    try:
        from stochforge.inference import observed_current_increments

        currents = [
            observed_current_increments(obs_model, (a, b))
            for a in range(n_obs)
            for b in range(a + 1, n_obs)
        ]
    except Exception:
        pass
    target_hot = np.zeros(W.shape[0])
    target_hot[0] = 1.0
    target_cold = np.zeros(W.shape[0])
    target_cold[2] = 1.0
    return {
        "W": W,
        "pi": pi,
        "mapping": mapping,
        "labels": [str(i) for i in range(W.shape[0])],
        "currents": currents,
        "p_hot": _mixture_p(target_hot, pi),
        "p_cold": _mixture_p(target_cold, pi),
        "metric": "kl",
        "extra": {
            "blind_model": model,
            "sigma_observed_semimarkov": float(model.observed_kl_rate()),
            "n_obs": n_obs,
        },
    }


def _build_fokker(params: dict[str, Any]) -> dict[str, Any]:
    N = int(params["N"])
    T = float(params["T"])
    T_hot = float(params["T_hot"])
    T_cold = float(params["T_cold"])
    a = float(params["a"])
    b = float(params["b"])
    x = np.linspace(-2.5, 2.5, N)
    V = double_well(x, a=a, b=b)
    W = fokker_planck_generator(x, V, T)
    pi = equilibrium_on_grid(V, T)
    p_hot = equilibrium_on_grid(V, T_hot)
    p_cold = equilibrium_on_grid(V, T_cold)
    return {
        "W": W,
        "pi": pi,
        "mapping": None,
        "labels": [f"{v:.3g}" for v in x],
        "currents": None,
        "p_hot": p_hot,
        "p_cold": p_cold,
        "metric": "l1",
        "extra": {
            "x": x,
            "V": V,
            "T_bath": T,
            "T_hot": T_hot,
            "T_cold": T_cold,
            "a": a,
            "b": b,
            "N": N,
        },
    }


def _build_spin(params: dict[str, Any]) -> dict[str, Any]:
    N = int(params["N"])
    J = float(params["J"])
    h = float(params["h"])
    periodic = bool(params["periodic"])
    T_bath = float(params["T_bath"])
    T_hot = float(params["T_hot"])
    T_cold = float(params["T_cold"])
    k_modes = int(params["k_modes"])
    n_grid = int(params["n_grid"])
    analysis = analyze_local_mpemba(
        N=N,
        T_bath=T_bath,
        T_hot=T_hot,
        T_cold=T_cold,
        J=J,
        h=h,
        periodic=periodic,
        observable="magnetization",
        k_modes=max(4, k_modes),
        n_grid=max(40, n_grid),
    )
    W = analysis["W"].toarray() if hasattr(analysis["W"], "toarray") else np.asarray(analysis["W"])
    pi = np.asarray(analysis["pi"], dtype=float)
    relaxation = {
        "times": np.asarray(analysis["times"], dtype=float),
        "D_hot": np.asarray(analysis["D_hot"], dtype=float),
        "D_cold": np.asarray(analysis["D_cold"], dtype=float),
        "metric": "local observable",
        "observable": "magnetization",
        "crossing_time": analysis.get("crossing_time"),
        "has_mpemba": bool(analysis.get("has_mpemba", False)),
        "strong_mpemba": bool(analysis.get("strong_mpemba", False)),
        "strong_relaxation": bool(analysis.get("strong_relaxation", False)),
        "observable_equilibrium": float(analysis.get("observable_equilibrium", 0.0)),
    }
    return {
        "W": W,
        "pi": pi,
        "mapping": None,
        "labels": [],
        "currents": None,
        "p_hot": np.asarray(analysis["p_hot"], dtype=float),
        "p_cold": np.asarray(analysis["p_cold"], dtype=float),
        "metric": "local observable",
        "extra": {
            "N": N,
            "J": J,
            "h": h,
            "periodic": periodic,
            "T_bath": T_bath,
            "T_hot": T_hot,
            "T_cold": T_cold,
            "k_modes": k_modes,
            "observable": "magnetization",
            "eigenvalues": np.asarray(analysis["eigenvalues"], dtype=float),
        },
        "relaxation_override": relaxation,
    }


@dataclass(frozen=True)
class SystemDef:
    id: str
    name: str
    description: str
    category: str
    kind: str
    tags: tuple[str, ...]
    parameters: tuple[dict[str, Any], ...]
    builder: Callable[[dict[str, Any]], dict[str, Any]]

    def defaults(self) -> dict[str, Any]:
        return {p["name"]: p["default"] for p in self.parameters}

    def to_public_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "name": self.name,
            "description": self.description,
            "category": self.category,
            "kind": self.kind,
            "tags": list(self.tags),
            "parameters": list(self.parameters),
            "defaults": self.defaults(),
        }


SYSTEMS: dict[str, SystemDef] = {
    "two_state_equilibrium": SystemDef(
        id="two_state_equilibrium",
        name="Two-state reversible switch",
        description=(
            "Minimal detailed-balance CTMC: zero entropy production, positive activity; "
            "useful baseline for TUR/MTUR and relaxation diagnostics."
        ),
        category="CTMC networks",
        kind="ctmc",
        tags=("equilibrium", "two-state", "baseline"),
        parameters=(
            _param("k12", 1.0, minimum=0.01, maximum=50.0, step=0.1, description="rate 0 -> 1"),
            _param("k21", 1.4, minimum=0.01, maximum=50.0, step=0.1, description="rate 1 -> 0"),
        ),
        builder=_build_two_state,
    ),
    "three_state_ring": SystemDef(
        id="three_state_ring",
        name="Driven three-state ring",
        description=(
            "Unicyclic three-state Markov ring with affinity A: nonzero steady-state current "
            "and entropy production, uniform stationary state."
        ),
        category="CTMC networks",
        kind="ctmc",
        tags=("driven", "ring", "tunable affinity", "mtur"),
        parameters=(
            _param("affinity", 1.5, minimum=0.0, maximum=20.0, step=0.1, description="cycle affinity"),
            _param("rate", 1.0, minimum=0.01, maximum=50.0, step=0.1, description="overall rate scale"),
        ),
        builder=_build_three_state,
    ),
    "four_state_ring": SystemDef(
        id="four_state_ring",
        name="Driven four-state ring",
        description=(
            "Four-state biased ring with uniform steady state; tests multicycle current "
            "covariance and MTUR combinations."
        ),
        category="CTMC networks",
        kind="ctmc",
        tags=("driven", "ring", "four-state", "mtur"),
        parameters=(
            _param("affinity", 1.0, minimum=0.0, maximum=20.0, step=0.1, description="cycle affinity"),
            _param("rate", 1.0, minimum=0.01, maximum=50.0, step=0.1, description="overall rate scale"),
        ),
        builder=_build_four_state,
    ),
    "blind_cycle": SystemDef(
        id="blind_cycle",
        name="Project A blind-cycle hidden Markov model",
        description=(
            "Five-state hidden Markov model with four observed blocks; hidden and "
            "observed dissipation differ, and link/WTD/MTUR bounds can become blind in "
            "the slow-trap regime."
        ),
        category="Hidden Markov / Project A",
        kind="ctmc",
        tags=("hidden markov", "project A", "semi-markov", "observed KL", "slow trap"),
        parameters=(
            _param("k", 1.0, minimum=0.01, maximum=20.0, step=0.1),
            _param("a", 1.0, minimum=0.0, maximum=20.0, step=0.1),
            _param("b", 1.0, minimum=0.0, maximum=20.0, step=0.1),
            _param("c", 1.0, minimum=0.01, maximum=20.0, step=0.1),
            _param("d", 1.0, minimum=0.01, maximum=20.0, step=0.1),
            _param("e", 0.1, minimum=1e-4, maximum=5.0, step=0.01),
            _param("g", 0.05, minimum=1e-4, maximum=5.0, step=0.01),
            _param("rho", 0.05, minimum=1e-5, maximum=1.0, step=0.01),
            _param("scale", 1.0, minimum=0.01, maximum=20.0, step=0.1),
        ),
        builder=_build_blind_cycle,
    ),
    "fokker_double_well": SystemDef(
        id="fokker_double_well",
        name="Overdamped Fokker-Planck double well",
        description=(
            "One-dimensional overdamped diffusion in a double-well potential on a lattice; "
            "detailed balance holds and hot/cold Gibbs states probe the Mpemba effect."
        ),
        category="Fokker-Planck",
        kind="fokker",
        tags=("diffusion", "double well", "mpemba", "reversible"),
        parameters=(
            _param("N", 41, kind="int", minimum=21, maximum=81, step=2, description="lattice sites"),
            _param("T", 0.5, minimum=0.05, maximum=5.0, step=0.05, description="bath temperature"),
            _param("T_hot", 2.0, minimum=0.1, maximum=10.0, step=0.1),
            _param("T_cold", 0.2, minimum=0.05, maximum=5.0, step=0.05),
            _param("a", 1.0, minimum=0.1, maximum=4.0, step=0.1),
            _param("b", 1.0, minimum=0.1, maximum=4.0, step=0.1),
        ),
        builder=_build_fokker,
    ),
    "ising_chain": SystemDef(
        id="ising_chain",
        name="Ising spin chain (Glauber dynamics)",
        description=(
            "Open Ising chain with Glauber rates; local magnetization relaxation can show "
            "weak/strong Mpemba and strong relaxation."
        ),
        category="Many-body / spin chains",
        kind="spin",
        tags=("ising", "glauber", "many-body", "local mpemba"),
        parameters=(
            _param("N", 5, kind="int", minimum=2, maximum=6, step=1, description="spins"),
            _param("J", 1.0, minimum=-3.0, maximum=3.0, step=0.1),
            _param("h", 0.0, minimum=-2.0, maximum=2.0, step=0.1),
            _param("T_bath", 1.5, minimum=0.05, maximum=10.0, step=0.1),
            _param("T_hot", 5.0, minimum=0.1, maximum=20.0, step=0.1),
            _param("T_cold", 0.8, minimum=0.05, maximum=10.0, step=0.1),
            _param("k_modes", 12, kind="int", minimum=4, maximum=32, step=1),
            _param("n_grid", 120, kind="int", minimum=40, maximum=400, step=10),
            _param("periodic", False, kind="bool", description="periodic boundary"),
        ),
        builder=_build_spin,
    ),
}

METHOD_CATALOG: list[dict[str, Any]] = [
    {
        "module": "stochforge.markov / stochforge.networks",
        "title": "Markov generators & networks",
        "description": "CTMC validation, stationary distributions, reversible/random graphs, Gibbs rates.",
    },
    {
        "module": "stochforge.thermodynamics / stochforge.counting",
        "title": "Entropy production & currents",
        "description": "EPR, activity, edge currents, tilted generators, SCGF, cumulants, large deviations.",
    },
    {
        "module": "stochforge.mtur / stochforge.wtd / stochforge.inference",
        "title": "Thermodynamic bounds",
        "description": "TUR, multidimensional MTUR, waiting-time/link TUR, WTD and hidden-state bounds.",
    },
    {
        "module": "stochforge.observation / stochforge.semimarkov / stochforge.blind_model",
        "title": "Partial observation & hidden dissipation",
        "description": "Coarse graining, strong lumpability, exact semi-Markov observed KL, blind cycle.",
    },
    {
        "module": "stochforge.mpemba / stochforge.metrics / stochforge.fokker / stochforge.spins",
        "title": "Relaxation & Mpemba",
        "description": "Spectral modes, distances, crossing times, Fokker-Planck and spin-chain Mpemba.",
    },
    {
        "module": "stochforge.discrete / stochforge.first_passage / stochforge.simulation",
        "title": "Discrete time, first passage & simulation",
        "description": "DTMC thermodynamics, first-passage TUR, Gillespie ensembles and trajectory utilities.",
    },
    {
        "module": "stochforge.cthmm / stochforge.hidden / stochforge.trajectory_inference",
        "title": "Trajectory inference",
        "description": "Hidden Markov forward/backward, path likelihood ratios, observed irreversibility bounds.",
    },
    {
        "module": "stochforge.symmetric_tilt / stochforge.lab.*",
        "title": "Project B & exact certificates",
        "description": "Symmetric-tilt Loewner checks, complete-positivity moments, r=4 search and local lab tools.",
    },
]


def list_systems() -> list[dict[str, Any]]:
    return [spec.to_public_dict() for spec in SYSTEMS.values()]


def list_methods() -> list[dict[str, Any]]:
    return list(METHOD_CATALOG)


def get_system(system_id: str) -> SystemDef:
    if system_id not in SYSTEMS:
        raise KeyError(f"unknown system: {system_id}")
    return SYSTEMS[system_id]


def _coerce_params(spec: SystemDef, overrides: dict[str, Any] | None) -> dict[str, Any]:
    params = spec.defaults()
    if not overrides:
        return params
    names = {p["name"]: p for p in spec.parameters}
    for key, value in overrides.items():
        if key not in names:
            raise ValueError(f"unknown parameter for {spec.id}: {key}")
        info = names[key]
        if info["kind"] == "bool":
            params[key] = bool(value)
        elif info["kind"] == "int":
            params[key] = int(value)
        else:
            params[key] = float(value)
        if info["kind"] != "bool":
            val = params[key]
            if not math.isfinite(float(val)):
                raise ValueError(f"parameter {key} must be finite")
            if info.get("min") is not None and float(val) < float(info["min"]):
                raise ValueError(f"parameter {key} is below min {info['min']}")
            if info.get("max") is not None and float(val) > float(info["max"]):
                raise ValueError(f"parameter {key} is above max {info['max']}")
    return params


def _spectral_summary(W: np.ndarray, gap_override: float | None = None) -> dict[str, Any]:
    W = np.asarray(W, dtype=float)
    vals = np.linalg.eigvals(W)
    order = np.argsort(-vals.real)
    vals = vals[order]
    top = [{"real": float(v.real), "imag": float(v.imag)} for v in vals[: min(10, vals.size)]]
    if gap_override is not None:
        gap = float(gap_override)
    else:
        nonzero = vals[np.abs(vals) > 1e-8]
        if nonzero.size == 0:
            gap = 0.0
        else:
            decaying = -nonzero.real[nonzero.real < -1e-10]
            gap = float(np.min(decaying)) if decaying.size else 0.0
    return {
        "top_eigenvalues": top,
        "relaxation_gap": gap,
        "mixing_time_estimate": (1.0 / gap) if gap > 1e-12 else None,
    }


def _relaxation_summary(
    W: np.ndarray,
    pi: np.ndarray,
    p_hot: np.ndarray,
    p_cold: np.ndarray,
    metric: str,
    gap: float,
    n_times: int = 120,
) -> dict[str, Any]:
    if metric == "local observable":
        # Overridden by spin builder.
        raise ValueError("local observable relaxation requires curves from builder")
    t_max = min(60.0, max(0.5, 7.0 / gap)) if gap > 1e-12 else 10.0
    times = np.linspace(0.0, t_max, int(n_times))
    modes = spectral_modes(W, pi)
    D_hot = np.asarray(distances_from_modes(modes, p_hot, times, metric=metric), dtype=float)
    D_cold = np.asarray(distances_from_modes(modes, p_cold, times, metric=metric), dtype=float)
    crossing = None
    has_mpemba = False
    for idx in range(1, len(times)):
        a = D_hot[idx - 1] - D_cold[idx - 1]
        b = D_hot[idx] - D_cold[idx]
        if a > 0.0 and b <= 0.0:
            frac = a / (a - b) if (a - b) != 0.0 else 0.0
            crossing = float(times[idx - 1] + frac * (times[idx] - times[idx - 1]))
            has_mpemba = True
            break
    return {
        "times": times,
        "D_hot": D_hot,
        "D_cold": D_cold,
        "metric": metric,
        "crossing_time": crossing,
        "has_mpemba": has_mpemba,
        "strong_mpemba": bool(has_mpemba and D_hot[0] <= 1e-12 and D_cold[0] > 1e-10),
    }


def _observation_summary(W: np.ndarray, mapping: np.ndarray | None, extra: dict[str, Any]) -> dict[str, Any] | None:
    if mapping is None:
        return None
    model = ObservationModel.from_mapping(mapping)
    out: dict[str, Any] = {
        "mapping": mapping.tolist(),
        "n_micro": int(W.shape[0]),
        "n_obs": int(model.n_obs),
        "lumpability_error": float(lumpability_error(W, model)),
        "strongly_lumpable": bool(is_strongly_lumpable(W, model)),
        "projected_stationary": projected_stationary(W, model),
    }
    try:
        detail = observed_kl_rate_semimarkov(W, mapping)
        out["observed_kl_rate"] = float(detail.get("rate"))
        out["semimarkov"] = {
            "n_edges": detail.get("n_edges"),
            "observed_jump_rate": detail.get("observed_jump_rate"),
            "residual_max": detail.get("residual_max"),
        }
    except Exception as exc:
        out["observed_kl_error"] = f"{type(exc).__name__}: {exc}"
    if "sigma_observed_semimarkov" in extra:
        out["observed_kl_model"] = float(extra["sigma_observed_semimarkov"])
    try:
        bounds = evaluate_bounds(W, model=model, include_wtd=True)
        out["bounds"] = {
            "sigma_exact": bounds.get("sigma_exact"),
            "sigma_observed": bounds.get("sigma_observed"),
            "best_sigma_micro_bound": bounds.get("best_sigma_micro_bound"),
            "best_sigma_observed_bound": bounds.get("best_sigma_observed_bound"),
            "wtd_skipped": bounds.get("wtd_skipped"),
            "link": list(bounds["link"]) if bounds.get("link") is not None else None,
            "bounds": [b.as_dict() if hasattr(b, "as_dict") else b for b in (bounds.get("bounds") or [])],
        }
    except Exception as exc:
        out["bounds_error"] = f"{type(exc).__name__}: {exc}"
    return out


def _currents_summary(W: np.ndarray, currents: list[np.ndarray] | None) -> dict[str, Any] | None:
    if not currents:
        return None
    try:
        lt = long_time_current_covariance(W, currents)
        mean = np.asarray(lt["mean_rate"], dtype=float)
        cov = np.asarray(lt["covariance_rate"], dtype=float)
        best = best_current_combination(mean, cov)
        return {
            "n_currents": len(currents),
            "mean_rates": mean,
            "covariance_rate": cov,
            "best_weights": best.get("weights"),
            "best_mean": best.get("mean"),
            "best_variance": best.get("variance"),
            "precision": best.get("precision"),
            "sigma_bound": best.get("sigma_bound"),
        }
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}"}


def _evaluate_built(
    system_info: dict[str, Any],
    parameters: dict[str, Any],
    built: dict[str, Any],
    *,
    include_bounds: bool = True,
    include_relaxation: bool = True,
    n_times: int = 120,
) -> dict[str, Any]:
    t0 = time.time()
    W = np.asarray(built["W"], dtype=float)
    pi = np.asarray(built["pi"], dtype=float)
    sigma = float(entropy_production_rate(W, pi))
    activity = float(mean_activity(W, pi))
    currents_matrix = net_edge_currents(W, pi)
    top_edges = []
    labels = built.get("labels") or []
    for i in range(W.shape[0]):
        for j in range(W.shape[0]):
            if i == j:
                continue
            val = float(currents_matrix[i, j])
            if abs(val) > 1e-10:
                top_edges.append({"from": i, "to": j, "current": val})
    top_edges.sort(key=lambda x: abs(x["current"]), reverse=True)
    spectral = _spectral_summary(W)
    gap = float(spectral["relaxation_gap"])

    relaxation = None
    if include_relaxation:
        override = built.get("relaxation_override")
        if override is not None:
            relaxation = dict(override)
            # Record the ground-state relaxation gap from the full generator too.
            eigenvalues = built.get("extra", {}).get("eigenvalues")
            if eigenvalues is not None:
                vals = np.asarray(eigenvalues, dtype=float)
                decaying = vals[(-vals.real > 1e-10) & (np.abs(vals) > 1e-8)]
                if decaying.size:
                    spectral["relaxation_gap"] = float(np.min(-decaying.real))
                    spectral["mixing_time_estimate"] = (
                        1.0 / spectral["relaxation_gap"]
                        if spectral["relaxation_gap"] > 1e-12
                        else None
                    )
        else:
            try:
                relaxation = _relaxation_summary(
                    W,
                    pi,
                    np.asarray(built["p_hot"], dtype=float),
                    np.asarray(built["p_cold"], dtype=float),
                    str(built.get("metric", "kl")),
                    gap,
                    n_times=n_times,
                )
            except Exception as exc:
                relaxation = {"error": f"{type(exc).__name__}: {exc}"}

    observation = (
        _observation_summary(W, built.get("mapping"), built.get("extra", {}))
        if include_bounds
        else None
    )
    currents = _currents_summary(W, built.get("currents")) if include_bounds else None
    if (
        observation is not None
        and "observed_kl_rate" in observation
        and math.isfinite(sigma)
        and sigma > 0
    ):
        observation["observed_to_hidden_ratio"] = float(observation["observed_kl_rate"]) / sigma

    return _jsonable(
        {
            "system": system_info,
            "parameters": parameters,
            "n_states": int(W.shape[0]),
            "generator": W,
            "stationary": pi,
            "labels": labels,
            "entropy_production": sigma,
            "entropy_production_infinite": not math.isfinite(sigma),
            "activity": activity,
            "top_current_edges": top_edges[:12],
            "spectral": spectral,
            "currents": currents,
            "observation": observation,
            "relaxation": relaxation,
            "elapsed_seconds": time.time() - t0,
        }
    )


def evaluate_system(
    system_id: str,
    params: dict[str, Any] | None = None,
    *,
    include_bounds: bool = True,
    include_relaxation: bool = True,
    n_times: int = 120,
) -> dict[str, Any]:
    """Evaluate a universal stochastic-thermodynamics preset."""
    spec = get_system(system_id)
    resolved = _coerce_params(spec, params)
    built = spec.builder(resolved)
    system_info = {
        "id": spec.id,
        "name": spec.name,
        "description": spec.description,
        "category": spec.category,
        "kind": spec.kind,
        "tags": list(spec.tags),
    }
    return _evaluate_built(
        system_info,
        resolved,
        built,
        include_bounds=include_bounds,
        include_relaxation=include_relaxation,
        n_times=n_times,
    )


def evaluate_custom_ctmc(
    payload: dict[str, Any],
    *,
    include_bounds: bool = True,
    include_relaxation: bool = True,
    n_times: int = 120,
) -> dict[str, Any]:
    """Evaluate an arbitrary user-supplied CTMC generator."""
    if not isinstance(payload, dict) or "W" not in payload:
        raise ValueError("custom CTMC payload must contain a square generator W")
    W = validate_generator(payload["W"])
    n = W.shape[0]
    pi = stationary_distribution(W)
    mapping = payload.get("mapping")
    if mapping is not None:
        mapping = np.asarray(mapping, dtype=int)
        if mapping.shape != (n,):
            raise ValueError("mapping must have one entry per microstate")
        ObservationModel.from_mapping(mapping)  # validate contiguity/labels
    labels = payload.get("labels")
    if labels is None:
        labels = [str(i) for i in range(n)]
    if len(labels) != n:
        raise ValueError("labels length must equal number of states")
    p_hot = payload.get("p_hot")
    p_cold = payload.get("p_cold")
    if p_hot is None:
        target_hot = np.zeros(n)
        target_hot[0] = 1.0
        p_hot = _mixture_p(target_hot, pi)
    else:
        p_hot = np.asarray(p_hot, dtype=float)
        if p_hot.shape != (n,) or np.any(p_hot < 0) or p_hot.sum() <= 0:
            raise ValueError("p_hot must be a nonnegative length-n distribution")
        p_hot = p_hot / p_hot.sum()
    if p_cold is None:
        target_cold = np.zeros(n)
        target_cold[n - 1 if n > 1 else 0] = 1.0
        p_cold = _mixture_p(target_cold, pi)
    else:
        p_cold = np.asarray(p_cold, dtype=float)
        if p_cold.shape != (n,) or np.any(p_cold < 0) or p_cold.sum() <= 0:
            raise ValueError("p_cold must be a nonnegative length-n distribution")
        p_cold = p_cold / p_cold.sum()
    metric = str(payload.get("metric", "kl"))
    if metric not in ("kl", "l1", "l2", "chi2", "hellinger", "max"):
        raise ValueError("unsupported relaxation metric")
    currents = [
        current_increments(n, i, j)
        for i in range(n)
        for j in range(i + 1, n)
        if abs(W[i, j]) + abs(W[j, i]) > 1e-12
    ]
    built = {
        "W": W,
        "pi": pi,
        "mapping": mapping,
        "labels": [str(x) for x in labels],
        "currents": currents,
        "p_hot": p_hot,
        "p_cold": p_cold,
        "metric": metric,
        "extra": {},
    }
    system_info = {
        "id": "custom_ctmc",
        "name": str(payload.get("name", "Custom CTMC")),
        "description": str(payload.get("description", "User-supplied CTMC generator")),
        "category": "Custom",
        "kind": "ctmc",
        "tags": ["custom"],
    }
    return _evaluate_built(
        system_info,
        {},
        built,
        include_bounds=include_bounds,
        include_relaxation=include_relaxation,
        n_times=n_times,
    )


def sweep_system(
    system_id: str,
    param: str,
    values: list[float],
    params: dict[str, Any] | None = None,
    *,
    metrics: list[str] | None = None,
) -> dict[str, Any]:
    """One-parameter sweep over a universal preset."""
    spec = get_system(system_id)
    valid = {p["name"] for p in spec.parameters}
    if param not in valid:
        raise ValueError(f"unknown sweep parameter for {system_id}: {param}")
    if not values:
        raise ValueError("sweep values must be nonempty")
    wanted = metrics or ["entropy_production", "activity", "relaxation_gap", "observed_kl"]
    rows = []
    for raw in values:
        value = float(raw)
        overrides = dict(params or {})
        overrides[param] = value
        res = evaluate_system(
            system_id,
            overrides,
            include_bounds=True,
            include_relaxation=False,
        )
        row: dict[str, Any] = {"value": value, "entropy_production": res["entropy_production"], "activity": res["activity"]}
        row["relaxation_gap"] = res["spectral"]["relaxation_gap"]
        obs = res.get("observation") or {}
        row["observed_kl"] = obs.get("observed_kl_rate")
        row["sigma_bound"] = (res.get("currents") or {}).get("sigma_bound")
        rows.append({k: row.get(k) for k in ["value", *wanted]})
    return _jsonable(
        {
            "system": system_id,
            "parameter": param,
            "parameters": _coerce_params(spec, params),
            "metrics": wanted,
            "rows": rows,
        }
    )


__all__ = [
    "METHOD_CATALOG",
    "SYSTEMS",
    "SystemDef",
    "evaluate_custom_ctmc",
    "evaluate_system",
    "get_system",
    "list_methods",
    "list_systems",
    "sweep_system",
]

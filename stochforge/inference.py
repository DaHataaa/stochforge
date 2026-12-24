"""Lower bounds on entropy production for fully and partially observed CTMCs.

All bounds here are **model-based** lower bounds computed from a generator
``W`` (or an observed coarse-grained generator) and, where needed, an
observation model.  They do not use finite trajectory samples; see
:mod:`stochforge.estimators` for data-driven estimators.

Scopes
------
``scope="sigma_micro"``
    Lower bound on the full microstate entropy production rate ``sigma(W)``.
    TUR/MTUR bounds for observed currents have this scope even when the
    observation is non-lumpable, because the TUR/MTUR inequalities hold for any
    current of the micro Markov chain.
``scope="sigma_observed"``
    Lower bound on the entropy production of the *observed* Markov chain when
    the observation is deterministic and strongly lumpable.  Hidden entropy
    production is not captured by such a bound.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

from .counting import long_time_cumulants
from .markov import stationary_distribution, validate_generator
from .mtur import long_time_current_covariance, mtur_precision
from .observation import (
    ObservationError,
    ObservationModel,
    is_strongly_lumpable,
    lumped_generator,
)
from .thermodynamics import entropy_production_rate
from .wtd import wtd_bound as _wtd_bound


class InferenceError(ValueError):
    """Raised for unsupported observation models or invalid link specifications."""


@dataclass(frozen=True)
class BoundResult:
    """A single lower bound on an entropy production rate."""

    name: str
    bound: float
    scope: str = "sigma_micro"
    details: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        return {"name": self.name, "bound": float(self.bound), "scope": self.scope, "details": dict(self.details)}


def _validate_link(link, n_obs: int) -> tuple[int, int]:
    try:
        a, b = int(link[0]), int(link[1])
    except Exception as exc:  # pragma: no cover - defensive
        raise InferenceError("link must be a pair of observed-state indices.") from exc
    if a == b or not (0 <= a < n_obs) or not (0 <= b < n_obs):
        raise InferenceError("link must be a pair of distinct valid observed-state indices.")
    return a, b


def observed_current_increments(model: ObservationModel, link) -> np.ndarray:
    """Microstate increment matrix of the net current through an observed link.

    A micro transition from any state in observed block ``a`` to any state in
    block ``b`` contributes ``+1``; a transition from ``b`` to ``a`` contributes
    ``-1``; all other transitions (including within a block) contribute ``0``.
    Requires a deterministic observation model.
    """
    if not isinstance(model, ObservationModel):
        raise InferenceError("model must be an ObservationModel.")
    if not model.is_deterministic:
        raise InferenceError("observed link currents require a deterministic observation model.")
    a, b = _validate_link(link, model.n_obs)
    mapping = model.mapping
    n = model.n_micro
    d = np.zeros((n, n), dtype=float)
    mask_a = mapping == a
    mask_b = mapping == b
    d[np.ix_(mask_a, mask_b)] = 1.0
    d[np.ix_(mask_b, mask_a)] = -1.0
    return d


def _observed_increments_list(model: ObservationModel, links) -> list[np.ndarray]:
    return [observed_current_increments(model, link) for link in links]


def _exact_or_none(value):
    return None if value is None else float(value)


def observed_link_tur_bound(W, model: ObservationModel, link) -> BoundResult:
    """TUR lower bound on ``sigma(W)`` from the net current through an observed link."""
    W = validate_generator(W)
    if not isinstance(model, ObservationModel):
        raise InferenceError("model must be an ObservationModel.")
    if W.shape[0] != model.n_micro:
        raise InferenceError("W size does not match model.n_micro.")
    d = observed_current_increments(model, link)
    lt = long_time_cumulants(W, d)
    mean = float(lt["mean_rate"])
    var = float(lt["variance_rate"])
    if var > 0.0 and mean != 0.0:
        bound = float(2.0 * mean * mean / var)
    else:
        bound = 0.0
    return BoundResult(
        name="TUR_link",
        bound=bound,
        scope="sigma_micro",
        details={
            "link": tuple(int(x) for x in link),
            "mean_rate": mean,
            "variance_rate": var,
        },
    )


def observed_mtur_bound(W, model: ObservationModel, links: Sequence) -> BoundResult:
    """MTUR lower bound on ``sigma(W)`` from a vector of observed-link currents.

    The bound is ``2 * j^T C^+ j`` where ``j`` is the vector of mean current
    rates and ``C`` their covariance rate matrix (pseudoinverse used when the
    currents are linearly dependent).
    """
    W = validate_generator(W)
    if not isinstance(model, ObservationModel):
        raise InferenceError("model must be an ObservationModel.")
    if W.shape[0] != model.n_micro:
        raise InferenceError("W size does not match model.n_micro.")
    links = [tuple(int(y) for y in link) for link in links]
    if len(links) == 0:
        raise InferenceError("links must contain at least one observed link.")
    ds = _observed_increments_list(model, links)
    lt = long_time_current_covariance(W, ds)
    mean = np.asarray(lt["mean_rate"], dtype=float)
    cov = np.asarray(lt["covariance_rate"], dtype=float)
    precision = float(mtur_precision(mean, cov))
    bound = float(2.0 * max(precision, 0.0))
    return BoundResult(
        name="MTUR",
        bound=bound,
        scope="sigma_micro",
        details={
            "links": links,
            "mean_rate": mean,
            "covariance_rate": cov,
            "precision": precision,
        },
    )


def wtd_bound_for_model(W, model: ObservationModel, link, **kwargs) -> BoundResult:
    """WTD lower bound from one observed link.

    Supported cases:

    * fully observed chain (``model`` is the identity mapping): the bound has
      scope ``sigma_micro`` and is a lower bound on ``sigma(W)``;
    * deterministic **strongly lumpable** observation: the bound is computed
      on the exact lumped observed generator and has scope ``sigma_observed``;
    * any other partially observed model raises :class:`InferenceError`,
      because the observed process is generally non-Markov and the standard
      WTD formula for a single Markov jump link does not apply directly.
    """
    W = validate_generator(W)
    if not isinstance(model, ObservationModel):
        raise InferenceError("model must be an ObservationModel.")
    if W.shape[0] != model.n_micro:
        raise InferenceError("W size does not match model.n_micro.")
    if not model.is_deterministic:
        raise InferenceError("WTD bound requires a deterministic observation model.")
    link = _validate_link(link, model.n_obs)
    if model.n_micro == model.n_obs and np.array_equal(model.mapping, np.arange(model.n_micro)):
        res = _wtd_bound(W, link, **kwargs)
        return BoundResult(
            name="WTD",
            bound=float(res["sigma_L"]),
            scope="sigma_micro",
            details={"link": link, "wtd": res},
        )
    if is_strongly_lumpable(W, model):
        W_obs = lumped_generator(W, model)
        res = _wtd_bound(W_obs, link, **kwargs)
        return BoundResult(
            name="WTD",
            bound=float(res["sigma_L"]),
            scope="sigma_observed",
            details={"link": link, "wtd": res},
        )
    raise InferenceError(
        "WTD bound for a partially observed model requires strong lumpability; "
        "the observed process is generally non-Markov."
    )


def exact_observed_entropy_production(W, model: ObservationModel) -> float:
    """Entropy production rate of the exact lumped observed chain (if lumpable)."""
    W = validate_generator(W)
    if not isinstance(model, ObservationModel):
        raise InferenceError("model must be an ObservationModel.")
    if W.shape[0] != model.n_micro:
        raise InferenceError("W size does not match model.n_micro.")
    if not model.is_deterministic or not is_strongly_lumpable(W, model):
        raise InferenceError("Observed process is not a strongly lumpable Markov chain.")
    return entropy_production_rate(lumped_generator(W, model))


def _default_observed_link(W, model: ObservationModel) -> tuple[int, int]:
    """Observed pair with maximal stationary bidirectional traffic."""
    mapping = model.mapping
    pi = stationary_distribution(W)
    n_obs = model.n_obs
    if n_obs < 2:
        raise InferenceError("At least two observed states are needed for a link current.")
    F = pi[:, None] * W
    best = (-1.0, 0, 1)
    for a in range(n_obs):
        ia = np.flatnonzero(mapping == a)
        for b in range(a + 1, n_obs):
            ib = np.flatnonzero(mapping == b)
            traffic = float(F[np.ix_(ia, ib)].sum() + F[np.ix_(ib, ia)].sum())
            if traffic > best[0]:
                best = (traffic, a, b)
    if best[0] <= 0.0:
        raise InferenceError("No observed link with positive stationary traffic.")
    return int(best[1]), int(best[2])


def evaluate_bounds(
    W,
    model: Optional[ObservationModel] = None,
    link=None,
    links: Optional[Sequence] = None,
    include_wtd: bool = True,
    wtd_kwargs: Optional[dict] = None,
) -> dict:
    """Compute all currently supported bounds for a generator and observation.

    Returns a dictionary with the exact micro entropy production, the list of
    :class:`BoundResult` objects, the best valid micro-scope lower bound and
    (for strongly lumpable observations) the exact observed entropy production
    and best observed-scope lower bound.
    """
    W = validate_generator(W)
    if model is None:
        model = ObservationModel.trivial(W.shape[0])
    if not isinstance(model, ObservationModel):
        raise InferenceError("model must be an ObservationModel.")
    if W.shape[0] != model.n_micro:
        raise InferenceError("W size does not match model.n_micro.")
    if not model.is_deterministic:
        raise InferenceError(
            "evaluate_bounds currently supports deterministic observation models."
        )
    n_obs = model.n_obs
    sigma_exact = entropy_production_rate(W)
    out = {
        "sigma_exact": float(sigma_exact),
        "bounds": [],
        "sigma_observed": None,
        "best_sigma_micro_bound": 0.0,
        "best_sigma_observed_bound": None,
        "wtd_skipped": None,
    }
    if n_obs >= 2:
        if link is None:
            link = _default_observed_link(W, model)
        link = _validate_link(link, n_obs)
        out["link"] = link
        if links is None:
            links = [link]
        links = [_validate_link(lk, n_obs) for lk in links]
        out["links"] = [tuple(lk) for lk in links]
        out["bounds"].append(observed_link_tur_bound(W, model, link))
        out["bounds"].append(observed_mtur_bound(W, model, links))
    if include_wtd:
        if n_obs < 2:
            out["wtd_skipped"] = "fewer than two observed states"
        else:
            try:
                out["bounds"].append(
                    wtd_bound_for_model(W, model, link, **(wtd_kwargs or {}))
                )
            except (InferenceError, ObservationError, ValueError) as exc:
                out["wtd_skipped"] = str(exc)
    micro = [b.bound for b in out["bounds"] if b.scope == "sigma_micro"]
    out["best_sigma_micro_bound"] = float(max(micro)) if micro else 0.0
    if is_strongly_lumpable(W, model):
        sigma_obs = entropy_production_rate(lumped_generator(W, model))
        out["sigma_observed"] = float(sigma_obs)
        obs_bounds = [b.bound for b in out["bounds"] if b.scope == "sigma_observed"]
        out["best_sigma_observed_bound"] = float(max(obs_bounds)) if obs_bounds else 0.0
    return out


__all__ = [
    "InferenceError",
    "BoundResult",
    "observed_current_increments",
    "observed_link_tur_bound",
    "observed_mtur_bound",
    "wtd_bound_for_model",
    "exact_observed_entropy_production",
    "evaluate_bounds",
]

"""Benchmark generators for partial-observation Markov models.

All generators are deterministic given a seed and return plain dictionaries
with numpy arrays, ready for tests and later inference campaigns.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from .discrete import validate_transition_matrix
from .markov import stationary_distribution, validate_generator
from .observation import ObservationModel, lumpability_error
from .thermodynamics import entropy_production_rate


def random_rate_matrix(
    n: int,
    rng: Optional[np.random.Generator] = None,
    mean_log: float = 0.0,
    sigma_log: float = 1.0,
) -> np.ndarray:
    """Irreducible CTMC generator with lognormal off-diagonal rates."""
    if n < 2:
        raise ValueError("n must be at least 2.")
    rng = np.random.default_rng() if rng is None else rng
    off = rng.lognormal(mean=mean_log, sigma=sigma_log, size=(n, n))
    np.fill_diagonal(off, 0.0)
    W = off
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def lumped_chain_from_generator(W_obs, n_hidden: int = 1) -> dict:
    """Inflate an observed generator to a strongly lumpable micro-chain.

    Each observed state ``a`` contains ``n_hidden`` microstates.  The total
    rate from any microstate in block ``a`` to block ``b`` equals
    ``W_obs[a, b]``, split equally among the ``n_hidden`` target microstates.
    """
    W_obs = validate_generator(W_obs)
    n_obs = W_obs.shape[0]
    if int(n_hidden) < 1:
        raise ValueError("n_hidden must be at least 1.")
    nh = int(n_hidden)
    n_micro = n_obs * nh
    mapping = np.repeat(np.arange(n_obs, dtype=np.int64), nh)
    model = ObservationModel.from_mapping(mapping)
    W = np.zeros((n_micro, n_micro), dtype=float)
    for a in range(n_obs):
        for b in range(n_obs):
            if a == b:
                continue
            for i in range(a * nh, (a + 1) * nh):
                W[i, b * nh : (b + 1) * nh] = W_obs[a, b] / nh
    np.fill_diagonal(W, -W.sum(axis=1))
    pi = stationary_distribution(W)
    pi_obs = stationary_distribution(W_obs)
    return {
        "name": "lumped_chain",
        "n_obs": n_obs,
        "n_micro": n_micro,
        "n_hidden": nh,
        "W": W,
        "model": model,
        "pi": pi,
        "pi_obs": pi_obs,
        "W_obs": W_obs,
        "sigma_exact": entropy_production_rate(W),
        "sigma_observed": entropy_production_rate(W_obs),
        "lumpability_error": lumpability_error(W, model),
        "strongly_lumpable": True,
    }


def random_hidden_ctmc(
    n_obs: int = 3,
    n_hidden: int = 2,
    seed: int = 0,
    lumpable: bool = False,
    sigma_log: float = 1.0,
    perturb_sigma: float = 0.6,
) -> dict:
    """Random micro-CTMC with a deterministic block observation.

    ``lumpable=True`` builds an exactly strongly lumpable chain from a random
    observed generator.  ``lumpable=False`` starts from it and multiplies every
    micro off-diagonal rate by an independent lognormal perturbation, making
    the observation non-lumpable in general.
    """
    rng = np.random.default_rng(int(seed))
    W_obs = random_rate_matrix(n_obs, rng=rng, sigma_log=sigma_log)
    base = lumped_chain_from_generator(W_obs, n_hidden=n_hidden)
    if lumpable:
        base["name"] = "hidden_lumpable"
        return base
    W = base["W"].copy()
    n_micro = W.shape[0]
    off = ~np.eye(n_micro, dtype=bool)
    W[off] *= rng.lognormal(mean=0.0, sigma=perturb_sigma, size=int(off.sum()))
    np.fill_diagonal(W, 0.0)
    np.fill_diagonal(W, -W.sum(axis=1))
    model = base["model"]
    pi = stationary_distribution(W)
    return {
        "name": "hidden_nonlumpable",
        "n_obs": n_obs,
        "n_micro": n_micro,
        "n_hidden": int(n_hidden),
        "W": W,
        "model": model,
        "pi": pi,
        "pi_obs": model.project_distribution(pi),
        "W_obs": None,
        "sigma_exact": entropy_production_rate(W),
        "sigma_observed": None,
        "lumpability_error": lumpability_error(W, model),
        "strongly_lumpable": False,
    }


def random_ctmc_benchmark(n: int = 4, seed: int = 0, sigma_log: float = 1.0) -> dict:
    """Fully observed random CTMC benchmark case."""
    rng = np.random.default_rng(int(seed))
    W = random_rate_matrix(n, rng=rng, sigma_log=sigma_log)
    model = ObservationModel.trivial(n)
    pi = stationary_distribution(W)
    return {
        "name": "random_ctmc",
        "n_obs": n,
        "n_micro": n,
        "n_hidden": 1,
        "W": W,
        "model": model,
        "pi": pi,
        "pi_obs": pi.copy(),
        "W_obs": W.copy(),
        "sigma_exact": entropy_production_rate(W),
        "sigma_observed": entropy_production_rate(W),
        "lumpability_error": 0.0,
        "strongly_lumpable": True,
    }


def alternating_ring_example(k_plus: float = 2.0, k_minus: float = 0.5) -> dict:
    """4-state driven ring observed only through parity (blocks {0,2}, {1,3}).

    The observation is strongly lumpable, but the lumped 2-state chain is
    reversible (zero observed entropy production) while the micro-chain is
    driven and has strictly positive entropy production.  Classic example of
    hidden dissipation.
    """
    if k_plus <= 0.0 or k_minus <= 0.0:
        raise ValueError("rates must be positive.")
    n = 4
    W = np.zeros((n, n), dtype=float)
    for i in range(n):
        j = (i + 1) % n
        W[i, j] += k_plus
        W[j, i] += k_minus
    np.fill_diagonal(W, -W.sum(axis=1))
    model = ObservationModel.from_mapping(np.array([0, 1, 0, 1], dtype=np.int64))
    pi = stationary_distribution(W)
    W_obs = np.array([[-(k_plus + k_minus), k_plus + k_minus], [k_plus + k_minus, -(k_plus + k_minus)]])
    return {
        "name": "alternating_ring",
        "n_obs": 2,
        "n_micro": 4,
        "n_hidden": 2,
        "W": W,
        "model": model,
        "pi": pi,
        "pi_obs": model.project_distribution(pi),
        "W_obs": W_obs,
        "sigma_exact": entropy_production_rate(W),
        "sigma_observed": entropy_production_rate(W_obs),
        "lumpability_error": lumpability_error(W, model),
        "strongly_lumpable": True,
    }


def random_hmm(
    n_hidden: int = 3,
    n_obs: int = 2,
    seed: int = 0,
    dirichlet_alpha: float = 1.0,
) -> dict:
    """Random discrete-time HMM with row-stochastic ``P`` and emission ``E``.

    Emission ``E[o, i]`` has shape ``(n_obs, n_hidden)`` and columns summing
    to one, matching :class:`ObservationModel` and :mod:`stochforge.hidden`.
    """
    if n_hidden < 1 or n_obs < 1:
        raise ValueError("n_hidden and n_obs must be positive.")
    rng = np.random.default_rng(int(seed))
    alpha = float(dirichlet_alpha)
    P = rng.dirichlet(np.full(n_hidden, alpha), size=n_hidden)
    E = rng.dirichlet(np.full(n_obs, alpha), size=n_hidden).T  # (n_obs, n_hidden)
    pi = rng.dirichlet(np.full(n_hidden, alpha))
    return {
        "name": "random_hmm",
        "n_hidden": int(n_hidden),
        "n_obs": int(n_obs),
        "P": validate_transition_matrix(P),
        "E": np.asarray(E, dtype=float),
        "pi": np.asarray(pi, dtype=float),
    }


def benchmark_suite(kind: str, n_samples: int = 10, seed: int = 0) -> list[dict]:
    """Generate reproducible lists of benchmark cases.

    ``kind`` is one of ``"random_ctmc"``, ``"hidden_lumpable"``,
    ``"hidden_nonlumpable"``, ``"hmm"``.
    """
    kind = str(kind).lower()
    rng = np.random.default_rng(int(seed))
    out: list[dict] = []
    for _ in range(int(n_samples)):
        s = int(rng.integers(0, 2**31 - 1))
        if kind == "random_ctmc":
            n = int(rng.integers(3, 7))
            out.append(random_ctmc_benchmark(n=n, seed=s))
        elif kind == "hidden_lumpable":
            n_obs = int(rng.integers(2, 5))
            n_hidden = int(rng.integers(2, 4))
            out.append(random_hidden_ctmc(n_obs=n_obs, n_hidden=n_hidden, seed=s, lumpable=True))
        elif kind == "hidden_nonlumpable":
            n_obs = int(rng.integers(2, 5))
            n_hidden = int(rng.integers(2, 4))
            out.append(random_hidden_ctmc(n_obs=n_obs, n_hidden=n_hidden, seed=s, lumpable=False))
        elif kind == "hmm":
            out.append(
                random_hmm(
                    n_hidden=int(rng.integers(2, 6)),
                    n_obs=int(rng.integers(2, 5)),
                    seed=s,
                )
            )
        else:
            raise ValueError(f"Unknown benchmark kind {kind!r}.")
    return out


__all__ = [
    "random_rate_matrix",
    "lumped_chain_from_generator",
    "random_hidden_ctmc",
    "random_ctmc_benchmark",
    "alternating_ring_example",
    "random_hmm",
    "benchmark_suite",
]

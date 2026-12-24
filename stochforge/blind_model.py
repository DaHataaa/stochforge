"""Minimal analytical model of current-blind, trajectory-visible dissipation.

The canonical **blind cycle** has five hidden states ``0..4`` and four observed
blocks

    obs 0 = {1},   obs 1 = {0},   obs 2 = {2},   obs 3 = {3, 4},

i.e. ``mapping = [1, 0, 2, 3, 3]``.  Hidden forward transitions are

    0 -> 1  (k)      1 -> 4  (a)      1 -> 3  (b)      3 -> 4  (c)
    4 -> 0  (d)      1 -> 2  (e)      2 -> 0  (g)

and every forward edge ``i -> j`` has a reverse edge ``j -> i`` with rate
``rho * rate(i -> j)``; all rates are multiplied by ``scale``.  State 0 is the
singleton block B, state 1 is A, state 2 is a slow trap C, and states 3 and 4
are merged into the two-state observed block D.

Three analytical facts organise the model.

1. **Unidirectional limit** (``rho -> 0``).  With

       Den = c d g (a+b+e) + c d g k + c d e k + b d g k + c g k (a+b),

   the stationary weights are

       pi0 = c d g (a+b+e)/Den,   pi1 = c d g k/Den,
       pi2 = c d e k/Den,         pi3 = b d g k/Den,
       pi4 = c g k (a+b)/Den.

   The hidden forward activity and the observed block-jump activity are

       A_hidden = c d g k (3a + 4b + 3e) / Den,
       A_obs    = 3 c d g k (a + b + e) / Den.

   The last forward transition ``3 -> 4`` is invisible because states 3 and 4
   belong to the same observed block.  Hence the exact leading-order visibility
   efficiency is

       kappa = A_obs / A_hidden = 3(a+b+e) / (3a + 4b + 3e)  in [3/4, 1].

   Since hidden entropy production is
   ``sigma ~ A_hidden * ln(1/rho)`` while the observed-path KL rate is
   ``R_obs ~ A_obs * ln(1/rho)``, we have ``R_obs / sigma -> kappa`` as
   ``rho -> 0`` (with a positive O(1/ln(1/rho)) correction).

2. **Exact observed-path KL rate at finite rho.**  Because every neighbour of
   the only non-singleton block D is a singleton, the observed jump process is
   a Markov renewal process on directed observed edges.  Its exact KL rate is
   computed deterministically by :mod:`stochforge.semimarkov` (no Monte Carlo).

3. **Current blindness via a slow trap.**  State 2 is entered from A at rate
   ``e`` and leaves to B at rate ``g``.  For ``e, g -> 0`` the observed currents
   are intermittent: the trap contributes a zero-frequency noise
   ``D_trap ~ 1/g`` that dominates the current covariance.  The single-link TUR
   bound scales as

       B_link ~ g + g^2 W_active / e,
       W_active = (a+b)/k + 1 + b/c + (a+b)/d,

   and the full MTUR bound over all observed links is also O(g + g^2/e).
   Thus ``old_bound / sigma -> 0`` while ``R_obs / sigma -> kappa`` stays
   finite: current bounds become blind, trajectory irreversibility does not.

References: internal derivation in ``docs/ANALYTICAL_BLIND_MODEL.md``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .markov import stationary_distribution, validate_generator
from .semimarkov import observed_kl_rate_semimarkov
from .thermodynamics import entropy_production_rate


BLIND_MAPPING = np.array([1, 0, 2, 3, 3], dtype=np.int64)


def _positive(name: str, value: float, *, allow_zero: bool = False) -> float:
    out = float(value)
    if not np.isfinite(out):
        raise ValueError(f"{name} must be finite.")
    if allow_zero:
        if out < 0.0:
            raise ValueError(f"{name} must be non-negative.")
    elif out <= 0.0:
        raise ValueError(f"{name} must be strictly positive.")
    return out


@dataclass(frozen=True)
class BlindCycleModel:
    """Five-state canonical blind-cycle CTMC with four deterministic blocks."""

    k: float = 1.0
    a: float = 0.9
    b: float = 0.1
    c: float = 1.0
    d: float = 1.0
    e: float = 2e-4
    g: float = 2e-4
    rho: float = 1e-4
    scale: float = 1.0

    def __post_init__(self) -> None:
        object.__setattr__(self, "k", _positive("k", self.k))
        object.__setattr__(self, "a", _positive("a", self.a, allow_zero=True))
        object.__setattr__(self, "b", _positive("b", self.b, allow_zero=True))
        object.__setattr__(self, "c", _positive("c", self.c))
        object.__setattr__(self, "d", _positive("d", self.d))
        object.__setattr__(self, "e", _positive("e", self.e))
        object.__setattr__(self, "g", _positive("g", self.g))
        object.__setattr__(self, "rho", _positive("rho", self.rho))
        object.__setattr__(self, "scale", _positive("scale", self.scale))
        if self.a + self.b <= 0.0:
            raise ValueError("a + b must be positive (state 1 must reach block D).")
        if not (0.0 < self.rho < 1.0):
            raise ValueError("rho must lie strictly between 0 and 1.")

    # ------------------------------------------------------------------
    # basic objects
    # ------------------------------------------------------------------
    @property
    def mapping(self) -> np.ndarray:
        return BLIND_MAPPING.copy()

    @property
    def n_hidden(self) -> int:
        return 5

    @property
    def n_obs(self) -> int:
        return 4

    @property
    def forward_edges(self) -> dict[tuple[int, int], float]:
        return {
            (0, 1): self.scale * self.k,
            (1, 4): self.scale * self.a,
            (1, 3): self.scale * self.b,
            (3, 4): self.scale * self.c,
            (4, 0): self.scale * self.d,
            (1, 2): self.scale * self.e,
            (2, 0): self.scale * self.g,
        }

    def generator(self) -> np.ndarray:
        """Full 5x5 hidden generator ``W`` (reverse rates are ``rho`` times forward)."""
        W = np.zeros((5, 5), dtype=float)
        for (i, j), rate in self.forward_edges.items():
            W[i, j] += rate
            W[j, i] += self.rho * rate
        np.fill_diagonal(W, -W.sum(axis=1))
        return validate_generator(W)

    # ------------------------------------------------------------------
    # closed-form unidirectional (rho -> 0) quantities
    # ------------------------------------------------------------------
    def _weights_unidirectional(self) -> np.ndarray:
        k, a, b, c, d, e, g = self.k, self.a, self.b, self.c, self.d, self.e, self.g
        return np.array(
            [
                c * d * g * (a + b + e),
                c * d * g * k,
                c * d * e * k,
                b * d * g * k,
                c * g * k * (a + b),
            ],
            dtype=float,
        )

    def stationary_unidirectional(self) -> np.ndarray:
        """Closed-form stationary distribution for ``rho -> 0``."""
        w = self._weights_unidirectional()
        return w / np.sum(w)

    def hidden_activity_unidirectional(self) -> float:
        """Forward jump rate in the unidirectional limit (includes base scale)."""
        w = self._weights_unidirectional()
        den = float(np.sum(w))
        return float(self.scale * w[1] * (3.0 * self.a + 4.0 * self.b + 3.0 * self.e) / den)

    def observed_activity_unidirectional(self) -> float:
        """Observed block-jump rate in the unidirectional limit."""
        w = self._weights_unidirectional()
        den = float(np.sum(w))
        return float(self.scale * w[1] * 3.0 * (self.a + self.b + self.e) / den)

    def visibility_efficiency(self) -> float:
        """Activity ratio ``A_obs / A_hidden``: kappa in ``[3/4, 1]``."""
        return float(
            3.0 * (self.a + self.b + self.e)
            / (3.0 * self.a + 4.0 * self.b + 3.0 * self.e)
        )

    def kl_ratio_limit(self) -> float:
        """Leading ``R_obs / sigma`` as ``rho -> 0`` at fixed positive rates.

        For ``a > 0`` this is :meth:`visibility_efficiency` (the direct branch
        1 -> 4 supplies reverse observed paths with ``rho^K`` scaling).  At the
        degenerate point ``a = 0`` the direct branch is absent, the forced
        internal jump 3 -> 4 is also exposed by the reversed likelihood, and
        the limit jumps to 1.
        """
        if self.a == 0.0:
            return 1.0
        return self.visibility_efficiency()

    def active_state_weight(self) -> float:
        """``W_active = (a+b)/k + 1 + b/c + (a+b)/d`` (dimensionless)."""
        return float(
            (self.a + self.b) / self.k + 1.0 + self.b / self.c + (self.a + self.b) / self.d
        )

    def active_state_probability_of_A(self) -> float:
        """Conditional probability of hidden state 1 (block A) inside active periods."""
        return float(1.0 / self.active_state_weight())

    def trap_occupation_unidirectional(self) -> float:
        """Stationary occupation of the slow trap state 2 for ``rho -> 0``."""
        w = self._weights_unidirectional()
        return float(w[2] / np.sum(w))

    def mean_active_excursion(self) -> float:
        """Renewal estimate of the mean active time between trap entries."""
        return float(1.0 / (self.scale * self.e * self.active_state_probability_of_A()))

    def mean_trap_time(self) -> float:
        """Mean residence time in the slow trap state 2."""
        return float(1.0 / (self.scale * self.g))

    # ------------------------------------------------------------------
    # exact / asymptotic thermodynamics and trajectory inference
    # ------------------------------------------------------------------
    def stationary(self) -> np.ndarray:
        return stationary_distribution(self.generator())

    def entropy_production(self) -> float:
        """Exact hidden entropy production rate ``sigma(W)``."""
        return float(entropy_production_rate(self.generator()))

    def entropy_production_asymptotic(self) -> float:
        """Leading ``ln(1/rho)`` term of ``sigma(W)`` as ``rho -> 0``."""
        return float(self.hidden_activity_unidirectional() * np.log(1.0 / self.rho))

    def observed_kl_asymptotic_rate(self) -> float:
        """Leading ``ln(1/rho)`` term of the observed-path KL rate as ``rho -> 0``."""
        return float(self.observed_activity_unidirectional() * np.log(1.0 / self.rho))

    def observed_kl_rate(self) -> float:
        """Exact observed-path KL rate for finite ``rho`` (Markov-renewal formula)."""
        return float(observed_kl_rate_semimarkov(self.generator(), self.mapping)["rate"])

    def observed_kl_detail(self) -> dict:
        """Detailed exact Markov-renewal calculation."""
        return observed_kl_rate_semimarkov(self.generator(), self.mapping)

    def single_link_tur_slow_trap_asymptotic(self, e: float | None = None, g: float | None = None) -> float:
        """Leading slow-trap TUR bound for a single active-cycle link.

        ``B_link ~ g_eff + g_eff^2 W_active / e_eff`` for small ``e, g``.
        """
        e_eff = self.scale * (self.e if e is None else float(e))
        g_eff = self.scale * (self.g if g is None else float(g))
        if e_eff <= 0.0 or g_eff <= 0.0:
            raise ValueError("e and g must be positive for the slow-trap asymptotic.")
        return float(g_eff + g_eff**2 * self.active_state_weight() / e_eff)

    def old_bounds(self) -> dict:
        """Exact model-based TUR/MTUR bounds on observed links (no sampling)."""
        from .inference import (
            observed_link_tur_bound,
            observed_mtur_bound,
        )
        from .observation import ObservationModel

        W = self.generator()
        model = ObservationModel.from_mapping(self.mapping)
        links = [(a, b) for a in range(self.n_obs) for b in range(a + 1, self.n_obs)]
        mtur = observed_mtur_bound(W, model, links)
        link_bounds = [observed_link_tur_bound(W, model, link) for link in links]
        best_link = max(link_bounds, key=lambda r: r.bound)
        return {
            "links": links,
            "mtur_bound": float(mtur.bound),
            "mtur_details": mtur.details,
            "best_link": tuple(best_link.details["link"]),
            "best_link_tur_bound": float(best_link.bound),
            "best_link_details": best_link.details,
            "all_link_bounds": {tuple(b.details["link"]): float(b.bound) for b in link_bounds},
        }

    def summary(self) -> dict:
        """All key analytical and numerical characteristics in one dictionary."""
        W = self.generator()
        sigma = float(entropy_production_rate(W))
        bounds = self.old_bounds()
        detail = observed_kl_rate_semimarkov(W, self.mapping)
        kl = float(detail["rate"])
        kappa = self.visibility_efficiency()
        b = bounds["mtur_bound"]
        bl = bounds["best_link_tur_bound"]
        return {
            "rates": {
                "k": self.k,
                "a": self.a,
                "b": self.b,
                "c": self.c,
                "d": self.d,
                "e": self.e,
                "g": self.g,
                "rho": self.rho,
                "scale": self.scale,
            },
            "mapping": self.mapping.tolist(),
            "sigma_exact": sigma,
            "sigma_asymptotic": self.entropy_production_asymptotic(),
            "hidden_activity_unidirectional": self.hidden_activity_unidirectional(),
            "observed_activity_unidirectional": self.observed_activity_unidirectional(),
            "observed_jump_rate": float(detail["observed_jump_rate"]),
            "mean_wait": float(detail["mean_wait"]),
            "visibility_efficiency_kappa": kappa,
            "observed_kl_rate_exact": kl,
            "observed_kl_asymptotic_rate": self.observed_kl_asymptotic_rate(),
            "observed_kl_ratio_exact": float(kl / sigma) if sigma > 0.0 else float("nan"),
            "observed_kl_ratio_asymptotic": self.kl_ratio_limit(),
            "old_mtur_bound": float(b),
            "old_mtur_ratio": float(b / sigma) if sigma > 0.0 else float("nan"),
            "old_best_link": bounds["best_link"],
            "old_best_link_tur_bound": float(bl),
            "old_best_link_ratio": float(bl / sigma) if sigma > 0.0 else float("nan"),
            "single_link_tur_asymptotic": self.single_link_tur_slow_trap_asymptotic(),
            "active_state_weight": self.active_state_weight(),
            "trap_occupation_unidirectional": self.trap_occupation_unidirectional(),
            "mean_active_excursion": self.mean_active_excursion(),
            "mean_trap_time": self.mean_trap_time(),
            "stationary_exact": [float(x) for x in stationary_distribution(W)],
            "stationary_unidirectional": [float(x) for x in self.stationary_unidirectional()],
        }


def symbolic_unidirectional_formulas() -> dict:
    """SymPy expressions for the closed-form unidirectional formulas.

    Returns a dictionary containing ``pi`` (list of 5 expressions), ``Den``,
    ``A_hidden``, ``A_obs``, ``kappa``, ``W_active`` and ``B_link``.
    """
    import sympy as sp

    k, a, b, c, d, e, g = sp.symbols("k a b c d e g", positive=True)
    den = (
        c * d * g * (a + b + e)
        + c * d * g * k
        + c * d * e * k
        + b * d * g * k
        + c * g * k * (a + b)
    )
    weights = [
        c * d * g * (a + b + e),
        c * d * g * k,
        c * d * e * k,
        b * d * g * k,
        c * g * k * (a + b),
    ]
    pi = [sp.cancel(w / den) for w in weights]
    A_hidden = sp.cancel(sp.factor(c * d * g * k * (3 * a + 4 * b + 3 * e) / den))
    A_obs = sp.cancel(sp.factor(3 * c * d * g * k * (a + b + e) / den))
    kappa = sp.simplify(sp.cancel(A_obs / A_hidden))
    W_active = sp.simplify((a + b) / k + 1 + b / c + (a + b) / d)
    B_link = sp.simplify(g + g**2 * W_active / e)
    return {
        "symbols": {"k": k, "a": a, "b": b, "c": c, "d": d, "e": e, "g": g},
        "Den": den,
        "weights": weights,
        "pi": pi,
        "A_hidden": A_hidden,
        "A_obs": A_obs,
        "kappa": kappa,
        "W_active": W_active,
        "B_link": B_link,
    }


__all__ = [
    "BLIND_MAPPING",
    "BlindCycleModel",
    "symbolic_unidirectional_formulas",
]

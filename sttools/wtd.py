"""Waiting-time distribution (WTD) bound and link TUR bound on entropy production.

For a stationary CTMC observed only through one bidirectional link ``a <-> b``
the WTD bound of Van der Meer, Ertel & Seifert (PRX 12, 031025 (2022)) and
Harunari et al. (PRX 12, 041026 (2022)) reads

    sigma_L = sigma_l + sigma_t,

    h_K = pi_b W[b, a] + pi_a W[a, b],
    P(+) = pi_b W[b, a] / h_K,     P(-) = pi_a W[a, b] / h_K,
    sigma_l = h_K [P(+) - P(-)] ln(P(+|+) / P(-|-)),

    sigma_t = h_K [ P(+) P(+|+) D_KL(psi_++ || psi_--)
                    + P(-) P(-|-) D_KL(psi_-- || psi_++) ],

with the survival generator ``S`` obtained from ``W`` by deleting the two
observed off-diagonal rates (diagonal unchanged).  The waiting-time densities
are

    psi_++(t) = -[exp(t S)]_{a,b} / (S^{-1})_{a,b},
    psi_--(t) = -[exp(t S)]_{b,a} / (S^{-1})_{b,a}.

The TUR bound obtained from the current through the same link is
``sigma_TUR = 2 j**2 / Var_rate``.  Jie Gu (arXiv:2601.04039) exhibited
four-state counterexamples where ``sigma_L < sigma_TUR``; the explicit matrix
from that paper is reproduced in :func:`counterexample_2601_04039`, and
:func:`search_wtd_tur_counterexample` samples random four-state networks to
find new ones.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from .counting import current_increments, long_time_cumulants
from .markov import stationary_distribution, validate_generator
from .thermodynamics import entropy_production_rate


def _prepare_link(W: np.ndarray, link) -> tuple[int, int]:
    n = W.shape[0]
    if link is None:
        # Default to the highest-traffic pair.
        pi = stationary_distribution(W)
        best = (-1.0, 0, 1)
        for i in range(n):
            for j in range(i + 1, n):
                traffic = pi[i] * W[i, j] + pi[j] * W[j, i]
                if traffic > best[0]:
                    best = (traffic, i, j)
        return int(best[1]), int(best[2])
    a, b = int(link[0]), int(link[1])
    if a == b or not (0 <= a < n) or not (0 <= b < n):
        raise ValueError("link must be a pair of distinct valid state indices.")
    return a, b


def best_observed_link(W) -> tuple[int, int]:
    """Return the bidirectional pair with the highest stationary traffic."""
    W = validate_generator(W)
    return _prepare_link(W, None)


def link_tur_bound(W, link=None) -> dict:
    """TUR entropy-production bound from the current through one observed link."""
    W = validate_generator(W)
    a, b = _prepare_link(W, link)
    d = current_increments(W.shape[0], a, b)
    lt = long_time_cumulants(W, d)
    mean_rate = float(lt["mean_rate"])
    var_rate = float(lt["variance_rate"])
    if var_rate <= 0.0 or mean_rate == 0.0:
        sigma_tur = 0.0 if mean_rate == 0.0 else float("inf")
    else:
        sigma_tur = float(2.0 * mean_rate * mean_rate / var_rate)
    return {
        "link": (a, b),
        "mean_rate": mean_rate,
        "variance_rate": var_rate,
        "sigma_TUR": sigma_tur,
    }


def wtd_bound(
    W,
    link=None,
    tail_factor: float = 40.0,
    n_grid: int = 8000,
    t_min: float = 1e-12,
    eps: float = 1e-300,
    return_curves: bool = False,
) -> dict:
    """Waiting-time distribution lower bound on the entropy production rate.

    Follows the numerical recipe of arXiv:2601.04039: eigendecomposition of the
    survival generator ``S``, uniform time grid up to ``tail_factor / alpha``
    (``alpha = -max Re eig(S)``), trapezoidal normalisation of the waiting-time
    densities and trapezoidal KL integrals.

    Returns a dict with ``sigma_L``, ``sigma_l``, ``sigma_t``, ``traffic``,
    ``P_plus``, ``P_minus``, ``P_same_plus``, ``P_same_minus``, ``link``,
    ``alpha``, ``t_max``.  With ``return_curves=True`` the time grid and both
    densities are included as well.
    """
    W = validate_generator(W)
    n = W.shape[0]
    if not np.isfinite(tail_factor) or tail_factor <= 0.0:
        raise ValueError("tail_factor must be finite and positive.")
    if int(n_grid) < 2:
        raise ValueError("n_grid must be at least 2.")
    if t_min < 0.0 or not np.isfinite(t_min):
        raise ValueError("t_min must be finite and non-negative.")
    a, b = _prepare_link(W, link)
    if W[a, b] <= 0.0 or W[b, a] <= 0.0:
        raise ValueError("The observed link must be bidirectional with positive rates.")
    pi = stationary_distribution(W)
    traffic = float(pi[b] * W[b, a] + pi[a] * W[a, b])
    if traffic <= 0.0:
        raise ValueError("Observed link has zero stationary traffic.")
    p_plus = float(pi[b] * W[b, a] / traffic)
    p_minus = float(pi[a] * W[a, b] / traffic)

    S = np.array(W, dtype=float, copy=True)
    S[a, b] = 0.0
    S[b, a] = 0.0
    try:
        S_inv = np.linalg.inv(S)
    except np.linalg.LinAlgError as exc:  # pragma: no cover - defensive
        raise ValueError("Survival generator is singular; link may disconnect the chain.") from exc

    p_same_plus = float(-W[b, a] * S_inv[a, b])
    p_same_minus = float(-W[a, b] * S_inv[b, a])
    if not (p_same_plus > 0.0 and p_same_minus > 0.0):
        raise ValueError("Conditional same-direction probabilities are not positive.")

    # Eigen-decomposition of the survival generator.
    lam, V = np.linalg.eig(S)
    alpha = float(-np.max(lam.real))
    if not (alpha > 0.0):
        raise ValueError("Survival generator has no decaying modes.")
    t_max = float(tail_factor / alpha)
    if t_max <= t_min:
        raise ValueError("t_min must be smaller than t_max = tail_factor / alpha.")
    times = np.linspace(float(t_min), t_max, int(n_grid))
    # exp(t S)_{i,j} = sum_m V[i,m] exp(lam_m t) V_inv[m,j].
    # Fall back to direct matrix exponentials if the eigendecomposition is
    # numerically unreliable (e.g. a nearly defective S).
    use_eig = True
    try:
        V_inv = np.linalg.inv(V)
        if not np.all(np.isfinite(V_inv)):
            use_eig = False
        else:
            norm_S = max(1.0, float(np.linalg.norm(S, ord=np.inf)))
            residual = float(np.max(np.abs(S @ V - V * lam[None, :])))
            if residual > 1e-8 * norm_S or np.linalg.cond(V) > 1e12:
                use_eig = False
    except np.linalg.LinAlgError:
        use_eig = False
    if use_eig:
        phase = np.exp(np.outer(times, lam))  # (M, n) complex
        entry_ab = (phase * (V[a, :] * V_inv[:, b])[None, :]).real.sum(axis=1)
        entry_ba = (phase * (V[b, :] * V_inv[:, a])[None, :]).real.sum(axis=1)
    else:  # pragma: no cover - rare defective survival generator
        from scipy.linalg import expm

        entry_ab = np.empty(times.size, dtype=float)
        entry_ba = np.empty(times.size, dtype=float)
        for k, t in enumerate(times):
            E = expm(S * float(t))
            entry_ab[k] = float(E[a, b])
            entry_ba[k] = float(E[b, a])
    psi_pp = -entry_ab / S_inv[a, b]
    psi_mm = -entry_ba / S_inv[b, a]
    psi_pp = np.clip(psi_pp, 0.0, None)
    psi_mm = np.clip(psi_mm, 0.0, None)
    norm_pp = float(np.trapezoid(psi_pp, times))
    norm_mm = float(np.trapezoid(psi_mm, times))
    if not (norm_pp > 0.0 and norm_mm > 0.0):
        raise ValueError("Waiting-time densities could not be normalised.")
    psi_pp = psi_pp / norm_pp
    psi_mm = psi_mm / norm_mm

    def _kl(f, g):
        ff = np.maximum(f, eps)
        gg = np.maximum(g, eps)
        integrand = np.where(f > 0.0, f * np.log(ff / gg), 0.0)
        return float(max(np.trapezoid(integrand, times), 0.0))

    kl_pp_mm = _kl(psi_pp, psi_mm)
    kl_mm_pp = _kl(psi_mm, psi_pp)

    sigma_l = float(traffic * (p_plus - p_minus) * np.log(p_same_plus / p_same_minus))
    sigma_t = float(
        traffic
        * (
            p_plus * p_same_plus * kl_pp_mm
            + p_minus * p_same_minus * kl_mm_pp
        )
    )
    sigma_L = float(sigma_l + sigma_t)
    out = {
        "link": (a, b),
        "sigma_L": sigma_L,
        "sigma_l": sigma_l,
        "sigma_t": sigma_t,
        "traffic": traffic,
        "P_plus": p_plus,
        "P_minus": p_minus,
        "P_same_plus": p_same_plus,
        "P_same_minus": p_same_minus,
        "KL_plus_minus": kl_pp_mm,
        "KL_minus_plus": kl_mm_pp,
        "alpha": alpha,
        "t_max": t_max,
    }
    if return_curves:
        out["times"] = times
        out["psi_pp"] = psi_pp
        out["psi_mm"] = psi_mm
    return out


def entropy_bounds(
    W,
    link=None,
    tail_factor: float = 40.0,
    n_grid: int = 8000,
) -> dict:
    """Compare exact entropy production with the TUR and WTD lower bounds."""
    W = validate_generator(W)
    a, b = _prepare_link(W, link)
    sigma = entropy_production_rate(W)
    tur = link_tur_bound(W, (a, b))
    wtd = wtd_bound(W, (a, b), tail_factor=tail_factor, n_grid=n_grid)
    return {
        "link": (a, b),
        "sigma_exact": float(sigma),
        "sigma_TUR": tur["sigma_TUR"],
        "sigma_WTD": wtd["sigma_L"],
        "sigma_l": wtd["sigma_l"],
        "sigma_t": wtd["sigma_t"],
        "tur_bound": tur,
        "wtd": wtd,
        "wtd_tighter_than_tur": bool(wtd["sigma_L"] >= tur["sigma_TUR"] - 1e-7),
        "both_valid": bool(
            wtd["sigma_L"] <= sigma + 1e-6 * max(1.0, sigma)
            and tur["sigma_TUR"] <= sigma + 1e-6 * max(1.0, sigma)
        ),
    }


def counterexample_2601_04039() -> dict:
    """Explicit four-state counterexample from arXiv:2601.04039 (Eq. 12).

    The paper uses the column convention; the matrix returned here is its
    transpose so that it follows the row-generator convention of sttools.
    The observed link is ``(0, 3)``.
    """
    W = np.array(
        [
            [-58.0, 11.0, 5.0, 42.0],
            [3.0, -50.0, 27.0, 20.0],
            [37.0, 3.0, -44.0, 4.0],
            [24.0, 51.0, 4.0, -79.0],
        ]
    )
    return {"W": W, "link": (0, 3)}


def search_wtd_tur_counterexample(
    seed: int = 0,
    max_trials: int = 20000,
    n: int = 4,
    link: tuple[int, int] = (0, 3),
    mu: float = 0.0,
    sigma_log: float = 1.0,
    n_grid: int = 2000,
    tail_factor: float = 30.0,
    verify_grid: int = 8000,
    verify_tail: float = 40.0,
) -> Optional[dict]:
    """Random search for a network with ``sigma_WTD < sigma_TUR``.

    Off-diagonal rates are drawn independently from a lognormal distribution
    (following arXiv:2601.04039) and the diagonal is fixed by row conservation.
    Candidates are screened with a cheaper WTD grid and then verified at the
    high-resolution settings used in the paper.  Returns a dict with the
    generator, bounds and diagnostics, or ``None`` if no counterexample was
    found within ``max_trials``.
    """
    rng = np.random.default_rng(seed)
    a, b = int(link[0]), int(link[1])
    if a == b or not (0 <= a < n) or not (0 <= b < n):
        raise ValueError("link must be a pair of distinct valid state indices.")
    for trial in range(int(max_trials)):
        off = rng.lognormal(mean=mu, sigma=sigma_log, size=(n, n))
        np.fill_diagonal(off, 0.0)
        W = off.copy()
        np.fill_diagonal(W, -W.sum(axis=1))
        try:
            tur = link_tur_bound(W, (a, b))
            if not np.isfinite(tur["sigma_TUR"]) or tur["sigma_TUR"] <= 0.0:
                continue
            wtd_fast = wtd_bound(
                W, (a, b), tail_factor=tail_factor, n_grid=n_grid
            )
            if not np.isfinite(wtd_fast["sigma_L"]) or wtd_fast["sigma_L"] <= 0.0:
                continue
            if wtd_fast["sigma_L"] >= tur["sigma_TUR"] - 1e-6:
                continue
            wtd_full = wtd_bound(
                W, (a, b), tail_factor=verify_tail, n_grid=verify_grid
            )
            if not (np.isfinite(wtd_full["sigma_L"]) and wtd_full["sigma_L"] > 0.0):
                continue
            if wtd_full["sigma_L"] < tur["sigma_TUR"] - 1e-6:
                sigma_exact = entropy_production_rate(W)
                return {
                    "W": W,
                    "link": (a, b),
                    "trial": trial,
                    "seed": int(seed),
                    "sigma_exact": float(sigma_exact),
                    "sigma_TUR": tur["sigma_TUR"],
                    "sigma_WTD": wtd_full["sigma_L"],
                    "sigma_l": wtd_full["sigma_l"],
                    "sigma_t": wtd_full["sigma_t"],
                    "mean_rate": tur["mean_rate"],
                    "variance_rate": tur["variance_rate"],
                    "wtd": wtd_full,
                    "tur": tur,
                }
        except (ValueError, np.linalg.LinAlgError):
            continue
    return None


__all__ = [
    "best_observed_link",
    "link_tur_bound",
    "wtd_bound",
    "entropy_bounds",
    "counterexample_2601_04039",
    "search_wtd_tur_counterexample",
]

"""Continuous-time hidden Markov forward likelihood for event-time trajectories.

We observe a CTMC with microstate generator ``W`` only through a deterministic
partition ``mapping: microstate -> observed state``.  An observed trajectory is
a compressed event path: observed states ``s_0, ..., s_K`` and waiting-time
durations ``d_0, ..., d_K`` (the last interval is censored at the observation
horizon ``T = sum_k d_k``).

For a generator ``G`` and stationary initial distribution ``pi`` the probability
density of the observed path is computed by block forward recursion:

    v = pi restricted to block s_0, normalised;  loglik = log(sum v)
    for k = 0 .. K-1:
        v <- v exp(G[s_k, s_k] d_k)
        w <- v G[s_k, s_{k+1}]              (density of the observed jump)
        m = sum(w);  loglik += log m;  v = w / m
    v <- v exp(G[s_K, s_K] d_K)
    loglik += log(sum v)

The time-reversed hidden generator is

    W^R[i, j] = pi[j] W[j, i] / pi[i]   (i != j),

with the diagonal fixed by row sums.  For the observed path

    R(path) = log P_fwd(path) - log P_rev(path),   E[R]/T <= sigma_exact(W)

by the data-processing inequality (the hidden path KL expectation equals
``T * sigma_exact``; observations are a deterministic function of the path).
Block evolutions use cached eigendecompositions with an automatic ``expm``
fallback for defective / ill-conditioned blocks.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import expm

from .markov import MarkovChainError, stationary_distribution, validate_generator
from .observation import ObservationError, ObservationModel


class CTHMMError(ValueError):
    """Raised for invalid continuous-time HMM inputs or paths."""


def _validate_mapping(mapping, n_micro: int) -> np.ndarray:
    try:
        model = ObservationModel.from_mapping(mapping)
    except ObservationError as exc:
        raise CTHMMError(str(exc)) from exc
    if model.n_micro != int(n_micro):
        raise CTHMMError("mapping length must equal the dimension of W.")
    return model.mapping.copy()


def _validate_path(states, durations, n_obs: int):
    s = np.asarray(states)
    d = np.asarray(durations, dtype=float)
    if s.ndim != 1 or d.ndim != 1 or s.size == 0 or s.size != d.size:
        raise CTHMMError("states and durations must be non-empty 1-D arrays of equal length.")
    if not np.issubdtype(s.dtype, np.integer):
        if not np.all(np.equal(np.mod(s, 1), 0)):
            raise CTHMMError("states must be integers.")
        s = s.astype(np.int64)
    s = s.astype(np.int64, copy=False)
    if np.any(s < 0) or np.any(s >= int(n_obs)):
        raise CTHMMError("observed state index out of range.")
    if not np.all(np.isfinite(d)) or np.any(d < -1e-15):
        raise CTHMMError("durations must be finite and non-negative.")
    if np.any(d < 0.0):
        d = np.clip(d, 0.0, None)
    if s.size > 1 and np.any(s[1:] == s[:-1]):
        raise CTHMMError(
            "consecutive observed states must differ (compressed path); merge equal states first."
        )
    return s, d


def time_reversed_generator(W, pi, tol: float = 1e-9) -> np.ndarray:
    """Time-reversed generator ``W^R`` for stationary distribution ``pi``."""
    W = validate_generator(W)
    n = W.shape[0]
    pi = np.asarray(pi, dtype=float)
    if pi.shape != (n,) or not np.all(np.isfinite(pi)) or np.any(pi <= 0.0):
        raise CTHMMError("pi must be a strictly positive stationary distribution.")
    s = float(pi.sum())
    if abs(s - 1.0) > 1e-8 * max(1.0, s):
        raise CTHMMError("pi must be normalised.")
    scale = max(1.0, float(np.max(np.abs(W))))
    if not np.allclose(pi @ W, 0.0, atol=tol * scale):
        raise CTHMMError("pi must be stationary for W.")
    WR = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            if i != j:
                WR[i, j] = pi[j] * W[j, i] / pi[i]
    np.fill_diagonal(WR, 0.0)
    WR = np.clip(WR, 0.0, None)
    np.fill_diagonal(WR, -WR.sum(axis=1))
    return WR


class _BlockEvolver:
    """Apply ``v exp(G_aa tau)`` inside each observed block; cached eig or expm."""

    def __init__(self, G: np.ndarray, mapping: np.ndarray, n_obs: int):
        self.G = np.asarray(G, dtype=float)
        self.mapping = mapping
        self.n_obs = int(n_obs)
        self.blocks = [np.flatnonzero(mapping == o) for o in range(n_obs)]
        self.eig_data = []
        for idx in self.blocks:
            A = self.G[np.ix_(idx, idx)]
            rec = {"A": A, "use_eig": False}
            try:
                lam, V = np.linalg.eig(A)
                Vinv = np.linalg.inv(V)
                scale = max(1.0, float(np.max(np.abs(A))))
                resid = float(np.max(np.abs(A @ V - V * lam[None, :])))
                if (
                    np.all(np.isfinite(Vinv))
                    and np.linalg.cond(V) < 1e8
                    and resid <= 1e-9 * scale
                ):
                    rec.update(use_eig=True, lam=lam, V=V, Vinv=Vinv)
            except np.linalg.LinAlgError:
                pass
            self.eig_data.append(rec)

    def initial(self, block: int, pi: np.ndarray) -> np.ndarray:
        return np.asarray(pi[self.blocks[block]], dtype=float).copy()

    def evolve(self, block: int, v: np.ndarray, tau: float) -> np.ndarray:
        if tau == 0.0:
            return v.copy()
        rec = self.eig_data[block]
        if rec["use_eig"]:
            res = ((v @ rec["V"]) * np.exp(rec["lam"] * tau)) @ rec["Vinv"]
            im = float(np.max(np.abs(np.imag(res)))) if np.iscomplexobj(res) else 0.0
            real = np.real(res).astype(float, copy=False)
            vscale = max(1.0, float(np.max(np.abs(v))))
            if (
                np.all(np.isfinite(real))
                and im <= 1e-9 * vscale
                and float(np.min(real)) >= -1e-9 * vscale
            ):
                real = np.clip(real, 0.0, None)
                return real
        # fallback: direct matrix exponential (correct for defective / ill-conditioned blocks)
        res = np.real(v @ expm(rec["A"] * float(tau)))
        return np.clip(res, 0.0, None)


class CTHMM:
    """Cached continuous-time hidden Markov likelihood for a fixed ``(W, mapping, pi)``."""

    def __init__(self, W, mapping, pi=None):
        try:
            self.W = validate_generator(W).copy()
            self.n = self.W.shape[0]
            if pi is None:
                pi = stationary_distribution(self.W)
        except (MarkovChainError, ValueError, TypeError) as exc:
            raise CTHMMError(str(exc)) from exc
        pi = np.asarray(pi, dtype=float)
        if pi.shape != (self.n,) or np.any(pi <= 0.0):
            raise CTHMMError("pi must be a strictly positive stationary distribution.")
        scale = max(1.0, float(np.max(np.abs(self.W))))
        if not np.allclose(pi @ self.W, 0.0, atol=1e-8 * scale):
            raise CTHMMError("pi must be stationary for W.")
        self.pi = pi / pi.sum()
        self.mapping = _validate_mapping(mapping, self.n)
        self.n_obs = int(self.mapping.max()) + 1
        try:
            self.W_rev = time_reversed_generator(self.W, self.pi)
        except MarkovChainError as exc:
            raise CTHMMError(str(exc)) from exc
        self._fwd_evolver = _BlockEvolver(self.W, self.mapping, self.n_obs)
        self._rev_evolver = _BlockEvolver(self.W_rev, self.mapping, self.n_obs)
        blocks = self._fwd_evolver.blocks
        self._cross_fwd = [
            [self.W[np.ix_(blocks[a], blocks[b])] for b in range(self.n_obs)]
            for a in range(self.n_obs)
        ]
        self._cross_rev = [
            [self.W_rev[np.ix_(blocks[a], blocks[b])] for b in range(self.n_obs)]
            for a in range(self.n_obs)
        ]

    def loglik(self, states, durations, reverse: bool = False) -> float:
        s, d = _validate_path(states, durations, self.n_obs)
        ev = self._rev_evolver if reverse else self._fwd_evolver
        cross_mat = self._cross_rev if reverse else self._cross_fwd
        K = s.size - 1
        block = int(s[0])
        v = ev.initial(block, self.pi)
        mass = float(v.sum())
        if not np.isfinite(mass) or mass <= 0.0:
            return float("-inf")
        loglik = float(np.log(mass))
        v /= mass
        for k in range(K):
            a = int(s[k])
            b = int(s[k + 1])
            v = ev.evolve(a, v, float(d[k]))
            w = v @ cross_mat[a][b]
            w = np.clip(np.real(w), 0.0, None)
            m = float(w.sum())
            if not np.isfinite(m) or m <= 0.0:
                return float("-inf")
            loglik += float(np.log(m))
            v = w / m
        v = ev.evolve(int(s[-1]), v, float(d[-1]))
        surv = float(np.sum(np.clip(np.real(v), 0.0, None)))
        if not np.isfinite(surv) or surv <= 0.0:
            return float("-inf")
        loglik += float(np.log(surv))
        return loglik

    def loglik_compressed(self, compressed: dict, reverse: bool = False) -> float:
        try:
            return self.loglik(compressed["states"], compressed["durations"], reverse=reverse)
        except KeyError as exc:
            raise CTHMMError("compressed must contain 'states' and 'durations'.") from exc

    def log_ratio(self, states, durations) -> float:
        lf = self.loglik(states, durations, reverse=False)
        lr = self.loglik(states, durations, reverse=True)
        return lf - lr

    def log_ratio_compressed(self, compressed: dict) -> float:
        lf = self.loglik_compressed(compressed, reverse=False)
        lr = self.loglik_compressed(compressed, reverse=True)
        return lf - lr


def cthmm_path_loglik(W, mapping, states, durations, reverse: bool = False, pi=None) -> float:
    """One-off convenience wrapper around :class:`CTHMM`."""
    return CTHMM(W, mapping, pi=pi).loglik(states, durations, reverse=reverse)


def cthmm_log_ratio(W, mapping, states, durations, pi=None) -> float:
    return CTHMM(W, mapping, pi=pi).log_ratio(states, durations)


def estimate_observed_kl_rate_ctmc(
    W,
    mapping,
    n_paths: int = 200,
    t_max: float = 50.0,
    seed: int = 0,
    confidence: float = 0.95,
    n_boot: int = 200,
    pi=None,
) -> dict:
    """Monte Carlo estimate of the CT observed-path irreversibility bound.

    Simulates ``n_paths`` independent stationary observed event paths of length
    ``t_max``, computes per-path log-likelihood ratios between forward and
    time-reversed hidden CTMC, and returns the plug-in bound
    ``mean(ratio)/t_max`` plus bootstrap lower confidence bound.
    """
    from .observation import simulate_observation

    cm = CTHMM(W, mapping, pi=pi)
    n_paths = int(n_paths)
    t_max = float(t_max)
    if n_paths < 2:
        raise CTHMMError("n_paths must be at least 2.")
    if not np.isfinite(t_max) or t_max <= 0.0:
        raise CTHMMError("t_max must be finite and positive.")
    if not (0.0 < float(confidence) < 1.0):
        raise CTHMMError("confidence must lie strictly between 0 and 1.")
    if int(n_boot) < 1:
        raise CTHMMError("n_boot must be at least 1.")
    model = ObservationModel.from_mapping(cm.mapping)
    rng = np.random.default_rng(int(seed))
    x0s = rng.choice(cm.n, size=n_paths, p=cm.pi)
    ratios = np.empty(n_paths, dtype=float)
    for i in range(n_paths):
        path_seed = (int(seed) * 1000003 + i * 9176 + 17) & 0x7FFFFFFF
        sim = simulate_observation(cm.W, model, x0=int(x0s[i]), t_max=t_max, seed=path_seed)
        comp = sim["compressed"]
        ratio = cm.log_ratio_compressed(comp)
        ratios[i] = ratio
    if not np.all(np.isfinite(ratios)):
        n_bad = int(np.sum(~np.isfinite(ratios)))
        raise CTHMMError(f"non-finite log-likelihood ratio for {n_bad} paths.")
    per_time = ratios / t_max
    raw_mean = float(per_time.mean())
    estimate = max(0.0, raw_mean)
    rb = np.random.default_rng(int(seed) + 130363)
    boot = np.empty(int(n_boot), dtype=float)
    for b in range(int(n_boot)):
        idx = rb.integers(0, n_paths, size=n_paths)
        boot[b] = float(ratios[idx].mean()) / t_max
    conf = float(confidence)
    lower_raw = float(np.quantile(boot, 1.0 - conf))
    two_low = float(np.quantile(boot, 0.5 * (1.0 - conf)))
    two_high = float(np.quantile(boot, 1.0 - 0.5 * (1.0 - conf)))
    lower_bound = min(max(0.0, lower_raw), estimate)
    ci_low = min(max(0.0, two_low), estimate)
    ci_high = max(two_high, estimate)
    return {
        "sigma_obs": estimate,
        "sigma_obs_raw": raw_mean,
        "lower_bound": lower_bound,
        "lower_bound_raw": lower_raw,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "mean_log_ratio": float(ratios.mean()),
        "ratios": ratios,
        "n_paths": n_paths,
        "t_max": t_max,
        "confidence": conf,
        "n_boot": int(n_boot),
    }


__all__ = [
    "CTHMMError",
    "time_reversed_generator",
    "CTHMM",
    "cthmm_path_loglik",
    "cthmm_log_ratio",
    "estimate_observed_kl_rate_ctmc",
]

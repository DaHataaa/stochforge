"""Diagnostic engine for the Project B Research Lab.

The engine evaluates phase-type block kernels, the symmetric-tilt matrix M(t),
exact Loewner derivatives/Hankel certificates (when rational arithmetic is
available), Horn CP witnesses, the quantitative B4i bound, and a small
interactive r=4 search.
"""

from __future__ import annotations

import json
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm

from sttools.project_b_inference import (
    HORN_5,
    b4i_single_window_bound,
    horn_functional,
    min_eigenvalue,
)
from sttools.symmetric_tilt import build_symmetric_tilt_certificate

from .models import ROOT, ModelSpec, get_model


class KernelEvaluator:
    """Fast evaluator of H(t) and M(t) for a ModelSpec."""

    def __init__(self, model: ModelSpec):
        self.model = model
        self.Q = np.array([[float(x) for x in row] for row in model.Q], dtype=float)
        self.V = np.array([[float(x) for x in row] for row in model.V], dtype=float)
        self.R = np.array([[float(x) for x in row] for row in model.R], dtype=float)
        try:
            vals, vecs = np.linalg.eig(self.Q)
            self._diag = True
            self._lam = vals
            self._A = self.V @ vecs
            self._B = np.linalg.inv(vecs) @ self.R
        except Exception:
            self._diag = False

    def H(self, t: float) -> np.ndarray:
        t = float(max(0.0, t))
        if self._diag:
            ex = np.exp(self._lam * t)
            return np.real(self._A @ (ex[:, None] * self._B))
        return self.V @ expm(self.Q * t) @ self.R

    def M(self, t: float) -> np.ndarray:
        H = self.H(t)
        M = H.copy()
        r = H.shape[0]
        for a in range(r):
            for b in range(a + 1, r):
                val = float(np.sqrt(max(H[a, b] * H[b, a], 0.0)))
                M[a, b] = M[b, a] = val
        return M


def _exact_loewner_summary(model: ModelSpec, max_order: int = 3, block_order: int = 1) -> dict:
    try:
        cert = build_symmetric_tilt_certificate(
            model.Q,
            model.V,
            model.R,
            max_order=max(2, int(max_order)),
            block_order=max(1, int(block_order)),
            include_derivatives=True,
        )
        return {
            "available": True,
            "certified_uniform_gap": bool(cert.get("certified_uniform_gap")),
            "exact_arithmetic": bool(cert.get("exact_arithmetic")),
            "status": cert.get("status"),
            "witness": cert.get("witness"),
            "derivative_checks": cert.get("derivative_checks"),
            "hankel_checks": cert.get("block_hankel_checks", cert.get("hankel_checks")),
        }
    except Exception as exc:  # pragma: no cover - depends on exact square roots
        return {"available": False, "error": str(exc)}


def _reshape_square(values: list[list[float]]) -> list[list[float]]:
    return values


def evaluate_model(
    model_id: str | ModelSpec,
    t_max: float = 10.0,
    n_times: int = 120,
    window: tuple[float, float] = (0.0, 1.0),
    *,
    max_order: int = 3,
    block_order: int = 1,
    compute_loewner: bool = True,
) -> dict[str, Any]:
    model = get_model(model_id) if isinstance(model_id, str) else model_id
    ev = KernelEvaluator(model)
    times = np.linspace(0.0, float(t_max), int(n_times))
    H_list = [ev.H(float(t)) for t in times]
    M_list = [ev.M(float(t)) for t in times]
    r = model.n_ports

    # Matrix-valued curves: diagonal entries and max off-diagonal magnitude.
    curves = []
    for a in range(r):
        for b in range(a, r):
            curves.append(
                {
                    "a": a,
                    "b": b,
                    "label": f"H{a+1}{b+1}",
                    "values": [float(H[a, b]) for H in H_list],
                    "M_values": [float(M_ab[a, b]) for M_ab in M_list],
                }
            )
    M0 = M_list[0]
    eigs_curve = [float(np.linalg.eigvalsh(Mk)[0]) for Mk in M_list]
    min_entry_curve = [float(np.min(Mk)) for Mk in M_list]
    horn_M0 = float(horn_functional(M0)) if r == 5 else None
    min_eig_M0 = float(min_eigenvalue(M0))

    exact = _exact_loewner_summary(model, max_order=max_order, block_order=block_order) if compute_loewner and r <= 5 else {"available": False}

    b4i = None
    if r == 5 and model.fluxes is not None:
        try:
            cert = b4i_single_window_bound(
                ev.M,
                model.fluxes,
                window=window,
                Hkernel=ev.H,
                horn=HORN_5,
                n_grid=600,
                order=30,
            )
            cert.pop("K", None)
            cert["sup_ratio"] = np.asarray(cert["sup_ratio"]).tolist()
            b4i = cert
        except Exception as exc:
            b4i = {"error": str(exc)}

    return {
        "model": {
            "id": model.id,
            "name": model.name,
            "description": model.description,
            "n_ports": r,
            "n_hidden": model.n_hidden,
            "port_labels": model.port_labels,
            "metadata": model.metadata,
        },
        "times": [float(t) for t in times],
        "curves": curves,
        "M0": M0.tolist(),
        "min_eigenvalue_M0": min_eig_M0,
        "Horn_M0": horn_M0,
        "min_entry_M_curve": min_entry_curve,
        "min_eigenvalue_M_curve": eigs_curve,
        "loewner_exact": exact,
        "b4i": b4i,
        "window": list(window),
        "t_max": float(t_max),
        "n_times": int(n_times),
    }


def sweep_physical_ring(
    eps_values: list[float] | None = None,
    window: tuple[float, float] = (0.0, 1.0),
) -> dict[str, Any]:
    """Sweep the reverse rate epsilon of the finite-affinity ring.

    Returns true sigma_hidden, observed R_obs, true sigma_cond and the B4i
    certified lower bound as functions of epsilon.
    """
    from sttools.semimarkov import observed_kl_rate_semimarkov
    from sttools.thermodynamics import entropy_production_rate

    if eps_values is None:
        eps_values = [0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20]
    A = np.array(
        [
            [8, 6, 0, 0, 4],
            [6, 6, 2, 0, 2],
            [0, 2, 3, 2, 0],
            [0, 0, 2, 12, 8],
            [4, 2, 0, 8, 8],
        ],
        dtype=float,
    )
    rs = A.sum(axis=1)
    mapping = [0, 1, 2, 3, 4, 5, 5, 5, 5, 5]
    rows = []
    for eps in eps_values:
        eps = float(eps)
        W = np.zeros((10, 10))
        for a in range(5):
            for k in range(5):
                if A[a, k] > 0:
                    W[a, 5 + k] = A[a, k] / rs[a]
                    W[5 + k, a] = (1.0 if k == a else 0.0) + eps
        for i in range(10):
            W[i, i] = -W[i].sum()
        sigma_hidden = float(entropy_production_rate(W))
        R_obs = float(observed_kl_rate_semimarkov(W, mapping)["rate"])
        vals, vecs = np.linalg.eig(W.T)
        idx = int(np.argmin(np.abs(vals)))
        pi = np.real(vecs[:, idx])
        pi = pi / pi.sum()
        V = W[:5, 5:]
        R = W[5:, :5]
        Q = W[5:, 5:]
        fluxes = pi[:5] * V.sum(axis=1)
        lam = np.diag(Q)
        # diagonal hidden block: H_ab(t) = sum_k V[a,k] R[k,b] exp(lam_k t)
        def Hfunc(t, V=V, R=R, lam=lam):
            ex = np.exp(lam * float(t))
            return (V * ex[None, :]) @ R
        def Mfunc(t, Hfunc=Hfunc):
            H = Hfunc(t)
            M = H.copy()
            for a in range(5):
                for b in range(a + 1, 5):
                    val = float(np.sqrt(max(H[a, b] * H[b, a], 0.0)))
                    M[a, b] = M[b, a] = val
            return M
        cert = b4i_single_window_bound(
            Mfunc, fluxes, window=window, Hkernel=Hfunc, order=24, n_grid=300
        )
        rows.append(
            {
                "epsilon": eps,
                "true_sigma_hidden": sigma_hidden,
                "observed_R_obs": R_obs,
                "true_sigma_cond": sigma_hidden - R_obs,
                "certified_sigma_cond": float(cert["bound"]) if cert["positive_part"] else 0.0,
                "certified_hidden_lower_bound": R_obs + (float(cert["bound"]) if cert["positive_part"] else 0.0),
                "Delta": float(cert["Delta"]),
                "Gamma": float(cert["Gamma"]),
            }
        )
    return {"window": list(window), "rows": rows}


def scan_r4_threshold(
    n_trials: int = 200,
    seed: int = 0,
    modes: int = 2,
) -> dict[str, Any]:
    """Quick numerical scan for a multi-mode r=4 CP moment counterexample.

    For two modes, random spectral measures with ``S1`` and ``S1+S2``
    entrywise nonnegative are generated.  For ``modes >= 3``, signed PSD
    faster modes are compensated by a minimal positive slow mode on a time
    grid.  For every trial all principal 5x5 Horn functionals of K are
    tested; a negative value would be an explicit non-complete-positivity
    certificate.
    """
    rng = np.random.default_rng(int(seed))
    import itertools

    horn = HORN_5
    subs = list(itertools.combinations(range(8), 5))
    idx = np.array([list(s) for s in subs])
    J4 = np.ones((4, 4))
    modes = max(1, int(modes))
    best = 1e9
    best_trial = -1
    t0 = time.time()
    lams = np.linspace(0.2, 2.5, modes) if modes >= 2 else np.array([0.2])
    tg = np.geomspace(1e-4, 60.0, 40)
    for trial in range(int(n_trials)):
        X = np.abs(rng.normal(size=(4, 3)))
        S1_0 = X @ X.T
        if modes == 2:
            Y = rng.normal(size=(4, 3)) * rng.uniform(0.2, 1.5)
            S2 = Y @ Y.T
            mn = float(np.min(S1_0 + S2))
            c = max(0.0, -mn) + float(rng.uniform(0.0, 0.05))
            Ss = [S1_0 + c * J4, S2]
            a2 = rng.uniform(0.0, 1.0, size=2)
            a = np.array([[1.0, 1.0], a2])
        else:
            Ss = [S1_0]
            for _ in range(modes - 1):
                Y = rng.normal(size=(4, 3)) * rng.uniform(0.2, 1.5)
                Ss.append(Y @ Y.T)
            # minimal c for entrywise positivity of sum_k exp(-lam_k t) S_k
            c = 0.0
            for t in tg:
                other = sum(np.exp(-lams[k] * t) * Ss[k] for k in range(1, modes))
                mn = float(np.min(S1_0 + other))
                if mn < 0:
                    c = max(c, -mn / float(np.exp(-lams[0] * t)))
            c += float(rng.uniform(0.0, 0.05))
            Ss[0] = S1_0 + c * J4
            s1, s2 = rng.uniform(0.0, 2.0, size=2)
            a = np.array([[np.exp(-lam * s1), np.exp(-lam * s2)] for lam in lams])
        K = np.zeros((8, 8))
        for k in range(modes):
            for i in range(2):
                for j in range(2):
                    K[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += a[k, i] * a[k, j] * Ss[k]
        if float(np.min(K)) < -1e-7:
            continue
        tot = float(np.sum(K))
        if tot <= 0:
            continue
        Ksel = K[idx[:, :, None], idx[:, None, :]]
        vals = np.einsum("ij,sij->s", horn, Ksel) / tot
        val = float(np.min(vals))
        if val < best:
            best = val
            best_trial = trial
    return {
        "n_trials": int(n_trials),
        "seed": int(seed),
        "modes": modes,
        "best_normalized_horn": best,
        "best_trial": best_trial,
        "counterexample_found": bool(best < -1e-8),
        "elapsed_seconds": time.time() - t0,
        "note": f"{modes}-mode r=4 scan; negative best would be a non-CP certificate.",
    }

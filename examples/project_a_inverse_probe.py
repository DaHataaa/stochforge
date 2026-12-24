"""Quick inverse-problem probes for Project A.

Question: for a fixed observed semi-Markov law (the canonical blind-cycle
model), can hidden lifts approach the data-processing lower bound
sigma_hidden = R_obs?

The probe explores:
1. All two-state minimal realizations of the non-transparent block D that
   preserve the observed kernels, parameterized by the similarity matrix
   T = [[u, 1-u], [v, 1-v]].
2. Transparent 2-state extensions of the singleton blocks A, B, C (at fixed D
   and jointly with optimized D).
3. A small parameter scan of the canonical family.
4. Reference comparison with the A14 family, where the bound is attained.

Outputs ``results/project_a/inverse_probe.json``.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, minimize

from stochforge import observed_dissipation_report
from stochforge.blind_model import BlindCycleModel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_a" / "inverse_probe.json"


def hidden_sigma(W: np.ndarray) -> float:
    """Finite hidden entropy production for an irreducible generator."""
    n = W.shape[0]
    if np.min(W - np.diag(np.diag(W))) < -1e-8:
        return 1e9
    A = np.vstack([W.T[:-1], np.ones(n)])
    b = np.r_[np.zeros(n - 1), 1.0]
    try:
        pi = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        return 1e9
    if np.any(pi <= 1e-14) or not np.all(np.isfinite(pi)):
        return 1e9
    J = pi[:, None] * W
    upper = np.triu_indices(n, 1)
    f = J[upper]
    r = J.T[upper]
    both = (f > 1e-18) & (r > 1e-18)
    if np.any((f + r > 1e-12) & ~both):
        return 1e9
    f = f[both]
    r = r[both]
    return float(np.sum((f - r) * np.log(f / r)))


def canonical_parts(model: BlindCycleModel):
    sp = model.summary()
    r = sp["rates"]
    k, a, b, c, d, e, g, rho = [r[x] for x in ["k", "a", "b", "c", "d", "e", "g", "rho"]]
    QD = np.array([[-(c + rho * b), c], [rho * c, -(rho * c + rho * a + d)]])
    vA = np.array([b / (a + b), a / (a + b)])
    vB = np.array([0.0, 1.0])
    rA = np.array([rho * b, rho * a])
    rB = np.array([0.0, d])
    return (k, a, b, c, d, e, g, rho), QD, vA, vB, rA, rB


def build_W_with_D(
    params: tuple[float, ...],
    QD: np.ndarray,
    vA: np.ndarray,
    vB: np.ndarray,
    rA: np.ndarray,
    rB: np.ndarray,
    ext: dict | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Build a hidden lift with optional 2-state transparent extensions.

    State ordering without extension: A, B, C, D1, D2 (blocks 0,1,2,3,3).
    With ext={'rates': {...}, 'splits': {...}} each extended block receives
    two transparent states.
    """
    k, a, b, c, d, e, g, rho = params
    ext_rates = (ext or {}).get("rates", {})
    mA = 2 if "A" in ext_rates else 1
    mB = 2 if "B" in ext_rates else 1
    mC = 2 if "C" in ext_rates else 1
    n = mA + mB + mC + 2
    iA, iB, iC, iD = 0, mA, mA + mB, mA + mB + mC
    W = np.zeros((n, n))
    # internal rates for extended blocks: ext['rates'][block] = (r01, r10)
    if ext:
        for block, (r01, r10) in ext["rates"].items():
            start = {"A": iA, "B": iB, "C": iC}[block]
            W[start, start + 1] += r01
            W[start + 1, start] += r10
        # entry distributions into extended blocks from each source
        for (src, dst), p in ext["splits"].items():
            pass
    # exit totals from observed blocks
    # A hidden states -> B: rho*k, C: e, D: (a+b)*vA
    split = (ext or {}).get("splits", {}) if ext else {}
    p_AB = np.array(split.get(("A", "B"), [1.0, 0.0])) if mA == 2 else None
    p_AC = np.array(split.get(("A", "C"), [1.0, 0.0])) if mC == 2 else None
    p_BA = np.array(split.get(("B", "A"), [1.0, 0.0])) if mB == 2 else None
    p_BC = np.array(split.get(("B", "C"), [1.0, 0.0])) if mC == 2 else None
    p_CA = np.array(split.get(("C", "A"), [1.0, 0.0])) if mC == 2 else None
    p_CB = np.array(split.get(("C", "B"), [1.0, 0.0])) if mC == 2 else None
    p_DA = np.array(split.get(("D", "A"), [1.0, 0.0])) if mA == 2 else None
    p_DB = np.array(split.get(("D", "B"), [1.0, 0.0])) if mB == 2 else None
    for u in range(mA):
        ia = iA + u
        if mB == 1:
            W[ia, iB] += rho * k
        else:
            W[ia, iB:iB + mB] += rho * k * p_AB
        if mC == 1:
            W[ia, iC] += e
        else:
            W[ia, iC:iC + mC] += e * p_AC
        W[ia, iD:iD + 2] += (a + b) * vA
    for u in range(mB):
        ib = iB + u
        if mA == 1:
            W[ib, iA] += k
        else:
            W[ib, iA:iA + mA] += k * p_BA
        if mC == 1:
            W[ib, iC] += rho * g
        else:
            W[ib, iC:iC + mC] += rho * g * p_BC
        W[ib, iD:iD + 2] += (rho * d) * vB
    for u in range(mC):
        ic = iC + u
        if mA == 1:
            W[ic, iA] += rho * e
        else:
            W[ic, iA:iA + mA] += rho * e * p_CA
        if mB == 1:
            W[ic, iB] += g
        else:
            W[ic, iB:iB + mB] += g * p_CB
    for u in range(2):
        id_ = iD + u
        if mA == 1:
            W[id_, iA] += rA[u]
        else:
            W[id_, iA:iA + mA] += rA[u] * p_DA
        if mB == 1:
            W[id_, iB] += rB[u]
        else:
            W[id_, iB:iB + mB] += rB[u] * p_DB
    W[iD, iD + 1] += QD[0, 1]
    W[iD + 1, iD] += QD[1, 0]
    W = W - np.diag(W.sum(axis=1))
    mapping = (
        np.r_[
            np.full(mA, 0),
            np.full(mB, 1),
            np.full(mC, 2),
            [3, 3],
        ]
    )
    return W, mapping


def similarity_realization(QD, vA, vB, rA, rB, u, v):
    """Apply T=[[u,1-u],[v,1-v]] to a 2-state block realization."""
    T = np.array([[u, 1 - u], [v, 1 - v]], dtype=float)
    if abs(u - v) < 1e-9:
        return None
    Ti = np.linalg.inv(T)
    Qp = Ti @ QD @ T
    vAp = vA @ T
    vBp = vB @ T
    rAp = Ti @ rA
    rBp = Ti @ rB
    if min(vAp.min(), vBp.min(), rAp.min(), rBp.min()) < -1e-10:
        return None
    if min(Qp[0, 1], Qp[1, 0]) < -1e-10:
        return None
    if np.max(np.abs(Qp.sum(axis=1) + rAp + rBp)) > 1e-7:
        return None
    return Qp, vAp, vBp, rAp, rBp


def optimize_D_similarity(model: BlindCycleModel, verbose=False):
    params, QD, vA, vB, rA, rB = canonical_parts(model)
    W0 = model.generator()
    mp0 = model.mapping
    rep0 = observed_dissipation_report(W0, mp0)
    R_obs = float(rep0["rate"])
    sigma0 = float(rep0["sigma_hidden"])

    def sigma_of_uv(z):
        real = similarity_realization(QD, vA, vB, rA, rB, z[0], z[1])
        if real is None:
            return 1e9
        Qp, vAp, vBp, rAp, rBp = real
        W, _ = build_W_with_D(params, Qp, vAp, vBp, rAp, rBp)
        return hidden_sigma(W)

    res = differential_evolution(
        sigma_of_uv,
        [(-0.8, 1.8), (-0.8, 1.8)],
        seed=11,
        maxiter=90,
        popsize=12,
        tol=1e-8,
        polish=False,
    )
    best_x, best_f = res.x, float(res.fun)
    for start in (res.x, [1.0, 0.0], [0.0, 1.0]):
        loc = minimize(
            sigma_of_uv,
            start,
            method="Nelder-Mead",
            options={"maxiter": 700, "xatol": 1e-9, "fatol": 1e-9},
        )
        if loc.fun < best_f:
            best_x, best_f = loc.x, float(loc.fun)
    real = similarity_realization(QD, vA, vB, rA, rB, best_x[0], best_x[1])
    Qp, vAp, vBp, rAp, rBp = real
    Wbest, mp = build_W_with_D(params, Qp, vAp, vBp, rAp, rBp)
    repb = observed_dissipation_report(Wbest, mp)
    return {
        "params": params,
        "R_obs": R_obs,
        "sigma_original": sigma0,
        "gap_original": sigma0 - R_obs,
        "kappa_original": R_obs / sigma0,
        "u_star": float(best_x[0]),
        "v_star": float(best_x[1]),
        "sigma_min_D2": best_f,
        "gap_min_D2": best_f - R_obs,
        "kappa_max_D2": R_obs / best_f,
        "min_relative_gap": (best_f - R_obs) / R_obs,
        "observed_rate_diff": float(repb["rate"] - R_obs),
        "optimal_realization": {
            "Q": Qp.tolist(),
            "vA": vAp.tolist(),
            "vB": vBp.tolist(),
            "rA": rAp.tolist(),
            "rB": rBp.tolist(),
        },
    }


def softmax2(z):
    z = np.array([z, 0.0], dtype=float)
    z -= z.max()
    p = np.exp(z)
    return p / p.sum()


def optimize_combined_extensions(model: BlindCycleModel, base: dict):
    """Jointly probe D similarity and 2-state transparent extensions A,B,C."""
    params, QD, vA, vB, rA, rB = canonical_parts(model)
    rep0 = observed_dissipation_report(model.generator(), model.mapping)
    R_obs = float(rep0["rate"])
    sigma0 = float(rep0["sigma_hidden"])

    def obj(x):
        u, v = x[0], x[1]
        real = similarity_realization(QD, vA, vB, rA, rB, u, v)
        if real is None:
            return 1e6
        Qp, vAp, vBp, rAp, rBp = real
        rates = np.exp(np.clip(x[2:8], -30, 4))
        z = x[8:]
        ext = {
            "rates": {
                "A": (rates[0], rates[1]),
                "B": (rates[2], rates[3]),
                "C": (rates[4], rates[5]),
            },
            "splits": {
                ("B", "A"): softmax2(z[0]),
                ("C", "A"): softmax2(z[1]),
                ("D", "A"): softmax2(z[2]),
                ("A", "B"): softmax2(z[3]),
                ("C", "B"): softmax2(z[4]),
                ("D", "B"): softmax2(z[5]),
                ("A", "C"): softmax2(z[6]),
                ("B", "C"): softmax2(z[7]),
            },
        }
        W, _ = build_W_with_D(params, Qp, vAp, vBp, rAp, rBp, ext=ext)
        return hidden_sigma(W)

    x0 = np.r_[
        base["u_star"],
        base["v_star"],
        np.full(6, -8.0),
        [8.0, -8.0, 8.0, 8.0, -8.0, 8.0, 8.0, 8.0],
    ]
    start_val = obj(x0)
    loc = minimize(
        obj,
        x0,
        method="Nelder-Mead",
        options={"maxiter": 260, "xatol": 1e-5, "fatol": 1e-5},
    )
    x = loc.x
    real = similarity_realization(QD, vA, vB, rA, rB, x[0], x[1])
    Qp, vAp, vBp, rAp, rBp = real
    rates = np.exp(np.clip(x[2:8], -30, 4))
    z = x[8:]
    ext = {
        "rates": {
            "A": (rates[0], rates[1]),
            "B": (rates[2], rates[3]),
            "C": (rates[4], rates[5]),
        },
        "splits": {
            ("B", "A"): softmax2(z[0]),
            ("C", "A"): softmax2(z[1]),
            ("D", "A"): softmax2(z[2]),
            ("A", "B"): softmax2(z[3]),
            ("C", "B"): softmax2(z[4]),
            ("D", "B"): softmax2(z[5]),
            ("A", "C"): softmax2(z[6]),
            ("B", "C"): softmax2(z[7]),
        },
    }
    W, mp = build_W_with_D(params, Qp, vAp, vBp, rAp, rBp, ext=ext)
    rep = observed_dissipation_report(W, mp)
    return {
        "sigma_ext_start": float(start_val),
        "sigma_min_combined": float(loc.fun),
        "gap_min_combined": float(loc.fun) - R_obs,
        "sigma_original": sigma0,
        "R_obs": R_obs,
        "observed_rate_diff": float(rep["rate"] - R_obs),
        "observed_sigma_final": float(rep["sigma_hidden"]),
    }


def derivative_certificate(model: BlindCycleModel):
    """Exact algebraic obstruction: H_AB'/H_AB != H_BA'/H_BA at t=0."""
    params, QD, vA, vB, rA, rB = canonical_parts(model)
    k, a, b, c, d, e, g, rho = params
    HAB0 = float(vA @ rB)
    HBA0 = float(vB @ rA)
    HAB1 = float(vA @ QD @ rB)
    HBA1 = float(vB @ QD @ rA)
    wronskian = HAB1 * HBA0 - HAB0 * HBA1
    exact = a * b * c * d * rho * (1.0 - rho) / (a + b)
    return {
        "H_AB_0": HAB0,
        "H_BA_0": HBA0,
        "H_AB_1": HAB1,
        "H_BA_1": HBA1,
        "wronskian": wronskian,
        "exact_formula": exact,
        "abs_error": abs(wronskian - exact),
        "ratio_at_0": HAB0 / HBA0,
        "derivative_of_ratio_at_0_times_denom": wronskian,
    }


def tight_non_markov_example():
    """Residual-free non-Markov observed law via Theorem A16 (reversible block D).

    Three blocks A={0}, B={1}, D={2,3}; Q_D is detailed-balanced wrt
    gamma=(0.4,0.6), and entry/exit vectors satisfy v_a(i) ∝ gamma_i r_a(i).
    """
    gamma = np.array([0.4, 0.6])
    q01, q10 = 1.2, 0.8
    rA = np.array([0.6, 0.2])
    rB = np.array([0.1, 0.5])
    vA = gamma * rA
    vA = vA / vA.sum()
    vB = gamma * rB
    vB = vB / vB.sum()
    p, q = 0.7, 1.1
    kA, kB = 1.3, 0.9
    W = np.zeros((4, 4))
    W[0, 1], W[1, 0] = p, q
    W[0, 2:4] = kA * vA
    W[1, 2:4] = kB * vB
    W[2, 0], W[2, 1] = rA[0], rB[0]
    W[3, 0], W[3, 1] = rA[1], rB[1]
    W[2, 3], W[3, 2] = q01, q10
    W = W - np.diag(W.sum(axis=1))
    mapping = np.array([0, 1, 2, 2])
    rep = observed_dissipation_report(W, mapping)
    QD = W[np.ix_([2, 3], [2, 3])]
    eigenvalues = sorted(np.linalg.eigvals(QD).real.tolist())
    return {
        "W": W.tolist(),
        "mapping": mapping.tolist(),
        "rates": {"p": p, "q": q, "kA": kA, "kB": kB, "q01": q01, "q10": q10},
        "gamma": gamma.tolist(),
        "rA": rA.tolist(),
        "rB": rB.tolist(),
        "vA": vA.tolist(),
        "vB": vB.tolist(),
        "R_obs": rep["rate"],
        "sigma_hidden": rep["sigma_hidden"],
        "residual": rep["residual"],
        "visibility_kappa": rep["visibility_kappa"],
        "edge_kl_rate": rep["edge_kl_rate"],
        "timing_kl_rate": rep["timing_kl_rate"],
        "QD_eigenvalues": eigenvalues,
        "non_exponential_D_waiting": abs(eigenvalues[0] - eigenvalues[1]) > 1e-3,
        "detailed_balance_gamma": bool(
            abs(gamma[0] * q01 - gamma[1] * q10) < 1e-14
        ),
        "entry_exit_factorization": bool(
            np.allclose(vA, gamma * rA / np.sum(gamma * rA), atol=1e-12)
            and np.allclose(vB, gamma * rB / np.sum(gamma * rB), atol=1e-12)
        ),
    }


def main():
    results = {}
    # 1. Main canonical default.
    model0 = BlindCycleModel()
    results["derivative_certificate"] = derivative_certificate(model0)
    results["tight_non_markov_example"] = tight_non_markov_example()
    base_default = optimize_D_similarity(model0)
    results["canonical_default"] = base_default
    results["canonical_default"]["combined_transparent_extensions"] = optimize_combined_extensions(
        model0, base_default
    )

    # 2. Small parameter scan across the canonical family (valid finite lifts).
    scan_params = [
        {"rho": 0.01, "e": 0.02, "g": 0.02},
        {"a": 0.5, "b": 0.5, "c": 2.0, "d": 1.0, "e": 0.05, "g": 0.05, "rho": 0.01},
        {"a": 2.0, "b": 0.1, "c": 0.5, "d": 1.5, "e": 0.02, "g": 0.01, "rho": 0.001},
    ]
    results["parameter_scan"] = []
    for p in scan_params:
        item = optimize_D_similarity(BlindCycleModel(**p))
        item["params_overrides"] = p
        results["parameter_scan"].append(item)

    # 3. A14 reference: strict lower bound attained.
    full_scan = json.loads(
        (ROOT / "results" / "project_a" / "hidden_dissipation_scan.json").read_text(encoding="utf-8")
    )
    fs = full_scan["full_spectrum_summary"]
    results["A14_reference"] = {
        "R_obs_theory": fs["R_obs_theory"],
        "sigma_at_alpha_star": fs["sigma_at_alpha_star"],
        "gap_at_alpha_star": fs["sigma_at_alpha_star"] - fs["R_obs_theory"],
        "min_observed_law_difference": fs["max_observed_law_difference"],
    }

    summary = {
        "canonical_R_obs": results["canonical_default"]["R_obs"],
        "canonical_sigma_original": results["canonical_default"]["sigma_original"],
        "canonical_sigma_min_D2": results["canonical_default"]["sigma_min_D2"],
        "canonical_gap_min_D2": results["canonical_default"]["gap_min_D2"],
        "canonical_kappa_max_D2": results["canonical_default"]["kappa_max_D2"],
        "canonical_sigma_min_combined": results["canonical_default"][
            "combined_transparent_extensions"
        ]["sigma_min_combined"],
        "canonical_gap_min_combined": results["canonical_default"][
            "combined_transparent_extensions"
        ]["gap_min_combined"],
        "all_scan_gaps_positive": all(
            item["gap_min_D2"] > 0 and item["observed_rate_diff"] < 1e-5
            for item in results["parameter_scan"]
        ),
        "A14_gap": results["A14_reference"]["gap_at_alpha_star"],
        "wronskian_AB_BA": results["derivative_certificate"]["wronskian"],
        "wronskian_exact": results["derivative_certificate"]["exact_formula"],
        "tight_non_markov_residual": results["tight_non_markov_example"]["residual"],
        "tight_non_markov_R_obs": results["tight_non_markov_example"]["R_obs"],
        "tight_non_markov_is_non_exponential": results["tight_non_markov_example"][
            "non_exponential_D_waiting"
        ],
    }
    payload = {"summary": summary, "results": results}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

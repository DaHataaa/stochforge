"""Deterministic scan for Project A: same observed law, hidden dissipation range.

Builds the transparent-block families of Theorem A11 for every block count
k = 2,...,5, varying the internal circulation rate alpha at fixed observed
semi-Markov reduction.  For each family it records the reversible lift
(sigma_hidden = 0) and non-reversible lifts with growing sigma_hidden, while
the observed embedded matrix, flux weights and mean waiting time stay fixed.

Writes ``results/project_a/hidden_dissipation_scan.json``.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from stochforge import observed_dissipation_report, semimarkov_reduction

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_a" / "hidden_dissipation_scan.json"


def build_two(alpha, beta=1.0, reversible=False):
    off = np.zeros((3, 3), dtype=float)
    if reversible:
        off[0, 1], off[0, 2] = 0.5, 0.5
        alpha = beta
    else:
        off[0, 1], off[0, 2] = 1 / 3, 2 / 3
    off[1, 0] = off[2, 0] = 1.0
    off[1, 2], off[2, 1] = alpha, beta
    W = off - np.diag(off.sum(axis=1))
    return W, np.array([0, 1, 1])


def build_k(k, alpha, beta=1.0, reversible=False):
    n = 4 + max(0, k - 3)
    off = np.zeros((n, n), dtype=float)
    off[0, 1] = off[1, 0] = 1.0
    off[0, 2], off[0, 3] = 1 / 3, 2 / 3
    if reversible:
        off[1, 2], off[1, 3] = 1 / 3, 2 / 3
    else:
        off[1, 2], off[1, 3] = 3 / 4, 1 / 4
    off[2, 0] = off[2, 1] = off[3, 0] = off[3, 1] = 1.0
    off[2, 3], off[3, 2] = alpha, beta
    mapping = [0, 1, 2, 2]
    for m in range(max(0, k - 3)):
        s = 4 + m
        off[0, s] = 1.0
        off[s, 0] = 1.0
        mapping.append(3 + m)
    return off - np.diag(off.sum(axis=1)), np.array(mapping)


def build_full_spectrum(alpha, p=2.0, q=1.0, v1=0.7, beta=1.0):
    """Five-state hidden CTMC of Theorem A14.

    Blocks A={0}, B={1}, C={2}, D={3,4}; observed block process is the
    four-state cycle with clockwise rate p and counter-clockwise rate q,
    independent of alpha, beta and the entry split v.
    """
    v2 = 1.0 - v1
    W = np.zeros((5, 5), dtype=float)
    W[0, 1] = W[1, 2] = p
    W[1, 0] = W[2, 1] = q
    W[2, 3], W[2, 4] = p * v1, p * v2
    W[3, 0] = W[4, 0] = p
    W[3, 2] = W[4, 2] = q
    W[0, 3], W[0, 4] = q * v1, q * v2
    W[3, 4], W[4, 3] = alpha, beta
    return W - np.diag(W.sum(axis=1)), np.array([0, 1, 2, 3, 3])


def main():
    alphas = (1.0, 10.0, 100.0, 1000.0)
    records = []
    for k in range(2, 6):
        if k == 2:
            Wrev, mapping = build_two(1.0, reversible=True)
            P_ref = semimarkov_reduction(Wrev, mapping)["P"]
            flux_ref = semimarkov_reduction(Wrev, mapping)["flux_weights"]
            wait_ref = semimarkov_reduction(Wrev, mapping)["mean_wait"]
            rep_rev = observed_dissipation_report(Wrev, mapping)
            records.append(
                {
                    "k": k,
                    "kind": "reversible_lift",
                    "alpha": None,
                    "sigma_hidden": rep_rev["sigma_hidden"],
                    "R_obs": rep_rev["rate"],
                    "R_edge": rep_rev["edge_kl_rate"],
                    "R_time": rep_rev["timing_kl_rate"],
                    "residual": rep_rev["residual"],
                    "kappa": rep_rev["visibility_kappa"],
                    "observed_P_max_diff": 0.0,
                    "observed_flux_max_diff": 0.0,
                    "observed_wait_diff": 0.0,
                }
            )
        else:
            Wrev, mapping = build_k(k, 2.0, reversible=True)
            red_ref = semimarkov_reduction(Wrev, mapping)
            P_ref = red_ref["P"]
            flux_ref = red_ref["flux_weights"]
            wait_ref = red_ref["mean_wait"]
            rep_rev = observed_dissipation_report(Wrev, mapping)
            records.append(
                {
                    "k": k,
                    "kind": "reversible_lift",
                    "alpha": 2.0,
                    "sigma_hidden": rep_rev["sigma_hidden"],
                    "R_obs": rep_rev["rate"],
                    "R_edge": rep_rev["edge_kl_rate"],
                    "R_time": rep_rev["timing_kl_rate"],
                    "residual": rep_rev["residual"],
                    "kappa": rep_rev["visibility_kappa"],
                    "observed_P_max_diff": 0.0,
                    "observed_flux_max_diff": 0.0,
                    "observed_wait_diff": 0.0,
                }
            )
        for alpha in alphas:
            if k == 2:
                W, mapping = build_two(alpha)
            else:
                W, mapping = build_k(k, alpha)
            red = semimarkov_reduction(W, mapping)
            rep = observed_dissipation_report(W, mapping)
            records.append(
                {
                    "k": k,
                    "kind": "non_reversible",
                    "alpha": alpha,
                    "sigma_hidden": rep["sigma_hidden"],
                    "R_obs": rep["rate"],
                    "R_edge": rep["edge_kl_rate"],
                    "R_time": rep["timing_kl_rate"],
                    "residual": rep["residual"],
                    "kappa": rep["visibility_kappa"],
                    "observed_P_max_diff": float(np.max(np.abs(red["P"] - P_ref))),
                    "observed_flux_max_diff": float(
                        np.max(np.abs(red["flux_weights"] - flux_ref))
                    ),
                    "observed_wait_diff": float(abs(red["mean_wait"] - wait_ref)),
                }
            )
    summary = {
        "n_records": len(records),
        "block_counts": [2, 3, 4, 5],
        "alphas": list(alphas),
        "max_observed_law_difference": max(
            max(
                r["observed_P_max_diff"],
                r["observed_flux_max_diff"],
                r["observed_wait_diff"],
            )
            for r in records
        ),
        "max_abs_R_obs": max(abs(r["R_obs"]) for r in records),
        "reversible_lift_max_sigma": max(
            r["sigma_hidden"] for r in records if r["kind"] == "reversible_lift"
        ),
        "non_reversible_sigma_min": min(
            r["sigma_hidden"] for r in records if r["kind"] == "non_reversible"
        ),
        "non_reversible_sigma_max": max(
            r["sigma_hidden"] for r in records if r["kind"] == "non_reversible"
        ),
    }
    # Theorem A14: full visibility spectrum at a fixed irreversible observed law.
    p, q, v1, beta = 2.0, 1.0, 0.7, 1.0
    v2 = 1.0 - v1
    alpha_star = beta * v2 / v1
    R_obs_theory = (p - q) * np.log(p / q)
    W_ref, mapping_ref = build_full_spectrum(alpha_star, p, q, v1, beta)
    red_ref = semimarkov_reduction(W_ref, mapping_ref)
    spectrum_alphas = (0.1, alpha_star, 1.0, 10.0, 100.0, 1000.0)
    spectrum_records = []
    for alpha in spectrum_alphas:
        W, mapping = build_full_spectrum(alpha, p, q, v1, beta)
        red = semimarkov_reduction(W, mapping)
        rep = observed_dissipation_report(W, mapping)
        spectrum_records.append(
            {
                "alpha": alpha,
                "alpha_star": alpha_star,
                "sigma_hidden": rep["sigma_hidden"],
                "R_obs": rep["rate"],
                "R_edge": rep["edge_kl_rate"],
                "R_time": rep["timing_kl_rate"],
                "residual": rep["residual"],
                "kappa": rep["visibility_kappa"],
                "observed_P_max_diff": float(np.max(np.abs(red["P"] - red_ref["P"]))),
                "observed_flux_max_diff": float(
                    np.max(np.abs(red["flux_weights"] - red_ref["flux_weights"]))
                ),
                "observed_wait_diff": float(abs(red["mean_wait"] - red_ref["mean_wait"])),
            }
        )
    spectrum_summary = {
        "p": p,
        "q": q,
        "v1": v1,
        "beta": beta,
        "alpha_star": alpha_star,
        "R_obs_theory": R_obs_theory,
        "n_records": len(spectrum_records),
        "max_abs_R_obs_diff": max(abs(r["R_obs"] - R_obs_theory) for r in spectrum_records),
        "max_observed_law_difference": max(
            max(
                r["observed_P_max_diff"],
                r["observed_flux_max_diff"],
                r["observed_wait_diff"],
            )
            for r in spectrum_records
        ),
        "sigma_at_alpha_star": next(
            r["sigma_hidden"] for r in spectrum_records if r["alpha"] == alpha_star
        ),
        "sigma_min": min(r["sigma_hidden"] for r in spectrum_records),
        "sigma_max": max(r["sigma_hidden"] for r in spectrum_records),
        "kappa_max": max(r["kappa"] for r in spectrum_records if r["kappa"] is not None),
        "kappa_min": min(r["kappa"] for r in spectrum_records if r["kappa"] is not None),
    }
    payload = {
        "summary": summary,
        "records": records,
        "full_spectrum_summary": spectrum_summary,
        "full_spectrum_records": spectrum_records,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"summary": summary, "full_spectrum_summary": spectrum_summary}, indent=2))


if __name__ == "__main__":
    main()

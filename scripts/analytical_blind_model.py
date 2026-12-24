"""Analytical blind-cycle model: verification sweeps, hero exact rates, phase diagram.

Run:
  python scripts/analytical_blind_model.py --out results/analytical_blind_model

Outputs:
  results/analytical_blind_model/
    summary.json
    rho_sweep.csv
    eta_sweep.csv
    branch_sweep.csv
    phase_grid.csv
    phase_diagram.png
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

from campaign_ct_structured import build_network
from stochforge import (
    BlindCycleModel,
    ObservationModel,
    entropy_production_rate,
    evaluate_bounds,
    observed_kl_rate_semimarkov,
)
from stochforge.cthmm import estimate_observed_kl_rate_ctmc


def _write_csv(path: str, rows: list[dict]) -> None:
    if not rows:
        return
    keys: list[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=keys)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k) for k in keys})


def _rho_sweep() -> dict:
    rhos = [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6]
    rows = []
    for rho in rhos:
        model = BlindCycleModel(rho=rho)
        s = model.summary()
        log_inv = float(np.log(1.0 / rho))
        rows.append(
            {
                "rho": rho,
                "log_inv_rho": log_inv,
                "sigma_exact": s["sigma_exact"],
                "sigma_asymptotic": s["sigma_asymptotic"],
                "observed_kl_rate_exact": s["observed_kl_rate_exact"],
                "observed_kl_asymptotic_rate": s["observed_kl_asymptotic_rate"],
                "kl_ratio_exact": s["observed_kl_ratio_exact"],
                "kappa": s["visibility_efficiency_kappa"],
                "kl_ratio_limit": s["observed_kl_ratio_asymptotic"],
                "ratio_minus_kappa": s["observed_kl_ratio_exact"] - s["visibility_efficiency_kappa"],
                "sigma_rel_error_asymptotic": s["sigma_asymptotic"] / s["sigma_exact"] - 1.0,
            }
        )
    # Fit R/sigma = kappa + C / ln(1/rho) on the small-rho tail.
    tail = rows[2:]
    x = np.array([1.0 / r["log_inv_rho"] for r in tail])
    y = np.array([r["kl_ratio_exact"] for r in tail])
    slope, intercept = np.polyfit(x, y, 1)
    pred = intercept + slope * x
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return {
        "rows": rows,
        "fit_tail_rho_le_1e-3": {
            "intercept": float(intercept),
            "slope_C_over_log": float(slope),
            "kappa": float(rows[0]["kappa"]),
            "r2": float(1.0 - ss_res / ss_tot) if ss_tot > 0 else 1.0,
            "max_abs_residual": float(np.max(np.abs(y - pred))),
        },
        "ratio_at_rho_1e-6": float(rows[-1]["kl_ratio_exact"]),
        "kappa": float(rows[0]["kappa"]),
    }


def _eta_sweep() -> dict:
    etas = [2e-2, 1e-2, 5e-3, 2e-3, 1e-3, 5e-4, 2e-4, 1e-4, 5e-5, 2e-5]
    rows = []
    for eta in etas:
        model = BlindCycleModel(e=eta, g=eta)
        s = model.summary()
        asym = s["single_link_tur_asymptotic"]
        rows.append(
            {
                "eta": eta,
                "sigma_exact": s["sigma_exact"],
                "old_mtur_bound": s["old_mtur_bound"],
                "old_mtur_ratio": s["old_mtur_ratio"],
                "old_mtur_over_eta": s["old_mtur_bound"] / eta,
                "best_link_tur_bound": s["old_best_link_tur_bound"],
                "best_link_ratio": s["old_best_link_ratio"],
                "best_link_over_eta": s["old_best_link_tur_bound"] / eta,
                "single_link_tur_asymptotic": asym,
                "single_link_rel_error": s["old_best_link_tur_bound"] / asym - 1.0,
                "observed_kl_rate_exact": s["observed_kl_rate_exact"],
                "kl_ratio_exact": s["observed_kl_ratio_exact"],
                "kappa": s["visibility_efficiency_kappa"],
                "trap_occupation": s["trap_occupation_unidirectional"],
                "mean_active_excursion": s["mean_active_excursion"],
                "mean_trap_time": s["mean_trap_time"],
            }
        )
    small = rows[-4:]
    m_slope, m_intercept = np.polyfit(
        [np.log(r["eta"]) for r in small],
        [np.log(r["old_mtur_bound"]) for r in small],
        1,
    )
    l_slope, l_intercept = np.polyfit(
        [np.log(r["eta"]) for r in small],
        [np.log(r["best_link_tur_bound"]) for r in small],
        1,
    )
    return {
        "rows": rows,
        "small_eta_loglog_fit": {
            "mtur_slope": float(m_slope),
            "mtur_prefactor_exp_intercept": float(np.exp(m_intercept)),
            "link_slope": float(l_slope),
            "link_prefactor_exp_intercept": float(np.exp(l_intercept)),
            "predicted_link_prefactor": float(1.0 + BlindCycleModel().active_state_weight()),
        },
        "blind_ratio_at_eta_2e-5": {
            "old_mtur_ratio": rows[-1]["old_mtur_ratio"],
            "old_best_link_ratio": rows[-1]["best_link_ratio"],
            "kl_ratio_exact": rows[-1]["kl_ratio_exact"],
        },
        "at_eta_2e-4": rows[6],
    }


def _branch_sweep() -> dict:
    b_values = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]
    rho = 1e-8  # far in the log-asymptotic regime while a remains positive
    rows = []
    for b in b_values:
        a = 1.0 - b
        model = BlindCycleModel(a=a, b=b, rho=rho)
        s = model.summary()
        rows.append(
            {
                "b": b,
                "a": a,
                "rho": rho,
                "visibility_efficiency_kappa": s["visibility_efficiency_kappa"],
                "kl_ratio_limit": s["observed_kl_ratio_asymptotic"],
                "kl_ratio_exact": s["observed_kl_ratio_exact"],
                "diff_to_limit": s["observed_kl_ratio_exact"] - s["observed_kl_ratio_asymptotic"],
                "sigma_exact": s["sigma_exact"],
                "old_mtur_ratio": s["old_mtur_ratio"],
            }
        )
    # Explicit degenerate endpoint a=0 (the forced detour exposes the internal jump).
    model_sing = BlindCycleModel(a=0.0, b=1.0, rho=rho)
    s_sing = model_sing.summary()
    singular = {
        "b": 1.0,
        "a": 0.0,
        "rho": rho,
        "visibility_efficiency_kappa": s_sing["visibility_efficiency_kappa"],
        "kl_ratio_limit": s_sing["observed_kl_ratio_asymptotic"],
        "kl_ratio_exact": s_sing["observed_kl_ratio_exact"],
        "diff_to_limit": s_sing["observed_kl_ratio_exact"] - s_sing["observed_kl_ratio_asymptotic"],
        "sigma_exact": s_sing["sigma_exact"],
        "old_mtur_ratio": s_sing["old_mtur_ratio"],
    }
    return {"rows": rows, "singular_a0_b1": singular, "rho": rho}


def _phase_grid() -> tuple[list[dict], dict]:
    bs = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.65]
    etas = list(np.logspace(np.log10(1e-5), np.log10(3e-2), 12))
    rows = []
    for b in bs:
        for eta in etas:
            model = BlindCycleModel(a=1.0 - b, b=b, e=float(eta), g=float(eta))
            s = model.summary()
            rows.append(
                {
                    "b": float(b),
                    "eta": float(eta),
                    "sigma_exact": s["sigma_exact"],
                    "old_mtur_ratio": s["old_mtur_ratio"],
                    "old_best_link_ratio": s["old_best_link_ratio"],
                    "kl_ratio_exact": s["observed_kl_ratio_exact"],
                    "kappa": s["visibility_efficiency_kappa"],
                    "old_mtur_bound": s["old_mtur_bound"],
                    "observed_kl_rate_exact": s["observed_kl_rate_exact"],
                }
            )
    return rows, {"b_values": bs, "eta_values": [float(x) for x in etas]}


def _plot_phase(rows: list[dict], meta: dict, path: str) -> bool:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return False
    bs = np.array(meta["b_values"], dtype=float)
    etas = np.array(meta["eta_values"], dtype=float)
    old = np.empty((len(bs), len(etas)))
    kl = np.empty((len(bs), len(etas)))
    for row in rows:
        i = int(np.argmin(np.abs(bs - row["b"])))
        j = int(np.argmin(np.abs(np.log(etas) - np.log(row["eta"]))))
        old[i, j] = row["old_mtur_ratio"]
        kl[i, j] = row["kl_ratio_exact"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), constrained_layout=True)
    for ax, data, title, cbar in (
        (axes[0], np.log10(np.clip(old, 1e-12, None)), "current blindness: log10(old MTUR / sigma)", "log10 ratio"),
        (axes[1], kl, "trajectory visibility: exact observed-KL / sigma", "R_obs / sigma"),
    ):
        im = ax.pcolormesh(etas, bs, data, shading="auto", cmap="viridis")
        ax.set_xscale("log")
        ax.set_xlabel("trap rate eta = e = g")
        ax.set_ylabel("detour branching b (a = 1 - b)")
        ax.set_title(title)
        fig.colorbar(im, ax=ax, label=cbar)
    fig.suptitle("Canonical blind-cycle model: current-blind but trajectory-visible (rho = 1e-4)")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return True


def _heroes(exploit_path: str) -> list[dict]:
    if not os.path.exists(exploit_path):
        return []
    with open(exploit_path, encoding="utf-8") as fh:
        records = [json.loads(line) for line in fh if line.strip()]
    out = []
    for seed in (352406173, 1356991480):
        matches = [r for r in records if int(r.get("seed", -1)) == seed]
        if not matches:
            continue
        rec = matches[0]
        W, _P, mapping = build_network(rec)
        sigma = float(entropy_production_rate(W))
        model = ObservationModel.from_mapping(mapping)
        links = [(a, b) for a in range(4) for b in range(a + 1, 4)]
        eb = evaluate_bounds(W, model, link=links[0], links=links, include_wtd=False)
        old_bound = float(eb["best_sigma_micro_bound"])
        detail = observed_kl_rate_semimarkov(W, mapping)
        rate = float(detail["rate"])
        out.append(
            {
                "seed": seed,
                "mapping": mapping.tolist(),
                "alpha": float(rec.get("alpha", float("nan"))),
                "rate_scale": float(rec.get("rate_scale", float("nan"))),
                "sigma_exact": sigma,
                "old_bound_exact": old_bound,
                "old_ratio_exact": old_bound / sigma,
                "old_ratio_record": float(rec.get("old_ratio", float("nan"))),
                "observed_kl_rate_exact": rate,
                "observed_kl_ratio_exact": rate / sigma,
                "screen_kl_est_ratio_record": float(rec.get("kl_est", float("nan"))) / sigma,
                "screen_kl_lcb_ratio_record": float(rec.get("kl_ratio", float("nan"))),
                "observed_jump_rate": float(detail["observed_jump_rate"]),
                "n_edges": int(detail["n_edges"]),
            }
        )
    return out


def _monte_carlo_check() -> dict:
    model = BlindCycleModel(a=0.8, b=0.2, e=0.05, g=0.05, rho=0.05)
    W = model.generator()
    exact = model.observed_kl_rate()
    sigma = model.entropy_production()
    t0 = time.perf_counter()
    est = estimate_observed_kl_rate_ctmc(
        W, model.mapping, n_paths=300, t_max=40.0, seed=11, confidence=0.95, n_boot=100
    )
    runtime = time.perf_counter() - t0
    se = float(np.std(est["ratios"]) / np.sqrt(300) / 40.0)
    return {
        "params": {"a": 0.8, "b": 0.2, "e": 0.05, "g": 0.05, "rho": 0.05},
        "sigma_exact": sigma,
        "observed_kl_rate_exact": exact,
        "mc_estimate": float(est["sigma_obs"]),
        "mc_lcb95": float(est["lower_bound"]),
        "mc_standard_error": se,
        "z_score": float((est["sigma_obs"] - exact) / se) if se > 0 else 0.0,
        "relative_error": float((est["sigma_obs"] - exact) / exact),
        "n_paths": 300,
        "t_max": 40.0,
        "runtime_s": runtime,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=str, default="results/analytical_blind_model")
    ap.add_argument("--exploit-records", type=str, default="results/campaign_ct_dirichlet_exploit/records.jsonl")
    args = ap.parse_args()
    out_dir = args.out
    os.makedirs(out_dir, exist_ok=True)
    t_wall0 = dt.datetime.now().astimezone()
    t0 = time.perf_counter()

    default_model = BlindCycleModel()
    default_summary = default_model.summary()

    t1 = time.perf_counter()
    rho_sweep = _rho_sweep()
    t2 = time.perf_counter()
    eta_sweep = _eta_sweep()
    t3 = time.perf_counter()
    branch_sweep = _branch_sweep()
    t4 = time.perf_counter()
    phase_rows, phase_meta = _phase_grid()
    t5 = time.perf_counter()
    figure_ok = _plot_phase(phase_rows, phase_meta, os.path.join(out_dir, "phase_diagram.png"))
    t6 = time.perf_counter()
    heroes = _heroes(args.exploit_records)
    t7 = time.perf_counter()
    mc_check = _monte_carlo_check()
    t8 = time.perf_counter()

    _write_csv(os.path.join(out_dir, "rho_sweep.csv"), rho_sweep["rows"])
    _write_csv(os.path.join(out_dir, "eta_sweep.csv"), eta_sweep["rows"])
    _write_csv(os.path.join(out_dir, "branch_sweep.csv"), branch_sweep["rows"])
    _write_csv(os.path.join(out_dir, "phase_grid.csv"), phase_rows)

    t_wall1 = dt.datetime.now().astimezone()
    summary = {
        "started": t_wall0.isoformat(timespec="seconds"),
        "finished": t_wall1.isoformat(timespec="seconds"),
        "elapsed_s": float(t8 - t0),
        "stage_timings_s": {
            "default_summary": t1 - t0,
            "rho_sweep": t2 - t1,
            "eta_sweep": t3 - t2,
            "branch_sweep": t4 - t3,
            "phase_grid": t5 - t4,
            "plot": t6 - t5,
            "heroes_exact": t7 - t6,
            "monte_carlo_check": t8 - t7,
        },
        "canonical_model": default_summary,
        "rho_sweep": {
            "fit_tail_rho_le_1e-3": rho_sweep["fit_tail_rho_le_1e-3"],
            "ratio_at_rho_1e-6": rho_sweep["ratio_at_rho_1e-6"],
            "kappa": rho_sweep["kappa"],
            "rows": rho_sweep["rows"],
        },
        "eta_sweep": eta_sweep,
        "branch_sweep": branch_sweep,
        "phase_grid": {
            "meta": phase_meta,
            "n_models": len(phase_rows),
            "old_ratio_min": min(r["old_mtur_ratio"] for r in phase_rows),
            "old_ratio_max": max(r["old_mtur_ratio"] for r in phase_rows),
            "kl_ratio_min": min(r["kl_ratio_exact"] for r in phase_rows),
            "kl_ratio_max": max(r["kl_ratio_exact"] for r in phase_rows),
            "figure_created": figure_ok,
        },
        "heroes": heroes,
        "monte_carlo_check": mc_check,
    }
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)

    print("=== Canonical blind-cycle model ===")
    for key in (
        "sigma_exact", "old_mtur_bound", "old_mtur_ratio", "old_best_link_tur_bound",
        "old_best_link_ratio", "observed_kl_rate_exact", "observed_kl_ratio_exact",
        "visibility_efficiency_kappa", "observed_jump_rate",
    ):
        print(f"  {key:32s} {default_summary[key]:.10g}")
    print("  closed-form kappa               ", default_summary["visibility_efficiency_kappa"])
    print("  slow-trap link asymptotics      ", default_summary["single_link_tur_asymptotic"],
          "vs exact best-link", default_summary["old_best_link_tur_bound"])
    print("=== Rho sweep ===")
    print("  fit intercept/slope/r2:", rho_sweep["fit_tail_rho_le_1e-3"])
    print("  ratio at rho=1e-6:", rho_sweep["ratio_at_rho_1e-6"], "kappa:", rho_sweep["kappa"])
    print("=== Eta sweep ===")
    print("  loglog small-eta fit:", eta_sweep["small_eta_loglog_fit"])
    print("  blind at eta=2e-5:", eta_sweep["blind_ratio_at_eta_2e-5"])
    print("=== Branch sweep ===")
    print("  singular a=0,b=1:", branch_sweep["singular_a0_b1"])
    print("  rho:", branch_sweep["rho"])
    print("=== Hero exact rates ===")
    for h in heroes:
        print(f"  seed {h['seed']}: old {100*h['old_ratio_exact']:.5f}% -> exact observed-KL "
              f"{100*h['observed_kl_ratio_exact']:.3f}% sigma "
              f"(screen MC LCB {100*h['screen_kl_lcb_ratio_record']:.1f}%)")
    print("=== Monte Carlo cross-check ===")
    print("  exact", mc_check["observed_kl_rate_exact"], "MC", mc_check["mc_estimate"],
          "z", mc_check["z_score"])
    print("=== Outputs ===")
    print(" ", out_dir, "elapsed", round(summary["elapsed_s"], 3), "s")


if __name__ == "__main__":
    main()

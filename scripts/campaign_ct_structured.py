"""Adaptive CT campaign over structured sparse hidden CTMCs.

Family: W = rate_scale * (P - I), where P is a random row-stochastic matrix
with Dirichlet(alpha) rows.  Low alpha gives sparse / near-deterministic hidden
dynamics whose jump chain has strong memory; the deterministic observation is a
skewed/random/contiguous partition.  This is the continuous-time embedding of
the discrete-time hidden chains that produced strong "heroes" in 0.7.0.

Run:
  python scripts/campaign_ct_structured.py --iterations 12 --batch 30 \
      --alpha-min 0.04 --alpha-max 0.7 --out results/campaign_ct_dirichlet
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

from campaign_cthmm import make_mapping
from stochforge import (
    ObservationModel,
    entropy_production_rate,
    evaluate_bounds,
)
from stochforge.cthmm import estimate_observed_kl_rate_ctmc
from stochforge.discrete import dtmc_stationary


def build_network(rec: dict):
    rng = np.random.default_rng(int(rec["seed"]))
    nh = int(rec["n_hidden"])
    no = int(rec["n_obs"])
    alpha = float(rec["alpha"])
    scale = float(rec["rate_scale"])
    P = rng.dirichlet(np.full(nh, alpha), size=nh)
    mapping = make_mapping(str(rec["mapping_type"]), nh, no, rng)
    W = scale * (P - np.eye(nh))
    return W, P, mapping


def evaluate_genome(g, n_paths, t_max, n_boot, confidence=0.95, alpha_min=0.04, alpha_max=0.7):
    nh = int(g["n_hidden"])
    no = int(g["n_obs"])
    if nh <= no or no not in (3, 4):
        return None
    if not (alpha_min <= float(g["alpha"]) <= alpha_max):
        return None
    seed = int(g["seed"])
    W, P, mapping = build_network(g)
    if len(np.unique(mapping)) != no:
        return None
    try:
        pi = dtmc_stationary(P)
        sigma = float(entropy_production_rate(W))
    except Exception:
        return None
    if not np.isfinite(sigma) or sigma < 1e-5:
        return None
    model = ObservationModel.from_mapping(mapping)
    links = [(a, b) for a in range(no) for b in range(a + 1, no)]
    try:
        ebm = evaluate_bounds(W, model, link=links[0], links=links, include_wtd=False)
    except Exception:
        return None
    old_bound = float(ebm["best_sigma_micro_bound"])
    if not np.isfinite(old_bound):
        return None
    eval_seed = (seed * 999983 + 54321) & 0x7FFFFFFF
    try:
        est = estimate_observed_kl_rate_ctmc(
            W, mapping, n_paths=n_paths, t_max=t_max, seed=eval_seed,
            confidence=confidence, n_boot=n_boot, pi=pi,
        )
    except Exception:
        return None
    lcb = float(est["lower_bound"])
    kl_est = float(est["sigma_obs"])
    if not (np.isfinite(lcb) and np.isfinite(kl_est)):
        return None
    valid = bool(lcb <= sigma * (1.0 + 1e-7) + 1e-10)
    old_ratio = old_bound / sigma
    kl_ratio = lcb / sigma
    gain_ratio = (lcb - old_bound) / sigma
    hero = bool(old_ratio < 0.05 and kl_ratio > 0.2 and valid)
    fitness = (gain_ratio + (0.5 * kl_ratio if old_ratio < 0.05 else 0.0)) if valid else -10.0
    ev = np.sort(np.abs(np.linalg.eigvals(P)))[::-1]
    spectral_gap = float(1.0 - ev[1]) if ev.size >= 2 else 0.0
    counts = np.bincount(mapping, minlength=no).astype(float)
    pb = counts / counts.sum()
    mapping_entropy = float(-np.sum(pb * np.log(pb)))
    return {
        "family": "dirichlet_ct",
        "n_hidden": nh,
        "n_obs": no,
        "alpha": float(g["alpha"]),
        "rate_scale": float(g["rate_scale"]),
        "mapping_type": str(g["mapping_type"]),
        "seed": seed,
        "eval_seed": eval_seed,
        "sigma_hidden": sigma,
        "old_bound": old_bound,
        "kl_est": kl_est,
        "kl_lcb": lcb,
        "old_ratio": float(old_ratio),
        "kl_ratio": float(kl_ratio),
        "gain_ratio": float(gain_ratio),
        "fitness": float(fitness),
        "valid": valid,
        "blind_old": bool(old_ratio < 0.05),
        "hero": hero,
        "spectral_gap": spectral_gap,
        "mapping_entropy": mapping_entropy,
        "n_paths": int(n_paths),
        "t_max": float(t_max),
        "n_boot": int(n_boot),
    }


def random_genome(rng, alpha_min, alpha_max, nh_min=4, nh_max=6, no_choices=(3, 4)):
    no = int(rng.choice(no_choices))
    nh_lo = max(int(nh_min), no + 1)
    nh = int(rng.integers(nh_lo, int(nh_max) + 1))
    return {
        "n_hidden": nh,
        "n_obs": no,
        "alpha": float(np.exp(rng.uniform(np.log(alpha_min), np.log(alpha_max)))),
        "rate_scale": float(np.exp(rng.uniform(np.log(0.5), np.log(2.5)))),
        "mapping_type": str(rng.choice(["random", "skewed", "contiguous"], p=[0.35, 0.45, 0.2])),
        "seed": int(rng.integers(0, 2**31 - 1)),
    }


def mutate(g, rng, alpha_min, alpha_max, nh_min=4, nh_max=6, no_choices=(3, 4), step=0.3):
    out = dict(g)
    if rng.random() < 0.35:
        out["n_obs"] = int(rng.choice(no_choices))
    if rng.random() < 0.4:
        out["n_hidden"] = int(np.clip(out["n_hidden"] + rng.choice([-1, 1]), max(nh_min, out["n_obs"] + 1), nh_max))
    out["n_hidden"] = max(int(out["n_hidden"]), int(out["n_obs"]) + 1)
    out["n_hidden"] = min(int(out["n_hidden"]), nh_max)
    if out["n_hidden"] <= out["n_obs"]:
        out["n_obs"] = out["n_hidden"] - 1
    if out["n_obs"] not in no_choices:
        out["n_obs"] = int(no_choices[0])
        out["n_hidden"] = max(out["n_hidden"], out["n_obs"] + 1)
    if rng.random() < 0.65:
        out["alpha"] = float(np.clip(out["alpha"] * np.exp(rng.normal(0, step)), alpha_min, alpha_max))
    if rng.random() < 0.45:
        out["rate_scale"] = float(np.clip(out["rate_scale"] * np.exp(rng.normal(0, 0.25)), 0.3, 4.0))
    if rng.random() < 0.2:
        out["mapping_type"] = str(rng.choice(["random", "skewed", "contiguous"], p=[0.35, 0.45, 0.2]))
    if rng.random() < 0.9:
        out["seed"] = int(rng.integers(0, 2**31 - 1))
    return out


def validate_record(rec, n_paths, t_max, n_boot, confidence=0.99):
    W, P, mapping = build_network(rec)
    pi = dtmc_stationary(P)
    sigma = float(entropy_production_rate(W))
    model = ObservationModel.from_mapping(mapping)
    no = int(rec["n_obs"])
    links = [(a, b) for a in range(no) for b in range(a + 1, no)]
    ebm = evaluate_bounds(W, model, link=links[0], links=links, include_wtd=False)
    old_bound = float(ebm["best_sigma_micro_bound"])
    fresh_seed = (int(rec["eval_seed"]) * 1664525 + 1013904223) & 0x7FFFFFFF
    est = estimate_observed_kl_rate_ctmc(
        W, mapping, n_paths=n_paths, t_max=t_max, seed=fresh_seed,
        confidence=confidence, n_boot=n_boot, pi=pi,
    )
    lcb = float(est["lower_bound"])
    return {
        "sigma_hidden": sigma,
        "old_bound": old_bound,
        "kl_est": float(est["sigma_obs"]),
        "kl_lcb": lcb,
        "old_ratio": old_bound / sigma,
        "kl_ratio": lcb / sigma,
        "gain_ratio": (lcb - old_bound) / sigma,
        "valid": bool(lcb <= sigma * (1.0 + 1e-7) + 1e-10),
        "n_paths_val": int(n_paths),
        "t_max_val": float(t_max),
        "confidence": float(confidence),
        "fresh_seed": int(fresh_seed),
    }


def load_parents(path):
    if not path:
        return []
    if not os.path.exists(path):
        return []
    recs = [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()]
    recs = [r for r in recs if r.get("valid", True) and "alpha" in r]
    recs.sort(key=lambda r: -float(r.get("fitness", r.get("gain_ratio", 0.0))))
    return [
        {k: r[k] for k in ("n_hidden", "n_obs", "alpha", "rate_scale", "mapping_type", "seed")}
        for r in recs
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iterations", type=int, default=12)
    ap.add_argument("--batch", type=int, default=30)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--n-paths", type=int, default=100)
    ap.add_argument("--t-max", type=float, default=12.0)
    ap.add_argument("--n-boot", type=int, default=80)
    ap.add_argument("--alpha-min", type=float, default=0.04)
    ap.add_argument("--alpha-max", type=float, default=0.7)
    ap.add_argument("--nh-min", type=int, default=4)
    ap.add_argument("--nh-max", type=int, default=6)
    ap.add_argument("--no-choices", type=int, nargs="+", default=[3, 4])
    ap.add_argument("--parents", type=str, default="")
    ap.add_argument("--fresh-frac", type=float, default=0.2)
    ap.add_argument("--min-iterations", type=int, default=6)
    ap.add_argument("--patience", type=int, default=5)
    ap.add_argument("--time-budget", type=float, default=300.0)
    ap.add_argument("--out", type=str, default=os.path.join("results", "campaign_ct_dirichlet"))
    ap.add_argument("--n-paths-val", type=int, default=300)
    ap.add_argument("--t-max-val", type=float, default=30.0)
    ap.add_argument("--n-boot-val", type=int, default=250)
    ap.add_argument("--n-finalists", type=int, default=8)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    records_path = os.path.join(args.out, "records.jsonl")
    summary_path = os.path.join(args.out, "summary.json")
    parents = load_parents(args.parents)
    # rank parents by fitness if available in records (load_parents sorts by missing -> keep order)
    rng = np.random.default_rng(args.seed)
    t_start = time.perf_counter()
    archive = []
    iteration_stats = []
    best_so_far = -float("inf")
    no_improve = 0
    t_iter_total = 0.0
    n_attempted = 0
    with open(records_path, "w", encoding="utf-8") as f:
        pass
    for it in range(int(args.iterations)):
        t_it = time.perf_counter()
        if it == 0 and parents:
            genomes = []
            n_fresh = int(args.fresh_frac * args.batch)
            n_mut = args.batch - n_fresh
            for _ in range(n_mut):
                p = parents[rng.integers(0, min(len(parents), 20))]
                genomes.append(mutate(p, rng, args.alpha_min, args.alpha_max, args.nh_min, args.nh_max, tuple(args.no_choices)))
            genomes.extend(random_genome(rng, args.alpha_min, args.alpha_max, args.nh_min, args.nh_max, tuple(args.no_choices)) for _ in range(n_fresh))
            # also include some unmutated parents for direct re-eval? no, keep fresh genomes
            rng.shuffle(genomes)
        elif it == 0 or len(archive) < 4:
            genomes = [random_genome(rng, args.alpha_min, args.alpha_max, args.nh_min, args.nh_max, tuple(args.no_choices)) for _ in range(args.batch)]
        else:
            ranked = sorted(archive, key=lambda r: r["fitness"], reverse=True)
            elites = ranked[: max(4, args.batch // 4)]
            genomes = []
            n_fresh = max(1, int(args.fresh_frac * args.batch))
            n_mut = args.batch - n_fresh
            for _ in range(n_mut):
                p = elites[rng.integers(0, len(elites))]
                g = {k: p[k] for k in ("n_hidden", "n_obs", "alpha", "rate_scale", "mapping_type", "seed")}
                genomes.append(mutate(g, rng, args.alpha_min, args.alpha_max, args.nh_min, args.nh_max, tuple(args.no_choices)))
            genomes.extend(random_genome(rng, args.alpha_min, args.alpha_max, args.nh_min, args.nh_max, tuple(args.no_choices)) for _ in range(n_fresh))
            rng.shuffle(genomes)
        new_records = []
        for genome in genomes:
            if time.perf_counter() - t_start > args.time_budget and it >= args.min_iterations:
                break
            n_attempted += 1
            rec = evaluate_genome(genome, args.n_paths, args.t_max, args.n_boot, alpha_min=args.alpha_min, alpha_max=args.alpha_max)
            if rec is None:
                continue
            rec["iteration"] = it
            new_records.append(rec)
            archive.append(rec)
        with open(records_path, "a", encoding="utf-8") as f:
            for rec in new_records:
                f.write(json.dumps(rec, ensure_ascii=False) + "\n")
        t_it_elapsed = time.perf_counter() - t_it
        t_iter_total += t_it_elapsed
        it_best = max(new_records, key=lambda r: r["fitness"]) if new_records else None
        it_med_old = float(np.median([r["old_ratio"] for r in new_records])) if new_records else float("nan")
        it_med_kl = float(np.median([r["kl_ratio"] for r in new_records])) if new_records else float("nan")
        n_hero = sum(1 for r in new_records if r["hero"])
        n_blind = sum(1 for r in new_records if r["blind_old"])
        n_invalid = sum(1 for r in new_records if not r["valid"])
        best_now = max((r["fitness"] for r in archive), default=-float("inf"))
        improved = best_now > best_so_far + 1e-4
        if improved:
            best_so_far = best_now
            no_improve = 0
        else:
            no_improve += 1
        row = {
            "iteration": it,
            "n_evaluated": len(new_records),
            "seconds": t_it_elapsed,
            "ms_per_case": 1000.0 * t_it_elapsed / max(1, len(new_records)),
            "best_fitness": best_now,
            "it_best_old_ratio": None if it_best is None else it_best["old_ratio"],
            "it_best_kl_ratio": None if it_best is None else it_best["kl_ratio"],
            "it_best_n_hidden": None if it_best is None else it_best["n_hidden"],
            "it_best_n_obs": None if it_best is None else it_best["n_obs"],
            "it_best_mapping_type": None if it_best is None else it_best["mapping_type"],
            "median_old_ratio": it_med_old,
            "median_kl_ratio": it_med_kl,
            "n_blind_old": n_blind,
            "n_heroes": n_hero,
            "n_invalid": n_invalid,
            "cumulative_best": best_now,
            "no_improve": no_improve,
        }
        iteration_stats.append(row)
        print(
            f"iter {it+1:02d}/{args.iterations}: n={len(new_records):2d} {t_it_elapsed:5.1f}s "
            f"({1000*t_it_elapsed/max(1,len(new_records)):5.0f} ms/case) best_fit={best_now:.3f} "
            f"old_r={row['it_best_old_ratio']} kl_r={row['it_best_kl_ratio']} "
            f"med_old={it_med_old:.3f} med_kl={it_med_kl:.3f} blind={n_blind} heroes={n_hero} invalid={n_invalid}",
            flush=True,
        )
        if it + 1 >= args.min_iterations and no_improve >= args.patience:
            print(f"early stop: no improvement for {no_improve} iterations", flush=True)
            break
    elapsed = time.perf_counter() - t_start
    # finalists: top valid by fitness + top heroes by kl_ratio
    valid_recs = [r for r in archive if r["valid"]]
    ranked = sorted(valid_recs, key=lambda r: r["fitness"], reverse=True)
    finalists = []
    seen = set()
    for r in ranked:
        key = (r["n_hidden"], r["n_obs"], r["seed"], r["mapping_type"])
        if key in seen:
            continue
        seen.add(key)
        finalists.append(r)
        if len(finalists) >= args.n_finalists:
            break
    heroes = sorted([r for r in valid_recs if r["hero"]], key=lambda r: r["kl_ratio"], reverse=True)
    for r in heroes[: max(2, args.n_finalists // 2)]:
        key = (r["n_hidden"], r["n_obs"], r["seed"], r["mapping_type"])
        if key not in seen:
            seen.add(key)
            finalists.append(r)
    validated = []
    t_val = time.perf_counter()
    for r in finalists:
        v = validate_record(r, args.n_paths_val, args.t_max_val, args.n_boot_val, confidence=0.99)
        entry = {
            "screen": {k: r[k] for k in ("iteration", "n_hidden", "n_obs", "alpha", "rate_scale", "mapping_type",
                                          "seed", "sigma_hidden", "old_bound", "kl_est", "kl_lcb", "old_ratio",
                                          "kl_ratio", "gain_ratio", "fitness", "valid", "hero")},
            "validation": v,
        }
        validated.append(entry)
        print(
            f"validate seed={r['seed']} nh={r['n_hidden']} no={r['n_obs']} a={r['alpha']:.4f} {r['mapping_type']}: "
            f"old_r={v['old_ratio']:.3f} kl_r={v['kl_ratio']:.3f} gain={v['gain_ratio']:.3f} "
            f"hero={bool(v['old_ratio']<0.05 and v['kl_ratio']>0.2 and v['valid'])} valid={v['valid']}",
            flush=True,
        )
    val_seconds = time.perf_counter() - t_val
    summary = {
        "config": vars(args),
        "total_seconds": elapsed,
        "iteration_seconds_sum": t_iter_total,
        "validation_seconds": val_seconds,
        "n_attempted": n_attempted,
        "n_records": len(archive),
        "n_valid": len(valid_recs),
        "n_invalid": len(archive) - len(valid_recs),
        "cases_per_second": len(archive) / max(t_iter_total, 1e-12),
        "iteration_stats": iteration_stats,
        "global_best": ranked[0] if ranked else None,
        "top_records": ranked[:20],
        "heroes": heroes[:30],
        "validated_finalists": validated,
        "n_heroes_total": len(heroes),
        "n_blind_old": int(sum(1 for r in archive if r["blind_old"])),
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print("saved:", records_path)
    print("saved:", summary_path)
    print(f"total: {elapsed:.1f}s (iterations {t_iter_total:.1f}s, validation {val_seconds:.1f}s), "
          f"{len(archive)} records, heroes={len(heroes)}, {summary['cases_per_second']:.2f} cases/s")


if __name__ == "__main__":
    main()

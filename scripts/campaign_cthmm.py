"""Adaptive campaign: continuous-time observed-path KL bound vs current bounds.

Run:  python scripts/campaign_cthmm.py --iterations 8 --batch 20
Outputs: results/campaign_cthmm/records.jsonl and summary.json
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

from stochforge import (
    ObservationModel,
    entropy_production_rate,
    evaluate_bounds,
    random_rate_matrix,
    stationary_distribution,
)
from stochforge.cthmm import estimate_observed_kl_rate_ctmc
from stochforge.observation import lumpability_error


def make_mapping(kind: str, n_hidden: int, n_obs: int, rng: np.random.Generator) -> np.ndarray:
    if kind == "contiguous":
        cuts = np.linspace(0, n_hidden, n_obs + 1, dtype=int)
        m = np.empty(n_hidden, dtype=np.int64)
        for o in range(n_obs):
            m[cuts[o] : cuts[o + 1]] = o
        perm = rng.permutation(n_obs)
        return perm[m]
    if kind == "skewed":
        labels = np.arange(n_obs)
        rng.shuffle(labels)
        m = np.full(n_hidden, labels[-1], dtype=np.int64)
        for o in range(n_obs - 1):
            m[o] = labels[o]
        m[n_obs - 1 :] = labels[-1]
        perm = rng.permutation(n_obs)
        return perm[m]
    m = rng.integers(0, n_obs, size=n_hidden, dtype=np.int64)
    m[:n_obs] = np.arange(n_obs)
    rng.shuffle(m)
    return m


def build_network(rec: dict):
    """Rebuild (W, mapping) from a record (same RNG stream as evaluation)."""
    rng = np.random.default_rng(int(rec["seed"]))
    n_hidden = int(rec["n_hidden"])
    n_obs = int(rec["n_obs"])
    W = random_rate_matrix(n_hidden, rng=rng, sigma_log=float(rec["sigma_log"]))
    mapping = make_mapping(str(rec["mapping_type"]), n_hidden, n_obs, rng)
    return W, mapping


def evaluate_genome(genome: dict, n_paths: int, t_max: float, n_boot: int, confidence: float = 0.95) -> dict | None:
    seed = int(genome["seed"])
    rng = np.random.default_rng(seed)
    n_hidden = int(genome["n_hidden"])
    n_obs = int(genome["n_obs"])
    if n_hidden <= n_obs:
        return None
    sigma_log = float(genome["sigma_log"])
    W = random_rate_matrix(n_hidden, rng=rng, sigma_log=sigma_log)
    mapping = make_mapping(str(genome["mapping_type"]), n_hidden, n_obs, rng)
    if len(np.unique(mapping)) != n_obs:
        return None
    try:
        pi = stationary_distribution(W)
        sigma = float(entropy_production_rate(W))
    except Exception:
        return None
    if not np.isfinite(sigma) or sigma < 1e-4:
        return None
    model = ObservationModel.from_mapping(mapping)
    links = [(a, b) for a in range(n_obs) for b in range(a + 1, n_obs)]
    try:
        ebm = evaluate_bounds(
            W, model, link=links[0], links=links, include_wtd=True,
            wtd_kwargs={"n_grid": 1200, "tail_factor": 20.0},
        )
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
    fitness = gain_ratio if valid else -10.0
    ev = np.linalg.eigvals(W).real
    ev = np.sort(ev)[::-1]
    spectral_gap = float(-ev[1]) if ev.size >= 2 else 0.0
    counts = np.bincount(mapping, minlength=n_obs).astype(float)
    pb = counts / counts.sum()
    mapping_entropy = float(-np.sum(pb * np.log(pb)))
    return {
        "family": "ctmc_hidden",
        "n_hidden": n_hidden,
        "n_obs": n_obs,
        "sigma_log": sigma_log,
        "mapping_type": str(genome["mapping_type"]),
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
        "hero": bool(old_ratio < 0.05 and kl_ratio > 0.2 and valid),
        "spectral_gap": spectral_gap,
        "mapping_entropy": mapping_entropy,
        "lumpability_error": float(lumpability_error(W, model)),
        "n_paths": int(n_paths),
        "t_max": float(t_max),
        "n_boot": int(n_boot),
    }


def random_genome(rng: np.random.Generator) -> dict:
    n_obs = int(rng.integers(2, 5))
    n_hidden = int(rng.integers(max(3, n_obs + 1), 7))
    return {
        "n_hidden": n_hidden,
        "n_obs": n_obs,
        "sigma_log": float(rng.uniform(0.3, 1.6)),
        "mapping_type": str(rng.choice(["random", "contiguous", "skewed"], p=[0.5, 0.25, 0.25])),
        "seed": int(rng.integers(0, 2**31 - 1)),
    }


def mutate(genome: dict, rng: np.random.Generator) -> dict:
    g = dict(genome)
    if rng.random() < 0.45:
        g["n_obs"] = int(np.clip(g["n_obs"] + rng.choice([-1, 1]), 2, 4))
    if rng.random() < 0.45:
        g["n_hidden"] = int(np.clip(g["n_hidden"] + rng.choice([-1, 1]), max(3, g["n_obs"] + 1), 6))
    g["n_hidden"] = max(int(g["n_hidden"]), int(g["n_obs"]) + 1)
    if g["n_hidden"] > 6:
        g["n_hidden"] = 6
    if g["n_hidden"] <= g["n_obs"]:
        g["n_obs"] = g["n_hidden"] - 1
    if rng.random() < 0.6:
        g["sigma_log"] = float(np.clip(g["sigma_log"] + rng.normal(0, 0.2), 0.1, 2.0))
    if rng.random() < 0.25:
        g["mapping_type"] = str(rng.choice(["random", "contiguous", "skewed"]))
    if rng.random() < 0.9:
        g["seed"] = int(rng.integers(0, 2**31 - 1))
    return g


def validate_record(rec: dict, n_paths: int, t_max: float, n_boot: int, confidence: float = 0.99) -> dict:
    W, mapping = build_network(rec)
    pi = stationary_distribution(W)
    sigma = float(entropy_production_rate(W))
    model = ObservationModel.from_mapping(mapping)
    n_obs = int(rec["n_obs"])
    links = [(a, b) for a in range(n_obs) for b in range(a + 1, n_obs)]
    ebm = evaluate_bounds(
        W, model, link=links[0], links=links, include_wtd=True,
        wtd_kwargs={"n_grid": 2000, "tail_factor": 25.0},
    )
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


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--iterations", type=int, default=8)
    ap.add_argument("--batch", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261220)
    ap.add_argument("--n-paths", type=int, default=50)
    ap.add_argument("--t-max", type=float, default=10.0)
    ap.add_argument("--n-boot", type=int, default=80)
    ap.add_argument("--min-iterations", type=int, default=5)
    ap.add_argument("--patience", type=int, default=4)
    ap.add_argument("--time-budget", type=float, default=300.0)
    ap.add_argument("--out", type=str, default=os.path.join("results", "campaign_cthmm"))
    ap.add_argument("--n-paths-val", type=int, default=150)
    ap.add_argument("--t-max-val", type=float, default=20.0)
    ap.add_argument("--n-boot-val", type=int, default=250)
    ap.add_argument("--n-finalists", type=int, default=6)
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    records_path = os.path.join(args.out, "records.jsonl")
    summary_path = os.path.join(args.out, "summary.json")
    rng = np.random.default_rng(args.seed)
    t_start = time.perf_counter()
    archive: list[dict] = []
    iteration_stats: list[dict] = []
    best_so_far = -float("inf")
    no_improve = 0
    n_attempted = 0
    t_iter_total = 0.0
    with open(records_path, "w", encoding="utf-8") as f:
        pass
    for it in range(int(args.iterations)):
        t_it = time.perf_counter()
        if it == 0 or len(archive) < 4:
            genomes = [random_genome(rng) for _ in range(args.batch)]
        else:
            ranked = sorted(archive, key=lambda r: r["fitness"], reverse=True)
            elites = ranked[: max(4, args.batch // 4)]
            genomes = []
            n_fresh = max(1, int(0.25 * args.batch))
            n_mut = args.batch - n_fresh
            for _ in range(n_mut):
                parent = elites[rng.integers(0, len(elites))] if rng.random() < 0.8 else elites[rng.integers(0, min(len(elites), 15))]
                g = {k: parent[k] for k in ("n_hidden", "n_obs", "sigma_log", "mapping_type", "seed")}
                genomes.append(mutate(g, rng))
            genomes.extend(random_genome(rng) for _ in range(n_fresh))
            rng.shuffle(genomes)
        new_records = []
        for genome in genomes:
            if time.perf_counter() - t_start > args.time_budget and it >= args.min_iterations:
                break
            n_attempted += 1
            rec = evaluate_genome(genome, args.n_paths, args.t_max, args.n_boot)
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
        it_med_gain = float(np.median([r["gain_ratio"] for r in new_records])) if new_records else float("nan")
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
            "median_gain_ratio": it_med_gain,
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
    ranked = sorted([r for r in archive if r["valid"]], key=lambda r: r["fitness"], reverse=True)
    finalists = []
    seen = set()
    for r in ranked:
        key = (r["n_hidden"], r["n_obs"], r["seed"])
        if key in seen:
            continue
        seen.add(key)
        finalists.append(r)
        if len(finalists) >= args.n_finalists:
            break
    heroes = sorted([r for r in archive if r["hero"] and r["valid"]], key=lambda r: r["kl_ratio"], reverse=True)
    for r in heroes[: max(1, args.n_finalists // 2)]:
        key = (r["n_hidden"], r["n_obs"], r["seed"])
        if key not in seen:
            seen.add(key)
            finalists.append(r)
    validated = []
    t_val = time.perf_counter()
    for r in finalists:
        v = validate_record(r, args.n_paths_val, args.t_max_val, args.n_boot_val, confidence=0.99)
        entry = {
            "screen": {k: r[k] for k in ("iteration", "n_hidden", "n_obs", "sigma_log", "mapping_type", "seed",
                                          "sigma_hidden", "old_bound", "kl_est", "kl_lcb", "old_ratio",
                                          "kl_ratio", "gain_ratio", "fitness", "valid", "hero")},
            "validation": v,
        }
        validated.append(entry)
        print(
            f"validate seed={r['seed']} nh={r['n_hidden']} no={r['n_obs']} {r['mapping_type']}: "
            f"old_r={v['old_ratio']:.3f} kl_r={v['kl_ratio']:.3f} gain={v['gain_ratio']:.3f} valid={v['valid']}",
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
        "n_valid": int(sum(1 for r in archive if r["valid"])),
        "n_invalid": int(sum(1 for r in archive if not r["valid"])),
        "cases_per_second": len(archive) / max(t_iter_total, 1e-12),
        "iteration_stats": iteration_stats,
        "global_best": ranked[0] if ranked else None,
        "top_records": ranked[:20],
        "heroes": heroes[:20],
        "validated_finalists": validated,
        "n_heroes_total": len(heroes),
        "n_blind_old": int(sum(1 for r in archive if r["blind_old"])),
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print("saved:", records_path)
    print("saved:", summary_path)
    print(f"total: {elapsed:.1f}s (iterations {t_iter_total:.1f}s, validation {val_seconds:.1f}s), "
          f"{len(archive)} records, {summary['cases_per_second']:.2f} cases/s")


if __name__ == "__main__":
    main()

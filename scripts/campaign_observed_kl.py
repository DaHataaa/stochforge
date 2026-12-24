"""Adaptive multi-iteration campaign: observed-path KL bound vs current TUR bound.

Run:  python scripts/campaign_observed_kl.py --iterations 12 --batch 120
Outputs: results/campaign_observed_kl/records.jsonl and summary.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from scipy.linalg import expm

from stochforge.discrete import dtmc_entropy_production, dtmc_stationary
from stochforge.trajectory_inference import (
    best_observed_link_tur_bound_dtmc,
    deterministic_emission,
    estimate_observed_kl_rate,
)


def make_mapping(kind: str, n_hidden: int, n_obs: int, rng: np.random.Generator) -> np.ndarray:
    if kind == "contiguous":
        # split hidden states into n_obs contiguous blocks, then randomly relabel blocks
        cuts = np.linspace(0, n_hidden, n_obs + 1, dtype=int)
        m = np.empty(n_hidden, dtype=np.int64)
        for o in range(n_obs):
            m[cuts[o] : cuts[o + 1]] = o
        # ensure nonempty if cuts had duplicates (n_hidden >= n_obs so cuts strictly increase)
        perm = rng.permutation(n_obs)
        return perm[m]
    if kind == "skewed":
        m = np.zeros(n_hidden, dtype=np.int64)
        labels = np.arange(n_obs)
        rng.shuffle(labels)
        m[:] = labels[-1]
        # singleton blocks for all but the last label, remaining states in the last block
        for o in range(n_obs - 1):
            m[o] = labels[o]
        # assign remaining states to the last label
        m[n_obs - 1 :] = labels[-1]
        # random relabel to make block sizes not tied to label order
        perm = rng.permutation(n_obs)
        return perm[m]
    # random surjective mapping
    m = rng.integers(0, n_obs, size=n_hidden, dtype=np.int64)
    m[:n_obs] = np.arange(n_obs)
    rng.shuffle(m)
    return m


def evaluate_genome(genome: dict, T: int, n_sequences: int, n_boot: int, confidence: float = 0.95) -> dict | None:
    """Build the hidden network and evaluate old and new lower bounds."""
    seed = int(genome["seed"])
    rng = np.random.default_rng(seed)
    n_hidden = int(genome["n_hidden"])
    n_obs = int(genome["n_obs"])
    if n_hidden <= n_obs:
        # would be a bijection / fully observed chain, not partial observation
        return None
    family = str(genome["family"])
    if family == "dtmc":
        alpha = float(genome["alpha"])
        P = rng.dirichlet(np.full(n_hidden, alpha), size=n_hidden)
        P = np.asarray(P, dtype=float)
        dt = None
        sigma_log = None
    elif family == "ctmc_sampled":
        sigma_log = float(genome["sigma_log"])
        dt = float(genome["dt"])
        W = rng.lognormal(mean=0.0, sigma=sigma_log, size=(n_hidden, n_hidden))
        np.fill_diagonal(W, 0.0)
        np.fill_diagonal(W, -W.sum(axis=1))
        P = expm(W * dt)
        P = np.clip(P, 0.0, None)
        P /= P.sum(axis=1, keepdims=True)
    else:
        raise ValueError(f"unknown family {family!r}")
    try:
        pi = dtmc_stationary(P)
        sigma = float(dtmc_entropy_production(P, pi))
    except Exception:
        return None
    if not np.isfinite(sigma) or sigma < 1e-4:
        return None
    mapping = make_mapping(str(genome["mapping_type"]), n_hidden, n_obs, rng)
    if mapping.size < n_obs or len(np.unique(mapping)) != n_obs:
        return None
    E = deterministic_emission(mapping)
    old = best_observed_link_tur_bound_dtmc(P, mapping)
    old_bound = float(old["sigma_bound"])
    if not np.isfinite(old_bound):
        return None
    eval_seed = (seed * 1000003 + 12345) & 0x7FFFFFFF
    est = estimate_observed_kl_rate(
        P, E, pi, T=T, n_sequences=n_sequences, seed=eval_seed,
        confidence=confidence, n_boot=n_boot, use_native=True,
    )
    lcb = float(est["lower_bound"])
    kl_est = float(est["sigma_obs"])
    if not (np.isfinite(lcb) and np.isfinite(kl_est) and np.isfinite(old_bound)):
        return None
    valid = bool(lcb <= sigma * (1.0 + 1e-7) + 1e-10)
    old_ratio = old_bound / sigma
    kl_ratio = lcb / sigma
    gain_ratio = (lcb - old_bound) / sigma
    fitness = gain_ratio if valid else -10.0 + 0.0 * gain_ratio
    # spectral features
    ev = np.sort(np.abs(np.linalg.eigvals(P)))
    spectral_gap = float(1.0 - ev[-2]) if ev.size >= 2 else 0.0
    counts = np.bincount(mapping, minlength=n_obs).astype(float)
    p_blocks = counts / counts.sum()
    mapping_entropy = float(-np.sum(p_blocks * np.log(p_blocks)))
    record = {
        "family": family,
        "n_hidden": n_hidden,
        "n_obs": n_obs,
        "alpha": float(genome["alpha"]),
        "sigma_log": float(genome["sigma_log"]),
        "dt": float(genome["dt"]),
        "mapping_type": str(genome["mapping_type"]),
        "seed": seed,
        "eval_seed": eval_seed,
        "sigma_hidden": sigma,
        "old_bound": old_bound,
        "old_link": None if old["link"] is None else list(old["link"]),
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
        "T": int(T),
        "n_sequences": int(n_sequences),
        "n_boot": int(n_boot),
    }
    return record


def random_genome(rng: np.random.Generator) -> dict:
    family = "dtmc" if rng.random() < 0.5 else "ctmc_sampled"
    n_obs = int(rng.integers(2, 5))
    n_hidden = int(rng.integers(max(3, n_obs + 1), 7))  # 3..6 and strictly > n_obs
    genome = {
        "family": family,
        "n_hidden": n_hidden,
        "n_obs": n_obs,
        "alpha": float(np.exp(rng.uniform(np.log(0.25), np.log(3.0)))),
        "sigma_log": float(rng.uniform(0.3, 1.6)),
        "dt": float(np.exp(rng.uniform(np.log(0.08), np.log(0.8)))),
        "mapping_type": str(rng.choice(["random", "contiguous", "skewed"], p=[0.5, 0.25, 0.25])),
        "seed": int(rng.integers(0, 2**31 - 1)),
    }
    return genome


def mutate(genome: dict, rng: np.random.Generator) -> dict:
    g = dict(genome)
    if rng.random() < 0.15:
        g["family"] = "dtmc" if g["family"] == "ctmc_sampled" else "ctmc_sampled"
    if rng.random() < 0.45:
        g["n_obs"] = int(np.clip(g["n_obs"] + rng.choice([-1, 1]), 2, 4))
    if rng.random() < 0.45:
        g["n_hidden"] = int(np.clip(g["n_hidden"] + rng.choice([-1, 1]), max(3, g["n_obs"] + 1), 6))
    # enforce genuine partial observation: at least one hidden state per observed block
    g["n_hidden"] = max(int(g["n_hidden"]), int(g["n_obs"]) + 1)
    if g["n_hidden"] > 6:
        g["n_hidden"] = 6
    if g["n_hidden"] <= g["n_obs"]:
        g["n_obs"] = g["n_hidden"] - 1
    if rng.random() < 0.6:
        g["alpha"] = float(np.clip(g["alpha"] * np.exp(rng.normal(0, 0.35)), 0.15, 4.0))
    if rng.random() < 0.6:
        g["sigma_log"] = float(np.clip(g["sigma_log"] + rng.normal(0, 0.2), 0.1, 2.0))
    if rng.random() < 0.6:
        g["dt"] = float(np.clip(g["dt"] * np.exp(rng.normal(0, 0.35)), 0.03, 1.5))
    if rng.random() < 0.25:
        g["mapping_type"] = str(rng.choice(["random", "contiguous", "skewed"]))
    if rng.random() < 0.9:
        g["seed"] = int(rng.integers(0, 2**31 - 1))
    return g


def rebuild_and_validate(rec: dict, T: int, n_sequences: int, n_boot: int, confidence: float = 0.99) -> dict:
    """Rebuild the exact network of a record and validate with a fresh sampling seed."""
    seed = int(rec["seed"])
    rng = np.random.default_rng(seed)
    n_hidden = int(rec["n_hidden"])
    n_obs = int(rec["n_obs"])
    family = str(rec["family"])
    if family == "dtmc":
        alpha = float(rec["alpha"])
        P = rng.dirichlet(np.full(n_hidden, alpha), size=n_hidden)
    else:
        sigma_log = float(rec["sigma_log"])
        dt = float(rec["dt"])
        W = rng.lognormal(mean=0.0, sigma=sigma_log, size=(n_hidden, n_hidden))
        np.fill_diagonal(W, 0.0)
        np.fill_diagonal(W, -W.sum(axis=1))
        P = expm(W * dt)
        P = np.clip(P, 0.0, None)
        P /= P.sum(axis=1, keepdims=True)
    pi = dtmc_stationary(P)
    sigma = float(dtmc_entropy_production(P, pi))
    mapping = make_mapping(str(rec["mapping_type"]), n_hidden, n_obs, rng)
    E = deterministic_emission(mapping)
    old = best_observed_link_tur_bound_dtmc(P, mapping)
    # fresh sampling seed (independent from screening eval seed)
    fresh_seed = (int(rec["eval_seed"]) * 1664525 + 1013904223) & 0x7FFFFFFF
    est = estimate_observed_kl_rate(
        P, E, pi, T=T, n_sequences=n_sequences, seed=fresh_seed,
        confidence=confidence, n_boot=n_boot, use_native=True,
    )
    lcb = float(est["lower_bound"])
    old_bound = float(old["sigma_bound"])
    return {
        "sigma_hidden": sigma,
        "old_bound": old_bound,
        "kl_est": float(est["sigma_obs"]),
        "kl_lcb": lcb,
        "old_ratio": old_bound / sigma,
        "kl_ratio": lcb / sigma,
        "gain_ratio": (lcb - old_bound) / sigma,
        "valid": bool(lcb <= sigma * (1.0 + 1e-7) + 1e-10),
        "T_val": int(T),
        "n_sequences_val": int(n_sequences),
        "confidence": float(confidence),
        "fresh_seed": int(fresh_seed),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--iterations", type=int, default=12)
    ap.add_argument("--batch", type=int, default=120)
    ap.add_argument("--seed", type=int, default=20261219)
    ap.add_argument("--T", type=int, default=60)
    ap.add_argument("--n-sequences", type=int, default=400)
    ap.add_argument("--n-boot", type=int, default=100)
    ap.add_argument("--min-iterations", type=int, default=8)
    ap.add_argument("--patience", type=int, default=6)
    ap.add_argument("--time-budget", type=float, default=240.0)
    ap.add_argument("--out", type=str, default=os.path.join("results", "campaign_observed_kl"))
    ap.add_argument("--T-val", type=int, default=200)
    ap.add_argument("--n-sequences-val", type=int, default=2000)
    ap.add_argument("--n-boot-val", type=int, default=400)
    ap.add_argument("--n-finalists", type=int, default=8)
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
    t_iter_total = 0.0
    n_attempted = 0
    # truncate old log
    with open(records_path, "w", encoding="utf-8") as f:
        pass

    for it in range(int(args.iterations)):
        t_it = time.perf_counter()
        n_eval = 0
        # build candidate genomes
        if it == 0 or len(archive) < 4:
            genomes = [random_genome(rng) for _ in range(args.batch)]
        else:
            ranked = sorted(archive, key=lambda r: r["fitness"], reverse=True)
            elites = ranked[: max(8, args.batch // 6)]
            # keep diversity in family/mapping/n_obs
            elites = sorted(elites, key=lambda r: r["fitness"], reverse=True)
            genomes = []
            n_fresh = max(1, int(0.25 * args.batch))
            n_mut = args.batch - n_fresh
            for _ in range(n_mut):
                parent = elites[rng.integers(0, min(len(elites), 25))] if rng.random() < 0.8 else elites[rng.integers(0, len(elites))]
                g = {k: parent[k] for k in ("family", "n_hidden", "n_obs", "alpha", "sigma_log", "dt", "mapping_type", "seed")}
                genomes.append(mutate(g, rng))
            genomes.extend(random_genome(rng) for _ in range(n_fresh))
            rng.shuffle(genomes)
        new_records = []
        for genome in genomes:
            if time.perf_counter() - t_start > args.time_budget and it >= args.min_iterations:
                break
            n_attempted += 1
            rec = evaluate_genome(genome, args.T, args.n_sequences, args.n_boot)
            if rec is None:
                continue
            rec["iteration"] = it
            new_records.append(rec)
            archive.append(rec)
            n_eval += 1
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
            "n_evaluated": n_eval,
            "seconds": t_it_elapsed,
            "ms_per_case": 1000.0 * t_it_elapsed / max(1, n_eval),
            "best_fitness": best_now,
            "it_best_fitness": None if it_best is None else it_best["fitness"],
            "it_best_old_ratio": None if it_best is None else it_best["old_ratio"],
            "it_best_kl_ratio": None if it_best is None else it_best["kl_ratio"],
            "it_best_family": None if it_best is None else it_best["family"],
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
            f"iter {it+1:02d}/{args.iterations}: n={n_eval:3d} {t_it_elapsed:5.1f}s "
            f"({1000*t_it_elapsed/max(1,n_eval):4.1f} ms/case)  "
            f"best_fit={best_now:.3f}  best_old_ratio={row['it_best_old_ratio']}  "
            f"best_kl_ratio={row['it_best_kl_ratio']}  med_old={it_med_old:.3f}  med_kl={it_med_kl:.3f}  "
            f"blind={n_blind} heroes={n_hero} invalid={n_invalid}",
            flush=True,
        )
        if it + 1 >= args.min_iterations and no_improve >= args.patience:
            print(f"early stop: no improvement for {no_improve} iterations", flush=True)
            break

    elapsed = time.perf_counter() - t_start
    # finalist validation
    ranked = sorted([r for r in archive if r["valid"]], key=lambda r: r["fitness"], reverse=True)
    finalists = []
    seen = set()
    for r in ranked:
        key = (r["family"], r["n_hidden"], r["n_obs"], r["seed"])
        if key in seen:
            continue
        seen.add(key)
        finalists.append(r)
        if len(finalists) >= args.n_finalists:
            break
    # also include the best blind/hero cases if not already present
    heroes = sorted([r for r in archive if r["hero"] and r["valid"]], key=lambda r: r["kl_ratio"], reverse=True)
    for r in heroes[: max(2, args.n_finalists // 2)]:
        key = (r["family"], r["n_hidden"], r["n_obs"], r["seed"])
        if key not in seen:
            seen.add(key)
            finalists.append(r)
    validated = []
    t_val = time.perf_counter()
    for r in finalists:
        v = rebuild_and_validate(r, args.T_val, args.n_sequences_val, args.n_boot_val, confidence=0.99)
        entry = {
            "screen": {k: r[k] for k in ("iteration", "family", "n_hidden", "n_obs", "alpha", "sigma_log", "dt",
                                          "mapping_type", "seed", "sigma_hidden", "old_bound", "kl_est", "kl_lcb",
                                          "old_ratio", "kl_ratio", "gain_ratio", "fitness", "valid", "hero")},
            "validation": v,
        }
        validated.append(entry)
        print(
            f"validate seed={r['seed']} {r['family']} nh={r['n_hidden']} no={r['n_obs']} {r['mapping_type']}: "
            f"old_ratio={v['old_ratio']:.3f} kl_ratio={v['kl_ratio']:.3f} gain={v['gain_ratio']:.3f} valid={v['valid']}",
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
          f"{len(archive)} records, {summary['cases_per_second']:.1f} cases/s")


if __name__ == "__main__":
    main()

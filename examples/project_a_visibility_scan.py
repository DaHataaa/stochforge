"""Deterministic visibility scan for Project A (rank-one multi-block CTMCs).

Generates random rank-one renewal-lumpable generators for several block-size
profiles, computes the observed/hidden dissipation report and writes a compact
JSON artefact to ``results/project_a/visibility_scan.json``.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from stochforge import SemiMarkovError, observed_dissipation_report

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_a" / "visibility_scan.json"


def random_rank_one_generator(rng, sizes):
    n = int(sum(sizes))
    blocks = []
    start = 0
    for size in sizes:
        blocks.append(np.arange(start, start + size))
        start += size
    off = np.zeros((n, n), dtype=float)
    for a, ia in enumerate(blocks):
        for b, ib in enumerate(blocks):
            if a == b:
                for i in ia:
                    for j in ib:
                        if i != j:
                            off[i, j] = float(rng.uniform(0.05, 1.5))
            else:
                vec = rng.uniform(0.05, 1.5, size=len(ib)) / len(ib)
                scales = rng.uniform(0.05, 1.5, size=len(ia))
                off[np.ix_(ia, ib)] = scales[:, None] * vec[None, :]
    return off - np.diag(off.sum(axis=1))


def main():
    rng = np.random.default_rng(20261221)
    profiles = ([1, 2], [2, 1], [2, 2], [1, 3], [3, 1], [1, 2, 1], [2, 1, 1], [1, 1, 2], [2, 2, 2])
    records = []
    for sizes in profiles:
        mapping = np.concatenate([np.full(s, b) for b, s in enumerate(sizes)])
        for trial in range(4):
            W = random_rank_one_generator(rng, sizes)
            try:
                rep = observed_dissipation_report(W, mapping)
            except SemiMarkovError as exc:  # pragma: no cover - diagnostic record
                records.append({"sizes": sizes, "trial": trial, "error": str(exc)})
                continue
            records.append(
                {
                    "sizes": sizes,
                    "trial": trial,
                    "n_blocks": len(sizes),
                    "n_edges": rep["n_edges"],
                    "sigma_hidden": rep["sigma_hidden"],
                    "R_obs": rep["rate"],
                    "R_edge": rep["edge_kl_rate"],
                    "R_time": rep["timing_kl_rate"],
                    "timing_fraction": rep["timing_fraction"],
                    "residual": rep["residual"],
                    "kappa": rep["visibility_kappa"],
                    "data_processing_ok": rep["data_processing_ok"],
                    "residual_nonnegative": rep["residual_nonnegative"],
                }
            )
    good = [r for r in records if "error" not in r and r["kappa"] is not None]
    two_block = [r for r in good if r["n_blocks"] == 2]
    multi = [r for r in good if r["n_blocks"] >= 3]
    timing_good = [r for r in multi if r.get("timing_fraction") is not None]
    summary = {
        "n_records": len(records),
        "n_two_block": len(two_block),
        "two_block_max_abs_R_obs": max((abs(r["R_obs"]) for r in two_block), default=0.0),
        "multi_block_kappa_min": min((r["kappa"] for r in multi), default=None),
        "multi_block_kappa_max": max((r["kappa"] for r in multi), default=None),
        "multi_block_timing_fraction_min": min(
            (r["timing_fraction"] for r in timing_good), default=None
        ),
        "multi_block_timing_fraction_max": max(
            (r["timing_fraction"] for r in timing_good), default=None
        ),
        "all_hierarchy_ok": all(
            r["R_edge"] <= r["R_obs"] + 1e-7 * max(1.0, abs(r["R_obs"])) + 1e-12
            for r in records
            if "error" not in r
        ),
        "all_data_processing_ok": all(r["data_processing_ok"] for r in records if "error" not in r),
        "all_residual_nonnegative": all(r["residual_nonnegative"] for r in records if "error" not in r),
    }
    payload = {"summary": summary, "records": records}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

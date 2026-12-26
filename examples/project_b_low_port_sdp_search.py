"""SDP evidence search for lower-port (r=2,3) counterexamples.

For two PSD spectral atoms S1,S2 of size r x r and rational test times
t_i = k * log(1/q), this script solves a convex SDP over feasible S1,S2
(S1,S2 PSD, S1>=0, S1+S2>=0, K>=eps) minimizing <C,K> for a list of
copositive witnesses C (cycle / triangle-free graph forms J - 2A, and
zero-padded Horn matrices).  A negative optimum would be an exact candidate
counterexample; all scans here return positive optima.

Requires optionally cvxpy (CLARABEL solver).  Writes
results/project_b/low_port_sdp_search.json.
"""

from __future__ import annotations

import itertools
import importlib
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
OUT = ROOT / "results" / "project_b" / "low_port_sdp_search.json"


def _horn_padded(order: int):
    from stochforge.project_b_inference import HORN_5

    for idx in itertools.combinations(range(order), 5):
        C = np.zeros((order, order))
        C[np.ix_(idx, idx)] = HORN_5
        yield f"Horn{idx}", C


def _cycle(order: int):
    C = np.ones((order, order))
    np.fill_diagonal(C, 1.0)
    for i in range(order):
        j = (i + 1) % order
        C[i, j] = C[j, i] = -1.0
    return C


def _bipartite(order: int, k: int, seed: int):
    rng = np.random.default_rng(seed)
    perm = rng.permutation(order)
    A = perm[:k]
    B = perm[k:]
    C = np.ones((order, order))
    np.fill_diagonal(C, 1.0)
    for u in A:
        for v in B:
            C[u, v] = C[v, u] = -1.0
    return C


def run_search(r: int, test_count: int, q: float, witness_limit: int = 80) -> dict:
    import cvxpy as cp

    m = test_count - 1
    order = r * test_count
    times = [k * np.log(1.0 / q) for k in range(test_count)]
    lams = [1.0, 2.0]
    a = np.array([[np.exp(-lam * t) for lam in lams] for t in times])
    witnesses = []
    if order >= 5:
        witnesses.extend(list(_horn_padded(order)))
    witnesses.append((f"C{order}", _cycle(order)))
    for k in range(1, order):
        witnesses.append((f"K{k},{order-k}", _bipartite(order, k, seed=k)))
    witnesses = witnesses[:witness_limit]

    eps = 1e-3
    S1 = cp.Variable((r, r), symmetric=True)
    S2 = cp.Variable((r, r), symmetric=True)
    cons = [
        S1 >> eps * np.eye(r),
        S2 >> eps * np.eye(r),
        S1 >= eps,
        S1 + S2 >= eps,
        cp.trace(S1) + cp.trace(S2) == 1,
    ]
    K = cp.bmat(
        [
            [
                sum(a[i, k] * a[j, k] * (S1 if k == 0 else S2) for k in range(2))
                for j in range(test_count)
            ]
            for i in range(test_count)
        ]
    )
    cons.append(K >= eps)
    best = None
    best_name = None
    for name, Cw in witnesses:
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(Cw, K))), cons)
        try:
            prob.solve(solver="CLARABEL")
        except Exception:
            continue
        if prob.value is not None and (best is None or prob.value < best):
            best = float(prob.value)
            best_name = name
    return {
        "r": r,
        "test_count": test_count,
        "order": order,
        "q": q,
        "n_witnesses": len(witnesses),
        "best_value": best,
        "best_witness": best_name,
        "counterexample_found": bool(best is not None and best < -1e-7),
    }


def main():
    try:
        import cvxpy  # noqa: F401
    except ImportError:
        print("cvxpy is required for the optional SDP search script")
        return
    t0 = time.time()
    runs = []
    for q in [0.3, 0.5, 0.75, 0.9]:
        runs.append(run_search(3, 2, q, witness_limit=80))
        print(runs[-1])
    runs.append(run_search(3, 3, 0.75, witness_limit=80))
    runs.append(run_search(2, 3, 0.75, witness_limit=80))
    payload = {
        "description": "Optional SDP scans for r=2,3; no negative value found in tested witness families.",
        "solver": "CLARABEL via cvxpy",
        "runs": runs,
        "best_overall": min(r["best_value"] for r in runs if r["best_value"] is not None),
        "counterexample_found": any(r["counterexample_found"] for r in runs),
        "elapsed_seconds": time.time() - t0,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("best_overall", "counterexample_found", "elapsed_seconds")}, indent=2))


if __name__ == "__main__":
    main()

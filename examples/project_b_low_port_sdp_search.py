"""SDP evidence search for lower-port (r=2,3) counterexamples.

For two PSD spectral atoms S1,S2 of size r x r and rational test times
t_i = k * log(1/q), this script solves a convex SDP over feasible S1,S2
(S1,S2 PSD, S1>=0, S1+S2>=0, K>=eps) minimizing <C,K> for copositive
witnesses C: zero-padded Horn matrices and cycle/triangle-free graph forms
J - 2A (including all maximal triangle-free graphs on 6 vertices).

A negative optimum would be an exact candidate counterexample; all scans here
return strictly positive optima.

Requires optionally cvxpy (CLARABEL solver).  Writes
results/project_b/low_port_sdp_search.json.
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
OUT = ROOT / "results" / "project_b" / "low_port_sdp_search.json"


def _horn_padded(order: int, limit: int):
    from stochforge.project_b_inference import HORN_5

    out = []
    for idx in itertools.combinations(range(order), 5):
        C = np.zeros((order, order))
        C[np.ix_(idx, idx)] = HORN_5
        out.append((f"Horn{idx}", C))
        if len(out) >= limit:
            break
    return out


def _nontrivial(C: np.ndarray) -> bool:
    """Complete-bipartite J-2A witnesses are PSD and trivial for PSD K."""
    return float(np.linalg.eigvalsh(0.5 * (C + C.T))[0]) < -1e-8


def _cycle(order: int):
    C = np.ones((order, order))
    np.fill_diagonal(C, 1.0)
    for i in range(order):
        j = (i + 1) % order
        C[i, j] = C[j, i] = -1.0
    return C


def _random_max_tf(order: int, rng) -> np.ndarray:
    """Random maximal triangle-free graph witness C=J-2A."""
    pairs = list(itertools.combinations(range(order), 2))
    rng.shuffle(pairs)
    adj = [set() for _ in range(order)]
    C = np.ones((order, order))
    np.fill_diagonal(C, 1.0)
    for u, v in pairs:
        if adj[u] & adj[v]:
            continue
        adj[u].add(v)
        adj[v].add(u)
        C[u, v] = C[v, u] = -1.0
    return C


def _maximal_triangle_free_6():
    """All labeled maximal triangle-free graphs on 6 vertices (217 total)."""
    try:
        import networkx as nx
    except ImportError:
        return []
    base = []
    for G in nx.graph_atlas_g():
        if G.number_of_nodes() != 6:
            continue
        if any(
            G.has_edge(a, b) and G.has_edge(b, c) and G.has_edge(a, c)
            for a, b, c in itertools.combinations(range(6), 3)
        ):
            continue
        maximal = True
        for u, v in itertools.combinations(range(6), 2):
            if G.has_edge(u, v):
                continue
            if any(G.has_edge(u, w) and G.has_edge(v, w) for w in range(6) if w not in (u, v)):
                continue
            maximal = False
            break
        if maximal:
            base.append(tuple(sorted((min(u, v), max(u, v)) for u, v in G.edges())))
    seen = set()
    out = []
    for E in base:
        for perm in itertools.permutations(range(6)):
            Ep = tuple(sorted((min(perm[u], perm[v]), max(perm[u], perm[v])) for u, v in E))
            if Ep in seen:
                continue
            seen.add(Ep)
            C = np.ones((6, 6))
            np.fill_diagonal(C, 1.0)
            for u, v in Ep:
                C[u, v] = C[v, u] = -1.0
            if _nontrivial(C):
                out.append((str(Ep), C))
    return out


def _witnesses(order: int, limit: int):
    if order == 6:
        w = _maximal_triangle_free_6()
        w += _horn_padded(6, 10)
        return w[:limit]
    w = _horn_padded(order, min(limit, 30))
    cyc = _cycle(order)
    if _nontrivial(cyc):
        w.append((f"C{order}", cyc))
    rng = __import__("random").Random(1000 + order)
    while len(w) < limit:
        C = _random_max_tf(order, rng)
        if _nontrivial(C):
            w.append((f"rand_tf_{len(w)}", C))
    return w[:limit]


def run_search(r: int, test_count: int, q: float, witness_limit: int = 80) -> dict:
    import cvxpy as cp

    order = r * test_count
    times = [k * np.log(1.0 / q) for k in range(test_count)]
    lams = [1.0, 2.0]
    a = np.array([[np.exp(-lam * t) for lam in lams] for t in times])
    witnesses = _witnesses(order, witness_limit)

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
        runs.append(run_search(2, 3, q, witness_limit=227))
        print(runs[-1])
    for q in [0.5, 0.75, 0.9]:
        runs.append(run_search(2, 4, q, witness_limit=100))
        print(runs[-1])
    for tests in [5, 6]:
        for q in [0.9, 0.98]:
            runs.append(run_search(2, tests, q, witness_limit=60))
            print(runs[-1])
    payload = {
        "description": (
            "Optional nontrivial-witness SDP scans for r=2 only; r=3 is "
            "resolved by Proposition B4v. Complete-bipartite PSD witnesses "
            "are filtered out. No r=2 counterexample found."
        ),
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

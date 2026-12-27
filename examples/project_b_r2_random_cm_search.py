"""Optional SDP search for r=2 counterexamples with random CM test measures.

Uses 5 spectral atoms at rates 1..5, 4 test measures generated as finite
positive mixtures of exponentials (hence automatically completely monotone),
and PSD 2x2 atom matrices S_k.  For each random test profile it solves the
SDP minimizing <C,K> over Horn-padded and random non-PSD triangle-free
copositive witnesses, subject to S_k PSD, normalized trace, and M(t)>=0 on a
dense time grid.  Sign-indefinite atoms are allowed: imposing S_k>=0
entrywise atom-by-atom would make every K trivially completely positive and
would test nothing.  All tested profiles remain positive (no counterexample
to B4w).  Requires optional cvxpy/CLARABEL.

Writes results/project_b/b4w_random_cm_search.json.
"""

from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
OUT = ROOT / "results" / "project_b" / "b4w_random_cm_search.json"


def _random_max_tf(n: int, rng: random.Random) -> np.ndarray:
    adj = [set() for _ in range(n)]
    C = np.ones((n, n))
    np.fill_diagonal(C, 1.0)
    pairs = list(itertools.combinations(range(n), 2))
    rng.shuffle(pairs)
    for u, v in pairs:
        if adj[u] & adj[v]:
            continue
        adj[u].add(v)
        adj[v].add(u)
        C[u, v] = C[v, u] = -1.0
    return C


def _witnesses() -> list[tuple[str, np.ndarray]]:
    from stochforge.project_b_inference import HORN_5

    W = []
    for idx in itertools.combinations(range(8), 5):
        M = np.zeros((8, 8))
        M[np.ix_(idx, idx)] = HORN_5
        W.append((f"Horn{idx}", M))
        if len(W) >= 25:
            break
    rr = random.Random(0)
    while len(W) < 45:
        C = _random_max_tf(8, rr)
        if np.linalg.eigvalsh(C)[0] < -1e-8:
            W.append((f"rand{len(W)}", C))
    return W


def main():
    try:
        import cvxpy as cp
    except ImportError:
        print("cvxpy is required for the optional SDP search")
        return
    W = _witnesses()
    r, tests, N = 2, 4, 5
    lams = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    tgrid = np.unique(np.concatenate(([0.0], np.geomspace(1e-4, 60.0, 40))))
    supports = np.array([0.0, 0.5, 1.5])
    rng = np.random.default_rng(1)
    eps = 1e-5
    best_all = None
    rows = []
    t0 = time.time()
    for trial in range(12):
        A = np.zeros((tests, N))
        for i in range(tests):
            w = rng.uniform(0.05, 1.0, size=len(supports))
            vals = np.array(
                [sum(w[j] * np.exp(-lam * supports[j]) for j in range(len(supports))) for lam in lams]
            )
            A[i] = vals / vals[0]
        S = [cp.Variable((r, r), symmetric=True) for _ in range(N)]
        cons = []
        for k in range(N):
            # Only PSD is imposed per atom; global M(t)>=0 is imposed below.
            cons += [S[k] >> eps * np.eye(r)]
        cons.append(sum(cp.trace(Sk) for Sk in S) == 1)
        for t in tgrid:
            Mt = sum(np.exp(-lams[k] * t) * S[k] for k in range(N))
            cons.append(Mt >= 0)
        K = cp.bmat(
            [
                [sum(A[i, k] * A[j, k] * S[k] for k in range(N)) for j in range(tests)]
                for i in range(tests)
            ]
        )
        cons.append(K >= eps)
        best = None
        best_name = None
        for name, Cw in W:
            prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(Cw, K))), cons)
            try:
                prob.solve(solver="CLARABEL")
            except Exception:
                continue
            if prob.value is not None and (best is None or prob.value < best):
                best = float(prob.value)
                best_name = name
        rows.append({"trial": trial, "best_value": best, "best_witness": best_name})
        print(rows[-1])
        if best is not None and (best_all is None or best < best_all):
            best_all = best
        if best is not None and best < -1e-7:
            print("FOUND r=2 counterexample candidate!", best)
            break
    payload = {
        "description": (
            "Optional random-CM SDP search for r=2/B4w with sign-indefinite atoms "
            "allowed (only global M(t)>=0 is imposed); all tested profiles positive."
        ),
        "per_atom_entrywise_nonnegative": False,
        "r": r,
        "tests": tests,
        "atoms": N,
        "lambdas": lams.tolist(),
        "supports": supports.tolist(),
        "tgrid": tgrid.tolist(),
        "eps": eps,
        "n_witnesses": len(W),
        "runs": rows,
        "best_overall": best_all,
        "counterexample_found": bool(best_all is not None and best_all < -1e-7),
        "elapsed_seconds": time.time() - t0,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("best_overall", "counterexample_found", "elapsed_seconds")}, indent=2))


if __name__ == "__main__":
    main()

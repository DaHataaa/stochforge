"""Exact rational three-port counterexample and phase-type realization.

Exact counterpart of the four-port construction, now at r=3:

* lambda1 = 1, lambda2 = 2; test measures with a(lambda1)=1 and
  a(lambda2) = q_i for q=(1, 1/2, 1/10):
    phi0 = delta_0,
    phi1 = (1/3) delta_0 + (8/3) delta_{ln 4},
    phi2 = (1/19) delta_0 + (360/19) delta_{ln 20}.
* Rational 3x3 S1,S2 below are PSD, S1>=0 and S1+S2>=0, so
  M(t)=e^{-t}S1+e^{-2t}S2 is Loewner CM and entrywise nonnegative.
* K_{ij}=S1 + q_i q_j S2 (i,j=0,1,2) has min entry 1/1000; for the
  zero-padded Horn matrix on indices (0,1,4,5,6),
      <C0,K> = -7/250 < 0,
  so K is not completely positive.
* The same 6-hidden-state phase-type realization construction as in the
  four-port case gives valid 3-port kernels H' and a non-CP moment matrix K',
  proving that the full converse fails already at r=3.

Writes results/project_b/b4o_r3_counterexample.json.
"""

from __future__ import annotations

import itertools
import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "b4o_r3_counterexample.json"


def det(M):
    n = len(M)
    if n == 0:
        return F(1)
    A = [row[:] for row in M]
    d = F(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if A[r][i] != 0), None)
        if piv is None:
            return F(0)
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            d = -d
        pv = A[i][i]
        d *= pv
        for r in range(i + 1, n):
            if A[r][i] != 0:
                fac = A[r][i] / pv
                for c in range(i, n):
                    A[r][c] -= fac * A[i][c]
    return d


def principal_minors(M):
    n = len(M)
    return [
        (idx, det([[M[i][j] for j in idx] for i in idx]))
        for r in range(1, n + 1)
        for idx in itertools.combinations(range(n), r)
    ]


def main():
    r = 3
    S1 = [
        [F(306, 1000), F(1, 1000), F(56, 1000)],
        [F(1, 1000), F(454, 1000), F(83, 1000)],
        [F(56, 1000), F(83, 1000), F(26, 1000)],
    ]
    S2 = [
        [F(45, 1000), F(66, 1000), F(-55, 1000)],
        [F(66, 1000), F(100, 1000), F(-82, 1000)],
        [F(-55, 1000), F(-82, 1000), F(69, 1000)],
    ]
    M0 = [[S1[i][j] + S2[i][j] for j in range(r)] for i in range(r)]
    for name, M in (("S1", S1), ("S2", S2), ("M0", M0)):
        minors = principal_minors(M)
        assert all(v >= 0 for _, v in minors), (name, min(v for _, v in minors))
    assert all(S1[i][j] >= 0 for i in range(r) for j in range(r))
    assert all(M0[i][j] >= 0 for i in range(r) for j in range(r))

    qs = [F(1), F(1, 2), F(1, 10)]
    K = [[F(0)] * 9 for _ in range(9)]
    for ii in range(3):
        for jj in range(3):
            for a in range(r):
                for b in range(r):
                    K[3 * ii + a][3 * jj + b] = (
                        S1[a][b] + qs[ii] * qs[jj] * S2[a][b]
                    )
    assert all(K[i][j] >= 0 for i in range(9) for j in range(9))
    hard = min(K[i][j] for i in range(9) for j in range(9))
    assert hard == F(1, 1000), hard

    H5 = [
        [F(1), F(-1), F(1), F(1), F(-1)],
        [F(-1), F(1), F(-1), F(1), F(1)],
        [F(1), F(-1), F(1), F(-1), F(1)],
        [F(1), F(1), F(-1), F(1), F(-1)],
        [F(-1), F(1), F(1), F(-1), F(1)],
    ]
    idx = (0, 1, 4, 5, 6)
    C0 = [[F(0)] * 9 for _ in range(9)]
    for a in range(5):
        for b in range(5):
            C0[idx[a]][idx[b]] = H5[a][b]
    horn = sum(C0[i][j] * K[i][j] for i in range(9) for j in range(9))
    assert horn == F(-7, 250), horn

    alpha = F(1, 1000)
    P1 = [[alpha * M0[i][j] for j in range(r)] for i in range(r)]
    P2 = [[(1 - alpha) * M0[i][j] for j in range(r)] for i in range(r)]
    D = [[S1[i][j] - P1[i][j] for j in range(r)] for i in range(r)]
    assert all(D[i][j] >= 0 for i in range(r) for j in range(r))
    c = [sum(P1[i]) + F(1, 2) * sum(D[i]) for i in range(r)]
    B = [[D[i][j] / (2 * c[i]) for j in range(r)] for i in range(r)]
    Q = [[F(0)] * (2 * r) for _ in range(2 * r)]
    for i in range(r):
        Q[i][i] = F(-1)
        Q[r + i][r + i] = F(-2)
        for j in range(r):
            Q[i][r + j] = B[i][j]
    R = [[F(0)] * r for _ in range(2 * r)]
    for i in range(r):
        for j in range(r):
            R[i][j] = P1[i][j] / c[i]
        R[r + i][i] = F(2)
    assert all(Q[i][j] >= 0 for i in range(2 * r) for j in range(2 * r) if i != j)
    assert all(sum(Q[i]) + sum(R[i]) == 0 for i in range(2 * r))
    V = [[F(0)] * (2 * r) for _ in range(r)]
    for i in range(r):
        V[i][i] = c[i]
        for j in range(r):
            V[i][r + j] = P2[i][j] / 2
    s_rows = [sum(V[i]) for i in range(r)]
    Vn = [[V[i][j] / s_rows[i] for j in range(2 * r)] for i in range(r)]
    assert all(sum(Vn[i]) == 1 for i in range(r))

    payload = {
        "statement": (
            "Exact rational three-port counterexample and valid 6-state "
            "phase-type realization; full converse fails at r=3"
        ),
        "rates": ["1", "2"],
        "test_values_at_lambda1": ["1", "1", "1"],
        "test_values_at_lambda2": ["1", "1/2", "1/10"],
        "test_measures": [
            "delta_0",
            "(1/3) delta_0 + (8/3) delta_{ln 4}",
            "(1/19) delta_0 + (360/19) delta_{ln 20}",
        ],
        "S1": [[str(x) for x in row] for row in S1],
        "S2": [[str(x) for x in row] for row in S2],
        "M0": [[str(x) for x in row] for row in M0],
        "K": [[str(x) for x in row] for row in K],
        "min_entry_K": str(hard),
        "horn_witness_indices": list(idx),
        "horn_C0_K": str(horn),
        "alpha": str(alpha),
        "P1": [[str(x) for x in row] for row in P1],
        "P2": [[str(x) for x in row] for row in P2],
        "D": [[str(x) for x in row] for row in D],
        "c": [str(x) for x in c],
        "B": [[str(x) for x in row] for row in B],
        "Q": [[str(x) for x in row] for row in Q],
        "V": [[str(x) for x in row] for row in V],
        "V_normalized": [[str(x) for x in row] for row in Vn],
        "R": [[str(x) for x in row] for row in R],
        "row_sums_V": [str(x) for x in s_rows],
        "H_relation": "V exp(tQ) R = exp(-t) S1 + exp(-2t) S2 = M(t)",
        "conclusion": (
            "B4o is false at r=3; full converse fails at r=3; "
            "minimal port threshold is in {2,3}"
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("min_entry_K", "horn_C0_K", "conclusion")}, indent=2))


if __name__ == "__main__":
    main()

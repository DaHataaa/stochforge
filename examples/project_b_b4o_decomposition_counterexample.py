"""Exact rational counterexample to the decomposition-independent B4o statement.

The script verifies with ``fractions.Fraction`` that:

* C8 = J8 - 2 A(C8) is copositive (C8 is bipartite; see proof in the paper);
* for test measures delta_0, delta_1 and rates lambda1=ln(4/3),
  lambda2=ln(8/3), the spectral atoms have rational Laplace values
  a(lambda1)=(1,3/4) and a(lambda2)=(1,3/8);
* the two 4x4 matrices D1, D2 = D_{C8}(a(lambda_i)) admit Diananda
  decompositions D_i = P_i + N_i with P_i PSD (all principal minors
  nonnegative) and N_i entrywise nonnegative;
* for S1=1*1^T and S2=v*v^T, v=(1,1,-1,-1), the N-part integral is
  tr(N1 S1) + tr(N2 S2) = 127/500 - 421/250 = -143/100 < 0.

At the same time K is completely positive by Proposition B4m (two rank-one
atoms with entrywise-nonnegative M(t)), so this refutes only the
decomposition-independent strengthening of Conjecture B4o, not the threshold.

Writes ``results/project_b/b4o_decomposition_counterexample.json``.
"""

from __future__ import annotations

import itertools
import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "b4o_decomposition_counterexample.json"


def det(M):
    n = len(M)
    if n == 0:
        return F(1)
    if n == 1:
        return M[0][0]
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
    out = []
    for r in range(1, n + 1):
        for idx in itertools.combinations(range(n), r):
            sub = [[M[i][j] for j in idx] for i in idx]
            out.append((idx, det(sub)))
    return out


def c8_matrix():
    C = [[F(1) for _ in range(8)] for _ in range(8)]
    for i in range(8):
        j = (i + 1) % 8
        C[i][j] = C[j][i] = F(-1)
    return C


def d_c(a0, a1):
    C = c8_matrix()
    aa = [a0, a1]
    D = [[F(0) for _ in range(4)] for _ in range(4)]
    for i in range(2):
        for j in range(2):
            for a in range(4):
                for b in range(4):
                    D[a][b] += aa[i] * aa[j] * C[4 * i + a][4 * j + b]
    return D


def main():
    D1 = d_c(F(1), F(3, 4))
    D2 = d_c(F(1), F(3, 8))
    N1 = [
        [F(0), F(0), F(32, 1000), F(32, 1000)],
        [F(0), F(0), F(31, 1000), F(32, 1000)],
        [F(32, 1000), F(31, 1000), F(0), F(0)],
        [F(32, 1000), F(32, 1000), F(0), F(0)],
    ]
    N2 = [
        [F(0), F(0), F(209, 1000), F(248, 1000)],
        [F(0), F(0), F(176, 1000), F(209, 1000)],
        [F(209, 1000), F(176, 1000), F(0), F(0)],
        [F(248, 1000), F(209, 1000), F(0), F(0)],
    ]
    P1 = [[D1[i][j] - N1[i][j] for j in range(4)] for i in range(4)]
    P2 = [[D2[i][j] - N2[i][j] for j in range(4)] for i in range(4)]
    assert all(x >= 0 for M in (N1, N2) for row in M for x in row)
    m1 = principal_minors(P1)
    m2 = principal_minors(P2)
    assert all(v >= 0 for _, v in m1), min(v for _, v in m1)
    assert all(v >= 0 for _, v in m2), min(v for _, v in m2)
    S1 = [[F(1) for _ in range(4)] for _ in range(4)]
    v = [F(1), F(1), F(-1), F(-1)]
    S2 = [[v[i] * v[j] for j in range(4)] for i in range(4)]
    tr1 = sum(N1[i][j] * S1[i][j] for i in range(4) for j in range(4))
    tr2 = sum(N2[i][j] * S2[i][j] for i in range(4) for j in range(4))
    total = tr1 + tr2
    assert total == F(-143, 100), total

    def dump(M):
        return [[str(x) for x in row] for row in M]

    payload = {
        "statement": "decomposition-independent B4o is false; K is CP by B4m",
        "C8": "J8 - 2 A(C8), bipartite cycle => copositive",
        "test_measures": ["delta_0", "delta_1"],
        "lambdas": ["ln(4/3)", "ln(8/3)"],
        "a_values": [["1", "3/4"], ["1", "3/8"]],
        "D1": dump(D1),
        "D2": dump(D2),
        "N1": dump(N1),
        "N2": dump(N2),
        "P1": dump(P1),
        "P2": dump(P2),
        "min_principal_minor_P1": str(min(v for _, v in m1)),
        "min_principal_minor_P2": str(min(v for _, v in m2)),
        "tr_N1_S1": str(tr1),
        "tr_N2_S2": str(tr2),
        "integral_N": str(total),
        "conclusion": (
            "tr(N1 S1)+tr(N2 S2)=-143/100<0 while K is CP by Proposition B4m; "
            "the decomposition-independent version of Conjecture B4o is false, "
            "the decomposition-free threshold condition remains open."
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

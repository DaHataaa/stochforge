"""Exact rational counterexample to Conjecture B4o and four-port threshold 5.

Construction summary
--------------------
* Rates lambda1 = 1, lambda2 = 2; test measures delta_0 and delta_s with
  s = ln(4/3), so a(lambda1) = (1, 3/4), a(lambda2) = (1, 9/16).
* Rational 4x4 matrices S1, S2 (below) are PSD, S1 and S1+S2 are entrywise
  nonnegative, so M(t) = exp(-t) S1 + exp(-2t) S2 is Loewner completely
  monotone and entrywise nonnegative for all t >= 0.
* For K = [[M(0), M(s)], [M(s), M(2s)]] and C0 = zero-padded 5x5 Horn matrix
  on indices 0..4, exact rational arithmetic gives
      <C0, K> = -93/2000 < 0.
  Hence K is not completely positive: Conjecture B4o (even corrected
  decomposition-free form) is false.
* The script also builds a valid 8-hidden-state phase-type block sub-generator
  Q with entry vectors V' (row sums 1) and exit vectors R satisfying
  Q 1 + R 1 = 0.  Before row normalization H(t) = V exp(tQ) R = M(t) exactly;
  after normalization the symmetric tilt is M'(t) = D M(t) D with
  D = diag(1/sqrt(s_a)), and K' = (I_2 kron D) K (I_2 kron D) is still non-CP
  with copositive witness C0' = (I_2 kron D)^{-1} C0 (I_2 kron D)^{-1}
  and <C0', K'> = -93/2000.  Thus a valid four-port observed phase-type block
  has non-CP multi-time moment matrix, so the minimal port threshold is <= 4.

Writes ``results/project_b/b4o_r4_counterexample.json``.
"""

from __future__ import annotations

import itertools
import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "b4o_r4_counterexample.json"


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


def scale_A(A, factor):
    return [[F(factor) * x for x in row] for row in A]


def main():
    S1 = [
        [F(253, 1000), F(1, 1000), F(3, 1000), F(87, 1000)],
        [F(1, 1000), F(62, 1000), F(115, 1000), F(61, 1000)],
        [F(3, 1000), F(115, 1000), F(218, 1000), F(116, 1000)],
        [F(87, 1000), F(61, 1000), F(116, 1000), F(92, 1000)],
    ]
    S2 = [
        [F(208, 1000), F(151, 1000), F(-2, 1000), F(-86, 1000)],
        [F(151, 1000), F(115, 1000), F(4, 1000), F(-60, 1000)],
        [F(-2, 1000), F(4, 1000), F(11, 1000), F(6, 1000)],
        [F(-86, 1000), F(-60, 1000), F(6, 1000), F(40, 1000)],
    ]
    M0 = [[S1[i][j] + S2[i][j] for j in range(4)] for i in range(4)]
    for name, M in (("S1", S1), ("S2", S2), ("M0", M0)):
        minors = principal_minors(M)
        assert all(v >= 0 for _, v in minors), (name, min(v for _, v in minors))
    assert all(S1[i][j] >= 0 for i in range(4) for j in range(4))
    assert all(M0[i][j] >= 0 for i in range(4) for j in range(4))

    a1 = [F(3, 4), F(9, 16)]
    K = [[F(0)] * 8 for _ in range(8)]
    for ii in range(2):
        for jj in range(2):
            for a in range(4):
                for b in range(4):
                    K[4 * ii + a][4 * jj + b] = (
                        a1[0] ** (ii + jj) * S1[a][b]
                        + a1[1] ** (ii + jj) * S2[a][b]
                    )
    assert all(K[i][j] >= 0 for i in range(8) for j in range(8))
    assert min(K[i][j] for i in range(8) for j in range(8)) == F(1, 1000)

    H5 = [
        [F(1), F(-1), F(1), F(1), F(-1)],
        [F(-1), F(1), F(-1), F(1), F(1)],
        [F(1), F(-1), F(1), F(-1), F(1)],
        [F(1), F(1), F(-1), F(1), F(-1)],
        [F(-1), F(1), F(1), F(-1), F(1)],
    ]
    C0 = [[F(0)] * 8 for _ in range(8)]
    for i in range(5):
        for j in range(5):
            C0[i][j] = H5[i][j]
    horn_value = sum(C0[i][j] * K[i][j] for i in range(8) for j in range(8))
    assert horn_value == F(-93, 2000), horn_value

    # Phase-type realization.
    alpha = F(1, 1000)
    P1 = scale_A(M0, alpha)
    P2 = scale_A(M0, 1 - alpha)
    D = [[S1[i][j] - P1[i][j] for j in range(4)] for i in range(4)]
    assert all(D[i][j] >= 0 for i in range(4) for j in range(4))
    P1_one = [sum(P1[i]) for i in range(4)]
    D_one = [sum(D[i]) for i in range(4)]
    P2_one = [sum(P2[i]) for i in range(4)]
    c = [P1_one[i] + F(1, 2) * D_one[i] for i in range(4)]
    B = [[D[i][j] / (2 * c[i]) for j in range(4)] for i in range(4)]
    Q = [[F(0)] * 8 for _ in range(8)]
    for i in range(4):
        Q[i][i] = F(-1)
        Q[4 + i][4 + i] = F(-2)
        for j in range(4):
            Q[i][4 + j] = B[i][j]
    R = [[F(0)] * 4 for _ in range(8)]
    for i in range(4):
        for j in range(4):
            R[i][j] = P1[i][j] / c[i]
        R[4 + i][i] = F(2)
    # Valid sub-generator: off-diagonal Q >= 0 and Q*1 + R*1 = 0.
    assert all(Q[i][j] >= 0 for i in range(8) for j in range(8) if i != j)
    assert all(sum(Q[i]) + sum(R[i]) == 0 for i in range(8))
    V = [[F(0)] * 8 for _ in range(4)]
    for i in range(4):
        V[i][i] = c[i]
        for j in range(4):
            V[i][4 + j] = P2[i][j] / 2
    s_rows = [sum(V[i]) for i in range(4)]
    assert all(x > 0 for x in s_rows)
    Vn = [[V[i][j] / s_rows[i] for j in range(8)] for i in range(4)]
    assert all(sum(Vn[i]) == 1 for i in range(4))

    payload = {
        "statement": (
            "Exact rational counterexample to corrected B4o and a valid 4-port "
            "phase-type observed block with non-CP multi-time moment matrix K'"
        ),
        "rates": ["1", "2"],
        "test_measure_time_s": "ln(4/3)",
        "a_values": [["1", "3/4"], ["1", "9/16"]],
        "S1": [[str(x) for x in row] for row in S1],
        "S2": [[str(x) for x in row] for row in S2],
        "M0": [[str(x) for x in row] for row in M0],
        "K": [[str(x) for x in row] for row in K],
        "min_entry_K": str(min(K[i][j] for i in range(8) for j in range(8))),
        "horn_C0_K": str(horn_value),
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
        "normalized_symmetric_tilt": (
            "M'(t) = D M(t) D with D = diag(1/sqrt(s_a)); "
            "K' = (I_2 kron D) K (I_2 kron D); "
            "C0' = (I_2 kron D)^(-1) C0 (I_2 kron D)^(-1) is copositive and "
            "<C0', K'> = <C0, K> = -93/2000 < 0"
        ),
        "conclusion": (
            "B4o is false; the four-port full converse fails; "
            "the minimal port threshold is at most 4"
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("min_entry_K", "horn_C0_K", "conclusion")}, indent=2))


if __name__ == "__main__":
    main()

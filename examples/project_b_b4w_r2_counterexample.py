"""Exact rational two-port counterexample refuting Conjecture B4w.

M(t) = exp(-t) S0 + exp(-2t) S1 + exp(-3t) S2 with integer rank-one PSD atoms
S_k = w_k w_k^T, where
    w0 = (3710, 160), w1 = (3098, -1456), w2 = (2317, 3787).
The off-diagonal function is y0 + y1 e^{-t} + y2 e^{-2t} with
    y = (593600, -4510688, 8774479), discriminant D = y1^2 - 4 y0 y2
      = -487816704256 < 0,
so M(t) is entrywise positive (and Loewner completely monotone) for all t>=0.

Test measures are the four point masses at times s_i = i ln(3/2), i=0..3.
The test values at rates lambda=1,2,3 are powers of r=2/3:
    rate 1: (1, r, r^2, r^3)
    rate 2: (1, r^2, r^4, r^6)
    rate 3: (1, r^3, r^6, r^9).
The resulting rational 8x8 moment matrix K has minimum entry 159939584/19683 > 0.

The integer matrix C below is J - 2 A(G) for a triangle-free graph G, hence
copositive.  With C_shift = D^{-1} C D^{-1}, D = diag(r^i) repeated on the two
ports for test i=0..3, exact rational arithmetic gives
    <C_shift, K> = -3627109816/59049 < 0,
so K is not completely positive.  This refutes Conjecture B4w; at r=1
automaticity is elementary, so the minimal port count for the automatic
multi-time CP moment property is 2.

Writes results/project_b/b4w_r2_counterexample.json.
"""

from __future__ import annotations

import itertools
import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "b4w_r2_counterexample.json"

W_VECTORS = [(3710, 160), (3098, -1456), (2317, 3787)]
RATES = [1, 2, 3]
C_MATRIX = [
    [1, -1, -1, 1, -1, 1, 1, 1],
    [-1, 1, 1, -1, 1, -1, 1, -1],
    [-1, 1, 1, -1, 1, -1, -1, 1],
    [1, -1, -1, 1, -1, 1, 1, 1],
    [-1, 1, 1, -1, 1, -1, -1, 1],
    [1, -1, -1, 1, -1, 1, 1, 1],
    [1, 1, -1, 1, -1, 1, 1, -1],
    [1, -1, 1, 1, 1, 1, -1, 1],
]


def _det2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


def main():
    S = []
    for a, b in W_VECTORS:
        S.append([[F(a * a), F(a * b)], [F(a * b), F(b * b)]])
    y = [F(a * b) for a, b in W_VECTORS]
    disc = y[1] * y[1] - 4 * y[0] * y[2]
    assert y[0] > 0 and y[2] > 0 and disc < 0, disc
    # All three S_k are explicitly rank-one outer products, hence PSD.
    for k, (a, b) in enumerate(W_VECTORS):
        assert S[k][0][0] == a * a and S[k][0][1] == a * b and S[k][1][1] == b * b
        assert S[k][0][0] * S[k][1][1] - S[k][0][1] ** 2 == 0

    C = [[F(v) for v in row] for row in C_MATRIX]
    n = 8
    assert all(C[i][j] == C[j][i] for i in range(n) for j in range(n))
    assert all(C[i][i] == 1 for i in range(n))
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if C[i][j] == -1]
    triangles = [
        tri for tri in itertools.combinations(range(n), 3)
        if all(C[a][b] == -1 for a, b in itertools.combinations(tri, 2))
    ]
    assert triangles == []
    assert all(C[i][j] == (1 if i == j or (i, j) not in edges and (j, i) not in edges else -1)
               for i in range(n) for j in range(n))

    r = F(2, 3)
    # Test value vectors at rates 1,2,3 for test times s_i = i ln(3/2).
    a = [
        [r ** i for i in range(4)],
        [r ** (2 * i) for i in range(4)],
        [r ** (3 * i) for i in range(4)],
    ]
    K = [[F(0) for _ in range(n)] for _ in range(n)]
    for k in range(3):
        for i in range(4):
            for j in range(4):
                fac = a[k][i] * a[k][j]
                for p in range(2):
                    for q in range(2):
                        K[2 * i + p][2 * j + q] += fac * S[k][p][q]
    assert all(K[i][j] > 0 for i in range(n) for j in range(n))
    Ddiag = [r ** i for i in range(4) for _ in range(2)]
    C_shift = [[C[i][j] / (Ddiag[i] * Ddiag[j]) for j in range(n)] for i in range(n)]
    total = sum(C_shift[i][j] * K[i][j] for i in range(n) for j in range(n))
    trace = sum(K[i][i] for i in range(n))
    assert total == F(-3627109816, 59049), total
    assert total < 0
    assert all(C_shift[i][j] == C_shift[j][i] for i in range(n) for j in range(n))

    payload = {
        "statement": "Exact rational two-port counterexample refuting Conjecture B4w",
        "rates": [str(v) for v in RATES],
        "w_vectors": [[str(a0), str(b0)] for a0, b0 in W_VECTORS],
        "S": [[[str(x) for x in row] for row in Sk] for Sk in S],
        "offdiag_coefficients": [str(v) for v in y],
        "offdiag_discriminant": str(disc),
        "test_times": "s_i = i ln(3/2), i=0,1,2,3",
        "test_values_at_rates": [[str(x) for x in row] for row in a],
        "C_matrix": C_MATRIX,
        "C_edges": [[i, j] for i, j in edges],
        "C_triangle_free": True,
        "K_min_entry": str(min(K[i][j] for i in range(n) for j in range(n))),
        "trace_K": str(trace),
        "witness_C_shift_K": str(total),
        "witness_normalized": str(total / trace),
        "K": [[str(K[i][j]) for j in range(n)] for i in range(n)],
        "C_shift": [[str(C_shift[i][j]) for j in range(n)] for i in range(n)],
        "conclusion": (
            "K is not completely positive; Conjecture B4w is false; "
            "minimal port count for the automatic multi-time CP moment property is 2"
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "offdiag_discriminant": payload["offdiag_discriminant"],
        "K_min_entry": payload["K_min_entry"],
        "witness_C_shift_K": payload["witness_C_shift_K"],
        "witness_normalized": payload["witness_normalized"],
        "conclusion": payload["conclusion"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

"""Multi-time complete-positivity counterexample beyond all-time pointwise CP.

This is Theorem B4h.  The five-port observed lift has ten hidden states and
yields a symmetric matrix-valued completely monotone function

    M(t) = diag(beta_a) exp(-t) + alpha A' exp(-1000 t),

where A' = A + J/100 is PSD entrywise positive but not completely positive,
alpha = 4/25 and beta_a = 1 - r'_a/6250.  Both endpoints diag(beta) and
diag(beta) + alpha A' are completely positive (the latter by strict diagonal
dominance), so convexity of the CP cone makes M(t) completely positive for
every t >= 0.

Nevertheless, with two nonnegative atomic test measures whose Laplace moments
at lambda=1 and lambda=1000 are (1,1) and (9/10,1/10), the 10x10 moment matrix
K of Theorem B1e is not completely positive.  The explicit nonnegative 5x10
compression P satisfies <Horn, P K P^T> = -4476/15625 < 0.
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "project_b" / "multitime_cp_counterexample.json"


def main() -> dict:
    A = sp.Matrix(
        [
            [8, 6, 0, 0, 4],
            [6, 6, 2, 0, 2],
            [0, 2, 3, 2, 0],
            [0, 0, 2, 12, 8],
            [4, 2, 0, 8, 8],
        ]
    )
    Horn = sp.Matrix(
        [
            [1, -1, 1, 1, -1],
            [-1, 1, -1, 1, 1],
            [1, -1, 1, -1, 1],
            [1, 1, -1, 1, -1],
            [-1, 1, 1, -1, 1],
        ]
    )
    J = sp.ones(5, 5)
    Ap = A + J / 100
    r = [sum(A.row(i)) for i in range(5)]
    rp = [sum(Ap.row(i)) for i in range(5)]

    alpha = sp.Rational(4, 25)
    lam2 = 1000
    beta = [sp.Rational(1) - rp[a] / 6250 for a in range(5)]
    assert r == [18, 16, 7, 22, 22]
    assert rp == [
        sp.Rational(361, 20),
        sp.Rational(321, 20),
        sp.Rational(141, 20),
        sp.Rational(441, 20),
        sp.Rational(441, 20),
    ]
    assert all(beta[a] > 0 for a in range(5))

    V_A = sp.Matrix(
        [
            [-2, 2, 0],
            [-2, 1, -1],
            [-1, -1, -1],
            [-2, -2, 2],
            [-2, 0, 2],
        ]
    )
    assert V_A * V_A.T == A
    assert Ap == V_A * V_A.T + (sp.ones(5, 1) / 10) * (sp.ones(1, 5) / 10)
    horn_Ap = sum(Horn[i, j] * Ap[i, j] for i in range(5) for j in range(5))
    assert horn_Ap == sp.Rational(-59, 20)

    # Strict diagonal dominance of diag(beta) + alpha A' at t=0.
    diag_dominance = [
        sp.simplify(beta[a] + alpha * (2 * Ap[a, a] - rp[a])) for a in range(5)
    ]
    assert all(x > 0 for x in diag_dominance)

    # Finite lift: block 1 has Q=-I and exits 1; block 2 has Q=-1000 I and
    # exits 1000.
    Q = sp.zeros(10, 10)
    for k in range(5):
        Q[k, k] = -1
        Q[5 + k, 5 + k] = -lam2
    V = sp.zeros(5, 10)
    for a in range(5):
        V[a, a] = beta[a]
        for k in range(5):
            V[a, 5 + k] = alpha * Ap[a, k] / lam2
    R = sp.zeros(10, 5)
    for k in range(5):
        R[k, k] = 1
        R[5 + k, k] = lam2
    assert [sum(V.row(a)) for a in range(5)] == [1] * 5
    assert [sum(R.row(k)) for k in range(10)] == [1] * 5 + [lam2] * 5
    assert all(-Q[k, k] == sum(R.row(k)) for k in range(10))

    t = sp.symbols("t", positive=True)
    exp_diag = [sp.exp(-t)] * 5 + [sp.exp(-lam2 * t)] * 5
    H = sp.Matrix(
        5,
        5,
        lambda a, c: sp.simplify(
            sum(V[a, k] * R[k, c] * exp_diag[k] for k in range(10))
        ),
    )
    M_expected = sp.Matrix(
        5,
        5,
        lambda a, c: (beta[a] if a == c else 0) * sp.exp(-t)
        + alpha * Ap[a, c] * sp.exp(-lam2 * t),
    )
    assert sp.simplify(H - M_expected) == sp.zeros(5, 5)
    assert sp.simplify(H - H.T) == sp.zeros(5, 5)

    # Test measures: two atoms with Laplace moments u at 1 and v at 1000.
    u = [sp.Integer(1), sp.Integer(1)]
    v = [sp.Rational(9, 10), sp.Rational(1, 10)]
    K = sp.zeros(10, 10)
    for i in range(2):
        for j in range(2):
            for a in range(5):
                for b in range(5):
                    K[5 * i + a, 5 * j + b] = (
                        u[i] * u[j] * (beta[a] if a == b else 0)
                        + v[i] * v[j] * alpha * Ap[a, b]
                    )
    assert K == K.T

    # Nonnegative compression P and exact Horn witness.
    P = sp.zeros(5, 10)
    for row, cols in enumerate([[4, 8], [3], [2], [1, 5, 7], [0, 6, 9]]):
        for c in cols:
            P[row, c] = 1
    M_P = P * K * P.T
    horn_PKP = sum(Horn[i, j] * M_P[i, j] for i in range(5) for j in range(5))
    assert horn_PKP == sp.Rational(-4476, 15625)

    # Exact CP factorization of M(0) by diagonal dominance:
    # M(0) = diag(delta_a) + sum_{a<c} (alpha Ap[a,c]) (e_a+e_c)(e_a+e_c)^T.
    M0 = sp.Matrix(
        5,
        5,
        lambda a, c: (beta[a] if a == c else 0) + alpha * Ap[a, c],
    )
    delta = [sp.simplify(M0[a, a] - sum(M0[a, c] for c in range(5) if c != a)) for a in range(5)]
    assert delta == diag_dominance
    assert all(x > 0 for x in delta)
    cp_sum = sp.zeros(5, 5)
    for a in range(5):
        for c in range(a + 1, 5):
            vec = sp.Matrix([1 if i in (a, c) else 0 for i in range(5)])
            cp_sum += alpha * Ap[a, c] * vec * vec.T
    assert M0 == sp.diag(*delta) + cp_sum

    result = {
        "description": (
            "Five-port counterexample showing that Theorem B1e (multi-time "
            "CP moment obstruction) is strictly stronger than Corollary B1f "
            "(all-time pointwise complete positivity)."
        ),
        "A": [[int(A[i, j]) for j in range(5)] for i in range(5)],
        "A_prime": [[str(Ap[i, j]) for j in range(5)] for i in range(5)],
        "row_sums_A": [int(x) for x in r],
        "row_sums_A_prime": [str(x) for x in rp],
        "alpha": str(alpha),
        "lambda1": 1,
        "lambda2": lam2,
        "beta": [str(x) for x in beta],
        "M_t_formula": "diag(beta_a) exp(-t) + alpha A' exp(-1000 t)",
        "M_loewner_completely_monotone": True,
        "M_all_time_completely_positive": True,
        "M0_diagonal_dominance_remainders": [str(x) for x in delta],
        "M0_cp_factorization": (
            "M(0)=diag(delta_a)+sum_{a<c} alpha A'_ac (e_a+e_c)(e_a+e_c)^T"
        ),
        "horn_inner_product_A_prime": str(horn_Ap),
        "hidden_dimension": 10,
        "Q_diagonal": [-1] * 5 + [-lam2] * 5,
        "V": [[str(V[i, j]) for j in range(10)] for i in range(5)],
        "R": [[str(R[i, j]) for j in range(5)] for i in range(10)],
        "V_row_sums": ["1"] * 5,
        "R_row_sums": ["1"] * 5 + [str(lam2)] * 5,
        "test_measures": {
            "moments_at_1": [str(x) for x in u],
            "moments_at_1000": [str(x) for x in v],
            "realization": (
                "phi_1=e^(T1) delta_{T1}, T1=log(10/9)/999; "
                "phi_2=e^(T2) delta_{T2}, T2=log(10)/999"
            ),
        },
        "K": [[str(K[i, j]) for j in range(10)] for i in range(10)],
        "compression_P": [[int(P[i, j]) for j in range(10)] for i in range(5)],
        "Horn_inner_product_P_K_PT": str(horn_PKP),
        "Horn_inner_product_float": float(horn_PKP),
        "conclusion": (
            "M(t) is Loewner completely monotone and completely positive for "
            "all t>=0, yet the two-test-function moment matrix K is not "
            "completely positive by the copositive Horn functional on P K P^T. "
            "Hence no tight sequence exists by Theorem B1e."
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    data = main()
    print("Horn(P K P^T) =", data["Horn_inner_product_P_K_PT"])
    print("wrote", OUT)

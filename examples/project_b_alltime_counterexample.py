"""All-time complete-positivity obstruction and five-port counterexample B4f/B4g.

The observed block has five ports and ten hidden states (two groups of five).
Its symmetrized matrix is

    M(t) = (1/100) A' exp(-t) + diag(2 beta_a) exp(-2t),

where A' = A + J/100 is a positive symmetric PSD entrywise-nonnegative matrix
that is not completely positive, and beta_a = 1 - r'_a/100 > 0 with r'_a the
row sums of A'.  Thus M(t) is Loewner completely monotone and M(0) is even
strictly diagonally dominant (hence completely positive), but M(t) ceases to
be completely positive for large t.  Corollary B1f therefore rules out any
tight sequence.  For the explicit gap bound B4g we use the single test function
phi = 1_[3,4] and rigorous rational enclosures of exp(-1).
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "project_b" / "alltime_counterexample.json"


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
    one = sp.ones(5, 5)
    A_prime = A + one / 100
    r = [sum(A.row(i)) for i in range(5)]
    r_prime = [sum(A_prime.row(i)) for i in range(5)]
    beta = [sp.Rational(1) - r_prime[a] / 100 for a in range(5)]

    assert A.is_symmetric()
    assert all(A[i, j] >= 0 for i in range(5) for j in range(5))
    assert A_prime.is_symmetric()
    assert all(A_prime[i, j] > 0 for i in range(5) for j in range(5))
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
    assert A_prime == V_A * V_A.T + (sp.ones(5, 1) / 10) * (sp.ones(1, 5) / 10)
    assert all(beta[a] > 0 for a in range(5))
    assert r == [18, 16, 7, 22, 22]
    assert r_prime == [
        sp.Rational(361, 20),
        sp.Rational(321, 20),
        sp.Rational(141, 20),
        sp.Rational(441, 20),
        sp.Rational(441, 20),
    ]

    horn_A = sum(Horn[i, j] * A[i, j] for i in range(5) for j in range(5))
    horn_one = sum(Horn[i, j] for i in range(5) for j in range(5))
    horn_A_prime = sum(Horn[i, j] * A_prime[i, j] for i in range(5) for j in range(5))
    assert horn_A == -3
    assert horn_one == 5
    assert horn_A_prime == sp.Rational(-59, 20)

    # Hidden generator, entry distributions and exits.
    Q = sp.zeros(10, 10)
    for k in range(5):
        Q[k, k] = -1
        Q[5 + k, 5 + k] = -2
    V = sp.zeros(5, 10)
    for a in range(5):
        for k in range(5):
            V[a, k] = A_prime[a, k] / 100
        V[a, 5 + a] = beta[a]
    R = sp.zeros(10, 5)
    for k in range(5):
        R[k, k] = 1
        R[5 + k, k] = 2

    assert [sum(V.row(a)) for a in range(5)] == [1] * 5
    assert [sum(R.row(k)) for k in range(10)] == [1] * 5 + [2] * 5
    assert all(-Q[k, k] == sum(R.row(k)) for k in range(10))
    assert Q == Q.T

    t = sp.symbols("t", positive=True)
    # H_ac(t) = sum_k V[a,k] R[k,c] exp(t Q[k,k]).
    exp_diag = [sp.exp(-t)] * 5 + [sp.exp(-2 * t)] * 5
    H = sp.Matrix(
        5,
        5,
        lambda a, c: sp.simplify(
            sum(V[a, k] * R[k, c] * exp_diag[k] for k in range(10))
        ),
    )
    expected = sp.Matrix(
        5,
        5,
        lambda a, c: A_prime[a, c] * sp.exp(-t) / 100
        + (2 * beta[a] * sp.exp(-2 * t) if a == c else 0),
    )
    assert sp.simplify(H - expected) == sp.zeros(5, 5)
    assert sp.simplify(H - H.T) == sp.zeros(5, 5)

    # M(t) = H(t), and Horn functional at time t.
    horn_M = sp.simplify(sum(Horn[i, j] * expected[i, j] for i in range(5) for j in range(5)))
    horn_M_expected = sp.exp(-t) * (
        -sp.Rational(59, 2000) + sp.Rational(1659, 200) * sp.exp(-t)
    )
    assert sp.simplify(horn_M - horn_M_expected) == 0
    threshold = sp.log(sp.Rational(16590, 59))

    # M(0) is strictly diagonally dominant and explicitly completely positive.
    M0 = expected.subs(t, 0)
    diag_remainder = []
    for a in range(5):
        delta = M0[a, a] - sum(M0[a, c] for c in range(5) if c != a)
        diag_remainder.append(delta)
        assert delta > 0
    cp_terms = []
    for a in range(5):
        for c in range(a + 1, 5):
            coeff = M0[a, c]
            assert coeff >= 0
            cp_terms.append(str(coeff))

    # Explicit gap from phi = 1_[3,4] and rational bounds on exp(-1).
    a_lo = Fraction(1839, 5000)
    a_hi = Fraction(3679, 10000)
    # e^{-1} = 0.367879441... lies strictly between a_lo and a_hi.
    c1_low = a_lo**6 * (1 - a_hi) ** 2
    c2_up = a_hi**12 * (1 - a_lo**2) ** 2 / 4
    delta_low = Fraction(59, 2000) * c1_low - Fraction(1659, 200) * c2_up
    flux = Fraction(800, 6341)
    gap_exact = flux * delta_low
    clean = Fraction(2, 10**6)
    assert delta_low > 0
    assert gap_exact > clean

    result = {
        "description": (
            "Five-port counterexample to the converse with M(0) completely "
            "positive but M(t) not completely positive for large t; detected "
            "by Corollary B1f and quantified by Theorem B4g."
        ),
        "A": [[int(A[i, j]) for j in range(5)] for i in range(5)],
        "A_prime": [[str(A_prime[i, j]) for j in range(5)] for i in range(5)],
        "row_sums_A": [int(x) for x in r],
        "row_sums_A_prime": [str(x) for x in r_prime],
        "beta": [str(x) for x in beta],
        "hidden_dimension": 10,
        "Q_diagonal": [-1] * 5 + [-2] * 5,
        "V": [[str(V[i, j]) for j in range(10)] for i in range(5)],
        "R": [[str(R[i, j]) for j in range(5)] for i in range(10)],
        "V_row_sums": ["1"] * 5,
        "R_row_sums": ["1"] * 5 + ["2"] * 5,
        "horn_inner_product_A": -3,
        "horn_inner_product_A_prime": str(horn_A_prime),
        "horn_inner_product_M_t_formula": (
            "exp(-t)*(-59/2000 + (1659/200)*exp(-t))"
        ),
        "threshold_t": str(threshold),
        "M0_diagonal_remainders": [str(x) for x in diag_remainder],
        "M0_completely_positive": True,
        "M0_cp_factorization": (
            "M(0)=diag(delta_a)+sum_{a<c} M0_ac (e_a+e_c)(e_a+e_c)^T, "
            "with all delta_a>0 and M0_ac>=0"
        ),
        "M0_cp_offdiag_coefficients": cp_terms,
        "explicit_gap_certificate": {
            "test_function": "1_{[3,4]}",
            "a_lower": str(a_lo),
            "a_upper": str(a_hi),
            "c1_lower": str(c1_low),
            "c2_upper": str(c2_up),
            "delta_lower": str(delta_low),
            "delta_lower_float": float(delta_low),
            "flux_lower": str(flux),
            "flux_lower_float": float(flux),
            "gap_exact_lower_bound": str(gap_exact),
            "gap_lower_bound_float": float(gap_exact),
            "clean_lower_bound": str(clean),
            "clean_lower_bound_float": float(clean),
        },
        "conclusion": (
            "The observed law passes all Loewner/Hankel tests and has M(0) "
            "completely positive, yet M(t) is not completely positive for "
            "t > log(16590/59); Corollary B1f implies no tight sequence exists "
            "and Theorem B4g gives sigma_cond >= 2e-6."
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    data = main()
    print(json.dumps(data["explicit_gap_certificate"], indent=2))
    print("wrote", OUT)

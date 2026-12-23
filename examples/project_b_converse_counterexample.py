"""Counterexample to the full converse of the symmetric-tilt obstruction.

A five-port phase-type block is constructed whose limiting matrix M(t) is
Loewner completely monotone for all t >= 0 (all derivative and block-Hankel
tests pass), yet no tight sequence of finite lifts exists.

The key algebraic input is a 5x5 doubly nonnegative (PSD and entrywise
nonnegative) matrix A which is not completely positive.  We use

    A = V V^T,

with V and the standard Horn copositive matrix H satisfying
trace(H A) = sum_{i,j} H_ij A_ij = -3 < 0, which certifies that A is not
completely positive.

The observed kernels are H_ac(t) = c_a A_ac exp(-t), where c_a is chosen so
that every row of diag(c) A sums to one.  Then M(0) = D^{1/2} A D^{1/2} is
PSD but not completely positive, so a tight sequence would force a
completely positive limit at t=0, a contradiction.

Output: ``results/project_b/converse_counterexample.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction
from math import isqrt
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "converse_counterexample.json"


def main() -> None:
    V = sp.Matrix([
        [-2, 2, 0],
        [-2, 1, -1],
        [-1, -1, -1],
        [-2, -2, 2],
        [-2, 0, 2],
    ])
    A = V * V.T
    H = sp.Matrix([
        [1, -1, 1, 1, -1],
        [-1, 1, -1, 1, 1],
        [1, -1, 1, -1, 1],
        [1, 1, -1, 1, -1],
        [-1, 1, 1, -1, 1],
    ])
    assert A == A.T
    assert all(x >= 0 for x in A)
    assert all(A[i, i] > 0 for i in range(5))
    # A = V V^T is symmetric positive semidefinite of rank 3.
    assert A.rank() == 3
    inner = sum(H[i, j] * A[i, j] for i in range(5) for j in range(5))
    assert inner == -3

    row_sums = [sum(A.row(i)) for i in range(5)]
    assert row_sums == [18, 16, 7, 22, 22]

    # Rigorous positive lower bound for delta = -<Horn, M0>.
    scale = 10**9

    def sqrt_bounds(q: int):
        n = q * scale * scale
        lo = isqrt(n)
        hi = lo if lo * lo == n else lo + 1
        return Fraction(lo, scale), Fraction(hi, scale)

    inner_lo = Fraction(0)
    inner_hi = Fraction(0)
    for i in range(5):
        val = Fraction(int(A[i, i]), row_sums[i])
        inner_lo += val
        inner_hi += val
    for i in range(5):
        for j in range(i + 1, 5):
            aij = int(A[i, j])
            if aij == 0:
                continue
            coef = Fraction(2 * int(H[i, j]) * aij)
            s_lo, s_hi = sqrt_bounds(row_sums[i] * row_sums[j])
            inv_lo, inv_hi = 1 / s_hi, 1 / s_lo
            if coef > 0:
                inner_lo += coef * inv_lo
                inner_hi += coef * inv_hi
            else:
                inner_lo += coef * inv_hi
                inner_hi += coef * inv_lo
    assert inner_hi < -Fraction(83, 500)
    delta_lower = Fraction(83, 500)
    cphi_lower = Fraction(17, 27) ** 2  # e > 27/10
    assert cphi_lower == Fraction(289, 729)
    C0 = Fraction(33)
    derived = delta_lower * cphi_lower / C0
    assert derived == Fraction(23987, 12028500)
    assert derived > Fraction(19, 10000)

    c = [sp.Rational(1, int(r)) for r in row_sums]
    D_sqrt = sp.diag(*[sp.sqrt(x) for x in c])
    M0 = D_sqrt * A * D_sqrt
    assert M0 == M0.T
    assert all(x >= 0 for x in M0)
    # M0 is congruent to A, hence PSD; exact factorization:
    assert sp.simplify(M0 - (D_sqrt * V) * (D_sqrt * V).T) == sp.zeros(5, 5)

    result = {
        "description": (
            "Five-port counterexample to the full converse: M(t)=M0*exp(-t) "
            "is Loewner completely monotone, but M0 is PSD and entrywise "
            "nonnegative yet not completely positive, so no tight sequence "
            "exists. The certificate also yields an explicit lower bound "
            "on sigma_cond."
        ),
        "V": [[int(x) for x in V.row(i)] for i in range(5)],
        "A": [[int(x) for x in A.row(i)] for i in range(5)],
        "A_is_symmetric_psd_rank_3": True,
        "horn_copositive_matrix": [
            [int(x) for x in H.row(i)] for i in range(5)
        ],
        "horn_inner_product": int(inner),
        "non_complete_positivity_witness": (
            "Horn matrix is copositive, so <H, B B^T> >= 0 for every B >= 0; "
            "<H, A> = -3 < 0."
        ),
        "row_sums_A": [int(r) for r in row_sums],
        "c": [str(x) for x in c],
        "M0_entrywise_nonnegative_psd": True,
        "M0_loewner_completely_monotone_as_M0_exp_minus_t": True,
        "observed_kernels": "H_ac(t) = c_a A_ac exp(-t) (5 ports)",
        "block_realization": {
            "Q": "-I_5",
            "v_a(k)": "c_a A_{a,k}",
            "r_c(k)": "delta_{c,k}",
            "note": (
                "Row sums of v_a are 1 and total exits from hidden state k "
                "are 1 = -Q_kk, so this is a valid finite block lift."
            ),
        },
        "conclusion": (
            "The observed law passes all Loewner/Hankel tests (M(t)=M0e^{-t} "
            "is CM) but has a uniform positive gap for every finite lift. "
            "Thus the converse of Theorem B1c is false; complete positivity "
            "of M(0) is an additional obstruction for at least five ports."
        ),
        "explicit_gap_certificate": {
            "method": (
                "Horn functional on the single-test-function moment matrix "
                "K=(1-e^{-1})^2 M0; CP gives <Horn,K_n> >= 0, while "
                "<Horn,K(M)> = -(1-e^{-1})^2 delta < 0."
            ),
            "delta_lower_bound": "83/500",
            "cphi_lower_bound": "289/729",
            "C0": "33",
            "derived_bound": "23987/12028500",
            "clean_lower_bound": "19/10000",
            "clean_lower_bound_float": 0.0019,
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2)[:1800])


if __name__ == "__main__":
    main()

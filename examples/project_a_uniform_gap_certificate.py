"""Exact certificate for the uniform strict gap of the canonical blind-cycle law.

The proof of Theorem A19 reduces a hypothetical sequence of finite lifts with
sigma_cond -> 0 to the Loewner complete monotonicity of the limiting 2x2
matrix

    S*(t) = [[H_AA(t), sqrt(H_AB(t) H_BA(t))],
             [sqrt(H_AB(t) H_BA(t)), H_BB(t)]]

at default canonical parameters.  Complete monotonicity requires
(-1)^k S*^(k)(t) to be positive semidefinite for all t >= 0 and k >= 0.
At t = 0 and k = 4 the determinant is a strictly negative rational number:

    det(M_4) = -19013141023389858065568655756875554259743 /
                45000000000000000000000000000000000000000000000.

All arithmetic here uses exact fractions; no floating point enters the
certificate.  The result is written to
``results/project_a/uniform_gap_certificate.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_a" / "uniform_gap_certificate.json"


def frac(x) -> Fraction:
    return x if isinstance(x, Fraction) else Fraction(x)


def sqrt_fraction(q: Fraction) -> Fraction:
    """Exact rational square root (raises if not a perfect square)."""
    n, d = q.numerator, q.denominator
    if n < 0:
        raise ValueError("negative radicand")
    rn, rd = isqrt(n), isqrt(d)
    if rn * rn != n or rd * rd != d:
        raise ValueError(f"{q} is not a rational square")
    return Fraction(rn, rd)


def matmul(A, B):
    n, p, m = len(A), len(B), len(B[0])
    return [
        [sum((A[i][k] * B[k][j] for k in range(p)), Fraction(0)) for j in range(m)]
        for i in range(n)
    ]


def matvec(A, v):
    return [sum((A[i][j] * v[j] for j in range(len(v))), Fraction(0)) for i in range(len(A))]


def dot(u, v):
    return sum((x * y for x, y in zip(u, v)), Fraction(0))


def main() -> None:
    # Default canonical parameters, exact.
    a = Fraction(9, 10)
    b = Fraction(1, 10)
    c = Fraction(1)
    d = Fraction(1)
    rho = Fraction(1, 10000)

    Q = [
        [-(c + rho * b), c],
        [rho * c, -(rho * c + rho * a + d)],
    ]
    vA = [b / (a + b), a / (a + b)]
    vB = [Fraction(0), Fraction(1)]
    rA = [rho * b, rho * a]
    rB = [Fraction(0), d]

    # H_XY^(k)(0) = v_X Q^k r_Y, k = 0..4.
    def derivatives(v, r, kmax=4):
        out = []
        vec = list(v)
        # v Q^k: start with row vector v, multiply on the right by Q
        # Using Q^T v (column) is equivalent; do explicit row-times-matrix.
        cur = list(v)
        for _ in range(kmax + 1):
            out.append(dot(cur, r))
            cur = [
                sum((cur[j] * Q[j][i] for j in range(2)), Fraction(0))
                for i in range(2)
            ]
        return out

    hAA = derivatives(vA, rA)
    hBB = derivatives(vB, rB)
    hAB = derivatives(vA, rB)
    hBA = derivatives(vB, rA)

    # g(t) = H_AB(t) H_BA(t); derivatives at 0 by Leibniz.
    g = [
        sum((Fraction(comb(k, j)) * hAB[j] * hBA[k - j] for j in range(k + 1)), Fraction(0))
        for k in range(5)
    ]

    # Taylor-derivative coefficients of sqrt(g(t)).
    # s(t) = sqrt(g(t)) = sum_k s_k t^k/k!, with s_k = s^(k)(0).
    s0 = sqrt_fraction(g[0])
    s = [s0]
    for k in range(1, 5):
        rest = sum(
            (Fraction(comb(k, j)) * s[j] * s[k - j] for j in range(1, k)),
            Fraction(0),
        )
        s.append((g[k] - rest) / (2 * s0))

    # M4 = (-1)^4 S*^(4)(0), exact rational entries.
    m00 = hAA[4]
    m01 = s[4]
    m11 = hBB[4]
    det = m00 * m11 - m01 * m01

    assert det < 0, "uniform-gap certificate failed: determinant is not negative"

    result = {
        "parameters": {"a": "9/10", "b": "1/10", "c": "1", "d": "1", "rho": "1/10000"},
        "definition": "M4 = (-1)^4 S*^(4)(0), S* = [[H_AA, sqrt(H_AB H_BA)], [sqrt(H_AB H_BA), H_BB]]",
        "M4": {
            "m00": f"{m00.numerator}/{m00.denominator}",
            "m01": f"{m01.numerator}/{m01.denominator}",
            "m11": f"{m11.numerator}/{m11.denominator}",
        },
        "det_M4": f"{det.numerator}/{det.denominator}",
        "det_M4_float": float(det),
        "proved_negative": True,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

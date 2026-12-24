"""Symbolic certificate for the whole canonical blind-cycle parameter family.

For arbitrary positive a, b, c, d and rho != 1, the (0,1,2) principal minor of
the order-1 block Hankel matrix of the symmetric-tilt limit equals

    - b^2 c^2 d rho^2 (a^2 + b^2) (rho - 1)^2 / (4 (a+b)^2) < 0.

Hence the general symmetric-tilt obstruction (Theorem B1 / Corollary B2)
upgrades Theorem A19 from the default parameter point to the entire canonical
family (with arbitrary positive remaining rates e, g, k).

Output: ``results/project_b/canonical_family_certificate.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import sympy as sp

from stochforge.symmetric_tilt import (
    block_hankel_matrix,
    symmetric_tilt_derivatives,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "canonical_family_certificate.json"


def canonical_block(a, b, c, d, rho):
    Q = [[-(c + rho * b), c], [rho * c, -(rho * c + rho * a + d)]]
    V = [[b / (a + b), a / (a + b)], [0, 1]]
    R = [[rho * b, 0], [rho * a, d]]
    return Q, V, R


def main() -> None:
    a, b, c, d, rho = sp.symbols("a b c d rho", positive=True)
    Q = sp.Matrix([[-(c + rho * b), c], [rho * c, -(rho * c + rho * a + d)]])
    vA = sp.Matrix([[b / (a + b), a / (a + b)]])
    vB = sp.Matrix([[0, 1]])
    rA = sp.Matrix([[rho * b], [rho * a]])
    rB = sp.Matrix([[0], [d]])

    def H(v, r, k):
        return sp.simplify((v * Q**k * r)[0, 0])

    hA = [H(vA, rA, k) for k in range(3)]
    hB = [H(vB, rB, k) for k in range(3)]
    hAB0 = H(vA, rB, 0)
    hAB1 = H(vA, rB, 1)
    hBA0 = H(vB, rA, 0)
    hBA1 = H(vB, rA, 1)

    # M_AB(t) = sqrt(H_AB(t) H_BA(t)).
    g0 = sp.simplify(hAB0 * hBA0)
    g1 = sp.simplify(hAB1 * hBA0 + hAB0 * hBA1)
    s0 = sp.sqrt(g0)
    s1 = g1 / (2 * s0)

    hankel_3x3 = sp.Matrix([
        [hA[0], s0, -hA[1]],
        [s0, hB[0], -s1],
        [-hA[1], -s1, hA[2]],
    ])
    determinant = sp.factor(sp.simplify(hankel_3x3.det()))
    expected = -b**2 * c**2 * d * rho**2 * (a**2 + b**2) * (rho - 1) ** 2 / (
        4 * (a + b) ** 2
    )
    equal = bool(sp.simplify(determinant - expected) == 0)
    assert equal

    # Exact consistency checks against the general API at several rational
    # points, including non-square radical cases and the canonical default.
    sample_points = [
        ("default", sp.Rational(9, 10), sp.Rational(1, 10), sp.Integer(1), sp.Integer(1), sp.Rational(1, 10000)),
        ("rho_quarter", sp.Integer(1), sp.Integer(1), sp.Integer(1), sp.Integer(2), sp.Rational(1, 4)),
        ("rho_four", sp.Integer(3), sp.Integer(1), sp.Integer(1), sp.Integer(1), sp.Integer(4)),
        ("generic", sp.Rational(1, 7), sp.Rational(5, 3), sp.Rational(2, 5), sp.Rational(11, 4), sp.Rational(13, 10)),
    ]
    checks = []
    for name, av, bv, cv, dv, rv in sample_points:
        qv, vv, rr = canonical_block(av, bv, cv, dv, rv)
        sim = sympy_rationalize(qv, vv, rr)
        Qn, Vn, Rn = sim
        M = symmetric_tilt_derivatives(Qn, Vn, Rn, 2)
        HB = block_hankel_matrix(M, 1)
        sub = [[HB[i][j] for j in (0, 1, 2)] for i in (0, 1, 2)]
        det_api = sp.factor(sp.Matrix(sub).det())
        det_formula = sp.factor(expected.subs({a: av, b: bv, c: cv, d: dv, rho: rv}))
        assert sp.simplify(det_api - det_formula) == 0
        assert det_formula < 0
        checks.append(
            {
                "name": name,
                "parameters": {
                    "a": str(av), "b": str(bv), "c": str(cv),
                    "d": str(dv), "rho": str(rv),
                },
                "det_api": str(det_api),
                "det_formula": str(det_formula),
                "match": True,
            }
        )

    result = {
        "description": (
            "Symbolic principal-minor certificate for the entire canonical "
            "blind-cycle family; upgrades A19 from the default point to all "
            "a,b,c,d>0 and rho != 1."
        ),
        "matrix": (
            "order-1 block Hankel principal submatrix on indices (0,A), "
            "(0,B), (1,A)"
        ),
        "determinant": str(determinant),
        "negative_form": (
            "- b^2 c^2 d rho^2 (a^2 + b^2) (rho - 1)^2 / (4 (a+b)^2)"
        ),
        "equals_negative_form": equal,
        "strictly_negative_conditions": (
            "a>0, b>0, c>0, d>0, rho>0, rho != 1 (remaining canonical rates "
            "e,g,k>0 arbitrary)"
        ),
        "sample_checks": checks,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


def sympy_rationalize(Q, V, R):
    """Convert Fraction/int matrices from canonical_block to SymPy matrices."""
    def conv(M):
        return [
            [
                x if isinstance(x, sp.Expr)
                else sp.Rational(x.numerator, x.denominator)
                if isinstance(x, Fraction)
                else sp.Integer(x)
                for x in row
            ]
            for row in M
        ]
    return conv(Q), conv(V), conv(R)


if __name__ == "__main__":
    main()

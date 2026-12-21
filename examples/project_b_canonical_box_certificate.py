"""Exact rational parameter-box certificate for the canonical D-block.

For the canonical two-port block, symbolic differentiation gives

    H_AA(0) H_AA''(0) - H_AA'(0)^2 = rho^2 F1 F2 / (a+b)^2,

with F1 and F2 as below.  On the explicit rational box

    a in [4/5, 1], b in [1/10, 1/5], c in [1, 3/2],
    d in [9/10, 1], rho in [1/10000, 1/1000],

monotonicity/positivity bounds prove F1 > 0 and F2 < 0 everywhere.
Consequently the scalar Hankel minor is strictly negative on the whole box,
so Corollary B3 gives a uniform positive gap for every observed law in that
parameter box (for any positive remaining canonical rates e, g, k).

Output: ``results/project_b/canonical_box_certificate.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "canonical_box_certificate.json"


def fstr(x: Fraction) -> str:
    return f"{x.numerator}/{x.denominator}"


def main() -> None:
    # Rational parameter box.
    a_lo, a_hi = Fraction(4, 5), Fraction(1)
    b_lo, b_hi = Fraction(1, 10), Fraction(1, 5)
    c_lo, c_hi = Fraction(1), Fraction(3, 2)
    d_lo, d_hi = Fraction(9, 10), Fraction(1)
    r_lo, r_hi = Fraction(1, 10000), Fraction(1, 1000)

    assert a_lo > 0 and b_lo > 0 and c_lo > 0 and d_lo > 0 and r_lo > 0
    assert a_lo < a_hi and b_lo < b_hi and c_lo < c_hi
    assert d_lo < d_hi and r_lo < r_hi

    # F1 = ac(a-b) + abd + rho*[ab(a-b+c) - b^2 c].
    # Lower bound:
    #   ac(a-b) >= a_lo*c_lo*(a_lo - b_hi)
    #   abd     >= a_lo*b_lo*d_lo
    #   rho*[ab(a-b+c) - b^2 c] >= -rho_hi*b_hi^2*c_hi
    f1_term1_lb = a_lo * c_lo * (a_lo - b_hi)
    f1_term2_lb = a_lo * b_lo * d_lo
    f1_rho_lb = -r_hi * b_hi**2 * c_hi
    f1_lower = f1_term1_lb + f1_term2_lb + f1_rho_lb
    assert f1_lower > 0

    # F2 = ab(d-c) + rho*[a^2 c + ab(a-b+c)] - b^2 c.
    # On the box d <= 1 <= c, so ab(d-c) <= 0.
    # Upper bound:
    #   rho*[a^2 c + ab(a-b+c)]
    #     <= rho_hi * [a_hi^2*c_hi + a_hi*b_hi*(a_hi+c_hi)]
    #   -b^2 c <= -b_lo^2*c_lo.
    f2_rho_ub = r_hi * (
        a_hi**2 * c_hi + a_hi * b_hi * (a_hi + c_hi)
    )
    f2_negative_ub = -b_lo**2 * c_lo
    f2_upper = f2_rho_ub + f2_negative_ub
    assert f2_upper < 0

    # Denominator and rho^2 are strictly positive, so sign(D_AA) = sign(F1*F2).
    result = {
        "description": (
            "Exact rational parameter-box certificate for the scalar diagonal "
            "Hankel obstruction of the canonical D-block."
        ),
        "box": {
            "a": [fstr(a_lo), fstr(a_hi)],
            "b": [fstr(b_lo), fstr(b_hi)],
            "c": [fstr(c_lo), fstr(c_hi)],
            "d": [fstr(d_lo), fstr(d_hi)],
            "rho": [fstr(r_lo), fstr(r_hi)],
            "remaining_rates": "e,g,k > 0 arbitrary",
        },
        "identities": {
            "H_AA_hankel_det": "rho^2 F1 F2 / (a+b)^2",
            "F1": "ac(a-b) + abd + rho*(ab*(a-b+c) - b^2*c)",
            "F2": "ab(d-c) + rho*(a^2*c + ab*(a-b+c)) - b^2*c",
        },
        "bounds": {
            "F1_lower": fstr(f1_lower),
            "F1_lower_float": float(f1_lower),
            "F1_components": {
                "ac(a-b)_lb": fstr(f1_term1_lb),
                "abd_lb": fstr(f1_term2_lb),
                "rho_part_lb": fstr(f1_rho_lb),
            },
            "F2_upper": fstr(f2_upper),
            "F2_upper_float": float(f2_upper),
            "F2_components": {
                "ab(d-c)_ub": "0",
                "rho_part_ub": fstr(f2_rho_ub),
                "-b^2c_ub": fstr(f2_negative_ub),
            },
        },
        "proved_F1_positive": bool(f1_lower > 0),
        "proved_F2_negative": bool(f2_upper < 0),
        "proved_scalar_hankel_negative": bool(f1_lower > 0 and f2_upper < 0),
        "consequence": (
            "Every finite Markov-renewal lift of every canonical observed law "
            "with D-block parameters in this box has a uniform positive gap "
            "above R_obs (Corollary B3)."
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

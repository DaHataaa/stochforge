"""Project B probe: symmetric-tilt Loewner certificates for block kernels.

This script exercises the general exact certificate in
``sttools.symmetric_tilt`` on the canonical blind-cycle D-block and on a
small rational parameter scan.  It records:

* the generic derivative/block-Hankel certificate;
* the scalar Hankel obstruction of the diagonal kernel H_AA, which already
  contradicts complete monotonicity at Hankel order 1;
* the original A19 fourth-derivative determinant, reproduced through the
  general API.

Output: ``results/project_b/symmetric_tilt_probe.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import sympy as sp

from sttools.symmetric_tilt import (
    build_symmetric_tilt_certificate,
    canonical_affinity_matrix_from_kernel,
    matrix_determinant,
    observed_kernel_derivatives,
    scalar_hankel_matrix,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "symmetric_tilt_probe.json"
A19_CERT = ROOT / "results" / "project_a" / "uniform_gap_certificate.json"


def canonical_block(
    a: Fraction,
    b: Fraction,
    c: Fraction = Fraction(1),
    d: Fraction = Fraction(1),
    rho: Fraction = Fraction(1, 10000),
):
    """Return (Q, V, R) for the two-state D-block of the canonical family."""
    Q = [
        [-(c + rho * b), c],
        [rho * c, -(rho * c + rho * a + d)],
    ]
    V = [
        [b / (a + b), a / (a + b)],
        [Fraction(0), Fraction(1)],
    ]
    R = [
        [rho * b, Fraction(0)],
        [rho * a, d],
    ]
    return Q, V, R


def frac_str(x: Fraction) -> str:
    return f"{x.numerator}/{x.denominator}"


def main() -> None:
    default_params = {
        "a": Fraction(9, 10),
        "b": Fraction(1, 10),
        "c": Fraction(1),
        "d": Fraction(1),
        "rho": Fraction(1, 10000),
    }
    Q0, V0, R0 = canonical_block(**default_params)

    default_cert = build_symmetric_tilt_certificate(
        Q0,
        V0,
        R0,
        max_order=6,
        block_order=2,
        include_derivatives=True,
    )
    assert default_cert["certified_uniform_gap"] is True
    assert default_cert["exact_arithmetic"] is True

    # Scalar Hankel obstruction for the diagonal kernel H_AA.
    h_derivs = observed_kernel_derivatives(Q0, V0, R0, max_order=2)
    h_aa = [entry for entry in (h_derivs[k][0, 0] for k in range(3))]
    scalar_hankel = scalar_hankel_matrix(h_aa, order=1)
    scalar_det = matrix_determinant(scalar_hankel)
    assert scalar_det < 0

    # Reproduce the original A19 fourth-derivative determinant through the
    # general symmetric-tilt API.
    m4 = canonical_affinity_matrix_from_kernel(Q0, V0, R0, order=4, signed=True)
    det_m4 = matrix_determinant(m4)
    assert det_m4 < 0
    a19_det = None
    matches_a19 = None
    if A19_CERT.exists():
        a19_data = json.loads(A19_CERT.read_text(encoding="utf-8"))
        a19_det = a19_data["det_M4"]
        matches_a19 = bool(sp.simplify(det_m4 - sp.Rational(a19_det)) == 0)
        assert matches_a19

    parameter_cases = [
        ("default", Fraction(9, 10), Fraction(1, 10), Fraction(1), Fraction(1), Fraction(1, 10000)),
        ("rho_quarter_d2", Fraction(1), Fraction(1), Fraction(1), Fraction(2), Fraction(1, 4)),
        ("rho_quarter_b3", Fraction(1), Fraction(3), Fraction(1), Fraction(1), Fraction(1, 4)),
        ("rho_eighth_d2", Fraction(2), Fraction(2), Fraction(1), Fraction(2), Fraction(1, 8)),
        ("rho_eighth_d4", Fraction(1, 2), Fraction(3, 2), Fraction(1), Fraction(4), Fraction(1, 8)),
        ("rho_four", Fraction(3), Fraction(1), Fraction(1), Fraction(1), Fraction(4)),
        ("nonsquare_radical", Fraction(9, 10), Fraction(1, 10), Fraction(2), Fraction(3), Fraction(1, 100)),
    ]
    probe = []
    for name, a, b, c, d, rho in parameter_cases:
        Q, V, R = canonical_block(a, b, c, d, rho)
        cert = build_symmetric_tilt_certificate(
            Q, V, R, max_order=6, block_order=2
        )
        probe.append(
            {
                "name": name,
                "parameters": {
                    "a": frac_str(a),
                    "b": frac_str(b),
                    "c": frac_str(c),
                    "d": frac_str(d),
                    "rho": frac_str(rho),
                },
                "certified_uniform_gap": cert["certified_uniform_gap"],
                "exact_arithmetic": cert["exact_arithmetic"],
                "status": cert["status"],
                "witness": cert["witness"],
                "witnesses": cert["witnesses"],
            }
        )
        assert cert["certified_uniform_gap"] is True

    result = {
        "description": (
            "General symmetric-tilt Loewner/Hankel certificates for canonical "
            "D-block kernels; the diagonal H_AA Hankel witness simplifies A19."
        ),
        "canonical_default": {
            "parameters": {k: frac_str(v) for k, v in default_params.items()},
            "certificate": default_cert,
            "scalar_H_AA_hankel": {
                "derivatives": [str(x) for x in h_aa],
                "matrix": [
                    [str(x) for x in row] for row in scalar_hankel
                ],
                "det": str(scalar_det),
                "det_float": float(sp.N(scalar_det, 40)),
                "proved_negative": bool(scalar_det < 0),
            },
            "matrix_det_order4": {
                "det": str(det_m4),
                "matches_A19_certificate": matches_a19,
                "A19_det": a19_det,
            },
        },
        "parameter_probe": probe,
        "summary": {
            "n_cases": len(probe),
            "n_certified": sum(
                1 for item in probe if item["certified_uniform_gap"]
            ),
            "all_certified": all(
                item["certified_uniform_gap"] for item in probe
            ),
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(
        {
            "out": str(OUT),
            "canonical_witness": default_cert["witness"],
            "scalar_H_AA_hankel_det": str(scalar_det),
            "matches_A19": matches_a19,
            "summary": result["summary"],
        },
        indent=2,
    ))


if __name__ == "__main__":
    main()

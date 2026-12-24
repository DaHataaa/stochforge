"""Project B probe: symmetric-tilt Loewner certificates for block kernels.

This script exercises the general exact certificate in
``stochforge.symmetric_tilt`` on the canonical blind-cycle D-block and on a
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

import numpy as np
import sympy as sp

from stochforge import entropy_production_rate, observed_kl_rate_semimarkov
from stochforge.symmetric_tilt import (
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

    # Hierarchy example: at (a,b,c,d,rho)=(1,1,1,2,1/4), all matrix derivative
    # PSD tests through order 6 pass, but block Hankel order 1 fails.
    Qh, Vh, Rh = canonical_block(
        Fraction(1), Fraction(1), Fraction(1), Fraction(2), Fraction(1, 4)
    )
    hcert = build_symmetric_tilt_certificate(
        Qh, Vh, Rh, max_order=6, block_order=2
    )
    assert all(item["psd"] is True for item in hcert["derivative_checks"])
    h1 = next(
        item for item in hcert["block_hankel_checks"] if item["order"] == 1
    )
    assert h1["psd"] is False
    assert h1["witness"]["principal_indices"] == [0, 1, 2]
    assert h1["witness"]["minor"] == "-9/1024"

    # Small exact rationality-preserving neighborhood around the canonical
    # default: vary a (with b=1-a, so a+b=1), c, keep d=1 and rho=1e-4.
    # Then H_AB(0)H_BA(0) = a^2/10000 is a rational square, so all
    # certificates stay exact rational.
    robustness_grid = []
    for a_val in (
        Fraction(4, 5),
        Fraction(17, 20),
        Fraction(9, 10),
        Fraction(19, 20),
        Fraction(24, 25),
    ):
        b_val = 1 - a_val
        for c_val in (Fraction(1, 2), Fraction(1), Fraction(3, 2)):
            Qg, Vg, Rg = canonical_block(
                a_val, b_val, c_val, Fraction(1), Fraction(1, 10000)
            )
            cert = build_symmetric_tilt_certificate(
                Qg, Vg, Rg, max_order=4, block_order=1
            )
            assert cert["certified_uniform_gap"] is True
            assert cert["exact_arithmetic"] is True
            robustness_grid.append(
                {
                    "a": frac_str(a_val),
                    "b": frac_str(b_val),
                    "c": frac_str(c_val),
                    "d": "1",
                    "rho": "1/10000",
                    "certified_uniform_gap": True,
                    "witness": cert["witness"],
                }
            )

    # A genuinely non-canonical three-port block: all diagonal kernels are
    # completely monotone (verified exactly via the symmetric-Q spectral
    # coefficients), but M(0) itself is not PSD.
    Q3 = [[Fraction(-1), Fraction(1, 4)], [Fraction(1, 4), Fraction(-1)]]
    V3 = [
        [Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 8), Fraction(7, 8)],
        [Fraction(1, 4), Fraction(3, 4)],
    ]
    R3_cols = [
        (Fraction(1, 4), Fraction(1, 16)),
        (Fraction(1, 4), Fraction(5, 16)),
        (Fraction(1, 4), Fraction(3, 8)),
    ]
    R3 = [
        [col[0] for col in R3_cols],
        [col[1] for col in R3_cols],
    ]
    assert all(
        sum(v) == 1 and all(x > 0 for x in v) for v in V3
    )
    assert all(
        all(x > 0 for x in col) for col in R3_cols
    )
    assert sum(Q3[0]) + sum(R3[0]) == 0
    assert sum(Q3[1]) + sum(R3[1]) == 0
    multiport_cert = build_symmetric_tilt_certificate(
        Q3, V3, R3, max_order=4, block_order=1, include_derivatives=True
    )
    assert multiport_cert["certified_uniform_gap"] is True
    assert multiport_cert["status"] == "exact_negative_witness"
    assert multiport_cert["witness"]["exact"] is True
    assert multiport_cert["witness"]["order"] == 0
    assert multiport_cert["witness"]["minor"] == "-1/512"

    # Q3 is symmetric with eigenvalues -1 +/- 1/4.  For a port with entry
    # v=(v0,v1) and exit r=(r0,r1), the two spectral coefficients are
    # c_+ = (r0+r1)/2 > 0 and c_- = (v0-v1)(r0-r1)/2.  Thus c_- >= 0 for
    # all three ports proves that every diagonal H_ii is completely monotone.
    diag_spectral = []
    for idx, col in enumerate(R3_cols):
        v0, v1 = V3[idx]
        r0, r1 = col
        c_plus = (r0 + r1) / 2
        c_minus = (v0 - v1) * (r0 - r1) / 2
        assert c_plus > 0 and c_minus >= 0
        diag_spectral.append(
            {
                "port": idx,
                "c_plus": frac_str(c_plus),
                "c_minus": frac_str(c_minus),
                "completely_monotone": True,
            }
        )

    # Embed the block in a concrete five-state hidden CTMC with three
    # singleton ports; verify R_obs > 0 and finite residuals numerically.
    W = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    for a in range(3):
        for b in range(3):
            if a != b:
                W[a][b] = Fraction(1)
        for j in range(2):
            W[a][3 + j] = V3[a][j]
        W[a][a] = -sum(
            W[a][b] for b in range(5) if b != a
        )
    for i in range(2):
        for j in range(2):
            if i != j:
                W[3 + i][3 + j] = Q3[i][j]
        for a in range(3):
            W[3 + i][a] = R3[i][a]
        W[3 + i][3 + i] = -sum(
            W[3 + i][b] for b in range(5) if b != 3 + i
        )
    assert all(sum(row) == 0 for row in W)
    W_float = np.array(
        [[float(x) for x in row] for row in W], dtype=float
    )
    observed = observed_kl_rate_semimarkov(
        W_float, np.array([0, 1, 2, 3, 3])
    )
    sigma_hidden = entropy_production_rate(W_float)
    assert observed["rate"] > 0.0
    assert sigma_hidden > observed["rate"]
    assert observed["residual"] > 0.0

    result = {
        "description": (
            "General symmetric-tilt Loewner/Hankel certificates for canonical "
            "D-block kernels, parameter probes, and a three-port example whose "
            "diagonal kernels are completely monotone but M(0) is not PSD."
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
        "derivative_vs_hankel_example": {
            "description": (
                "At (a,b,c,d,rho)=(1,1,1,2,1/4) all matrix derivative PSD "
                "tests through order 6 pass, but block Hankel order 1 fails."
            ),
            "parameters": {
                "a": "1/1",
                "b": "1/1",
                "c": "1/1",
                "d": "2/1",
                "rho": "1/4",
            },
            "derivative_checks": hcert["derivative_checks"],
            "block_hankel_checks": hcert["block_hankel_checks"],
            "witness": hcert["witness"],
        },
        "robustness_grid": {
            "description": (
                "15 exact rational parameter points around the canonical "
                "default with a in {4/5,17/20,9/10,19/20,24/25}, b=1-a, "
                "c in {1/2,1,3/2}, d=1, rho=1/10000."
            ),
            "cases": robustness_grid,
            "n_cases": len(robustness_grid),
            "all_certified_exact": all(
                item["certified_uniform_gap"] for item in robustness_grid
            ),
        },
        "multiport_example": {
            "description": (
                "Three-port block with symmetric Q, positive V/R, all diagonal "
                "kernels completely monotone, but det of ports (1,2) of M(0) "
                "equals -1/512 < 0."
            ),
            "Q": [[frac_str(x) for x in row] for row in Q3],
            "V": [[frac_str(x) for x in row] for row in V3],
            "R": [[frac_str(x) for x in row] for row in R3],
            "diagonal_spectral_coefficients": diag_spectral,
            "certificate": multiport_cert,
            "concrete_hidden_generator": [
                [frac_str(x) for x in row] for row in W
            ],
            "observed_law_numeric": {
                "R_obs": float(observed["rate"]),
                "sigma_hidden": float(sigma_hidden),
                "residual": float(observed["residual"]),
                "edge_kl_rate": float(observed["edge_kl_rate"]),
                "timing_kl_rate": float(observed["timing_kl_rate"]),
            },
        },
        "summary": {
            "n_cases": len(probe),
            "n_certified": sum(
                1 for item in probe if item["certified_uniform_gap"]
            ),
            "all_certified": all(
                item["certified_uniform_gap"] for item in probe
            ),
            "multiport_certified": multiport_cert["certified_uniform_gap"],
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
            "robustness_grid_cases": len(robustness_grid),
        },
        indent=2,
    ))


if __name__ == "__main__":
    main()

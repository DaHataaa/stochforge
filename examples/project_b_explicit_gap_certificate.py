"""Explicit dimension-free lower bound for the canonical default model.

This script proves an explicit positive lower bound on sigma_cond for *every*
finite lift of the canonical blind-cycle observed law at the default
parameters.  It uses only the diagonal kernel f(t) = H_AA(t), which is a
rational phase-type kernel with strictly negative second-order Hankel
obstruction.

Method
------
Let phi_0 = 1_[0,1], phi_1 = 1_[1,2] and define the 2x2 convolution moment
matrix
    G_ij = int int phi_i(s) phi_j(t) f(s+t) ds dt.
If f were completely monotone, G would be positive semidefinite.  Exact
Taylor integration (order N = 80) with a rigorous rational remainder bound
proves that G has a strictly negative determinant.  For any finite lift,
S_n,AA(t) = f(t) BC(P_AA,t, P_AA,t^R) satisfies 0 <= f(t)-S_n,AA(t) <= f(t)
KL(P_AA,t || P_AA,t^R).  The corresponding Gram matrix G_n is PSD, so the
entrywise error bound forces R := int f(t) KL(t) dt >= R_lower > 0.  The
residual decomposition gives sigma_cond >= J_{A,D} R >= J_{A,D} R_lower.

All arithmetic is exact (Fractions / SymPy rationals); no floating point is
used in the proof.

Output: ``results/project_b/explicit_gap_certificate.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction
from math import comb, factorial, isqrt
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "explicit_gap_certificate.json"


def fstr(x: Fraction) -> str:
    return f"{x.numerator}/{x.denominator}"


def main() -> None:
    # Default canonical parameters, exact.
    rho = Fraction(1, 10000)
    a = Fraction(9, 10)
    b = Fraction(1, 10)
    c = Fraction(1)
    d = Fraction(1)
    k = Fraction(1)
    e = Fraction(2, 10000)
    g = Fraction(2, 10000)

    # D-block data for H_AA(t) = v_A exp(t Q_D) r_A.
    Q = [
        [-(c + rho * b), c],
        [rho * c, -(rho * c + rho * a + d)],
    ]
    v = [b / (a + b), a / (a + b)]
    r = [rho * b, rho * a]
    assert sum(v) == 1
    assert sum(r) == rho * (a + b)

    # Exact Taylor data: H_AA(t) = sum_k h_k t^k / k!.
    N = 80
    cur = list(v)
    h = []
    for _ in range(N + 1):
        h.append(cur[0] * r[0] + cur[1] * r[1])
        cur = [
            cur[0] * Q[0][0] + cur[1] * Q[1][0],
            cur[0] * Q[0][1] + cur[1] * Q[1][1],
        ]

    def rectangle_integral(
        order: int,
        l1: Fraction,
        u1: Fraction,
        l2: Fraction,
        u2: Fraction,
    ) -> Fraction:
        """Exact integral of (s+t)^order over [l1,u1] x [l2,u2]."""
        total = Fraction(0)
        for j in range(order + 1):
            is_ = (u1 ** (j + 1) - l1 ** (j + 1)) / (j + 1)
            it_ = (u2 ** (order - j + 1) - l2 ** (order - j + 1)) / (
                order - j + 1
            )
            total += comb(order, j) * is_ * it_
        return total

    def taylor_moment(
        i1: tuple[Fraction, Fraction], i2: tuple[Fraction, Fraction]
    ) -> Fraction:
        l1, u1 = i1
        l2, u2 = i2
        total = Fraction(0)
        for order in range(N + 1):
            total += (
                h[order]
                / factorial(order)
                * rectangle_integral(order, l1, u1, l2, u2)
            )
        return total

    I0 = (Fraction(0), Fraction(1))
    I1 = (Fraction(1), Fraction(2))
    P00 = taylor_moment(I0, I0)
    P01 = taylor_moment(I0, I1)
    P11 = taylor_moment(I1, I1)

    # Rigorous remainder bound for t in [0, 4]:
    #   ||Q||_infty = 200001/100000, t ||Q||_infty < 9,
    #   e^9 < 3^9 < 20000, ||v||_1 = 1, ||r||_1 = rho = 1/10000.
    # Hence |f(t) - P_N(t)| <= 2 * 9^81 / 81! =: eps.
    q_inf = max(
        abs(Q[0][0]) + abs(Q[0][1]),
        abs(Q[1][0]) + abs(Q[1][1]),
    )
    assert q_inf == Fraction(200001, 100000)
    assert 4 * q_inf < 9
    eps = Fraction(2) * Fraction(9 ** (N + 1), factorial(N + 1))
    assert eps > 0

    # Each unit-area rectangle therefore has the actual moment in
    # [P_ij - eps, P_ij + eps].
    a_lo, a_hi = P00 - eps, P00 + eps
    b_lo, b_hi = P01 - eps, P01 + eps
    c_lo, c_hi = P11 - eps, P11 + eps
    assert b_lo > 0

    # Let E = G - G_n with 0 <= E_ij <= R (since sup |phi_i * phi_j| = 1,
    # where R = int f(t) KL_AA(t) dt).  If G_n = G - E is PSD, then
    # 0 <= det(G_n) <= a_hi*c_hi - (b_lo - R)^2, provided R < b_lo.
    # If R >= b_lo the desired bound is trivial; otherwise
    # R >= b_lo - sqrt(a_hi*c_hi).  We take a rational upper bound on the
    # square root with denominator 10^12.
    prod = a_hi * c_hi
    scale = 10 ** 12
    p_int = prod.numerator * scale * scale
    q_int = prod.denominator
    k_int = isqrt(p_int // q_int)
    while k_int * k_int * q_int < p_int:
        k_int += 1
    while (k_int - 1) * (k_int - 1) * q_int >= p_int:
        k_int -= 1
    sqrt_upper = Fraction(k_int, scale)
    assert sqrt_upper * sqrt_upper >= prod
    R_lower = b_lo - sqrt_upper
    assert R_lower > 0

    # Exact stationary distribution of the canonical hidden CTMC.
    # States: 0 = B, 1 = A, 2 = C, 3 = D_1, 4 = D_2.
    W = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    forward_edges = [
        (0, 1, k),
        (1, 4, a),
        (1, 3, b),
        (3, 4, c),
        (4, 0, d),
        (1, 2, e),
        (2, 0, g),
    ]
    for i, j, rate in forward_edges:
        W[i][j] += rate
        W[j][i] += rho * rate
    for i in range(5):
        W[i][i] = -sum(W[i][j] for j in range(5) if j != i)

    M = sp.Matrix(
        [[sp.Rational(x.numerator, x.denominator) for x in row] for row in W]
    )
    null_vec = M.T.nullspace()[0]
    pi_sym = [sp.Rational(x) for x in null_vec]
    total_pi = sum(pi_sym)
    pi_sym = [sp.simplify(x / total_pi) for x in pi_sym]
    assert all(x > 0 for x in pi_sym)
    assert sum(pi_sym) == 1
    assert all(
        sum(pi_sym[i] * sp.Rational(W[i][j].numerator, W[i][j].denominator)
            for i in range(5)) == 0
        for j in range(5)
    )
    pi = [Fraction(int(x.p), int(x.q)) for x in pi_sym]

    mapping = [1, 0, 2, 3, 3]  # A=1, B=0, C=2, D=3,4
    J_AD = pi[1] * (a + b)  # flux A -> D
    A_obs = sum(
        pi[i] * W[i][j]
        for i in range(5)
        for j in range(5)
        if i != j and mapping[i] != mapping[j]
    )
    assert J_AD > 0 and A_obs > 0
    assert 1 / A_obs > 0

    # sigma_cond >= J_{A,D} * R >= J_{A,D} * R_lower.
    lower_bound = J_AD * R_lower
    clean_bound = Fraction(7, 500_000_000)  # 1.4e-8, conservative
    assert lower_bound > clean_bound > 0

    result = {
        "description": (
            "Explicit dimension-free lower bound on sigma_cond for all finite "
            "Markov-renewal lifts of the canonical default observed law, via "
            "the scalar kernel H_AA and positive-time convolution moments."
        ),
        "parameters": {
            "a": fstr(a), "b": fstr(b), "c": fstr(c), "d": fstr(d),
            "rho": fstr(rho), "k": fstr(k), "e": fstr(e), "g": fstr(g),
        },
        "test_functions": {
            "phi0": "indicator of [0,1]",
            "phi1": "indicator of [1,2]",
            "sup_convolutions": "1 for every pair (phi_i, phi_j)",
        },
        "taylor_certificate": {
            "order": N,
            "norm_Q_infinity": fstr(q_inf),
            "remainder_bound_eps": fstr(eps),
            "remainder_bound_eps_float": float(eps),
        },
        "moment_intervals": {
            "G00": [fstr(a_lo), fstr(a_hi)],
            "G01": [fstr(b_lo), fstr(b_hi)],
            "G11": [fstr(c_lo), fstr(c_hi)],
        },
        "determinant_obstruction": {
            "sqrt_G00_G11_upper": fstr(sqrt_upper),
            "R_lower": fstr(R_lower),
            "R_lower_float": float(R_lower),
            "logic": (
                "0 <= det(G_n) <= a_hi*c_hi - (b_lo - R)^2 for R < b_lo; "
                "if R >= b_lo the bound is trivial; hence R >= b_lo - "
                "sqrt(a_hi*c_hi)."
            ),
        },
        "residual_weight": {
            "J_AD": fstr(J_AD),
            "J_AD_float": float(J_AD),
            "A_obs": fstr(A_obs),
            "A_obs_float": float(A_obs),
            "J_AD_over_A_obs": float(J_AD / A_obs),
        },
        "sigma_cond_lower_bound_exact": fstr(lower_bound),
        "sigma_cond_lower_bound_float": float(lower_bound),
        "certified_clean_lower_bound": fstr(clean_bound),
        "certified_clean_lower_bound_float": float(clean_bound),
        "proved_positive": bool(lower_bound > clean_bound > 0),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(
        json.dumps(
            {
                "out": str(OUT),
                "R_lower": float(R_lower),
                "J_AD": float(J_AD),
                "sigma_cond_lower_bound": float(lower_bound),
                "clean_lower_bound": float(clean_bound),
                "proved_positive": result["proved_positive"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()

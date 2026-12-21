"""Explicit dimension-free bound for a non-default two-port canonical model.

This certificate applies the general quantitative moment obstruction
(Theorem B8) to the canonical parameter point

    (a,b,c,d,rho) = (1,1,1,2,1/4),  k=e=g=1.

At this point both diagonal scalar kernels pass the order-1 Hankel test, and
all matrix derivative PSD tests through order 6 pass; the obstruction is
detected by the order-1 block-Hankel / positive-time moment matrix.  We
construct the big Gram matrix G of M(s+t) with phi_0=1_[0,1/2] and
phi_1=1_[1/2,1], enclose it using exact rational Taylor arithmetic, verify
a negative Rayleigh quotient, and bound the channel-KL error using the
observed flux weights.  The result is an explicit positive lower bound on
sigma_cond for every finite lift of this observed law.

Output: ``results/project_b/multiport_explicit_certificate.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction
from math import comb, factorial, isqrt
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "multiport_explicit_certificate.json"


def fstr(x: Fraction) -> str:
    return f"{x.numerator}/{x.denominator}"


def iadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def imul(x, y):
    vals = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return (min(vals), max(vals))


def iscale(x, c: Fraction):
    if c >= 0:
        return (x[0] * c, x[1] * c)
    return (x[1] * c, x[0] * c)


def poly_point(coeffs, x):
    res = Fraction(0)
    for c in reversed(coeffs):
        res = res * x + c
    return res


def isub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def idiv_pos(x, y):
    if y[0] <= 0:
        raise ValueError("denominator interval must be positive")
    vals = (x[0] / y[0], x[0] / y[1], x[1] / y[0], x[1] / y[1])
    return (min(vals), max(vals))


def poly_interval(coeffs, x):
    """Rigorous interval enclosure of a polynomial on x=(lo,hi)."""
    lo, hi = x
    mid = (lo + hi) / 2
    half = (hi - lo) / 2
    if half == 0:
        val = poly_point(coeffs, lo)
        return (val, val)
    p0 = poly_point(coeffs, mid)
    d1 = [k * coeffs[k] for k in range(1, len(coeffs))]
    d2 = [k * (k - 1) * coeffs[k] for k in range(2, len(coeffs))]
    p1 = poly_point(d1, mid) if d1 else Fraction(0)
    # Interval Horner for the second derivative gives a bound on |P''|.
    res = (Fraction(0), Fraction(0))
    for c in reversed(d2):
        res = iadd(imul(res, x), (c, c))
    max_abs_d2 = max(abs(res[0]), abs(res[1]))
    rad = abs(p1) * half + max_abs_d2 * half * half / 2
    return (p0 - rad, p0 + rad)


def sqrt_interval(q: Fraction, scale: int = 10**12):
    if q < 0:
        raise ValueError("negative sqrt")
    if q == 0:
        return (Fraction(0), Fraction(0))
    num = q.numerator * scale * scale
    den = q.denominator
    lo = isqrt(num // den)
    while (lo + 1) * (lo + 1) * den <= num:
        lo += 1
    while lo * lo * den > num:
        lo -= 1
    hi = lo if lo * lo * den == num else lo + 1
    return (Fraction(lo, scale), Fraction(hi, scale))


def rect_int(k, l1, u1, l2, u2):
    total = Fraction(0)
    for j in range(k + 1):
        is_ = (u1 ** (j + 1) - l1 ** (j + 1)) / (j + 1)
        it_ = (u2 ** (k - j + 1) - l2 ** (k - j + 1)) / (k - j + 1)
        total += comb(k, j) * is_ * it_
    return total


def main() -> None:
    # Parameter point p1 with simple outer rates.
    a = Fraction(1)
    b = Fraction(1)
    c = Fraction(1)
    d = Fraction(2)
    rho = Fraction(1, 4)
    k_rate = Fraction(1)
    e_rate = Fraction(1)
    g_rate = Fraction(1)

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
    # ports: 0 = A, 1 = B

    N = 50

    def h_derivs(port_in: int, port_out: int):
        cur = list(V[port_in])
        out = []
        for _ in range(N + 1):
            out.append(
                cur[0] * R[0][port_out] + cur[1] * R[1][port_out]
            )
            cur = [
                cur[0] * Q[0][0] + cur[1] * Q[1][0],
                cur[0] * Q[0][1] + cur[1] * Q[1][1],
            ]
        return out

    hAA = h_derivs(0, 0)
    hBB = h_derivs(1, 1)
    hAB = h_derivs(0, 1)
    hBA = h_derivs(1, 0)

    # M_AB = sqrt(H_AB * H_BA), derivatives at 0, exact rational recurrence.
    g = [
        sum(
            (comb(k, j) * hAB[j] * hBA[k - j] for j in range(k + 1)),
            Fraction(0),
        )
        for k in range(N + 1)
    ]
    assert g[0] == Fraction(1, 4)
    s0 = Fraction(1, 2)
    s = [s0]
    for k in range(1, N + 1):
        rest = sum(
            (comb(k, j) * s[j] * s[k - j] for j in range(1, k)),
            Fraction(0),
        )
        s.append((g[k] - rest) / (2 * s0))

    # Taylor coefficients (derivative / k!) for H and M entries.
    coeffs = {}
    coeffs[("A", "A")] = [hAA[k] / factorial(k) for k in range(N + 1)]
    coeffs[("B", "B")] = [hBB[k] / factorial(k) for k in range(N + 1)]
    coeffs[("A", "B")] = [hAB[k] / factorial(k) for k in range(N + 1)]
    coeffs[("B", "A")] = [hBA[k] / factorial(k) for k in range(N + 1)]
    coeffs[("M", "AB")] = [s[k] / factorial(k) for k in range(N + 1)]

    def deriv_poly(cs):
        return [k * cs[k] for k in range(1, len(cs))]

    deriv_coeffs = {
        ("A", "B"): deriv_poly(coeffs[("A", "B")]),
        ("B", "A"): deriv_poly(coeffs[("B", "A")]),
        ("M", "AB"): deriv_poly(coeffs[("M", "AB")]),
    }

    # Rigorous remainder bound for H entries on t in [0, 3]:
    # ||Q||_infty = 11/4, 3*11/4 = 33/4 < 9, e^9 < 20000;
    # ||v||_1 = 1, ||r||_1 <= 2.
    q_inf = max(
        abs(Q[0][0]) + abs(Q[0][1]),
        abs(Q[1][0]) + abs(Q[1][1]),
    )
    assert q_inf == Fraction(11, 4)
    assert 3 * q_inf < 9
    eps_H = Fraction(40000) * Fraction(9 ** (N + 1), factorial(N + 1))
    # First derivatives: |H'(t) - P_N'(t)| <= ||Q|| * 2 * 20000 * 9^N / N!.
    eps_dH = Fraction(110000) * Fraction(9 ** N, factorial(N))

    # Enclose H_AB, H_BA and sqrt(H_AB*H_BA) on [0,3/2].  On each interval
    # we bound |d(t)| = |sqrt(g(t)) - T_M(t)| by its value at the midpoint
    # plus (half-width) * sup |d'(t)|, using interval enclosures of d'.
    Umax = Fraction(3, 2)
    Msub = 150
    ratio_sq_max = None
    eps_sqrt = Fraction(0)
    for idx in range(Msub):
        lo = Umax * idx / Msub
        hi = Umax * (idx + 1) / Msub
        x = (lo, hi)
        mid = (lo + hi) / 2
        half = (hi - lo) / 2

        pAB = poly_interval(coeffs[("A", "B")], x)
        pBA = poly_interval(coeffs[("B", "A")], x)
        hAB_int = (pAB[0] - eps_H, pAB[1] + eps_H)
        hBA_int = (pBA[0] - eps_H, pBA[1] + eps_H)
        if hAB_int[0] <= 0:
            raise AssertionError("H_AB enclosure touched zero")
        local_ratio_sq = hBA_int[1] / hAB_int[0]
        if ratio_sq_max is None or local_ratio_sq > ratio_sq_max:
            ratio_sq_max = local_ratio_sq
        g_int = imul(hAB_int, hBA_int)
        if g_int[0] <= 0:
            raise AssertionError("H_AB*H_BA enclosure touched zero")
        sq_lo = sqrt_interval(g_int[0])[0]
        sq_hi = sqrt_interval(g_int[1])[1]
        sqrt_g_int = (sq_lo, sq_hi)

        # Derivative intervals of H entries over x.
        dpAB = poly_interval(deriv_coeffs[("A", "B")], x)
        dpBA = poly_interval(deriv_coeffs[("B", "A")], x)
        dhAB_int = (dpAB[0] - eps_dH, dpAB[1] + eps_dH)
        dhBA_int = (dpBA[0] - eps_dH, dpBA[1] + eps_dH)
        gp_int = iadd(
            imul(dhAB_int, hBA_int),
            imul(hAB_int, dhBA_int),
        )
        # d/dt sqrt(g) = g'/(2 sqrt(g))
        sqrt_g_prime_int = idiv_pos(
            gp_int,
            (2 * sqrt_g_int[0], 2 * sqrt_g_int[1]),
        )
        TM_prime_int = poly_interval(deriv_coeffs[("M", "AB")], x)
        dprime_int = isub(sqrt_g_prime_int, TM_prime_int)
        max_dprime = max(abs(dprime_int[0]), abs(dprime_int[1]))

        # Midpoint discrepancy between sqrt(g(mid)) and T_M(mid).
        pAB_mid = poly_point(coeffs[("A", "B")], mid)
        pBA_mid = poly_point(coeffs[("B", "A")], mid)
        g_mid = (
            (pAB_mid - eps_H) * (pBA_mid - eps_H),
            (pAB_mid + eps_H) * (pBA_mid + eps_H),
        )
        sqrt_mid_lo = sqrt_interval(g_mid[0])[0]
        sqrt_mid_hi = sqrt_interval(g_mid[1])[1]
        TM_mid = poly_point(coeffs[("M", "AB")], mid)
        d0 = max(
            abs(sqrt_mid_lo - TM_mid),
            abs(sqrt_mid_hi - TM_mid),
        )
        err_interval = d0 + half * max_dprime
        if err_interval > eps_sqrt:
            eps_sqrt = err_interval

    # Kernel bound: M_AB(t) <= K_AB H_AB(t) on [0,3/2].
    assert ratio_sq_max is not None
    K_AB = sqrt_interval(ratio_sq_max)[1]
    sqrt2_upper = Fraction(1415, 1000)  # 1.415 > sqrt(2)
    C_F = max(Fraction(2), 2 * sqrt2_upper * K_AB)

    # Time supports for phi_0 = 1_[0,T], phi_1 = 1_[T,2T], T = 3/4.
    T = Fraction(1, 2)
    supports = [(Fraction(0), T), (T, 2 * T)]
    area = T * T
    ports = ["A", "B"]

    def entry_label(p: int, q: int):
        if p == q:
            return (ports[p], ports[p]), eps_H
        return ("M", "AB"), eps_sqrt

    # Exact Taylor integrals and rigorous interval enclosures of G.
    G = [[None for _ in range(4)] for _ in range(4)]
    Gmid = [[Fraction(0) for _ in range(4)] for _ in range(4)]
    for pi in range(2):
        l1, u1 = supports[pi]
        for pj in range(2):
            l2, u2 = supports[pj]
            for a_idx in range(2):
                for b_idx in range(2):
                    key, err = entry_label(a_idx, b_idx)
                    cfs = coeffs[key]
                    poly_int = sum(
                        (
                            cfs[k] * rect_int(k, l1, u1, l2, u2)
                            for k in range(N + 1)
                        ),
                        Fraction(0),
                    )
                    err_rect = area * err
                    row = pi * 2 + a_idx
                    col = pj * 2 + b_idx
                    G[row][col] = (poly_int - err_rect, poly_int + err_rect)
                    Gmid[row][col] = poly_int

    # Rational test vector approximating the negative eigenvector.
    v = [
        Fraction(543, 1000),
        Fraction(119, 1000),
        Fraction(-326, 1000),
        Fraction(-765, 1000),
    ]
    q_int = (Fraction(0), Fraction(0))
    for i in range(4):
        for j in range(4):
            q_int = iadd(q_int, iscale(G[i][j], v[i] * v[j]))
    assert q_int[1] < 0
    vnorm2 = sum(x * x for x in v)
    mu0 = -q_int[1] / vnorm2
    assert mu0 > 0

    # Exact stationary distribution of the canonical hidden CTMC at p1.
    W = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    edges = [
        (0, 1, k_rate),
        (1, 4, a),
        (1, 3, b),
        (3, 4, c),
        (4, 0, d),
        (1, 2, e_rate),
        (2, 0, g_rate),
    ]
    for i, j, rate in edges:
        W[i][j] += rate
        W[j][i] += rho * rate
    for i in range(5):
        W[i][i] = -sum(W[i][j] for j in range(5) if j != i)
    Mw = sp.Matrix(
        [[sp.Rational(x.numerator, x.denominator) for x in row] for row in W]
    )
    ns = Mw.T.nullspace()[0]
    pi_sym = [sp.Rational(x) for x in ns]
    tot = sum(pi_sym)
    pi_sym = [sp.simplify(x / tot) for x in pi_sym]
    pi = [Fraction(int(x.p), int(x.q)) for x in pi_sym]
    # mapping: label 0=B(state0), 1=A(state1), 2=C(state2), 3=D(state3,4)
    J_AD = pi[1] * (a + b)  # A -> D
    J_BD = pi[0] * (W[0][3] + W[0][4])  # B -> D
    assert J_AD > 0 and J_BD > 0
    J_min = min(J_AD, J_BD)

    # ||G - G_n||_F <= T * C_F * (R_AA + R_AB + R_BB)
    # and sigma_cond >= J_min * (R_AA + R_AB + R_BB).
    lower_bound = J_min * mu0 / (T * C_F)
    clean_bound = Fraction(8, 100_000)  # 8e-5, conservative
    assert lower_bound > clean_bound > 0

    result = {
        "description": (
            "Explicit noncanonical two-port quantitative bound at "
            "(a,b,c,d,rho)=(1,1,1,2,1/4), k=e=g=1, via matrix-valued "
            "positive-time moment obstruction."
        ),
        "parameters": {
            "a": fstr(a), "b": fstr(b), "c": fstr(c), "d": fstr(d),
            "rho": fstr(rho), "k": fstr(k_rate),
            "e": fstr(e_rate), "g": fstr(g_rate),
        },
        "test_functions": {
            "phi0": "[0,1/2]", "phi1": "[1/2,1]", "T": fstr(T),
        },
        "taylor": {
            "order": N,
            "eps_H": fstr(eps_H), "eps_H_float": float(eps_H),
            "eps_sqrt": fstr(eps_sqrt), "eps_sqrt_float": float(eps_sqrt),
            "K_AB_upper": fstr(K_AB), "K_AB_upper_float": float(K_AB),
            "C_F": fstr(C_F), "C_F_float": float(C_F),
        },
        "rayleigh": {
            "vector": [fstr(x) for x in v],
            "q_interval": [fstr(q_int[0]), fstr(q_int[1])],
            "mu0": fstr(mu0), "mu0_float": float(mu0),
        },
        "fluxes": {
            "J_AD": fstr(J_AD), "J_BD": fstr(J_BD),
            "J_min": fstr(J_min), "J_min_float": float(J_min),
        },
        "sigma_cond_lower_bound_exact": fstr(lower_bound),
        "sigma_cond_lower_bound_float": float(lower_bound),
        "clean_lower_bound": fstr(clean_bound),
        "clean_lower_bound_float": float(clean_bound),
        "proved_positive": bool(lower_bound > clean_bound > 0),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(
        json.dumps(
            {
                "out": str(OUT),
                "eps_H": float(eps_H),
                "eps_sqrt": float(eps_sqrt),
                "mu0": float(mu0),
                "J_min": float(J_min),
                "C_F": float(C_F),
                "sigma_cond_lower_bound": float(lower_bound),
                "clean_lower_bound": float(clean_bound),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()

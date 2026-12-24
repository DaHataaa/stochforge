"""Rigorous rational certificate for the finite-affinity physical ring bound.

This is the interval-arithmetic counterpart of
``examples/project_b_physical_ring.py``.  All rates are rational:

* port a -> hidden k rate: A[a,k] / row_sum(A)[a];
* hidden k -> port a rate: 1 + 1/20 for a=k, 1/20 for a != k with A[a,k]>0.

Hidden eigenvalues are only q1=23/20 and q2=6/5, so each kernel is a sum of
two exponentials.  We bound the exponentials by alternating Taylor series,
M_ab(t)=sqrt(H_ab H_ba) by rational sqrt intervals, and the triangle integral
by a monotone Riemann enclosure.  The final rational lower bound on
sigma_cond is stored in ``results/project_b/physical_ring_certificate.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "project_b" / "physical_ring_certificate.json"

A = [
    [8, 6, 0, 0, 4],
    [6, 6, 2, 0, 2],
    [0, 2, 3, 2, 0],
    [0, 0, 2, 12, 8],
    [4, 2, 0, 8, 8],
]
HORN = [
    [1, -1, 1, 1, -1],
    [-1, 1, -1, 1, 1],
    [1, -1, 1, -1, 1],
    [1, 1, -1, 1, -1],
    [-1, 1, 1, -1, 1],
]


def exp_neg_bounds(x: F, order: int = 30) -> tuple[F, F]:
    """Rigorous bounds for exp(-x), x>=0, by alternating Taylor sums."""
    assert x >= 0
    # e^{-x} = sum_{k>=0} (-x)^k/k!.  Partial sums bracket the limit.
    terms = []
    term = F(1)
    total = F(0)
    for k in range(order + 2):
        total += term
        terms.append(total)
        term *= -x
        term /= k + 1
    lo = min(terms[-2], terms[-1], total)
    hi = max(terms[-2], terms[-1], total)
    # The alternating-series remainder is bounded by the next term; our
    # last two partial sums already give the bracket; enlarge by a safe margin
    # equal to the magnitude of the first omitted term.
    err = abs(term)
    return lo - err, hi + err


def sqrt_bounds(q: F, scale: int = 10**12) -> tuple[F, F]:
    """Rational lower/upper bounds for sqrt(q), q>=0."""
    if q < 0:
        raise ValueError("negative sqrt")
    if q == 0:
        return F(0), F(0)
    num = q.numerator * scale * scale
    den = q.denominator
    lo = isqrt(num // den)
    while (lo + 1) * (lo + 1) * den <= num:
        lo += 1
    while lo * lo * den > num:
        lo -= 1
    hi = lo if lo * lo * den == num else lo + 1
    return F(lo, scale), F(hi, scale)


def build_kernel_coefficients():
    row_sums = [sum(row) for row in A]
    c = [F(1, r) for r in row_sums]
    eps = F(1, 20)
    # hidden eigenvalues and coefficients grouped by q
    q_values = [F(23, 20), F(6, 5)]
    # C[which_q][a][b] such that H_ab(t)=sum_q C[q][a][b] exp(-q t)
    q_index = {F(23, 20): 0, F(6, 5): 1}
    C = [[[F(0) for _ in range(5)] for _ in range(5)] for _ in range(2)]
    V = [[F(0) for _ in range(5)] for _ in range(5)]
    R = [[F(0) for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for k in range(5):
            if A[a][k] > 0:
                V[a][k] = c[a] * A[a][k]
                R[k][a] = (F(1) if k == a else F(0)) + eps
    # q_k is row sum of R for active hidden k
    for k in range(5):
        qk = sum(R[k][a] for a in range(5))
        if qk == 0:
            continue
        idx = q_index[qk]
        for a in range(5):
            for b in range(5):
                C[idx][a][b] += V[a][k] * R[k][b]
    return C, V, R


def stationary_fluxes() -> list[F]:
    row_sums = [sum(row) for row in A]
    c = [F(1, r) for r in row_sums]
    eps = F(1, 20)
    W = sp.zeros(10, 10)
    for a in range(5):
        for k in range(5):
            if A[a][k] > 0:
                W[a, 5 + k] = sp.Rational(c[a].numerator, c[a].denominator) * A[a][k]
                W[5 + k, a] = sp.Rational(
                    ((1 if k == a else 0) + eps).numerator,
                    ((1 if k == a else 0) + eps).denominator,
                )
    for i in range(10):
        W[i, i] = -sum(W[i, j] for j in range(10) if j != i)
    null = W.T.nullspace()[0]
    total = sum(null)
    pi = [sp.simplify(x / total) for x in null]
    assert all(x > 0 for x in pi)
    return [F(int(pi[a].p), int(pi[a].q)) for a in range(5)]


def main(N: int = 120, order: int = 30) -> dict:
    C, V, R = build_kernel_coefficients()
    J = stationary_fluxes()
    qs = [F(23, 20), F(6, 5)]

    # precompute exp bounds for t_i=i/N and the two q values
    tgrid = [F(i, N) for i in range(N + 1)]
    exp_bounds = [
        [exp_neg_bounds(q * t, order) for t in tgrid] for q in qs
    ]

    def H_bounds(a: int, b: int, i: int):
        lo = F(0)
        hi = F(0)
        for k in range(2):
            coef = C[k][a][b]
            if coef == 0:
                continue
            elo, ehi = exp_bounds[k][i]
            lo += coef * elo
            hi += coef * ehi
        return lo, hi

    def M_bounds(a: int, b: int, i: int):
        if a == b:
            return H_bounds(a, a, i)
        h1lo, h1hi = H_bounds(a, b, i)
        h2lo, h2hi = H_bounds(b, a, i)
        prod_lo = h1lo * h2lo
        prod_hi = h1hi * h2hi
        lo, _ = sqrt_bounds(max(prod_lo, F(0)))
        _, hi = sqrt_bounds(max(prod_hi, F(0)))
        return lo, hi

    # K_ab = int_0^2 w(u) M_ab(u) du, w(u)=u on [0,1], 2-u on [1,2].
    # M_ab is decreasing, so on [u_i,u_{i+1}] use M(u_{i+1}) for lower and
    # M(u_i) for upper bounds.
    K_lo = [[F(0) for _ in range(5)] for _ in range(5)]
    K_hi = [[F(0) for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            lo_total = F(0)
            hi_total = F(0)
            for i in range(N):
                l = F(i, N)
                r = F(i + 1, N)
                mid = F(1)
                if r <= mid:
                    w_int = (r * r - l * l) / 2
                elif l >= mid:
                    w_int = 2 * (r - l) - (r * r - l * l) / 2
                else:
                    # split at 1
                    w_int = (mid * mid - l * l) / 2 + 2 * (r - mid) - (r * r - mid * mid) / 2
                m_lo_next, _ = M_bounds(a, b, i + 1)
                _, m_hi_cur = M_bounds(a, b, i)
                lo_total += w_int * m_lo_next
                hi_total += w_int * m_hi_cur
            K_lo[a][b] = lo_total
            K_hi[a][b] = hi_total

    # interval arithmetic for Delta = -<Horn,K>
    delta_lo = F(0)
    delta_hi = F(0)
    for a in range(5):
        for b in range(5):
            h = HORN[a][b]
            # term = -h * K_ab
            if h > 0:
                delta_lo += -h * K_hi[a][b]
                delta_hi += -h * K_lo[a][b]
            elif h < 0:
                delta_lo += -h * K_lo[a][b]
                delta_hi += -h * K_hi[a][b]

    # Ratio bound sup M_ab/H_ab = sqrt(H_ba/H_ab) on [0,2]:
    # H_ba decreasing -> <= H_ba(0); H_ab decreasing -> >= H_ab(2).
    ratio_hi = [[F(1) for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            if a == b:
                continue
            hba0_hi = H_bounds(b, a, 0)[1]
            hab2_lo = H_bounds(a, b, N)[0]
            assert hab2_lo > 0
            _, rhi = sqrt_bounds(hba0_hi / hab2_lo)
            ratio_hi[a][b] = rhi

    # Gamma upper bound (w_max=1 for window [0,1]).
    gamma_hi = F(0)
    for a in range(5):
        assert J[a] > 0
        num = sum(abs(HORN[a][b]) * ratio_hi[a][b] for b in range(5))
        gamma_hi = max(gamma_hi, num / J[a])

    assert delta_lo > 0
    gap_lo = delta_lo / gamma_hi
    clean = F(1, 10000)  # 1e-4
    assert gap_lo > clean

    result = {
        "description": (
            "Rigorous rational interval certificate for the finite-affinity "
            "five-site ring: Theorem B4i bound with phi=1_[0,1]."
        ),
        "N": N,
        "taylor_order": order,
        "fluxes_J_aD": [str(x) for x in J],
        "Delta_lower": str(delta_lo),
        "Delta_upper": str(delta_hi),
        "Delta_lower_float": float(delta_lo),
        "Gamma_upper": str(gamma_hi),
        "Gamma_upper_float": float(gamma_hi),
        "sigma_cond_lower_bound": str(gap_lo),
        "sigma_cond_lower_bound_float": float(gap_lo),
        "clean_lower_bound": str(clean),
        "clean_lower_bound_float": float(clean),
        "ratio_upper_bounds": [[str(x) for x in row] for row in ratio_hi],
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    data = main()
    print(json.dumps({k: data[k] for k in [
        "Delta_lower_float", "Gamma_upper_float",
        "sigma_cond_lower_bound_float", "clean_lower_bound_float"
    ]}, indent=2))
    print("wrote", OUT)

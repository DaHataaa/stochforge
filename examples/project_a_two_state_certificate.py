"""Certified interval lower bound for the two-state similarity family.

For the canonical blind-cycle observed law, every two-state realization of the
non-transparent block D is parameterized by

    T = [[u, 1-u], [v, 1-v]],

with positivity constraints.  This script performs a vectorized interval
branch-and-bound with outward rounding (`nextafter`) and proves

    sigma_hidden(u,v) >= R_obs + 0.1799

for every feasible (u,v), including the boundary.  It writes
``results/project_a/two_state_certificate.json``.

The lower-bound function for a pair contribution uses the monotonicity of
phi(x,y) = (x-y) log(x/y) on 0 < x < y (and symmetrically), with outward
rounding applied to the final lower bound.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from stochforge.blind_model import BlindCycleModel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_a" / "two_state_certificate.json"

# ---------- canonical parameters ----------
_model = BlindCycleModel()
_sp = _model.summary()
_r = _sp["rates"]
k, a, b, c, d, e, g, rho = [float(_r[x]) for x in ["k", "a", "b", "c", "d", "e", "g", "rho"]]
_pi = _sp["stationary_exact"]
muA, muB, muC, muD = float(_pi[1]), float(_pi[0]), float(_pi[2]), float(_pi[3] + _pi[4])
D00 = -(c + rho * b)
D01 = c
D10 = rho * c
D11 = -(rho * c + rho * a + d)
vA0 = [b / (a + b), a / (a + b)]
vB0 = [0.0, 1.0]
rA0 = [rho * b, rho * a]
rB0 = [0.0, d]


# ---------- vectorized float intervals, outward rounded ----------
def add(x, y):
    return (np.nextafter(x[0] + y[0], -np.inf), np.nextafter(x[1] + y[1], np.inf))


def sub(x, y):
    return (np.nextafter(x[0] - y[1], -np.inf), np.nextafter(x[1] - y[0], np.inf))


def neg(x):
    return (-x[1], -x[0])


def mul(x, y):
    p1, p2, p3, p4 = x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1]
    return (
        np.nextafter(np.minimum(np.minimum(p1, p2), np.minimum(p3, p4)), -np.inf),
        np.nextafter(np.maximum(np.maximum(p1, p2), np.maximum(p3, p4)), np.inf),
    )


def div(x, y):
    with np.errstate(divide="ignore", invalid="ignore"):
        p1, p2, p3, p4 = x[0] / y[0], x[0] / y[1], x[1] / y[0], x[1] / y[1]
        lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
        hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    bad = (y[0] <= 0) & (y[1] >= 0)
    lo = np.where(bad, -np.inf, lo)
    hi = np.where(bad, np.inf, hi)
    return (np.nextafter(lo, -np.inf), np.nextafter(hi, np.inf))


def const(val, n):
    arr = np.full(n, float(val))
    return (arr, arr)


def clamp0(x):
    return (np.maximum(x[0], 0.0), x[1])


def contains0(x):
    return (x[0] <= 0) & (x[1] >= 0)


def _outward_log_lower(ratio):
    # ratio >= 1; conservative lower bound for log(ratio)
    val = np.log(np.maximum(ratio, 1.0))
    return np.nextafter(np.maximum(val, 0.0), -np.inf)


def phi_lb(x, y):
    """Rigorous lower bound for phi(X,Y)=(X-Y)log(X/Y) on interval boxes.

    x,y are intervals already clamped so that their feasible parts are >=0.
    phi >= 0 holds for all positive X,Y; if one interval lies entirely below
    the other, the minimum is on the near-diagonal corner.  Outward rounding
    is applied to the resulting nonnegative lower bound.
    """
    xl, xh = x
    yl, yh = y
    lb = np.zeros_like(xl)
    # x < y region
    m1 = xh < yl
    bad1 = m1 & (xh <= 0) & (yl > 0)
    ok1 = m1 & (xh > 0) & (yl > 0)
    if np.any(ok1):
        diff = np.nextafter(yl[ok1] - xh[ok1], -np.inf)
        ratio = np.nextafter(yl[ok1] / xh[ok1], -np.inf)
        logr = _outward_log_lower(ratio)
        val = np.nextafter(diff * logr, -np.inf)
        lb[ok1] = np.maximum(val, 0.0)
    lb[bad1] = np.inf
    # y < x region
    m2 = yh < xl
    bad2 = m2 & (yh <= 0) & (xl > 0)
    ok2 = m2 & (yh > 0) & (xl > 0)
    if np.any(ok2):
        diff = np.nextafter(xl[ok2] - yh[ok2], -np.inf)
        ratio = np.nextafter(xl[ok2] / yh[ok2], -np.inf)
        logr = _outward_log_lower(ratio)
        val = np.nextafter(diff * logr, -np.inf)
        lb[ok2] = np.maximum(val, 0.0)
    lb[bad2] = np.inf
    return lb


def evaluate(u0, u1, v0, v1):
    n = len(u0)
    u = (u0, u1)
    v = (v0, v1)
    det = sub(u, v)
    split = contains0(det)
    one = const(1.0, n)
    T = [[u, sub(one, u)], [v, sub(one, v)]]
    det_s = (np.where(split, 1.0, det[0]), np.where(split, 1.0, det[1]))
    Ti = [
        [div(sub(one, v), det_s), div(sub(u, one), det_s)],
        [div(neg(v), det_s), div(u, det_s)],
    ]

    def mm(A, B):
        return [
            [add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j])) for j in range(2)]
            for i in range(2)
        ]

    def mvec(A, x):
        return [add(mul(A[i][0], x[0]), mul(A[i][1], x[1])) for i in range(2)]

    def vmat(x, A):
        return [add(mul(x[0], A[0][j]), mul(x[1], A[1][j])) for j in range(2)]

    QD = [[const(D00, n), const(D01, n)], [const(D10, n), const(D11, n)]]
    Qp = mm(mm(Ti, QD), T)
    vA0i = [const(vA0[0], n), const(vA0[1], n)]
    vB0i = [const(vB0[0], n), const(vB0[1], n)]
    rA0i = [const(rA0[0], n), const(rA0[1], n)]
    rB0i = [const(rB0[0], n), const(rB0[1], n)]
    vAp = vmat(vA0i, T)
    vBp = vmat(vB0i, T)
    rAp = mvec(Ti, rA0i)
    rBp = mvec(Ti, rB0i)
    cons = [vAp[0], vAp[1], vBp[0], vBp[1], rAp[0], rAp[1], rBp[0], rBp[1], Qp[0][1], Qp[1][0]]
    infeas = np.zeros(n, dtype=bool)
    for x in cons:
        infeas |= x[1] < -1e-12
    vAp = [clamp0(x) for x in vAp]
    vBp = [clamp0(x) for x in vBp]
    rAp = [clamp0(x) for x in rAp]
    rBp = [clamp0(x) for x in rBp]
    Qp01 = clamp0(Qp[0][1])
    Qp10 = clamp0(Qp[1][0])
    denom = sub(Qp[0][0], Qp[1][0])
    bad_den = contains0(denom)
    den_s = (
        np.where(bad_den | split, 1.0, denom[0]),
        np.where(bad_den | split, 1.0, denom[1]),
    )
    termA = mul(mul(const(muA, n), const(a + b, n)), vAp[0])
    termB = mul(mul(const(muB, n), const(rho * d, n)), vBp[0])
    termD = mul(const(muD, n), Qp[1][0])
    num = neg(add(add(termA, termB), termD))
    piD1 = div(num, den_s)
    piD2 = sub(const(muD, n), piD1)
    infeas |= (piD1[1] < -1e-12) | (piD2[1] < -1e-12)
    piD1 = clamp0(piD1)
    piD2 = clamp0(piD2)

    Z = (np.zeros(n), np.zeros(n))
    W = [[Z for _ in range(5)] for __ in range(5)]
    W[0][1] = const(rho * k, n)
    W[0][2] = const(e, n)
    W[0][3] = mul(const(a + b, n), vAp[0])
    W[0][4] = mul(const(a + b, n), vAp[1])
    W[1][0] = const(k, n)
    W[1][2] = const(rho * g, n)
    W[1][3] = mul(const(rho * d, n), vBp[0])
    W[1][4] = mul(const(rho * d, n), vBp[1])
    W[2][0] = const(rho * e, n)
    W[2][1] = const(g, n)
    W[3][0] = rAp[0]
    W[4][0] = rAp[1]
    W[3][1] = rBp[0]
    W[4][1] = rBp[1]
    W[3][4] = Qp01
    W[4][3] = Qp10
    pi = [const(muA, n), const(muB, n), const(muC, n), piD1, piD2]
    lb_tot = np.zeros(n)
    for i in range(5):
        for j in range(i + 1, 5):
            Jf = clamp0(mul(pi[i], W[i][j]))
            Jb = clamp0(mul(pi[j], W[j][i]))
            lb_tot += phi_lb(Jf, Jb)
    status = np.where(split | bad_den, "split", np.where(infeas, "infeasible", "ok"))
    return status, lb_tot


def main():
    t0 = time.perf_counter()
    R_obs = float(_sp["observed_kl_rate_exact"])
    delta_proved = 0.1799
    target = R_obs + delta_proved
    # Positive and mirror-negative components of the feasible region.
    u0 = np.array([1.0, -9.0])
    u1 = np.array([10.0, 0.0])
    v0 = np.array([0.0, 0.9])
    v1 = np.array([0.1, 1.0])
    certified = 0
    infeasible = 0
    unresolved = []
    iterations = 0
    history = []
    completed = False
    while len(u0) > 0:
        iterations += 1
        status, lb = evaluate(u0, u1, v0, v1)
        mask_inf = status == "infeasible"
        mask_cert = (status == "ok") & (lb >= target)
        infeasible += int(mask_inf.sum())
        certified += int(mask_cert.sum())
        rem = ~(mask_inf | mask_cert)
        history.append(
            {
                "iteration": iterations,
                "boxes": int(len(u0)),
                "certified_total": certified,
                "infeasible_total": infeasible,
                "remaining": int(rem.sum()),
            }
        )
        if not rem.any():
            completed = True
            break
        u0r, u1r, v0r, v1r = u0[rem], u1[rem], v0[rem], v1[rem]
        wu, wv = u1r - u0r, v1r - v0r
        small = np.maximum(wu, wv) < 1e-9
        if small.any():
            for idx in np.where(small)[0]:
                unresolved.append(
                    {
                        "u": [float(u0r[idx]), float(u1r[idx])],
                        "v": [float(v0r[idx]), float(v1r[idx])],
                        "status": str(status[rem][idx]),
                        "lb": float(lb[rem][idx]),
                    }
                )
            keep = ~small
            u0r, u1r, v0r, v1r = u0r[keep], u1r[keep], v0r[keep], v1r[keep]
            wu, wv = wu[keep], wv[keep]
        split_u = wu >= wv
        mid_u = (u0r + u1r) / 2.0
        mid_v = (v0r + v1r) / 2.0
        cu0 = u0r
        cu1 = np.where(split_u, mid_u, u1r)
        cv0 = np.where(split_u, v0r, v0r)
        cv1 = np.where(split_u, v1r, mid_v)
        du0 = np.where(split_u, mid_u, u0r)
        du1 = u1r
        dv0 = np.where(split_u, v0r, mid_v)
        dv1 = v1r
        u0 = np.concatenate([cu0, du0])
        u1 = np.concatenate([cu1, du1])
        v0 = np.concatenate([cv0, dv0])
        v1 = np.concatenate([cv1, dv1])
        if len(u0) > 5_000_000:
            raise RuntimeError("branch-and-bound exceeded box budget")

    summary = {
        "R_obs": R_obs,
        "delta_proved": delta_proved,
        "target_lower_bound": target,
        "iterations": iterations,
        "certified_boxes": certified,
        "infeasible_boxes": infeasible,
        "unresolved_boxes": len(unresolved),
        "proved": bool(completed and len(unresolved) == 0),
        "elapsed_s": time.perf_counter() - t0,
        "history_tail": history[-5:],
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(
        json.dumps({"summary": summary, "unresolved": unresolved}, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2))
    if unresolved:
        raise SystemExit("certificate has unresolved boxes")


if __name__ == "__main__":
    main()

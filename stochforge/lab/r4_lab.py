"""Workbench for the four-port threshold question (Conjecture B4o).

The module keeps the original two-mode diagnostic in
:mod:`stochforge.lab.diagnostics` and adds:

* exact Horn principal-minor analysis of a candidate moment matrix K;
* evaluation of arbitrary finite spectral models
  ``M(t) = sum_k exp(-lambda_k t) Sigma_k`` with PSD ``Sigma_k`` and dense
  verification of entrywise nonnegativity;
* a structured random search over multi-mode rank-one spectral models;
* a clean numerical interface for testing proposed B4o witnesses.

No numerical routine here claims a proof; a negative Horn inner product on a
valid entrywise-nonnegative spectral model would be a certified non-CP
counterexample, while a nonnegative scan is only evidence.
"""

from __future__ import annotations

import itertools
import json
import time
from typing import Any

import numpy as np

from stochforge.project_b_inference import HORN_5
from stochforge.lab.platform import _jsonable


def horn_principal_analysis(K: np.ndarray, tol: float = 1e-9) -> dict[str, Any]:
    """Check all 5x5 principal Horn functionals of a symmetric matrix K."""
    A = np.asarray(K, dtype=float)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("K must be square")
    if A.shape[0] < 5:
        raise ValueError("K must have order at least 5")
    A = 0.5 * (A + A.T)
    n = A.shape[0]
    eig = np.linalg.eigvalsh(A)
    best = None
    negative = []
    for idx in itertools.combinations(range(n), 5):
        sub = A[np.ix_(idx, idx)]
        raw = float(np.sum(HORN_5 * sub))
        trace = float(np.trace(sub))
        normalized = raw / trace if trace > 0 else raw
        item = {
            "subset": list(idx),
            "value": raw,
            "normalized": normalized,
            "min_entry": float(np.min(sub)),
            "min_eigenvalue": float(np.linalg.eigvalsh(sub)[0]),
        }
        if best is None or raw < best["value"]:
            best = item
        if raw < -float(tol):
            negative.append(item)
    negative.sort(key=lambda x: x["value"])
    return {
        "order": n,
        "n_subsets_checked": int(len(list(itertools.combinations(range(n), 5)))),
        "min_entry": float(np.min(A)),
        "min_eigenvalue": float(eig[0]),
        "psd": bool(eig[0] >= -1e-9),
        "entrywise_nonnegative": bool(np.min(A) >= -1e-9),
        "best_horn": best,
        "negative_witness": bool(negative),
        "n_negative_witnesses": len(negative),
        "negative_witnesses": negative[:8],
    }


def load_r4_counterexample_certificate(name: str = "b4o_r4_counterexample") -> dict[str, Any]:
    """Load the exact rational four-port counterexample artifact."""
    from pathlib import Path

    root = Path(__file__).resolve().parents[2]
    candidates = [
        root / "results" / "project_b" / f"{name}.json",
        Path(__file__).resolve().parent / "data" / f"{name}.json",
    ]
    for path in candidates:
        if path.exists():
            return json.loads(path.read_text(encoding="utf-8"))
    raise FileNotFoundError(f"counterexample artifact not found: {name}")


def verify_r4_counterexample() -> dict[str, Any]:
    """Recompute the key exact rational invariants of Proposition B4u."""
    from fractions import Fraction as F

    data = load_r4_counterexample_certificate()
    K = [[F(x) for x in row] for row in data["K"]]
    H = [
        [F(1), F(-1), F(1), F(1), F(-1)],
        [F(-1), F(1), F(-1), F(1), F(1)],
        [F(1), F(-1), F(1), F(-1), F(1)],
        [F(1), F(1), F(-1), F(1), F(-1)],
        [F(-1), F(1), F(1), F(-1), F(1)],
    ]
    horn = sum(H[i][j] * K[i][j] for i in range(5) for j in range(5))
    min_entry = min(x for row in K for x in row)
    Q = [[F(x) for x in row] for row in data["Q"]]
    R = [[F(x) for x in row] for row in data["R"]]
    compat = [sum(Q[i]) + sum(R[i]) for i in range(len(Q))]
    Vn = [[F(x) for x in row] for row in data["V_normalized"]]
    row_sums = [sum(row) for row in Vn]
    verified = (
        horn == F(-93, 2000)
        and min_entry == F(1, 1000)
        and all(x == 0 for x in compat)
        and all(x == 1 for x in row_sums)
        and all(Q[i][j] >= 0 for i in range(len(Q)) for j in range(len(Q)) if i != j)
    )
    return {
        "verified": bool(verified),
        "horn_C0_K": str(horn),
        "min_entry_K": str(min_entry),
        "Q1_plus_R1_zero": bool(all(x == 0 for x in compat)),
        "V_normalized_row_sums_one": bool(all(x == 1 for x in row_sums)),
        "statement": data.get("statement", ""),
        "conclusion": data.get("conclusion", ""),
        "artifact": data,
    }


def verify_r3_counterexample() -> dict[str, Any]:
    """Recompute exact rational invariants of the three-port counterexample."""
    from fractions import Fraction as F

    data = load_r4_counterexample_certificate("b4o_r3_counterexample")
    K = [[F(x) for x in row] for row in data["K"]]
    idx = tuple(data["horn_witness_indices"])
    H = [
        [F(1), F(-1), F(1), F(1), F(-1)],
        [F(-1), F(1), F(-1), F(1), F(1)],
        [F(1), F(-1), F(1), F(-1), F(1)],
        [F(1), F(1), F(-1), F(1), F(-1)],
        [F(-1), F(1), F(1), F(-1), F(1)],
    ]
    horn = sum(
        H[a][b] * K[idx[a]][idx[b]] for a in range(5) for b in range(5)
    )
    min_entry = min(x for row in K for x in row)
    Q = [[F(x) for x in row] for row in data["Q"]]
    R = [[F(x) for x in row] for row in data["R"]]
    compat = [sum(Q[i]) + sum(R[i]) for i in range(len(Q))]
    Vn = [[F(x) for x in row] for row in data["V_normalized"]]
    row_sums = [sum(row) for row in Vn]
    verified = (
        horn == F(-7, 250)
        and min_entry == F(1, 1000)
        and all(x == 0 for x in compat)
        and all(x == 1 for x in row_sums)
        and all(Q[i][j] >= 0 for i in range(len(Q)) for j in range(len(Q)) if i != j)
    )
    return {
        "verified": bool(verified),
        "horn_C0_K": str(horn),
        "min_entry_K": str(min_entry),
        "Q1_plus_R1_zero": bool(all(x == 0 for x in compat)),
        "V_normalized_row_sums_one": bool(all(x == 1 for x in row_sums)),
        "statement": data.get("statement", ""),
        "conclusion": data.get("conclusion", ""),
        "artifact": data,
    }


def verify_r2_counterexample() -> dict[str, Any]:
    """Recompute the key exact rational invariants of Proposition B4z."""
    from fractions import Fraction as F

    data = load_r4_counterexample_certificate("b4w_r2_counterexample")
    K = [[F(x) for x in row] for row in data["K"]]
    C = [[F(x) for x in row] for row in data["C_shift"]]
    w = [(int(a), int(b)) for a, b in data["w_vectors"]]
    y = [F(a * b) for a, b in w]
    disc = y[1] * y[1] - 4 * y[0] * y[2]
    edges = [(int(i), int(j)) for i, j in data["C_edges"]]
    n = 8
    triangle_free = True
    for tri in itertools.combinations(range(n), 3):
        if all((min(a, b), max(a, b)) in edges for a, b in itertools.combinations(tri, 2)):
            triangle_free = False
            break
    total = sum(C[i][j] * K[i][j] for i in range(n) for j in range(n))
    trace = sum(K[i][i] for i in range(n))
    min_entry = min(x for row in K for x in row)
    verified = (
        disc == F(-487816704256)
        and disc < 0
        and triangle_free
        and all(K[i][j] > 0 for i in range(n) for j in range(n))
        and total == F(-3627109816, 59049)
        and total < 0
        and trace > 0
        and min_entry == F(159939584, 19683)
    )
    return {
        "verified": bool(verified),
        "witness_C_shift_K": str(total),
        "witness_normalized": str(total / trace),
        "min_entry_K": str(min_entry),
        "offdiag_discriminant": str(disc),
        "C_triangle_free": bool(triangle_free),
        "statement": data.get("statement", ""),
        "conclusion": data.get("conclusion", ""),
        "artifact": data,
    }


def threshold_status() -> dict[str, Any]:
    """Summary of the current port-threshold status and available certificates."""
    return {
        "minimal_port_threshold_range": [2, 2],
        "minimal_port_threshold": 2,
        "open_ports": [],
        "proved_failure_ports": [2, 3, 4, 5],
        "automatic_ports": [1],
        "open_conjecture": None,
        "B4w_status": "refuted by B4z",
        "counterexamples": {
            "r=2": "B4z: exact rational, <C_shift,K>=-3627109816/59049, three rank-one atoms and four test measures",
            "r=3": "B4v: exact rational, <C0,K>=-7/250, valid 6-state phase-type realization",
            "r=5": "B4d/B4f/B4h; Cor B4l direct sums for r>=5",
            "r=4": "B4u: exact rational, <C0,K>=-93/2000, valid 8-state phase-type realization",
        },
        "certificates": {
            "r=2": "verify_r2_counterexample",
            "r=3": "verify_r3_counterexample",
            "r=4": "verify_r4_counterexample",
        },
        "proved_partial_for_B4w": (
            "Proposition B4x: r=2 with at most two spectral rates (arbitrary-rank "
            "PSD atoms) always satisfies the multi-time CP condition. "
            "Proposition B4y: r=2 holds when every sign-indefinite atom is faster "
            "than every entrywise-nonnegative atom. Both are superseded by the "
            "exact counterexample B4z in the interleaved pattern."
        ),
        "evidence_for_B4w": (
            "B4w is refuted by Proposition B4z; the earlier random-CM SDP scans "
            "remained positive because they did not include the interleaved "
            "three-atom/four-test construction."
        ),
    }


def cm_log_convexity_check(
    lambdas: list[float] | np.ndarray,
    values: list[float] | np.ndarray,
    tol: float = 1e-7,
) -> dict[str, Any]:
    """Necessary log-convexity check for a completely monotone value sequence.

    If ``v(lambda) = int exp(-lambda s) mu(ds)`` with a nonnegative measure
    ``mu``, then ``log v(lambda)`` is convex.  We check the slopes
    ``(log v_{k+1} - log v_k)/(lambda_{k+1} - lambda_k)`` are nondecreasing.
    Zero values are treated as boundary values: a zero followed by a larger
    lambda is allowed only if all later values are zero; otherwise the record
    is flagged non-CM.
    """
    lam = np.asarray(lambdas, dtype=float)
    val = np.asarray(values, dtype=float)
    if lam.ndim != 1 or val.ndim != 1 or lam.size != val.size or lam.size < 2:
        raise ValueError("lambdas and values must be 1D arrays of equal length >= 2")
    if np.any(~np.isfinite(lam)) or np.any(lam <= 0) or np.any(np.diff(lam) <= 0):
        raise ValueError("lambdas must be strictly increasing and positive")
    if np.any(~np.isfinite(val)) or np.any(val < 0):
        raise ValueError("values must be finite and nonnegative")
    slopes: list[float | None] = []
    zero_flag = False
    for k in range(lam.size - 1):
        v0, v1 = float(val[k]), float(val[k + 1])
        if v1 == 0.0:
            if v0 == 0.0:
                slopes.append(0.0)
            else:
                slopes.append(None)  # boundary drop to zero
            zero_flag = True
        elif v0 == 0.0:
            return {
                "lambdas": lam.tolist(),
                "values": val.tolist(),
                "slopes": slopes,
                "log_convex": False,
                "max_violation": float("inf"),
                "reason": "positive value after a zero value",
            }
        else:
            if zero_flag:
                return {
                    "lambdas": lam.tolist(),
                    "values": val.tolist(),
                    "slopes": slopes,
                    "log_convex": False,
                    "max_violation": float("inf"),
                    "reason": "positive value after a zero value",
                }
            slopes.append(float((np.log(v1) - np.log(v0)) / (lam[k + 1] - lam[k])))
    finite_slopes = [s for s in slopes if s is not None]
    max_violation = 0.0
    for a, b in zip(finite_slopes, finite_slopes[1:]):
        if a - b > max_violation:
            max_violation = a - b
    # A boundary drop to zero corresponds to slope -infinity and cannot be
    # followed by a finite slope while preserving convexity.
    boundary_violation = any(
        slopes[k] is None and any(s is not None for s in slopes[k + 1 :])
        for k in range(len(slopes))
    )
    ok = (max_violation <= tol) and not boundary_violation
    return {
        "lambdas": lam.tolist(),
        "values": val.tolist(),
        "slopes": slopes,
        "log_convex": bool(ok),
        "max_violation": float(max_violation),
        "boundary_violation": bool(boundary_violation),
    }


def evaluate_spectral_values(
    atoms: list[dict[str, Any]],
    test_values: list[list[float]] | np.ndarray,
    *,
    n_states: int = 4,
    n_time_check: int = 1200,
    tol: float = 1e-8,
) -> dict[str, Any]:
    """Evaluate explicit spectral atoms with explicit test-function values.

    ``test_values`` has shape ``(m+1, n_atoms)`` and gives ``a_i(lambda_k)``.
    The routine checks nonnegativity, log-convexity in ``lambda`` for each test
    index, dense ``M(t)>=0``, and copositive witnesses on the resulting K.
    """
    if not atoms:
        raise ValueError("at least one spectral atom is required")
    order = np.argsort([float(atom["lambda"]) for atom in atoms])
    sorted_atoms = [atoms[int(k)] for k in order]
    vals = np.asarray(test_values, dtype=float)
    if vals.ndim != 2 or vals.shape[1] != len(sorted_atoms):
        raise ValueError("test_values must have shape (m+1, n_atoms)")
    if np.any(vals < -1e-12):
        raise ValueError("test_values must be nonnegative")
    vals = vals[:, order]
    lams = np.array([float(atom["lambda"]) for atom in sorted_atoms], dtype=float)
    if np.any(lams <= 0) or np.any(np.diff(lams) <= 0):
        raise ValueError("atom lambdas must be distinct and positive")
    mats = [_atom_matrix(atom, int(n_states)) for atom in sorted_atoms]
    cm_checks = [
        cm_log_convexity_check(lams, vals[row], tol=tol)
        for row in range(vals.shape[0])
    ]
    # Build M and verify dense nonnegativity.
    def M(t: float) -> np.ndarray:
        out = np.zeros((int(n_states), int(n_states)), dtype=float)
        for lam, S in zip(lams, mats):
            out += np.exp(-lam * float(t)) * S
        return out

    t_max = max(20.0 / float(np.min(lams)), 20.0)
    grid = np.unique(np.concatenate(([0.0], np.geomspace(1e-5, t_max, int(n_time_check)))))
    min_entry = 1e9
    worst_t = 0.0
    for t in grid:
        mt = M(float(t))
        mn = float(np.min(mt))
        if mn < min_entry:
            min_entry = mn
            worst_t = float(t)
    slowest = [S for lam, S in zip(lams, mats) if abs(lam - float(np.min(lams))) <= 1e-12]
    tail_min = float(np.min(sum(slowest, np.zeros((int(n_states), int(n_states))))))
    m = vals.shape[0]
    K = np.zeros((m * n_states, m * n_states), dtype=float)
    for i in range(m):
        for j in range(m):
            blk = sum(vals[i, k] * vals[j, k] * mats[k] for k in range(len(mats)))
            K[i * n_states : (i + 1) * n_states, j * n_states : (j + 1) * n_states] = blk
    horn = horn_principal_analysis(K, tol=tol)
    witnesses = copositive_witness_analysis(K, tol=tol)
    cm_feasible = all(chk["log_convex"] for chk in cm_checks)
    return _jsonable(
        {
            "n_states": int(n_states),
            "n_atoms": len(sorted_atoms),
            "n_tests": int(m),
            "lambdas": lams,
            "cm_checks": cm_checks,
            "cm_log_convex": bool(cm_feasible),
            "entrywise_min_on_grid": min_entry,
            "worst_time": worst_t,
            "entrywise_nonnegative_on_grid": bool(min_entry >= -tol),
            "asymptotic_tail_min_entry": tail_min,
            "asymptotic_nonnegative": bool(tail_min >= -tol),
            "K": K,
            "horn": horn,
            "copositive_witnesses": witnesses,
            "counterexample_certificate": bool(
                cm_feasible
                and min_entry >= -tol
                and tail_min >= -tol
                and witnesses["negative_witness"]
                and horn["entrywise_nonnegative"]
                and horn["psd"]
            ),
        }
    )


def cycle_copositive_witness(n: int) -> np.ndarray:
    """C_n = J_n - 2 A(C_n): diag 1, -1 on cycle edges, +1 elsewhere.

    For every triangle-free graph, including all cycles C_n with n >= 4,
    the same bipartite/clique-number argument gives x^T C_n x >= 0 for x >= 0.
    """
    if n < 4:
        raise ValueError("cycle witness requires at least 4 vertices")
    C = np.ones((n, n), dtype=float)
    np.fill_diagonal(C, 1.0)
    for i in range(n):
        j = (i + 1) % n
        C[i, j] = C[j, i] = -1.0
    return C


def copositive_witness_analysis(
    K: np.ndarray,
    tol: float = 1e-9,
    cycle_lengths: tuple[int, ...] = (5, 6, 7, 8),
) -> dict[str, Any]:
    """Check Horn principal minors and cycle copositive witnesses."""
    A = np.asarray(K, dtype=float)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("K must be square")
    A = 0.5 * (A + A.T)
    n = A.shape[0]
    horn = horn_principal_analysis(A, tol=tol)
    cycle_results = []
    best_cycle = None
    negative_cycles = []
    for length in cycle_lengths:
        if length > n:
            continue
        Cn = cycle_copositive_witness(int(length))
        for idx in itertools.combinations(range(n), int(length)):
            sub = A[np.ix_(idx, idx)]
            raw = float(np.sum(Cn * sub))
            trace = float(np.trace(sub))
            normalized = raw / trace if trace > 0 else raw
            item = {
                "cycle_length": int(length),
                "subset": list(idx),
                "value": raw,
                "normalized": normalized,
            }
            cycle_results.append(item)
            if best_cycle is None or raw < best_cycle["value"]:
                best_cycle = item
            if raw < -float(tol):
                negative_cycles.append(item)
    negative_cycles.sort(key=lambda x: x["value"])
    return {
        "horn_negative": bool(horn["negative_witness"]),
        "horn_best": horn["best_horn"],
        "cycle_best": best_cycle,
        "cycle_negative_witness": bool(negative_cycles),
        "cycle_negative_examples": negative_cycles[:8],
        "n_cycle_functionals_checked": len(cycle_results),
        "negative_witness": bool(horn["negative_witness"] or negative_cycles),
    }


def _atom_matrix(atom: dict[str, Any], n: int) -> np.ndarray:
    if "matrix" in atom:
        S = np.asarray(atom["matrix"], dtype=float)
        if S.shape != (n, n):
            raise ValueError(f"atom matrix must have shape {(n, n)}")
        if not np.allclose(S, S.T, atol=1e-10):
            raise ValueError("atom matrix must be symmetric")
    elif "v" in atom:
        v = np.asarray(atom["v"], dtype=float)
        if v.shape != (n,):
            raise ValueError("atom vector v has wrong length")
        S = np.outer(v, v)
    else:
        raise ValueError("each atom needs 'matrix' or 'v'")
    vals = np.linalg.eigvalsh(S)
    if vals[0] < -1e-8 * max(1.0, float(np.max(np.abs(vals)))):
        raise ValueError(f"atom matrix must be PSD (min eig {vals[0]})")
    return S


def evaluate_spectral_model(
    atoms: list[dict[str, Any]],
    *,
    test_times: tuple[float, float] = (0.0, 1.0),
    n_states: int = 4,
    n_time_check: int = 1500,
    tol: float = 1e-8,
) -> dict[str, Any]:
    """Build M(t), check nonnegativity on a dense grid and analyse K."""
    if not atoms:
        raise ValueError("at least one spectral atom is required")
    if len(test_times) != 2:
        raise ValueError("test_times must contain exactly two nonnegative times")
    t0, t1 = float(test_times[0]), float(test_times[1])
    if t0 < 0 or t1 < 0:
        raise ValueError("test times must be nonnegative")
    parsed = []
    for atom in atoms:
        lam = float(atom["lambda"])
        if not np.isfinite(lam) or lam <= 0.0:
            raise ValueError("all decay rates lambda must be strictly positive")
        S = _atom_matrix(atom, int(n_states))
        parsed.append((lam, S))
    lams = np.array([x[0] for x in parsed], dtype=float)
    mats = [x[1] for x in parsed]

    def M(t: float) -> np.ndarray:
        out = np.zeros((int(n_states), int(n_states)), dtype=float)
        for lam, S in parsed:
            out += np.exp(-lam * float(t)) * S
        return out

    t_max = max(20.0 / float(np.min(lams)), 20.0)
    grid = np.unique(np.concatenate(([0.0], np.geomspace(1e-5, t_max, int(n_time_check)))))
    min_entry = float("inf")
    worst_t = 0.0
    neg_count = 0
    for t in grid:
        mt = M(float(t))
        mn = float(np.min(mt))
        if mn < min_entry:
            min_entry = mn
            worst_t = float(t)
        if mn < -tol:
            neg_count += 1
    # Asymptotic tail is governed by the smallest decay rate.
    slowest = [(lam, S) for lam, S in parsed if abs(lam - float(np.min(lams))) <= 1e-12]
    tail_matrix = sum((S for _, S in slowest), np.zeros((int(n_states), int(n_states))))
    asymptotic_min = float(np.min(tail_matrix))

    K = np.block([[M(t0 + t0), M(t0 + t1)], [M(t1 + t0), M(t1 + t1)]])
    analysis = horn_principal_analysis(K, tol=tol)
    witnesses = copositive_witness_analysis(K, tol=tol)
    return _jsonable(
        {
            "n_states": int(n_states),
            "n_atoms": len(parsed),
            "lambdas": lams,
            "test_times": [t0, t1],
            "entrywise_min_on_grid": min_entry,
            "worst_time": worst_t,
            "negative_grid_points": neg_count,
            "entrywise_nonnegative_on_grid": bool(neg_count == 0),
            "asymptotic_tail_min_entry": asymptotic_min,
            "asymptotic_nonnegative": bool(asymptotic_min >= -tol),
            "M0": M(t0 + t0),
            "M_t1": M(t0 + t1),
            "M_2t1": M(t1 + t1),
            "K": K,
            "horn": analysis,
            "copositive_witnesses": witnesses,
            "counterexample_certificate": bool(
                neg_count == 0
                and asymptotic_min >= -tol
                and witnesses["negative_witness"]
                and analysis["entrywise_nonnegative"]
                and analysis["psd"]
            ),
        }
    )


def scan_r4_spectral(
    n_trials: int = 100,
    seed: int = 0,
    atoms_count: int = 3,
    n_states: int = 4,
) -> dict[str, Any]:
    """Structured scan over 3+ rank-one spectral atoms with M(t)>=0 check."""
    rng = np.random.default_rng(int(seed))
    atoms_count = max(3, int(atoms_count))
    n_states = int(n_states)
    best = float("inf")
    best_trial = -1
    valid = 0
    found = None
    t0 = time.time()
    for trial in range(int(n_trials)):
        lams = np.sort(np.exp(rng.uniform(np.log(0.1), np.log(8.0), size=atoms_count)))[::-1]
        # slowest mode must give an entrywise nonnegative tail
        v0 = np.abs(rng.normal(size=n_states)) + 0.05
        atoms = [{"lambda": float(lams[0]), "v": v0.tolist()}]
        for k in range(1, atoms_count):
            vk = rng.normal(size=n_states) * rng.uniform(0.1, 1.5)
            atoms.append({"lambda": float(lams[k]), "v": vk.tolist()})
        t1 = float(rng.uniform(0.05, 2.0))
        try:
            result = evaluate_spectral_model(
                atoms,
                test_times=(0.0, t1),
                n_states=n_states,
                n_time_check=600,
            )
        except Exception:
            continue
        if not result["entrywise_nonnegative_on_grid"] or not result["asymptotic_nonnegative"]:
            continue
        valid += 1
        val = result["horn"]["best_horn"]["normalized"]
        if val < best:
            best = val
            best_trial = trial
        if result["counterexample_certificate"]:
            found = {"trial": trial, "atoms": atoms, "test_times": [0.0, t1], **result}
            break
    return _jsonable(
        {
            "n_trials": int(n_trials),
            "seed": int(seed),
            "atoms_count": atoms_count,
            "n_states": n_states,
            "n_valid": valid,
            "best_normalized_horn": best if best < float("inf") else None,
            "best_trial": best_trial,
            "counterexample_found": found is not None,
            "candidate": found,
            "elapsed_seconds": time.time() - t0,
            "note": (
                "Structured multi-mode scan with dense M(t)>=0 verification; "
                "a negative Horn witness on a valid model is a non-CP certificate."
            ),
        }
    )


__all__ = [
    "cm_log_convexity_check",
    "copositive_witness_analysis",
    "cycle_copositive_witness",
    "evaluate_spectral_model",
    "evaluate_spectral_values",
    "horn_principal_analysis",
    "load_r4_counterexample_certificate",
    "scan_r4_spectral",
    "threshold_status",
    "verify_r3_counterexample",
    "verify_r4_counterexample",
]

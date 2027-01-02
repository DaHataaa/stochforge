"""WP1: projected quantum kernels and multi-time CP moment scans.

For a Lindblad generator ``model``, two entry states ``states[a]`` and two
exit POVM effects ``effects[b]``, the projected block kernel is
``H_ab(t) = Tr[effects[b] * exp(t L)(states[a])]``.  The symmetrized active
kernel is ``M_aa = H_aa`` and ``M_ab = sqrt(H_ab H_ba)`` for ``a != b``.
Sampling ``M`` at strictly positive test times probes the boundary-support
version (Theorem B1b) of the multi-time CP moment obstruction.
"""

from __future__ import annotations

import itertools
import json
import math
import random
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np

from .linalg import random_unitary
from .lindblad import LindbladModel
from .obstructions import cp_screen, moment_matrix_from_kernel


def projected_kernel(
    model: LindbladModel,
    states: Sequence[np.ndarray],
    effects: Sequence[np.ndarray],
    t: float,
) -> np.ndarray:
    """Return H_ab(t) = Tr(E_b exp(tL)(rho_a)) for two or more ports."""
    r = len(states)
    if len(effects) != r:
        raise ValueError("states and effects must have the same length")
    out = np.zeros((r, r), dtype=float)
    for a, rho_a in enumerate(states):
        evolved = model.propagate(rho_a, float(t))
        for b, effect in enumerate(effects):
            out[a, b] = float(np.real(np.trace(effect @ evolved)))
    return out


def symmetrized_kernel_from_h(h: np.ndarray) -> np.ndarray:
    h = np.asarray(h, dtype=float)
    if h.ndim != 2 or h.shape[0] != h.shape[1]:
        raise ValueError("H must be a square matrix")
    r = h.shape[0]
    out = np.zeros((r, r), dtype=float)
    for a in range(r):
        out[a, a] = max(float(h[a, a]), 0.0)
        for b in range(a + 1, r):
            val = math.sqrt(max(float(h[a, b] * h[b, a]), 0.0))
            out[a, b] = out[b, a] = val
    return out


def projected_symmetric_kernel(
    model: LindbladModel,
    states: Sequence[np.ndarray],
    effects: Sequence[np.ndarray],
    t: float,
) -> np.ndarray:
    return symmetrized_kernel_from_h(projected_kernel(model, states, effects, t))


def random_triangle_free_witness(order: int, rng: random.Random) -> np.ndarray:
    """Return C = J - 2 A(G) for a random maximal triangle-free graph."""
    pairs = list(itertools.combinations(range(order), 2))
    rng.shuffle(pairs)
    adj = [set() for _ in range(order)]
    c = np.ones((order, order), dtype=float)
    for u, v in pairs:
        if adj[u] & adj[v]:
            continue
        adj[u].add(v)
        adj[v].add(u)
        c[u, v] = c[v, u] = -1.0
    return c


def b4z_witness() -> np.ndarray | None:
    root = Path(__file__).resolve().parents[2]
    path = root / "results" / "project_b" / "b4w_r2_counterexample.json"
    if not path.exists():
        return None
    data = json.loads(path.read_text(encoding="utf-8"))
    from fractions import Fraction

    return np.array([[float(Fraction(x)) for x in row] for row in data["C_shift"]], dtype=float)


def witness_bank(order: int = 8, n_random: int = 120, seed: int = 123, include_b4z: bool = True) -> list[tuple[str, np.ndarray]]:
    from stochforge.project_b_inference import HORN_5

    witnesses: list[tuple[str, np.ndarray]] = []
    for idx in itertools.combinations(range(order), 5):
        c = np.zeros((order, order), dtype=float)
        c[np.ix_(idx, idx)] = HORN_5
        witnesses.append((f"Horn{idx}", c))
    rng = random.Random(seed)
    while sum(1 for name, _ in witnesses if name.startswith("randTF")) < n_random:
        c = random_triangle_free_witness(order, rng)
        if np.linalg.eigvalsh(c)[0] < -1e-8:
            witnesses.append((f"randTF{len(witnesses)}", c))
    if include_b4z and order == 8:
        c = b4z_witness()
        if c is not None and c.shape == (order, order):
            witnesses.append(("B4z_C_shift", c))
    return witnesses


def witness_tensor(witnesses: Sequence[tuple[str, np.ndarray]]) -> np.ndarray:
    if not witnesses:
        raise ValueError("witness list is empty")
    return np.stack([np.asarray(c, dtype=float) for _, c in witnesses], axis=0)


def scan_witnesses_batch(
    matrices: Sequence[np.ndarray],
    witnesses: Sequence[tuple[str, np.ndarray]],
) -> dict[str, Any]:
    """Vectorized witness scan over a batch of square matrices."""
    names = [name for name, _ in witnesses]
    tensor = witness_tensor(witnesses)
    if not matrices:
        return {"best_value": None, "best_name": None, "best_index": None, "values": None, "negative_count": 0}
    mats = np.stack([np.asarray(k, dtype=float) for k in matrices], axis=0)
    traces = np.trace(mats, axis1=1, axis2=2)
    values = np.einsum("wij,nij->nw", tensor, mats, optimize=True)
    values = values / np.where(np.abs(traces) > 1e-15, traces, 1.0)[:, None]
    best_per_matrix = np.argmin(values, axis=1)
    best_values = values[np.arange(values.shape[0]), best_per_matrix]
    best_index = int(np.argmin(best_values))
    negative_count = int(np.sum(np.min(values, axis=1) < 0.0))
    return {
        "best_value": float(best_values[best_index]),
        "best_name": names[int(best_per_matrix[best_index])],
        "best_index": best_index,
        "best_per_matrix": best_per_matrix.tolist(),
        "best_values": best_values.tolist(),
        "values": values,
        "negative_count": negative_count,
        "names": names,
    }


def scan_witnesses(matrix: np.ndarray, witnesses: Sequence[tuple[str, np.ndarray]]) -> tuple[float, str]:
    trace = float(np.trace(matrix))
    best_value = float("inf")
    best_name = ""
    for name, c in witnesses:
        value = float(np.sum(c * matrix)) / trace if trace > 0 else float(np.sum(c * matrix))
        if value < best_value:
            best_value, best_name = value, name
    return best_value, best_name


def _random_model(rng: np.random.Generator, dim: int) -> LindbladModel:
    u = random_unitary(dim, rng)
    h = u @ np.diag(rng.uniform(-1.0, 1.0, dim)) @ u.conj().T
    n_jumps = int(rng.integers(1, 4))
    jumps = []
    for _ in range(n_jumps):
        a = rng.normal(size=(dim, dim)) + 1.0j * rng.normal(size=(dim, dim))
        jumps.append(a @ a.conj().T)
    rates = rng.uniform(0.1, 2.0, size=n_jumps)
    return LindbladModel(h, jumps, rates)


def _random_basis_projectors(rng: np.random.Generator, dim: int) -> tuple[list[np.ndarray], list[np.ndarray]]:
    # Orthogonal rank-1 ports in a random basis, plus a POVM-like non-orthogonal
    # variant.  The two states are the rank-1 projectors (trace 1); the effects
    # are either the same projectors (orthogonal) or a two-outcome POVM.
    u = random_unitary(dim, rng)
    p0 = np.outer(u[:, 0], u[:, 0].conj())
    p1 = np.outer(u[:, 1], u[:, 1].conj())
    states = [p0, p1]
    if rng.random() < 0.5:
        effects = [p0, p1]
    else:
        # non-orthogonal effects with E0 + E1 = I
        theta = float(rng.uniform(0.15, 0.85))
        v = random_unitary(dim, rng)
        e0 = v @ np.diag([theta, 1.0 - theta] + [0.0] * (dim - 2)) @ v.conj().T
        e1 = np.eye(dim, dtype=complex) - e0
        effects = [e0, e1]
    return states, effects


def run_projected_kernel_scan(
    n_trials: int = 300,
    dims: Sequence[int] = (2, 3, 4),
    times: Sequence[float] = (0.5, 1.5, 2.5, 3.5),
    seed: int = 2027,
    n_witnesses: int = 120,
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    witnesses = witness_bank(8, n_random=n_witnesses, seed=seed + 1)
    times = tuple(float(t) for t in times)
    stats = {"dn": 0, "not_psd": 0, "negative_entry": 0, "total": 0, "negative_witness": 0}
    best: dict[str, Any] | None = None
    for trial in range(int(n_trials)):
        dim = int(rng.choice(list(dims)))
        model = _random_model(rng, dim)
        states, effects = _random_basis_projectors(rng, dim)
        kernel = lambda t: projected_symmetric_kernel(model, states, effects, t)
        k = moment_matrix_from_kernel(kernel, times)
        stats["total"] += 1
        screen = cp_screen(k)
        if not screen["psd"]:
            stats["not_psd"] += 1
            continue
        if not screen["entrywise_nonnegative"]:
            stats["negative_entry"] += 1
            continue
        stats["dn"] += 1
        value, name = scan_witnesses(k, witnesses)
        record = {
            "trial": trial,
            "dim": dim,
            "best_witness": name,
            "best_normalized_value": value,
            "trace": float(np.trace(k)),
            "min_entry": float(np.min(k)),
            "horn_min_normalized": screen["horn_scores"][0]["normalized"] if screen["horn_scores"] else None,
            "status": screen["status"],
        }
        if value < -1e-8:
            stats["negative_witness"] += 1
        if best is None or value < best["best_normalized_value"]:
            best = record
            print("WP1 best", record, flush=True)
    payload = {
        "description": "WP1 projected quantum-kernel multi-time CP moment scan",
        "n_trials": int(n_trials),
        "dims": [int(d) for d in dims],
        "times": list(times),
        "n_witnesses": len(witnesses),
        "stats": stats,
        "best": best,
        "hypothesis_H1a_found": bool(stats["negative_witness"] > 0),
    }
    return payload


def run_projected_kernel_scan_batch(
    n_trials: int = 1000,
    dims: Sequence[int] = (2, 3, 4),
    times: Sequence[float] = (0.5, 1.5, 2.5, 3.5),
    seed: int = 2027,
    n_witnesses: int = 3000,
) -> dict[str, Any]:
    """Same random kernel scan with a vectorized large witness bank."""
    rng = np.random.default_rng(seed)
    witnesses = witness_bank(8, n_random=n_witnesses, seed=seed + 1)
    times = tuple(float(t) for t in times)
    stats = {"dn": 0, "not_psd": 0, "negative_entry": 0, "total": 0, "negative_witness": 0}
    matrices: list[np.ndarray] = []
    meta: list[dict[str, Any]] = []
    for trial in range(int(n_trials)):
        dim = int(rng.choice(list(dims)))
        model = _random_model(rng, dim)
        states, effects = _random_basis_projectors(rng, dim)
        kernel = lambda t: projected_symmetric_kernel(model, states, effects, t)
        k = moment_matrix_from_kernel(kernel, times)
        stats["total"] += 1
        screen = cp_screen(k)
        if not screen["psd"]:
            stats["not_psd"] += 1
            continue
        if not screen["entrywise_nonnegative"]:
            stats["negative_entry"] += 1
            continue
        stats["dn"] += 1
        matrices.append(k)
        meta.append({
            "trial": trial,
            "dim": dim,
            "trace": float(np.trace(k)),
            "min_entry": float(np.min(k)),
            "horn_min_normalized": screen["horn_scores"][0]["normalized"] if screen["horn_scores"] else None,
        })
    scan = scan_witnesses_batch(matrices, witnesses)
    best = None
    if scan["best_index"] is not None:
        record = dict(meta[scan["best_index"]])
        record["best_witness"] = scan["best_name"]
        record["best_normalized_value"] = scan["best_value"]
        record["status"] = "open_screen"
        best = record
    stats["negative_witness"] = int(scan["negative_count"])
    return {
        "description": "WP1 projected quantum-kernel scan with vectorized large copositive witness bank",
        "n_trials": int(n_trials),
        "dims": [int(d) for d in dims],
        "times": list(times),
        "n_witnesses": len(witnesses),
        "stats": stats,
        "best": best,
        "hypothesis_H1a_found": bool(stats["negative_witness"] > 0),
    }

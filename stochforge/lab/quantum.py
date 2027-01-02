"""Local quantum-computing artifact summaries for the StochForge lab server.

Only reads JSON artifacts already committed under ``results/quantum/``.
No network access is used; missing artifacts are reported explicitly.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
QUANTUM_DIR = ROOT / "results" / "quantum"

ARTIFACT_FILES: dict[str, str] = {
    "quantum_benchmark": "quantum_benchmark.json",
    "process_moment_scan": "process_moment_scan.json",
    "process_moment_scan_large": "process_moment_scan_large.json",
    "process_moment_scan_bigbank": "process_moment_scan_bigbank.json",
    "process_moment_optimize": "process_moment_optimize.json",
    "process_moment_optimize_dim2": "process_moment_optimize_dim2.json",
    "qec_benchmarks": "qec_benchmarks.json",
    "qiskit_crosscheck": "qiskit_crosscheck.json",
    "thermo_benchmarks": "thermo_benchmarks.json",
    "tomography_robustness": "tomography_robustness.json",
    "nonmarkov_qec": "nonmarkov_qec.json",
    "circuit_level_surface_code": "circuit_level_surface_code.json",
    "correlated_nonmarkov_qec": "correlated_nonmarkov_qec.json",
    "thermal_bridge": "thermal_bridge.json",
    "qutrit_tomography": "qutrit_tomography.json",
    "circuit_level_idle": "circuit_level_idle.json",
}


def _highlights(name: str, data: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    if name == "quantum_benchmark":
        return (
            {
                "qiskit_available": data.get("qiskit", {}).get("available"),
                "channels": len(data.get("channels", [])),
                "five_qubit_code_dimension": data.get("five_qubit_code", {}).get("code_dimension"),
            },
            {},
        )
    if name in ("process_moment_scan", "process_moment_scan_large", "process_moment_scan_bigbank"):
        stats = data.get("stats", {})
        best = data.get("best") or {}
        return (
            {
                "n_trials": data.get("n_trials"),
                "dims": data.get("dims"),
                "doubly_nonnegative": stats.get("dn"),
                "negative_witnesses": stats.get("negative_witness"),
                "best_normalized_value": best.get("best_normalized_value"),
                "hypothesis_H1a_found": data.get("hypothesis_H1a_found"),
            },
            {"H1a_not_found": data.get("hypothesis_H1a_found") is False},
        )
    if name in ("process_moment_optimize", "process_moment_optimize_dim2"):
        best_feasible = data.get("best_feasible") or {}
        best_overall = data.get("best_overall") or {}
        return (
            {
                "n_restarts": data.get("n_restarts"),
                "maxiter": data.get("maxiter"),
                "popsize": data.get("popsize"),
                "found_negative_feasible_witness": data.get("found_negative_feasible_witness"),
                "best_feasible_witness_value": best_feasible.get("witness_value"),
                "best_feasible_witness_name": best_feasible.get("witness_name"),
                "best_overall_witness_value": best_overall.get("witness_value"),
            },
            {"optimization_completed": bool(data.get("best_overall") is not None)},
        )
    if name == "qec_benchmarks":
        five = data.get("five_qubit", [])
        surface = data.get("surface_code_d3", {})
        dep = [r for r in five if r.get("noise") == "depolarizing" and r.get("param") == 0.01]
        return (
            {
                "five_qubit_rows": len(five),
                "repetition3_rows": len(data.get("repetition3", [])),
                "five_qubit_depolarizing_0.01_fidelity": dep[0]["logical_entanglement_fidelity"] if dep else None,
                "surface_code_distance": surface.get("summary", {}).get("distance"),
                "surface_code_code_capacity_rows": len(surface.get("code_capacity", [])),
            },
            {
                "all_pauli_rows_consistent": data.get("all_pauli_rows_consistent"),
                "all_repetition_rows_consistent": data.get("all_repetition_rows_consistent"),
            },
        )
    if name == "qiskit_crosscheck":
        return (
            {
                "available": data.get("available"),
                "all_ok": data.get("all_ok"),
                "statevector_circuits": len(data.get("statevector_circuits", [])),
                "noisy_channels": len(data.get("noisy_channels", [])),
            },
            {"all_ok": data.get("all_ok") is True or data.get("available") is False},
        )
    if name == "thermo_benchmarks":
        qubit = data.get("thermal_qubit", {}).get("coherent", {}).get("records", [])
        row_t2 = next((r for r in qubit if abs(r.get("time", -1) - 2.0) < 1e-9), None)
        chain = data.get("thermal_chain_3level", {}).get("pure_coherent", {})
        fidelities = chain.get("gibbs_fidelities", [])
        return (
            {
                "qubit_coherent_visibility_t2": row_t2.get("visibility") if row_t2 else None,
                "chain_gibbs_fidelity_final": fidelities[-1] if fidelities else None,
                "qubit_gns_defect": data.get("detailed_balance_controls", {})
                .get("thermal_qubit", {})
                .get("gns_detailed_balance", {})
                .get("gns_defect_abs"),
            },
            dict(data.get("checks", {})),
        )
    if name == "tomography_robustness":
        dep = data.get("channels", {}).get("depolarizing_0.05", {}).get("shots", [])
        return (
            {
                "n_trials": data.get("n_trials"),
                "depolarizing_0.05_fidelity_low_shots": dep[0]["mean_process_fidelity"] if dep else None,
                "depolarizing_0.05_fidelity_high_shots": dep[-1]["mean_process_fidelity"] if dep else None,
            },
            dict(data.get("checks", {})),
        )
    if name == "nonmarkov_qec":
        return (
            {
                "cp_divisible": data.get("cp_divisible"),
                "blp_measure": data.get("blp", {}).get("blp_measure"),
                "switching_rate": data.get("switching_rate"),
                "coupling": data.get("coupling"),
            },
            dict(data.get("checks", {})),
        )
    if name == "circuit_level_surface_code":
        rows = data.get("rows", [])
        return (
            {
                "rounds": data.get("rounds"),
                "elementary_faults": data.get("fault_counts", {}).get("elementary_faults"),
                "p_max": rows[-1]["p"] if rows else None,
                "logical_error_rate_at_p_max": rows[-1]["logical_error_rate"] if rows else None,
                "leading_order_p_failure_coefficient": data.get("single_fault_stats", {}).get(
                    "leading_order_p_failure_coefficient"
                ),
            },
            dict(data.get("checks_status", {})),
        )
    if name == "correlated_nonmarkov_qec":
        rows = data.get("rows", [])
        return (
            {
                "switching_rate": data.get("switching_rate"),
                "coupling": data.get("coupling"),
                "repetition_fidelity_t4": next(
                    (r["repetition3_logical_fidelity"] for r in rows if abs(r["time"] - 4.0) < 1e-9), None
                ),
                "repetition_fidelity_t6": next(
                    (r["repetition3_logical_fidelity"] for r in rows if abs(r["time"] - 6.0) < 1e-9), None
                ),
            },
            dict(data.get("checks", {})),
        )
    if name == "thermal_bridge":
        rows = data.get("rows", [])
        return (
            {
                "betas": data.get("betas"),
                "drive_max": rows[-1]["drive"] if rows else None,
                "j_cold_at_drive_max": rows[-1]["j_cold_into_system"] if rows else None,
                "entropy_production_at_drive_max": rows[-1]["entropy_production_rate"] if rows else None,
            },
            dict(data.get("checks", {})),
        )
    if name == "circuit_level_idle":
        rows = data.get("rows", [])
        return (
            {
                "shots_per_point": data.get("shots_per_point"),
                "p_max": rows[-1]["p"] if rows else None,
                "idle_error_rate_at_p_max": rows[-1]["idle_logical_error_rate"] if rows else None,
                "no_idle_error_rate_at_p_max": rows[-1]["no_idle_logical_error_rate"] if rows else None,
                "idle_elementary_faults": data.get("single_fault_stats", {}).get("idle", {}).get("elementary_faults"),
            },
            dict(data.get("checks", {})),
        )
    if name == "qutrit_tomography":
        dep = data.get("channels", {}).get("depolarizing_0.2_3", {}).get("shots", [])
        return (
            {
                "dim": data.get("dim"),
                "n_trials": data.get("n_trials"),
                "depolarizing_0.2_fidelity_low_shots": dep[0]["mean_process_fidelity"] if dep else None,
                "depolarizing_0.2_fidelity_high_shots": dep[-1]["mean_process_fidelity"] if dep else None,
            },
            dict(data.get("checks", {})),
        )
    return ({}, {})


def quantum_summary(artifact_dir: Path | None = None) -> dict[str, Any]:
    base = QUANTUM_DIR if artifact_dir is None else Path(artifact_dir)
    from stochforge import __version__ as package_version

    artifacts: dict[str, Any] = {}
    all_checks: list[bool] = []
    any_available = False
    for name, filename in ARTIFACT_FILES.items():
        path = base / filename
        if not path.exists():
            artifacts[name] = {"available": False, "path": str(path), "highlights": {}, "checks": {}}
            continue
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except Exception as exc:
            artifacts[name] = {
                "available": False,
                "path": str(path),
                "error": f"{type(exc).__name__}: {exc}",
                "highlights": {},
                "checks": {},
            }
            continue
        any_available = True
        highlights, checks = _highlights(name, data)
        all_checks.extend(bool(v) for v in checks.values())
        artifacts[name] = {
            "available": True,
            "path": str(path),
            "highlights": highlights,
            "checks": checks,
        }
    return {
        "available": any_available,
        "package_version": package_version,
        "artifacts": artifacts,
        "checks_total": len(all_checks),
        "checks_passed": sum(1 for v in all_checks if v),
        "all_checks_true": bool(all_checks) and all(all_checks),
        "results_doc": "docs/QUANTUM_RESULTS.md",
        "plan_doc": "docs/QUANTUM_PLAN.md",
    }


def quantum_artifact(name: str, artifact_dir: Path | None = None) -> dict[str, Any]:
    if name not in ARTIFACT_FILES:
        raise KeyError(f"unknown quantum artifact: {name}")
    base = QUANTUM_DIR if artifact_dir is None else Path(artifact_dir)
    path = base / ARTIFACT_FILES[name]
    if not path.exists():
        raise FileNotFoundError(str(path))
    return json.loads(path.read_text(encoding="utf-8"))

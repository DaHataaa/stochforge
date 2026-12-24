"""Experiment Studio: workspaces, pipelines, network builder and export.

This module lets the desktop lab be used as a creative workbench, not only a
model viewer:

* build arbitrary CTMC generators from directed rates or reversible energies;
* compose multi-step experiments from platform, Project B and custom steps;
* run the pipeline, persist results and save/load named workspaces;
* export a reproducible standalone Python script.
"""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import numpy as np

from stochforge.lab import diagnostics
from stochforge.lab.observables import (
    evaluate_current_fluctuations,
    evaluate_dtmc,
    evaluate_first_passage,
)
from stochforge.lab.platform import (
    _jsonable,
    evaluate_custom_ctmc,
    evaluate_system,
    sweep_system,
)
from stochforge.markov import validate_generator
from stochforge.networks import reversible_generator

ROOT = Path(__file__).resolve().parents[2]


def _state_dir(env: str, fallback: str) -> Path:
    import os

    value = os.environ.get(env)
    return Path(value) if value else (ROOT / "results" / "lab" / fallback)


def workspaces_dir(directory: str | Path | None = None) -> Path:
    return Path(directory) if directory is not None else _state_dir("STOCHFORGE_LAB_WORKSPACES_DIR", "workspaces")


def experiments_dir(directory: str | Path | None = None) -> Path:
    return Path(directory) if directory is not None else _state_dir("STOCHFORGE_LAB_EXPERIMENTS_DIR", "experiments")


def _slug(text: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(text).strip())[:80].strip("_")
    return s or "workspace"


def _atomic_write(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(_jsonable(data), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def list_workspaces(directory: str | Path | None = None) -> list[dict[str, Any]]:
    base = workspaces_dir(directory)
    if not base.exists():
        return []
    out: list[dict[str, Any]] = []
    for path in sorted(base.glob("*.json"), key=lambda p: p.stat().st_mtime, reverse=True):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            continue
        definition = data.get("definition") if isinstance(data, dict) else None
        steps = definition.get("steps") if isinstance(definition, dict) else None
        out.append(
            {
                "id": path.stem,
                "name": data.get("name", path.stem),
                "description": data.get("description", ""),
                "saved_at": data.get("saved_at"),
                "n_steps": len(steps) if isinstance(steps, list) else 0,
                "path": str(path),
            }
        )
    return out


def save_workspace(
    name: str,
    definition: dict[str, Any],
    *,
    description: str = "",
    directory: str | Path | None = None,
) -> dict[str, Any]:
    if not isinstance(definition, dict) or not isinstance(definition.get("steps"), list):
        raise ValueError("workspace definition must contain a steps list")
    if not definition["steps"]:
        raise ValueError("workspace must contain at least one step")
    clean_name = str(name).strip()
    if not clean_name:
        raise ValueError("workspace name must be nonempty")
    base = workspaces_dir(directory)
    workspace_id = _slug(clean_name)
    record = {
        "id": workspace_id,
        "name": clean_name,
        "description": str(description or definition.get("description") or ""),
        "saved_at": time.time(),
        "definition": definition,
    }
    path = base / f"{workspace_id}.json"
    _atomic_write(path, record)
    return {
        "id": workspace_id,
        "name": clean_name,
        "description": record["description"],
        "saved_at": record["saved_at"],
        "n_steps": len(definition["steps"]),
        "path": str(path),
    }


def load_workspace(workspace_id: str, directory: str | Path | None = None) -> dict[str, Any]:
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", str(workspace_id)):
        raise ValueError("invalid workspace id")
    path = workspaces_dir(directory) / f"{workspace_id}.json"
    if not path.is_file():
        raise FileNotFoundError(f"workspace not found: {workspace_id}")
    return json.loads(path.read_text(encoding="utf-8"))


def delete_workspace(workspace_id: str, directory: str | Path | None = None) -> bool:
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", str(workspace_id)):
        raise ValueError("invalid workspace id")
    path = workspaces_dir(directory) / f"{workspace_id}.json"
    if path.exists():
        path.unlink()
        return True
    return False


def _parse_edges_text(text: str) -> list[tuple[int, int, float]]:
    edges: list[tuple[int, int, float]] = []
    for line in re.split(r"[\n;]+", str(text)):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        nums = re.findall(r"\d+(?:\.\d+)?(?:[eE][+-]?\d+)?", line)
        if len(nums) < 3:
            raise ValueError(f"edge line must contain: from to rate — got {line!r}")
        i = int(float(nums[0]))
        j = int(float(nums[1]))
        rate = float(nums[2])
        if i == j or rate < 0:
            raise ValueError(f"invalid edge: {line!r}")
        edges.append((i, j, rate))
    if not edges:
        raise ValueError("no edges supplied")
    return edges


def build_network(payload: dict[str, Any]) -> dict[str, Any]:
    """Build a JSON-ready CTMC model from rates or reversible energies.

    Accepted forms:
      * ``{"states": n, "edges_text": "0 1 1.5\\n1 2 2.0"}`` (directed rates);
      * ``{"states": n, "edges": [[0, 1, 1.5], ...]}``;
      * ``{"states": n, "undirected_edges": [[0,1],...], "energies": [...],
         "beta": 1.0, "kind": "metropolis", "base_rate": 1.0}``.
    Optional fields: ``labels``, ``mapping``, ``p_hot``, ``p_cold``, ``metric``.
    """
    if not isinstance(payload, dict):
        raise ValueError("network payload must be an object")
    raw_edges = payload.get("edges")
    if "edges_text" in payload and payload["edges_text"]:
        raw_edges = _parse_edges_text(payload["edges_text"])
    energies = payload.get("energies")
    undirected = payload.get("undirected_edges")
    if energies is not None:
        if undirected is None and "edges_text" in payload:
            edges_und = [(i, j) for i, j, _ in _parse_edges_text(payload["edges_text"])]
        else:
            edges_und = []
            for edge in undirected or raw_edges or []:
                if isinstance(edge, dict):
                    edges_und.append((int(edge["from"]), int(edge["to"])))
                else:
                    edges_und.append((int(edge[0]), int(edge[1])))
        n = len(energies)
        beta = float(payload.get("beta", 1.0))
        kind = str(payload.get("kind", "metropolis"))
        base_rate = float(payload.get("base_rate", 1.0))
        if not edges_und:
            raise ValueError("undirected_edges or edges are required together with energies")
        W = reversible_generator(
            edges_und,
            [float(x) for x in energies],
            beta,
            kind=kind,
            base_rate=base_rate,
        )
    else:
        triples: list[tuple[int, int, float]] = []
        for edge in raw_edges or []:
            if isinstance(edge, dict):
                triples.append(
                    (int(edge["from"]), int(edge["to"]), float(edge.get("rate", 1.0)))
                )
            else:
                if len(edge) < 3:
                    raise ValueError("edge triples must be [from, to, rate]")
                triples.append((int(edge[0]), int(edge[1]), float(edge[2])))
        if not triples:
            raise ValueError("edges or edges_text or energies must be supplied")
        n = payload.get("states")
        if n is None:
            n = max(max(i, j) for i, j, _ in triples) + 1
        n = int(n)
        if n < 2:
            raise ValueError("network needs at least two states")
        W = np.zeros((n, n), dtype=float)
        for i, j, rate in triples:
            if not (0 <= i < n and 0 <= j < n) or i == j or rate < 0:
                raise ValueError(f"invalid edge ({i}, {j}, {rate}) for {n} states")
            W[i, j] += rate
        np.fill_diagonal(W, -W.sum(axis=1))
        W = validate_generator(W)
    n = W.shape[0]
    labels = payload.get("labels")
    if labels is not None and len(labels) != n:
        raise ValueError("labels length must equal number of states")
    model: dict[str, Any] = {
        "name": str(payload.get("name", "Constructed CTMC network")),
        "description": str(payload.get("description", "Network built in Experiment Studio")),
        "W": W.tolist(),
        "labels": [str(x) for x in labels] if labels is not None else [str(i) for i in range(n)],
    }
    for key in ("mapping", "p_hot", "p_cold", "metric"):
        if payload.get(key) is not None:
            model[key] = payload[key]
    return _jsonable(model)


def evaluate_network(payload: dict[str, Any], **kwargs: Any) -> dict[str, Any]:
    model = build_network(payload)
    result = evaluate_custom_ctmc(model, **kwargs)
    result.setdefault("built_model", {})
    result["built_model"] = {
        "name": model["name"],
        "n_states": len(model["W"]),
        "W": model["W"],
        "labels": model.get("labels"),
        "mapping": model.get("mapping"),
    }
    return _jsonable(result)


def compare_systems(items: list[dict[str, Any]]) -> dict[str, Any]:
    """Evaluate and compare several systems side by side."""
    if not isinstance(items, list) or not items:
        raise ValueError("items must be a nonempty list")
    if len(items) > 20:
        raise ValueError("at most 20 comparison items are allowed")
    rows = []
    for index, item in enumerate(items):
        if not isinstance(item, dict):
            raise ValueError("each comparison item must be an object")
        label = str(item.get("label") or item.get("system") or f"item_{index}")
        if "W" in item or "model" in item:
            payload = item.get("model") or item
            result = evaluate_custom_ctmc(payload, include_relaxation=False)
            system_id = "custom_ctmc"
            params = {}
        else:
            system_id = str(item.get("system", "three_state_ring"))
            params = item.get("params") or {}
            result = evaluate_system(
                system_id,
                params,
                include_bounds=True,
                include_relaxation=False,
            )
        obs = result.get("observation") or {}
        cur = result.get("currents") or {}
        rows.append(
            {
                "label": label,
                "system": system_id,
                "parameters": result.get("parameters", params),
                "n_states": result.get("n_states"),
                "entropy_production": result.get("entropy_production"),
                "activity": result.get("activity"),
                "relaxation_gap": (result.get("spectral") or {}).get("relaxation_gap"),
                "observed_kl": obs.get("observed_kl_rate"),
                "observed_to_hidden": obs.get("observed_to_hidden_ratio"),
                "sigma_bound": cur.get("sigma_bound"),
                "strongly_lumpable": obs.get("strongly_lumpable"),
            }
        )
    return _jsonable({"rows": rows})


def _step_summary(step_type: str, result: dict[str, Any]) -> dict[str, Any]:
    if step_type in ("platform_evaluate", "custom_ctmc", "network_build"):
        obs = result.get("observation") or {}
        rel = result.get("relaxation") or {}
        cur = result.get("currents") or {}
        return {
            "n_states": result.get("n_states"),
            "entropy_production": result.get("entropy_production"),
            "activity": result.get("activity"),
            "relaxation_gap": (result.get("spectral") or {}).get("relaxation_gap"),
            "observed_kl": obs.get("observed_kl_rate"),
            "sigma_bound": cur.get("sigma_bound"),
            "has_mpemba": rel.get("has_mpemba"),
        }
    if step_type == "platform_sweep":
        return {"n_points": len(result.get("rows", [])), "parameter": result.get("parameter")}
    if step_type == "project_b_evaluate":
        exact = result.get("loewner_exact") or {}
        b4i = result.get("b4i") or {}
        return {
            "model": (result.get("model") or {}).get("id"),
            "min_eigenvalue_M0": result.get("min_eigenvalue_M0"),
            "Horn_M0": result.get("Horn_M0"),
            "loewner_status": exact.get("status"),
            "b4i_bound": b4i.get("bound") if isinstance(b4i, dict) else None,
        }
    if step_type == "project_b_r4_scan":
        return {
            "best_normalized_horn": result.get("best_normalized_horn"),
            "counterexample_found": result.get("counterexample_found"),
            "n_trials": result.get("n_trials"),
            "modes": result.get("modes"),
        }
    if step_type == "ring_sweep":
        return {"n_rows": len(result.get("rows", []))}
    if step_type == "compare_systems":
        return {"n_rows": len(result.get("rows", []))}
    if step_type == "current_fluctuations":
        return {
            "mean_rate": (result.get("long_time") or {}).get("mean_rate"),
            "variance_rate": (result.get("long_time") or {}).get("variance_rate"),
            "entropy_production": result.get("entropy_production"),
            "tur_bound": (result.get("tur") or {}).get("sigma_bound"),
            "tur_ratio": (result.get("tur") or {}).get("ratio"),
        }
    if step_type == "first_passage":
        st = result.get("stats") or {}
        return {"mean": st.get("mean"), "variance": st.get("variance"), "cv": st.get("cv")}
    if step_type == "dtmc_evaluate":
        return {
            "entropy_production": result.get("entropy_production"),
            "mean_rate": (result.get("long_time") or {}).get("mean_rate"),
            "variance_rate": (result.get("long_time") or {}).get("variance_rate"),
            "tur_bound": (result.get("tur") or {}).get("sigma_bound"),
            "spectral_gap": (result.get("spectral") or {}).get("spectral_gap"),
        }
    return {}


def run_experiment(
    definition: dict[str, Any],
    *,
    save_result: bool = True,
    directory: str | Path | None = None,
    experiments_directory: str | Path | None = None,
) -> dict[str, Any]:
    """Execute a multi-step experiment definition and optionally persist it."""
    if not isinstance(definition, dict):
        raise ValueError("experiment definition must be an object")
    steps = definition.get("steps")
    if not isinstance(steps, list) or not steps:
        raise ValueError("experiment must contain at least one step")
    if len(steps) > 30:
        raise ValueError("at most 30 steps per experiment are allowed")
    started = time.time()
    out_steps: list[dict[str, Any]] = []
    for index, step in enumerate(steps):
        if not isinstance(step, dict):
            raise ValueError(f"step {index} must be an object")
        step_type = str(step.get("type", "")).strip()
        label = str(step.get("label") or step_type or f"step {index}")
        t0 = time.time()
        try:
            if step_type == "platform_evaluate":
                result = evaluate_system(
                    str(step.get("system", "three_state_ring")),
                    params=step.get("params") or {},
                    include_bounds=bool(step.get("include_bounds", True)),
                    include_relaxation=bool(step.get("include_relaxation", True)),
                    n_times=int(step.get("n_times", 120)),
                )
            elif step_type == "platform_sweep":
                values = step.get("values") or []
                if isinstance(values, str):
                    values = [float(x) for x in values.replace(";", ",").split(",") if x.strip()]
                result = sweep_system(
                    str(step.get("system", "three_state_ring")),
                    str(step.get("param", "affinity")),
                    [float(x) for x in values],
                    params=step.get("params") or {},
                    metrics=step.get("metrics"),
                )
            elif step_type == "custom_ctmc":
                payload = step.get("model") or {k: v for k, v in step.items() if k not in ("type", "label")}
                result = evaluate_custom_ctmc(
                    payload,
                    include_bounds=bool(step.get("include_bounds", True)),
                    include_relaxation=bool(step.get("include_relaxation", True)),
                    n_times=int(step.get("n_times", 120)),
                )
            elif step_type == "network_build":
                payload = step.get("network") or {k: v for k, v in step.items() if k not in ("type", "label")}
                result = evaluate_network(payload)
            elif step_type == "compare_systems":
                result = compare_systems(step.get("items") or [])
            elif step_type == "current_fluctuations":
                result = evaluate_current_fluctuations(step)
            elif step_type == "first_passage":
                result = evaluate_first_passage(step)
            elif step_type == "dtmc_evaluate":
                result = evaluate_dtmc(step)
            elif step_type == "project_b_evaluate":
                result = diagnostics.evaluate_model(
                    str(step.get("model", "physical_ring")),
                    t_max=float(step.get("t_max", 10.0)),
                    n_times=int(step.get("n_times", 120)),
                    window=tuple(step.get("window", [0.0, 1.0])),
                    max_order=int(step.get("max_order", 2)),
                    block_order=int(step.get("block_order", 1)),
                )
            elif step_type == "project_b_r4_scan":
                result = diagnostics.scan_r4_threshold(
                    n_trials=int(step.get("n_trials", 200)),
                    seed=int(step.get("seed", 0)),
                    modes=int(step.get("modes", 2)),
                )
            elif step_type == "ring_sweep":
                result = diagnostics.sweep_physical_ring(
                    eps_values=step.get("eps_values"),
                    window=tuple(step.get("window", [0.0, 1.0])),
                )
            else:
                raise ValueError(f"unknown experiment step type: {step_type!r}")
            result = _jsonable(result)
            out_steps.append(
                {
                    "index": index,
                    "type": step_type,
                    "label": label,
                    "status": "ok",
                    "elapsed_seconds": time.time() - t0,
                    "summary": _step_summary(step_type, result),
                    "result": result,
                }
            )
        except Exception as exc:
            out_steps.append(
                {
                    "index": index,
                    "type": step_type,
                    "label": label,
                    "status": "error",
                    "elapsed_seconds": time.time() - t0,
                    "error": f"{type(exc).__name__}: {exc}",
                }
            )
            break
    record = {
        "name": str(definition.get("name") or "Untitled experiment"),
        "description": str(definition.get("description") or ""),
        "started_at": started,
        "elapsed_seconds": time.time() - started,
        "steps": out_steps,
        "ok": all(s["status"] == "ok" for s in out_steps) and len(out_steps) == len(steps),
    }
    if save_result:
        base = experiments_dir(experiments_directory)
        base.mkdir(parents=True, exist_ok=True)
        stamp = time.strftime("%Y%m%d_%H%M%S")
        path = base / f"{stamp}_{_slug(record['name'])}.json"
        counter = 1
        while path.exists():
            path = base / f"{stamp}_{_slug(record['name'])}_{counter}.json"
            counter += 1
        _atomic_write(path, record)
        record["saved_path"] = str(path)
    return _jsonable(record)


def export_experiment_script(definition: dict[str, Any]) -> dict[str, Any]:
    """Return a standalone Python script reproducing the experiment."""
    if not isinstance(definition, dict) or not isinstance(definition.get("steps"), list):
        raise ValueError("experiment definition must contain a steps list")
    body = json.dumps(definition, ensure_ascii=False, indent=2)
    script = (
        '"""Standalone experiment exported from StochForge."""\n'
        "import json\n"
        "from stochforge.lab.studio import run_experiment\n\n"
        f"DEFINITION = {body}\n\n"
        'if __name__ == "__main__":\n'
        "    result = run_experiment(DEFINITION, save_result=False)\n"
        '    print(json.dumps(result, ensure_ascii=False, indent=2))\n'
    )
    filename = _slug(str(definition.get("name") or "experiment")) + ".py"
    return {"filename": filename, "script": script}


TEMPLATES: dict[str, dict[str, Any]] = {
    "affinity_sweep": {
        "name": "Affinity sweep of driven three-state ring",
        "description": "Basic nonequilibrium scan: EPR, activity, gap and MTUR bound vs affinity.",
        "steps": [
            {
                "type": "platform_evaluate",
                "label": "Reference ring at affinity 1.5",
                "system": "three_state_ring",
                "params": {"affinity": 1.5, "rate": 1.0},
            },
            {
                "type": "platform_sweep",
                "label": "Affinity sweep",
                "system": "three_state_ring",
                "param": "affinity",
                "values": [0.0, 0.5, 1.0, 1.5, 2.0, 3.0],
                "params": {"rate": 1.0},
            },
        ],
    },
    "blind_cycle_probe": {
        "name": "Project A blind-cycle dissipation probe",
        "description": "Observed KL vs hidden EPR and slow-trap scan over rho.",
        "steps": [
            {
                "type": "platform_evaluate",
                "label": "Blind cycle baseline",
                "system": "blind_cycle",
                "params": {"e": 0.1, "g": 0.05, "rho": 0.05},
            },
            {
                "type": "platform_sweep",
                "label": "Scan reverse rate rho",
                "system": "blind_cycle",
                "param": "rho",
                "values": [0.001, 0.005, 0.02, 0.05, 0.1, 0.3],
                "params": {"e": 0.1, "g": 0.05},
            },
        ],
    },
    "fokker_mpemba": {
        "name": "Fokker-Planck double-well Mpemba scan",
        "description": "Relaxation curves and scan of the hot-bath temperature.",
        "steps": [
            {
                "type": "platform_evaluate",
                "label": "Double-well relaxation",
                "system": "fokker_double_well",
                "params": {"T": 0.5, "T_hot": 2.0, "T_cold": 0.2, "N": 41},
            },
            {
                "type": "platform_sweep",
                "label": "T_hot sweep",
                "system": "fokker_double_well",
                "param": "T_hot",
                "values": [0.5, 1.0, 2.0, 4.0, 6.0],
                "params": {"T": 0.5, "T_cold": 0.2, "N": 41},
            },
        ],
    },
    "ising_mpemba": {
        "name": "Ising chain local Mpemba probe",
        "description": "Glauber spin chain and scan over hot temperature.",
        "steps": [
            {
                "type": "platform_evaluate",
                "label": "Five-spin chain",
                "system": "ising_chain",
                "params": {"N": 5, "T_bath": 1.5, "T_hot": 5.0, "T_cold": 0.8},
            },
            {
                "type": "platform_sweep",
                "label": "T_hot sweep",
                "system": "ising_chain",
                "param": "T_hot",
                "values": [2.0, 4.0, 6.0, 8.0],
                "params": {"N": 5, "T_bath": 1.5, "T_cold": 0.8},
            },
        ],
    },
    "current_fluctuations_probe": {
        "name": "Current fluctuations, SCGF and TUR",
        "description": "Arbitrary edge current on a driven ring, plus first-passage statistics.",
        "steps": [
            {
                "type": "current_fluctuations",
                "label": "Ring edge current 0->1",
                "system": "three_state_ring",
                "params": {"affinity": 1.5, "rate": 1.0},
                "current": {"edge": [0, 1]},
                "t": 1.0,
                "chi_max": 8.0,
                "n_chi": 61,
            },
            {
                "type": "first_passage",
                "label": "First passage to state 2",
                "system": "three_state_ring",
                "params": {"affinity": 1.5, "rate": 1.0},
                "target": [2],
                "x0": 0,
            },
        ],
    },
    "dtmc_probe": {
        "name": "Driven discrete-time Markov chain",
        "description": "Discrete-time EPR, current cumulants, TUR, SCGF and rate function.",
        "steps": [
            {
                "type": "dtmc_evaluate",
                "label": "Biased three-state DTMC",
                "P": [[0.5, 0.4, 0.1], [0.1, 0.5, 0.4], [0.4, 0.1, 0.5]],
                "current": {"edge": [0, 1]},
                "chi_max": 8.0,
                "n_chi": 61,
            }
        ],
    },
    "project_b_r4": {
        "name": "Project B five-port check and r=4 scan",
        "description": "Evaluate the finite-affinity ring and run a two-mode r=4 Horn scan.",
        "steps": [
            {
                "type": "project_b_evaluate",
                "label": "Physical ring",
                "model": "physical_ring",
                "t_max": 4.0,
                "n_times": 40,
                "max_order": 2,
            },
            {
                "type": "project_b_r4_scan",
                "label": "Two-mode r=4 scan",
                "n_trials": 100,
                "seed": 0,
                "modes": 2,
            },
        ],
    },
    "custom_ctmc_probe": {
        "name": "Custom driven three-state CTMC",
        "description": "Arbitrary generator with positive entropy production.",
        "steps": [
            {
                "type": "custom_ctmc",
                "label": "Driven CTMC",
                "model": {
                    "W": [[-2.0, 1.6, 0.4], [0.4, -2.0, 1.6], [1.6, 0.4, -2.0]],
                    "labels": ["0", "1", "2"],
                },
            }
        ],
    },
    "compare_presets": {
        "name": "Compare universal presets side by side",
        "description": "Compare entropy production, activity and bounds across three presets.",
        "steps": [
            {
                "type": "compare_systems",
                "label": "Ring vs equilibrium vs blind cycle",
                "items": [
                    {"label": "driven ring", "system": "three_state_ring", "params": {"affinity": 1.5}},
                    {"label": "equilibrium switch", "system": "two_state_equilibrium"},
                    {"label": "blind cycle", "system": "blind_cycle"},
                ],
            }
        ],
    },
    "network_energy_builder": {
        "name": "Constructed reversible network",
        "description": "Build a reversible path network from energies and evaluate it.",
        "steps": [
            {
                "type": "network_build",
                "label": "Energy-built network",
                "network": {
                    "states": 4,
                    "undirected_edges": [[0, 1], [1, 2], [2, 3]],
                    "energies": [0.0, 1.0, 0.5, 1.5],
                    "beta": 1.2,
                    "kind": "metropolis",
                    "base_rate": 1.0,
                },
            }
        ],
    },
}

STEP_TYPES: list[dict[str, Any]] = [
    {"type": "platform_evaluate", "label": "Platform system evaluation"},
    {"type": "platform_sweep", "label": "One-parameter system sweep"},
    {"type": "custom_ctmc", "label": "Custom CTMC generator"},
    {"type": "network_build", "label": "Construct CTMC network from rates/energies"},
    {"type": "compare_systems", "label": "Compare several systems"},
    {"type": "current_fluctuations", "label": "Current cumulants, SCGF, rate function, TUR"},
    {"type": "first_passage", "label": "First-passage statistics and distribution"},
    {"type": "dtmc_evaluate", "label": "Discrete-time Markov chain evaluation"},
    {"type": "project_b_evaluate", "label": "Project B phase-type evaluation"},
    {"type": "project_b_r4_scan", "label": "Project B r=4 Horn scan"},
    {"type": "ring_sweep", "label": "Finite-affinity physical ring epsilon sweep"},
]


def list_templates() -> list[dict[str, Any]]:
    return [
        {"id": key, "name": value["name"], "description": value.get("description", ""), "definition": value}
        for key, value in TEMPLATES.items()
    ]


def get_template(template_id: str) -> dict[str, Any]:
    if template_id not in TEMPLATES:
        raise KeyError(f"unknown template: {template_id}")
    return json.loads(json.dumps(TEMPLATES[template_id]))


__all__ = [
    "STEP_TYPES",
    "TEMPLATES",
    "build_network",
    "compare_systems",
    "delete_workspace",
    "evaluate_network",
    "experiments_dir",
    "export_experiment_script",
    "get_template",
    "list_templates",
    "list_workspaces",
    "load_workspace",
    "run_experiment",
    "save_workspace",
    "workspaces_dir",
]

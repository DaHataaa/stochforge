import json
import threading
import time
import urllib.request

from sttools.lab import evaluate_model, list_models, scan_r4_threshold
from sttools.lab.server import create_server
from sttools.lab.artifacts import list_runs, save_run
from sttools.lab.diagnostics import sweep_physical_ring
from sttools.lab.lean import lean_status
from sttools.lab.models import model_from_dict
from sttools.lab.theorems import list_theorems


def test_lab_registry_and_physical_ring_evaluation():
    ids = {m["id"] for m in list_models()}
    assert {"physical_ring", "b4h", "b4f", "canonical_default", "three_port"} <= ids
    data = evaluate_model("physical_ring", t_max=4.0, n_times=12, max_order=2)
    assert data["model"]["id"] == "physical_ring"
    assert data["Horn_M0"] is not None and data["Horn_M0"] < 0.0
    assert data["b4i"] is not None and data["b4i"]["bound"] > 3e-4
    assert data["loewner_exact"]["available"] is True
    assert len(data["times"]) == 12
    assert len(data["curves"]) == 15


def test_lab_three_port_and_canonical_evaluation():
    three = evaluate_model("three_port", t_max=1.0, n_times=6, max_order=2)
    assert three["loewner_exact"]["available"] is True
    assert three["loewner_exact"]["certified_uniform_gap"] is True
    canonical = evaluate_model("canonical_default", t_max=1.0, n_times=6, max_order=2)
    assert canonical["loewner_exact"]["available"] is True


def test_lab_r4_scan_api():
    out = scan_r4_threshold(n_trials=30, seed=3)
    assert out["n_trials"] == 30
    assert out["counterexample_found"] is False
    assert out["best_normalized_horn"] >= 0.0


def test_lab_ring_sweep_and_theorem_ledger():
    sweep = sweep_physical_ring([0.02, 0.05], window=(0.0, 1.0))
    assert len(sweep["rows"]) == 2
    for row in sweep["rows"]:
        assert row["true_sigma_hidden"] > row["observed_R_obs"] > 0.0
        assert row["certified_hidden_lower_bound"] >= row["observed_R_obs"]
    ledger = list_theorems()
    ids = {t["id"] for t in ledger}
    assert {"B1", "B4h", "B4n", "B4o"} <= ids
    assert next(t for t in ledger if t["id"] == "B4o")["status"] == "open"


def test_lab_custom_model_and_lean_status():
    spec = model_from_dict(
        {
            "Q": [[-2, 1], [1, -2]],
            "V": [[1, 0], [0, 1]],
            "R": [[1, 0], [0, 1]],
            "port_labels": ["A", "B"],
        }
    )
    out = evaluate_model(spec, t_max=1.0, n_times=5, max_order=2)
    assert out["model"]["id"] == "custom"
    assert len(out["curves"]) == 3
    status = lean_status()
    assert status["project_b_lean_file"] is True
    assert status["forbidden_sorry_or_admit"] == []


def test_lab_artifacts_and_multimode_scan(tmp_path):
    path = save_run("test", {"x": 1}, name="unit", directory=tmp_path)
    runs = list_runs(directory=tmp_path)
    assert len(runs) == 1
    assert runs[0]["kind"] == "test"
    assert runs[0]["file"].endswith(".json")
    assert path.endswith(".json")
    out = scan_r4_threshold(n_trials=10, seed=5, modes=3)
    assert out["modes"] == 3
    assert out["counterexample_found"] is False


def test_lab_http_server_smoke():
    server = create_server("127.0.0.1", 0)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/models", timeout=10) as fh:
            data = json.loads(fh.read().decode("utf-8"))
        assert any(m["id"] == "physical_ring" for m in data["models"])
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/theorems", timeout=10) as fh:
            theorems = json.loads(fh.read().decode("utf-8"))
        assert any(t["id"] == "B4o" for t in theorems["theorems"])
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/lean_status", timeout=10) as fh:
            lean = json.loads(fh.read().decode("utf-8"))
        assert lean["project_b_lean_file"] is True
        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/evaluate",
            data=json.dumps({"model": "three_port", "t_max": 1.0, "n_times": 5, "max_order": 1}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=30) as fh:
            result = json.loads(fh.read().decode("utf-8"))
        assert result["model"]["id"] == "three_port"
        assert result["loewner_exact"]["available"] is True
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)

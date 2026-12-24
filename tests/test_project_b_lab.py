import json
import threading
import time
import urllib.request

from sttools.lab import evaluate_model, list_models, scan_r4_threshold
from sttools.lab.server import create_server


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


def test_lab_http_server_smoke():
    server = create_server("127.0.0.1", 0)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/models", timeout=10) as fh:
            data = json.loads(fh.read().decode("utf-8"))
        assert any(m["id"] == "physical_ring" for m in data["models"])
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

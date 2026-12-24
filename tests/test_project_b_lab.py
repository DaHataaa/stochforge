import hashlib
import json
import subprocess
import sys
import threading
import urllib.request
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

from sttools.lab import evaluate_model, list_models, scan_r4_threshold
from sttools.lab.server import create_server
from sttools.lab.artifacts import list_runs, save_run
from sttools.lab.diagnostics import sweep_physical_ring
from sttools.lab.lean import lean_status
from sttools.lab.models import DATA_DIR, artifact_path, get_model, model_from_dict
from sttools.lab.theorems import list_theorems
from sttools.lab import updater
from sttools.lab.platform import (
    evaluate_custom_ctmc,
    evaluate_system,
    list_methods,
    list_systems,
    sweep_system,
)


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


def _write_manifest(path, version, asset_path=None, sha256=None, notes="Test release"):
    assets = []
    if asset_path is not None:
        assets.append(
            {
                "name": f"sttools-lab-{version}.zip",
                "url": str(asset_path),
                "size": asset_path.stat().st_size,
                "sha256": sha256,
            }
        )
    data = {
        "version": version,
        "name": f"Project B Research Lab {version}",
        "notes": notes,
        "release_url": f"https://example.invalid/releases/v{version}",
        "published_at": "2026-12-24T00:00:00Z",
        "assets": assets,
    }
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


def test_lab_embedded_artifacts_and_version_compare():
    assert (DATA_DIR / "physical_ring.json").exists()
    assert artifact_path("physical_ring.json").exists()
    assert get_model("b4h").n_ports == 5
    assert updater.is_newer("v1.74.0", "1.73.0") is True
    assert updater.is_newer("v1.73.0", "1.73.0") is False
    assert updater.parse_version("v2.3") == (2, 3, 0)


def test_lab_updater_local_manifest_check_download_and_preferences(tmp_path):
    current = updater.current_version()
    newer = "999.0.0"
    asset = tmp_path / f"sttools-lab-{newer}.zip"
    asset.write_bytes(b"fake release asset payload")
    digest = hashlib.sha256(asset.read_bytes()).hexdigest()
    manifest = _write_manifest(tmp_path / "manifest.json", newer, asset, digest)
    state = tmp_path / "state"

    result = updater.check_for_update(source=str(manifest), directory=state)
    assert result["status"] == "update_available"
    assert result["update_available"] is True
    assert result["latest_version"] == newer
    assert result["recommended_asset"]["name"] == f"sttools-lab-{newer}.zip"

    entry = updater.download_update(directory=state)
    assert entry["verified"] is True
    assert entry["sha256"] == digest
    assert (state / "downloads" / f"sttools-lab-{newer}.zip").exists()
    payload = updater.status_payload(directory=state)
    assert payload["current_version"] == current
    assert len(payload["staged"]) == 1
    assert payload["last_check"]["latest_version"] == newer

    prefs = updater.set_preferences(auto_check=False, auto_download=True, directory=state)
    assert prefs["auto_check"] is False and prefs["auto_download"] is True

    old_manifest = _write_manifest(tmp_path / "old.json", "0.0.1")
    old = updater.check_for_update(source=str(old_manifest), directory=state)
    assert old["status"] == "up_to_date"
    assert old["update_available"] is False

    bad_manifest = _write_manifest(
        tmp_path / "bad.json", newer, asset, "0" * 64
    )
    updater.check_for_update(source=str(bad_manifest), directory=state)
    try:
        updater.download_update(directory=state)
    except ValueError as exc:
        assert "sha256 mismatch" in str(exc)
    else:
        raise AssertionError("checksum mismatch must raise")


def test_lab_update_http_api(tmp_path, monkeypatch):
    monkeypatch.setenv("STTOOLS_LAB_STATE_DIR", str(tmp_path / "state"))
    newer = "999.0.0"
    asset = tmp_path / f"sttools-lab-{newer}.zip"
    asset.write_bytes(b"http release payload")
    digest = hashlib.sha256(asset.read_bytes()).hexdigest()
    manifest = _write_manifest(tmp_path / "manifest.json", newer, asset, digest)
    server = create_server("127.0.0.1", 0)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/update/status", timeout=10) as fh:
            status = json.loads(fh.read().decode("utf-8"))
        assert status["current_version"] == updater.current_version()
        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/update/check",
            data=json.dumps({"source": str(manifest), "allow_network": False}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=10) as fh:
            checked = json.loads(fh.read().decode("utf-8"))
        assert checked["status"] == "update_available"
        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/update/download",
            data=json.dumps({"version": newer}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=10) as fh:
            downloaded = json.loads(fh.read().decode("utf-8"))
        assert downloaded["verified"] is True
        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/update/preferences",
            data=json.dumps({"auto_check": False, "auto_download": True}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=10) as fh:
            prefs = json.loads(fh.read().decode("utf-8"))
        assert prefs["preferences"]["auto_check"] is False
        assert prefs["preferences"]["auto_download"] is True
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


def test_lab_platform_catalog_and_universal_systems():
    systems = list_systems()
    ids = {s["id"] for s in systems}
    assert {
        "two_state_equilibrium",
        "three_state_ring",
        "four_state_ring",
        "blind_cycle",
        "fokker_double_well",
        "ising_chain",
    } <= ids
    assert len(list_methods()) >= 6

    eq = evaluate_system("two_state_equilibrium")
    assert abs(eq["entropy_production"]) < 1e-12
    assert eq["activity"] > 0.0

    ring = evaluate_system("three_state_ring")
    assert ring["entropy_production"] > 0.0
    assert ring["currents"]["sigma_bound"] is not None
    assert ring["currents"]["sigma_bound"] <= ring["entropy_production"] + 1e-8
    assert ring["relaxation"]["has_mpemba"] is True
    assert len(ring["relaxation"]["times"]) == 120

    blind = evaluate_system("blind_cycle")
    assert blind["observation"]["observed_kl_rate"] > 0.0
    assert blind["entropy_production"] > blind["observation"]["observed_kl_rate"]
    assert blind["observation"]["strongly_lumpable"] is False

    fokker = evaluate_system("fokker_double_well")
    assert fokker["n_states"] == 41
    assert len(fokker["relaxation"]["D_hot"]) == 120
    assert abs(fokker["entropy_production"]) < 1e-10

    spin = evaluate_system("ising_chain")
    assert spin["n_states"] == 32
    assert len(spin["relaxation"]["D_hot"]) > 0

    for out in (eq, ring, blind, fokker, spin):
        json.dumps(out, allow_nan=False)


def test_lab_platform_sweep_and_custom_ctmc():
    sweep = sweep_system("three_state_ring", "affinity", [0.0, 1.0, 2.0])
    rows = sweep["rows"]
    assert len(rows) == 3
    assert rows[0]["entropy_production"] < rows[1]["entropy_production"] < rows[2]["entropy_production"]
    assert rows[0]["entropy_production"] == 0.0
    json.dumps(sweep, allow_nan=False)

    W = [
        [-2.0, 1.6, 0.4],
        [0.4, -2.0, 1.6],
        [1.6, 0.4, -2.0],
    ]
    custom = evaluate_custom_ctmc({"W": W, "mapping": [0, 1, 1], "labels": ["x", "y", "z"]})
    assert custom["system"]["id"] == "custom_ctmc"
    assert custom["entropy_production"] > 0.0
    assert custom["observation"]["n_obs"] == 2
    json.dumps(custom, allow_nan=False)

    custom_sweep = evaluate_custom_ctmc({"W": [[-1.0, 1.0], [2.0, -2.0]]})
    assert abs(custom_sweep["entropy_production"]) < 1e-12


def test_lab_release_builder_creates_portable_assets(tmp_path):
    out = tmp_path / "dist"
    result = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "build_lab_release.py"),
            "--output",
            str(out),
            "--skip-wheel",
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    info = json.loads(result.stdout)
    version = updater.current_version()
    zip_path = out / f"sttools-lab-{version}.zip"
    assert zip_path.exists()
    assert info["version"] == version
    with zipfile.ZipFile(zip_path) as zf:
        names = set(zf.namelist())
        assert "sttools/lab/web/index.html" in names
        assert "sttools/lab/data/physical_ring.json" in names
        assert "sttools/lab/updater.py" in names
        assert "start_lab.cmd" in names
        assert "README_LAB.md" in names
    manifest = json.loads((out / "update_manifest.json").read_text(encoding="utf-8"))
    assert manifest["version"] == version
    assert manifest["assets"][0]["name"] == zip_path.name
    assert manifest["assets"][0]["sha256"]
    checksums = (out / "SHA256SUMS.txt").read_text(encoding="utf-8")
    assert zip_path.name in checksums
    assert (out / "RELEASE_NOTES.md").exists()


def test_lab_platform_http_api():
    server = create_server("127.0.0.1", 0)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/platform/systems", timeout=10) as fh:
            catalog = json.loads(fh.read().decode("utf-8"))
        assert any(s["id"] == "three_state_ring" for s in catalog["systems"])
        assert len(catalog["methods"]) >= 6

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/platform/evaluate",
            data=json.dumps({"system": "blind_cycle", "params": {}}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            result = json.loads(fh.read().decode("utf-8"))
        assert result["system"]["id"] == "blind_cycle"
        assert result["entropy_production"] > 0.0
        assert result["observation"]["observed_kl_rate"] > 0.0

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/platform/sweep",
            data=json.dumps(
                {"system": "three_state_ring", "param": "affinity", "values": [0.0, 1.0]}
            ).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            sweep = json.loads(fh.read().decode("utf-8"))
        assert len(sweep["rows"]) == 2

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/platform/evaluate_custom",
            data=json.dumps(
                {"model": {"W": [[-1.0, 1.0], [2.0, -2.0]]}}
            ).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            custom = json.loads(fh.read().decode("utf-8"))
        assert custom["system"]["id"] == "custom_ctmc"
        assert custom["n_states"] == 2
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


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

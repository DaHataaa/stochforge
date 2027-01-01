import hashlib
import json
import subprocess
import numpy as np
import sys
import threading
import urllib.request
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

from stochforge.lab import evaluate_model, list_models, scan_r4_threshold
from stochforge.lab.server import create_server
from stochforge.lab.artifacts import list_runs, save_run
from stochforge.lab.diagnostics import sweep_physical_ring
from stochforge.lab.lean import lean_status
from stochforge.lab.models import DATA_DIR, artifact_path, get_model, model_from_dict
from stochforge.lab.theorems import list_theorems
from stochforge.lab import updater
from stochforge.lab.platform import (
    evaluate_custom_ctmc,
    evaluate_system,
    list_methods,
    list_systems,
    sweep_system,
)
from stochforge.lab import desktop, studio
from stochforge.lab.observables import (
    evaluate_current_fluctuations,
    evaluate_dtmc,
    evaluate_first_passage,
)
from stochforge.lab.r4_lab import (
    cm_log_convexity_check,
    copositive_witness_analysis,
    cycle_copositive_witness,
    evaluate_spectral_model,
    evaluate_spectral_values,
    horn_principal_analysis,
    scan_r4_spectral,
    threshold_status,
    verify_r2_counterexample,
    verify_r3_counterexample,
    verify_r4_counterexample,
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
    assert {"B1", "B4h", "B4n", "B4o", "B4u", "B4v", "B4w", "B4x", "B4y", "B4z"} <= ids
    assert next(t for t in ledger if t["id"] == "B4o")["status"] == "refuted"
    assert next(t for t in ledger if t["id"] == "B4u")["status"] == "proved"
    assert next(t for t in ledger if t["id"] == "B4v")["status"] == "proved"
    assert next(t for t in ledger if t["id"] == "B4w")["status"] == "refuted"
    assert next(t for t in ledger if t["id"] == "B4x")["status"] == "proved"
    assert next(t for t in ledger if t["id"] == "B4y")["status"] == "proved"
    assert next(t for t in ledger if t["id"] == "B4z")["status"] == "proved"
    st = threshold_status()
    assert st["minimal_port_threshold_range"] == [2, 2]
    assert st["minimal_port_threshold"] == 2
    assert st["open_ports"] == []
    assert st["B4w_status"] == "refuted by B4z"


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
                "name": f"stochforge-lab-{version}.zip",
                "url": str(asset_path),
                "size": asset_path.stat().st_size,
                "sha256": sha256,
            }
        )
    data = {
        "version": version,
        "name": f"StochForge {version}",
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
    asset = tmp_path / f"stochforge-lab-{newer}.zip"
    asset.write_bytes(b"fake release asset payload")
    digest = hashlib.sha256(asset.read_bytes()).hexdigest()
    manifest = _write_manifest(tmp_path / "manifest.json", newer, asset, digest)
    state = tmp_path / "state"

    result = updater.check_for_update(source=str(manifest), directory=state)
    assert result["status"] == "update_available"
    assert result["update_available"] is True
    assert result["latest_version"] == newer
    assert result["recommended_asset"]["name"] == f"stochforge-lab-{newer}.zip"

    entry = updater.download_update(directory=state)
    assert entry["verified"] is True
    assert entry["sha256"] == digest
    assert (state / "downloads" / f"stochforge-lab-{newer}.zip").exists()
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
    monkeypatch.setenv("STOCHFORGE_LAB_STATE_DIR", str(tmp_path / "state"))
    newer = "999.0.0"
    asset = tmp_path / f"stochforge-lab-{newer}.zip"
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


def test_b4o_decomposition_counterexample_artifact():
    path = REPO_ROOT / "results" / "project_b" / "b4o_decomposition_counterexample.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["integral_N"] == "-143/100"
    assert data["tr_N1_S1"] == "127/500"
    assert data["tr_N2_S2"] == "-421/250"
    assert "CP by B4m" in data["statement"]


def test_b4o_r4_counterexample_artifact():
    path = REPO_ROOT / "results" / "project_b" / "b4o_r4_counterexample.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["min_entry_K"] == "1/1000"
    assert data["horn_C0_K"] == "-93/2000"
    assert "threshold is at most 4" in data["conclusion"]
    verified = verify_r4_counterexample()
    assert verified["verified"] is True
    assert verified["horn_C0_K"] == "-93/2000"
    assert verified["Q1_plus_R1_zero"] is True
    assert verified["V_normalized_row_sums_one"] is True


def test_b4z_two_port_counterexample_artifact_and_verifier():
    path = REPO_ROOT / "results" / "project_b" / "b4w_r2_counterexample.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["offdiag_discriminant"] == "-487816704256"
    assert data["witness_C_shift_K"] == "-3627109816/59049"
    assert data["K_min_entry"] == "159939584/19683"
    assert data["C_triangle_free"] is True
    assert len(data["K"]) == 8 and len(data["C_shift"]) == 8
    verified = verify_r2_counterexample()
    assert verified["verified"] is True
    assert verified["witness_C_shift_K"] == "-3627109816/59049"
    assert verified["witness_normalized"] == "-11898733751388/11629986405964309"
    assert verified["C_triangle_free"] is True


def test_b4w_random_cm_search_artifact():
    path = REPO_ROOT / "results" / "project_b" / "b4w_random_cm_search.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["counterexample_found"] is False
    assert data["per_atom_entrywise_nonnegative"] is False
    assert 5.0e-5 < data["best_overall"] < 6.0e-5
    assert data["tests"] == 4 and data["atoms"] == 5
    assert len(data["runs"]) >= 8


def test_b4x_two_atom_formula_algebraic_identity():
    S = np.array([[2.0, 0.5], [0.5, 1.0]])
    T = np.array([[1.0, -0.4], [-0.4, 2.0]])
    a = np.array([1.0, 0.8, 0.6])
    b = np.array([0.7, 0.1, 0.2])
    assert np.linalg.eigvalsh(S)[0] >= 0 and np.linalg.eigvalsh(T)[0] >= 0
    assert np.all(S >= 0) and np.all(S + T >= 0) and np.all(a >= b) and np.all(b >= 0)
    K = np.kron(np.outer(a, a), S) + np.kron(np.outer(b, b), T)
    r = b / a
    r_min, r_max = float(r.min()), float(r.max())
    delta = r_max - r_min
    assert delta > 0
    u_plus = r_max * a - b
    u_minus = b - r_min * a
    assert np.all(u_plus >= 0) and np.all(u_minus >= 0)
    e1, e2 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    W = np.column_stack(
        [
            np.kron(u_plus, e1),
            np.kron(u_minus, e1),
            np.kron(u_plus, e2),
            np.kron(u_minus, e2),
        ]
    )
    J2 = np.ones((2, 2))
    rho = np.array([r_min, r_max])
    M0 = (np.kron(S, J2) + np.kron(T, np.outer(rho, rho))) / delta**2
    assert np.all(M0 >= -1e-12)
    assert np.linalg.eigvalsh(M0)[0] >= -1e-12
    assert np.allclose(K, W @ M0 @ W.T)


def test_b4y_rate_ordered_allocation_identity():
    S1 = np.array([[2.0, 1.0], [1.0, 2.0]])
    S2 = np.array([[3.0, 1.0], [1.0, 2.0]])
    S3 = np.array([[1.0, -1.5], [-1.5, 3.0]])
    p = np.array([S1[0, 1], S2[0, 1]])
    n_neg = -S3[0, 1]
    x = np.array([0.75, 0.75])
    assert abs(x.sum() - n_neg) < 1e-12 and np.all(x <= p)
    t = x / n_neg
    c = x / p
    assert abs(t.sum() - 1.0) < 1e-12 and np.all(c <= 1.0 + 1e-12)
    for tt in (0.0, 0.5, 1.0, 3.0):
        pairs = [
            c[0] * np.exp(-1.0 * tt) * S1 + t[0] * np.exp(-3.0 * tt) * S3,
            c[1] * np.exp(-2.0 * tt) * S2 + t[1] * np.exp(-3.0 * tt) * S3,
        ]
        for pair in pairs:
            assert np.all(pair >= -1e-12)
            assert np.linalg.eigvalsh(pair)[0] >= -1e-12
        leftovers = (1.0 - c[0]) * np.exp(-1.0 * tt) * S1 + (1.0 - c[1]) * np.exp(-2.0 * tt) * S2
        M = np.exp(-1.0 * tt) * S1 + np.exp(-2.0 * tt) * S2 + np.exp(-3.0 * tt) * S3
        assert np.allclose(pairs[0] + pairs[1] + leftovers, M)


def test_b4o_r3_counterexample_artifact():
    path = REPO_ROOT / "results" / "project_b" / "b4o_r3_counterexample.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["min_entry_K"] == "1/1000"
    assert data["horn_C0_K"] == "-7/250"
    assert "minimal port threshold is in {2,3}" in data["conclusion"]
    verified = verify_r3_counterexample()
    assert verified["verified"] is True
    assert verified["horn_C0_K"] == "-7/250"
    assert verified["Q1_plus_R1_zero"] is True
    assert verified["V_normalized_row_sums_one"] is True


def test_b4o_low_port_sdp_search_artifact():
    path = REPO_ROOT / "results" / "project_b" / "low_port_sdp_search.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["counterexample_found"] is False
    assert data["best_overall"] > 0.0
    assert all(r["r"] == 2 for r in data["runs"])
    assert max(r["n_witnesses"] for r in data["runs"]) >= 150


def test_b4t_counterexample_artifact():
    path = REPO_ROOT / "results" / "project_b" / "b4t_counterexample.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["min_entry_X"] == "4047/12500000"
    assert data["horn_inner"] == "-4814275623986347/1250000000000000"
    assert "B4t is false" in data["conclusion"]


def test_lab_r4_cm_log_convexity_and_explicit_values():
    good = cm_log_convexity_check([1.0, 2.0, 3.0], [1.0, 0.5, 0.3])
    assert good["log_convex"] is True
    # Violation: drops slowly, then drops much faster (non-convex log).
    bad = cm_log_convexity_check([1.0, 2.0, 3.0], [1.0, 0.5, 0.01])
    assert bad["log_convex"] is False
    assert bad["max_violation"] > 0.0
    # Explicit values from delta_0 and delta_1 test measures at lambda=1,2:
    # a0=(1,1), a1=(e^-1,e^-2) are CM and log-convex.
    out = evaluate_spectral_values(
        [
            {"lambda": 1.0, "v": [1.0, 0.2, 0.0, 0.0]},
            {"lambda": 2.0, "v": [0.0, 0.5, 0.5, 0.0]},
        ],
        [[1.0, 1.0], [np.exp(-1.0), np.exp(-2.0)]],
    )
    assert out["cm_log_convex"] is True
    assert out["counterexample_certificate"] is False
    json.dumps(out, allow_nan=False)


def test_lab_r4_spectral_analysis_and_structured_scan():
    # Known rank-3 DNN non-CP 5x5 block (C5 pattern) detects a Horn witness.
    n = 5
    A = np.zeros((n, n))
    phi = 1.618033988749895
    for i in range(n):
        A[i, i] = phi
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1.0
    K = np.eye(8)
    K[:5, :5] = A
    analysis = horn_principal_analysis(K)
    assert analysis["negative_witness"] is True
    assert analysis["best_horn"]["value"] < 0.0
    C8 = cycle_copositive_witness(8)
    assert C8.shape == (8, 8)
    assert np.allclose(np.diag(C8), 1.0)
    # C8 applied to a K with negative off-cycle pattern can be checked too.
    cycle_info = copositive_witness_analysis(K)
    assert cycle_info["n_cycle_functionals_checked"] > 0
    assert cycle_info["horn_negative"] is True

    model = evaluate_spectral_model(
        [
            {"lambda": 0.2, "v": [1.0, 0.2, 0.0, 0.0]},
            {"lambda": 1.0, "v": [0.0, 0.5, 0.5, 0.0]},
        ],
        test_times=(0.0, 1.0),
    )
    assert model["entrywise_nonnegative_on_grid"] is True
    assert model["horn"]["negative_witness"] is False
    assert model["counterexample_certificate"] is False
    json.dumps(model, allow_nan=False)

    scan = scan_r4_spectral(n_trials=10, seed=0, atoms_count=3)
    assert scan["n_trials"] == 10
    assert "best_normalized_horn" in scan
    assert scan["counterexample_found"] in (False, True)
    json.dumps(scan, allow_nan=False)


def test_lab_observables_currents_first_passage_and_dtmc():
    cur = evaluate_current_fluctuations(
        {
            "system": "three_state_ring",
            "params": {"affinity": 1.5, "rate": 1.0},
            "current": {"edge": [0, 1]},
            "chi_max": 8.0,
            "n_chi": 41,
            "t": 1.0,
        }
    )
    assert cur["long_time"]["variance_rate"] > 0.0
    assert cur["tur"]["ratio"] >= 2.0 - 1e-8
    assert len(cur["scgf"]["chi"]) == 41
    assert len(cur["rate_function"]["I"]) == 41
    json.dumps(cur, allow_nan=False)

    custom = evaluate_current_fluctuations(
        {
            "W": [[-2.0, 1.6, 0.4], [0.4, -2.0, 1.6], [1.6, 0.4, -2.0]],
            "current": {"edges": [[0, 1, 1.0], [1, 2, -0.5]]},
            "n_chi": 21,
        }
    )
    assert custom["source"]["kind"] == "custom_ctmc"
    assert custom["entropy_production"] > 0.0
    json.dumps(custom, allow_nan=False)

    fp = evaluate_first_passage(
        {"system": "three_state_ring", "target": [2], "x0": 0, "times": [0.0, 0.5, 1.0]}
    )
    assert fp["stats"]["mean"] > 0.0
    assert 0.0 <= fp["absorption_probabilities"][0] <= 1.0 + 1e-12
    assert len(fp["distribution"]["pdf"]) == 3
    json.dumps(fp, allow_nan=False)

    P = [[0.5, 0.4, 0.1], [0.1, 0.5, 0.4], [0.4, 0.1, 0.5]]
    dtmc = evaluate_dtmc({"P": P, "current": {"edge": [0, 1]}, "n_chi": 21})
    assert dtmc["entropy_production"] > 0.0
    assert dtmc["tur"]["ratio"] >= 1.0 - 1e-8
    assert dtmc["spectral"]["spectral_gap"] > 0.0
    assert len(dtmc["rate_function"]["I"]) == 21
    json.dumps(dtmc, allow_nan=False)


def test_lab_studio_network_builder_pipeline_and_workspaces(tmp_path):
    net = studio.build_network(
        {"states": 3, "edges_text": "0-1:1.5\n1 2 2.0\n2 1 0.5\n1 0 0.5\n2 0 0.5\n0 2 0.5"}
    )
    assert len(net["W"]) == 3
    evaluated = studio.evaluate_network(
        {"states": 3, "edges_text": "0-1:1.5\n1 2 2.0\n2 1 0.5\n1 0 0.5\n2 0 0.5\n0 2 0.5"}
    )
    assert evaluated["n_states"] == 3
    assert evaluated["entropy_production"] > 0.0
    assert evaluated["built_model"]["n_states"] == 3

    energy_net = studio.build_network(
        {
            "states": 4,
            "undirected_edges": [[0, 1], [1, 2], [2, 3]],
            "energies": [0.0, 1.0, 0.5, 1.5],
            "beta": 1.2,
            "kind": "metropolis",
        }
    )
    assert len(energy_net["W"]) == 4
    assert max(abs(sum(row)) for row in energy_net["W"]) < 1e-10

    comp = studio.compare_systems(
        [
            {"label": "ring", "system": "three_state_ring"},
            {"label": "blind", "system": "blind_cycle"},
        ]
    )
    assert len(comp["rows"]) == 2
    assert comp["rows"][0]["entropy_production"] > 0.0

    ws_dir = tmp_path / "workspaces"
    saved = studio.save_workspace(
        "My test workspace",
        studio.get_template("affinity_sweep"),
        directory=ws_dir,
    )
    assert saved["id"] == "My_test_workspace"
    listed = studio.list_workspaces(ws_dir)
    assert listed and listed[0]["name"] == "My test workspace"
    loaded = studio.load_workspace(saved["id"], ws_dir)
    assert loaded["definition"]["steps"][0]["type"] == "platform_evaluate"
    assert studio.delete_workspace(saved["id"], ws_dir) is True
    assert studio.list_workspaces(ws_dir) == []

    exp_dir = tmp_path / "experiments"
    run = studio.run_experiment(
        studio.get_template("compare_presets"),
        save_result=True,
        experiments_directory=exp_dir,
    )
    assert run["ok"] is True
    assert run["saved_path"] and Path(run["saved_path"]).exists()
    assert run["steps"][0]["summary"]["n_rows"] == 3
    dtmc_run = studio.run_experiment(
        studio.get_template("dtmc_probe"), save_result=False
    )
    assert dtmc_run["ok"] is True
    curr_run = studio.run_experiment(
        studio.get_template("current_fluctuations_probe"), save_result=False
    )
    assert curr_run["ok"] is True
    assert curr_run["steps"][0]["summary"]["tur_ratio"] >= 2.0 - 1e-8
    exported = studio.export_experiment_script(studio.get_template("affinity_sweep"))
    assert exported["filename"].endswith(".py")
    assert "run_experiment" in exported["script"]


def test_lab_studio_http_api(tmp_path, monkeypatch):
    monkeypatch.setenv("STOCHFORGE_LAB_WORKSPACES_DIR", str(tmp_path / "ws"))
    monkeypatch.setenv("STOCHFORGE_LAB_EXPERIMENTS_DIR", str(tmp_path / "exp"))
    server = create_server("127.0.0.1", 0)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/studio/templates", timeout=10) as fh:
            templates = json.loads(fh.read().decode("utf-8"))
        assert any(t["id"] == "affinity_sweep" for t in templates["templates"])
        assert len(templates["step_types"]) >= 6

        definition = templates["templates"][0]["definition"]
        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/studio/workspaces/save",
            data=json.dumps({"name": "http workspace", "definition": definition}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=10) as fh:
            saved = json.loads(fh.read().decode("utf-8"))
        assert saved["id"] == "http_workspace"
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/studio/workspaces", timeout=10) as fh:
            listed = json.loads(fh.read().decode("utf-8"))
        assert listed["workspaces"][0]["id"] == "http_workspace"

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/studio/run",
            data=json.dumps({"definition": definition, "save_result": True}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=30) as fh:
            run = json.loads(fh.read().decode("utf-8"))
        assert run["ok"] is True
        assert len(run["steps"]) == 2

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/platform/build_network",
            data=json.dumps(
                {
                    "states": 3,
                    "edges_text": "0 1 1.5\n1 0 0.5\n1 2 2.0\n2 1 0.4\n2 0 1.0\n0 2 0.2",
                }
            ).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            network = json.loads(fh.read().decode("utf-8"))
        assert network["n_states"] == 3
        assert network["entropy_production"] > 0.0

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/platform/compare",
            data=json.dumps(
                {
                    "items": [
                        {"label": "ring", "system": "three_state_ring"},
                        {"label": "eq", "system": "two_state_equilibrium"},
                    ]
                }
            ).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            compared = json.loads(fh.read().decode("utf-8"))
        assert len(compared["rows"]) == 2

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/observables/currents",
            data=json.dumps(
                {"system": "three_state_ring", "current": {"edge": [0, 1]}, "n_chi": 21}
            ).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=30) as fh:
            currents = json.loads(fh.read().decode("utf-8"))
        assert currents["tur"]["ratio"] >= 2.0 - 1e-8

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/observables/first_passage",
            data=json.dumps({"system": "three_state_ring", "target": [2], "x0": 0}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            fp = json.loads(fh.read().decode("utf-8"))
        assert fp["stats"]["mean"] > 0.0

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/observables/dtmc",
            data=json.dumps(
                {
                    "P": [[0.5, 0.4, 0.1], [0.1, 0.5, 0.4], [0.4, 0.1, 0.5]],
                    "current": {"edge": [0, 1]},
                    "n_chi": 21,
                }
            ).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            dtmc = json.loads(fh.read().decode("utf-8"))
        assert dtmc["tur"]["ratio"] >= 1.0 - 1e-8

        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/r4/analyze",
            data=json.dumps(
                {
                    "atoms": [
                        {"lambda": 0.2, "v": [1.0, 0.2, 0.0, 0.0]},
                        {"lambda": 1.0, "v": [0.0, 0.5, 0.5, 0.0]},
                    ],
                    "test_times": [0.0, 1.0],
                }
            ).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as fh:
            r4 = json.loads(fh.read().decode("utf-8"))
        assert r4["horn"]["negative_witness"] is False
        req = urllib.request.Request(
            f"http://127.0.0.1:{port}/api/r4/scan_spectral",
            data=json.dumps({"n_trials": 5, "seed": 0, "atoms_count": 3}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=30) as fh:
            r4scan = json.loads(fh.read().decode("utf-8"))
        assert r4scan["n_trials"] == 5
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


def test_lab_desktop_browser_args_and_launcher(tmp_path, monkeypatch):
    args = desktop.build_browser_args(
        Path("chrome.exe"),
        "http://127.0.0.1:9999/",
        profile=tmp_path / "profile",
        width=1280,
        height=800,
    )
    assert any(a.startswith("--app=http://127.0.0.1:9999/") for a in args)
    assert "--window-size=1280,800" in args
    assert any(str(tmp_path / "profile") in a for a in args)

    class FakeProc:
        def __init__(self, cmd, cwd=None):
            self.cmd = cmd
            self.cwd = cwd
            self.waited = False

        def wait(self):
            self.waited = True
            return 0

        def poll(self):
            return 0

        def terminate(self):
            pass

    captured = {}

    def fake_popen(cmd, cwd=None):
        proc = FakeProc(cmd, cwd=cwd)
        captured["proc"] = proc
        return proc

    monkeypatch.setattr(
        desktop,
        "find_app_browser",
        lambda engine: ("chrome", Path("chrome.exe")),
    )
    code = desktop.run_desktop(
        port=0,
        profile=tmp_path / "profile",
        _popen=fake_popen,
    )
    assert code == 0
    assert captured["proc"].waited is True
    assert any(a.startswith("--app=http://127.0.0.1:") for a in captured["proc"].cmd)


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
    zip_path = out / f"stochforge-lab-{version}.zip"
    assert zip_path.exists()
    assert info["version"] == version
    with zipfile.ZipFile(zip_path) as zf:
        names = set(zf.namelist())
        assert "stochforge/lab/web/index.html" in names
        assert "stochforge/lab/data/physical_ring.json" in names
        assert "stochforge/lab/updater.py" in names
        assert "stochforge/lab/platform.py" in names
        assert "stochforge/lab/studio.py" in names
        assert "stochforge/lab/desktop.py" in names
        assert "start_lab.cmd" in names
        assert "StochForge.cmd" in names
        assert "StochForge.pyw" in names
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

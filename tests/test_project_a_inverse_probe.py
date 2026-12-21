from __future__ import annotations

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PROBE = ROOT / "results" / "project_a" / "inverse_probe.json"


def test_two_state_interval_certificate_artifact():
    cert_path = ROOT / "results" / "project_a" / "two_state_certificate.json"
    data = json.loads(cert_path.read_text(encoding="utf-8"))
    summary = data["summary"]
    assert summary["proved"] is True
    assert summary["delta_proved"] == pytest.approx(0.1799, abs=1e-12)
    assert summary["unresolved_boxes"] == 0
    assert summary["certified_boxes"] > 1_000_000
    assert summary["target_lower_bound"] == pytest.approx(
        summary["R_obs"] + summary["delta_proved"], rel=1e-12
    )


def test_uniform_gap_rational_certificate_artifact():
    cert_path = ROOT / "results" / "project_a" / "uniform_gap_certificate.json"
    data = json.loads(cert_path.read_text(encoding="utf-8"))
    assert data["proved_negative"] is True
    from fractions import Fraction

    det = Fraction(data["det_M4"])
    assert det < 0
    assert data["M4"]["m00"].endswith("/50000000000000000000000000")
    assert data["M4"]["m11"].endswith("/100000000000000000000")


def test_inverse_probe_artifact_records_strict_gap_evidence():
    data = json.loads(PROBE.read_text(encoding="utf-8"))
    summary = data["summary"]
    assert summary["canonical_R_obs"] > 0.0
    assert summary["canonical_sigma_original"] > summary["canonical_R_obs"]
    assert summary["canonical_sigma_min_D2"] < summary["canonical_sigma_original"]
    assert summary["canonical_gap_min_D2"] > 0.19
    assert summary["canonical_gap_min_combined"] > 0.19
    assert summary["all_scan_gaps_positive"] is True
    assert abs(summary["A14_gap"]) < 1e-12
    assert summary["wronskian_AB_BA"] != 0.0
    assert abs(summary["wronskian_AB_BA"] - summary["wronskian_exact"]) < 1e-12
    default = data["results"]["canonical_default"]
    assert abs(default["observed_rate_diff"]) < 1e-7
    assert abs(default["combined_transparent_extensions"]["observed_rate_diff"]) < 1e-7
    for item in data["results"]["parameter_scan"]:
        assert item["R_obs"] > 0.0
        assert item["gap_min_D2"] > 0.0
        assert abs(item["observed_rate_diff"]) < 1e-5
    tight = data["results"]["tight_non_markov_example"]
    assert tight["R_obs"] > 0.0
    assert abs(tight["residual"]) < 1e-12
    assert tight["visibility_kappa"] == pytest.approx(1.0, abs=1e-9)
    assert tight["non_exponential_D_waiting"] is True
    assert tight["detailed_balance_gamma"] is True
    assert tight["entry_exit_factorization"] is True

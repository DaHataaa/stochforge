from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import pytest
import sympy as sp

from stochforge.symmetric_tilt import (
    SymmetricTiltError,
    build_symmetric_tilt_certificate,
    principal_minor_psd_check,
)

ROOT = Path(__file__).resolve().parents[1]
PROBE = ROOT / "results" / "project_b" / "symmetric_tilt_probe.json"


def test_canonical_probe_artifact_and_scalar_hankel_simplification():
    data = json.loads(PROBE.read_text(encoding="utf-8"))
    summary = data["summary"]
    assert summary["n_cases"] >= 7
    assert summary["all_certified"] is True
    assert summary["n_certified"] == summary["n_cases"]

    default = data["canonical_default"]
    cert = default["certificate"]
    assert cert["certified_uniform_gap"] is True
    assert cert["status"] == "exact_negative_witness"
    assert cert["exact_arithmetic"] is True

    witnesses = cert["witnesses"]
    assert any(
        w["kind"] == "derivative_psd" and w["order"] == 4 and w["exact"]
        for w in witnesses
    )
    assert any(
        w["kind"] == "block_hankel_psd" and w["order"] == 1 and w["exact"]
        for w in witnesses
    )

    scalar = default["scalar_H_AA_hankel"]
    assert scalar["proved_negative"] is True
    assert scalar["det"] == "-25066932883/312500000000000000000"
    assert Fraction(scalar["det"]) < 0

    m4 = default["matrix_det_order4"]
    assert m4["matches_A19_certificate"] is True
    assert m4["det"] == m4["A19_det"]
    assert Fraction(m4["det"]) < 0

    draft = (ROOT / "paper" / "project_b.md").read_text(encoding="utf-8")
    assert "Theorem B1" in draft and "Corollary B2" in draft
    assert "Theorem B5" in draft and "Proposition B4" in draft
    assert "placeholder" not in draft.lower()


def test_canonical_family_symbolic_certificate():
    data = json.loads(
        (ROOT / "results" / "project_b" / "canonical_family_certificate.json")
        .read_text(encoding="utf-8")
    )
    assert data["equals_negative_form"] is True
    assert "rho - 1" in data["determinant"]
    assert "rho != 1" in data["strictly_negative_conditions"]
    checks = data["sample_checks"]
    assert len(checks) >= 4
    assert {item["name"] for item in checks} >= {
        "default", "rho_quarter", "rho_four", "generic"
    }
    for item in checks:
        assert item["match"] is True
        assert item["det_api"] == item["det_formula"]
        assert Fraction(item["det_api"]) < 0
    by_name = {item["name"]: item for item in checks}
    assert by_name["rho_quarter"]["det_formula"] == "-9/1024"
    assert by_name["rho_four"]["det_formula"] == "-45/2"


def test_canonical_parameter_box_certificate():
    data = json.loads(
        (ROOT / "results" / "project_b" / "canonical_box_certificate.json")
        .read_text(encoding="utf-8")
    )
    bounds = data["bounds"]
    assert Fraction(bounds["F1_lower"]) == Fraction(27597, 50000) > 0
    assert Fraction(bounds["F2_upper"]) == Fraction(-1, 125) < 0
    assert data["proved_F1_positive"] is True
    assert data["proved_F2_negative"] is True
    assert data["proved_scalar_hankel_negative"] is True
    box = data["box"]
    assert box["a"] == ["4/5", "1/1"]
    assert box["b"] == ["1/10", "1/5"]
    assert box["c"] == ["1/1", "3/2"]
    assert box["d"] == ["9/10", "1/1"]
    assert box["rho"] == ["1/10000", "1/1000"]


def test_certificate_accepts_completely_monotone_scalar_kernel():
    cert = build_symmetric_tilt_certificate(
        [[-2]], [[1]], [[3]], max_order=6, block_order=2
    )
    assert cert["dimensions"] == {"hidden": 1, "ports": 1}
    assert cert["certified_uniform_gap"] is False
    assert cert["status"] == "no_obstruction_through_tested_orders"
    assert cert["exact_arithmetic"] is True
    assert all(item["psd"] is True for item in cert["derivative_checks"])
    assert all(item["psd"] is True for item in cert["block_hankel_checks"])


def test_principal_minor_psd_check_and_boundary_errors():
    good = principal_minor_psd_check(
        [[sp.Integer(1), sp.Integer(0)], [sp.Integer(0), sp.Integer(2)]]
    )
    assert good.psd is True and good.exact is True

    bad = principal_minor_psd_check(
        [[sp.Integer(1), sp.Integer(2)], [sp.Integer(2), sp.Integer(1)]]
    )
    assert bad.psd is False and bad.exact is True
    assert bad.witness_indices == (0, 1)
    assert bad.witness_minor == -3

    with pytest.raises(SymmetricTiltError):
        build_symmetric_tilt_certificate(
            [[-1, 0], [0, -2]],
            [[1, 0], [0, 1]],
            [[1, 0], [0, 1]],
            max_order=2,
            block_order=0,
        )
    with pytest.raises(SymmetricTiltError):
        build_symmetric_tilt_certificate(
            [[-1, 0, 0], [0, -1, 0]],
            [[1, 0], [0, 1]],
            [[1, 0], [0, 1]],
            max_order=2,
            block_order=0,
        )


def test_parameter_probe_has_exact_witnesses_in_multiple_regimes():
    data = json.loads(PROBE.read_text(encoding="utf-8"))
    probe = data["parameter_probe"]
    assert {item["name"] for item in probe} >= {
        "default",
        "rho_quarter_d2",
        "rho_quarter_b3",
        "rho_four",
        "nonsquare_radical",
    }
    for item in probe:
        assert item["certified_uniform_gap"] is True
        assert item["witness"]["exact"] is True
        assert Fraction(item["witness"]["minor"]) < 0
    assert any(item["exact_arithmetic"] is False for item in probe)
    all_witnesses = [
        witness for item in probe for witness in item["witnesses"]
    ]
    assert any(w["kind"] == "derivative_psd" for w in all_witnesses)
    assert any(w["kind"] == "block_hankel_psd" for w in all_witnesses)

    hierarchy = data["derivative_vs_hankel_example"]
    assert all(item["psd"] is True for item in hierarchy["derivative_checks"])
    h1 = next(
        item
        for item in hierarchy["block_hankel_checks"]
        if item["order"] == 1
    )
    assert h1["psd"] is False
    assert h1["witness"]["minor"] == "-9/1024"
    assert h1["witness"]["principal_indices"] == [0, 1, 2]

    robust = data["robustness_grid"]
    assert robust["n_cases"] == 15
    assert robust["all_certified_exact"] is True
    assert all(
        item["certified_uniform_gap"] is True
        and (item["witness"]["exact"] if "exact" in item["witness"] else True)
        for item in robust["cases"]
    )
    for item in robust["cases"]:
        assert Fraction(item["witness"]["minor"]) < 0

    multi = data["multiport_example"]
    mcert = multi["certificate"]
    assert mcert["certified_uniform_gap"] is True
    assert mcert["status"] == "exact_negative_witness"
    assert mcert["witness"]["order"] == 0
    assert mcert["witness"]["principal_indices"] == [1, 2]
    assert mcert["witness"]["minor"] == "-1/512"
    assert mcert["witness"]["exact"] is True
    assert all(
        item["completely_monotone"] is True
        and Fraction(item["c_plus"]) > 0
        and Fraction(item["c_minus"]) >= 0
        for item in multi["diagonal_spectral_coefficients"]
    )
    for row in multi["concrete_hidden_generator"]:
        assert sum(Fraction(x) for x in row) == 0
    numeric = multi["observed_law_numeric"]
    assert numeric["R_obs"] > 0.0
    assert numeric["sigma_hidden"] > numeric["R_obs"]
    assert numeric["residual"] > 0.0


def test_converse_counterexample_certificate_for_five_ports():
    data = json.loads(
        (ROOT / "results" / "project_b" / "converse_counterexample.json")
        .read_text(encoding="utf-8")
    )
    assert data["A_is_symmetric_psd_rank_3"] is True
    assert data["horn_inner_product"] == -3
    assert data["row_sums_A"] == [18, 16, 7, 22, 22]
    assert data["c"] == ["1/18", "1/16", "1/7", "1/22", "1/22"]
    assert data["M0_entrywise_nonnegative_psd"] is True
    assert "converse" in data["conclusion"].lower()
    gap = data["explicit_gap_certificate"]
    assert gap["delta_lower_bound"] == "83/500"
    assert gap["cphi_lower_bound"] == "289/729"
    assert gap["C0"] == "33"
    assert Fraction(gap["derived_bound"]) == Fraction(23987, 12028500)
    assert Fraction(gap["clean_lower_bound"]) == Fraction(19, 10000)
    A = data["A"]
    assert all(A[i][j] == A[j][i] >= 0 for i in range(5) for j in range(5))


def test_explicit_dimension_free_lower_bound_certificate():
    data = json.loads(
        (ROOT / "results" / "project_b" / "explicit_gap_certificate.json")
        .read_text(encoding="utf-8")
    )
    assert data["proved_positive"] is True
    assert Fraction(data["certified_clean_lower_bound"]) == Fraction(
        7, 500_000_000
    )
    exact_bound = Fraction(data["sigma_cond_lower_bound_exact"])
    assert exact_bound > Fraction(7, 500_000_000) > 0
    det = data["determinant_obstruction"]
    assert Fraction(det["R_lower"]) > 0
    assert abs(det["R_lower_float"] - 5.995219787e-8) < 1e-12
    assert abs(data["sigma_cond_lower_bound_float"] - float(exact_bound)) < 1e-20
    assert data["taylor_certificate"]["order"] == 80
    assert Fraction(data["taylor_certificate"]["remainder_bound_eps"]) > 0
    assert Fraction(data["residual_weight"]["J_AD"]) > 0
    assert Fraction(data["residual_weight"]["A_obs"]) > 0


def test_multiport_explicit_lower_bound_certificate():
    data = json.loads(
        (ROOT / "results" / "project_b" / "multiport_explicit_certificate.json")
        .read_text(encoding="utf-8")
    )
    assert data["proved_positive"] is True
    clean = Fraction(data["clean_lower_bound"])
    exact = Fraction(data["sigma_cond_lower_bound_exact"])
    assert clean == Fraction(8, 100_000)
    assert exact > clean > 0
    assert data["rayleigh"]["q_interval"][1].startswith("-")
    assert Fraction(data["rayleigh"]["q_interval"][1]) < 0
    assert Fraction(data["rayleigh"]["mu0"]) > 0
    assert Fraction(data["taylor"]["K_AB_upper"]) < 1
    assert Fraction(data["taylor"]["C_F"]) == 2
    assert Fraction(data["fluxes"]["J_min"]) > 0
    assert data["taylor"]["order"] == 50


def test_alltime_complete_positivity_counterexample_certificate():
    data = json.loads(
        (ROOT / "results" / "project_b" / "alltime_counterexample.json")
        .read_text(encoding="utf-8")
    )
    assert data["hidden_dimension"] == 10
    assert data["row_sums_A"] == [18, 16, 7, 22, 22]
    assert data["Q_diagonal"] == [-1] * 5 + [-2] * 5
    assert data["V_row_sums"] == ["1"] * 5
    assert data["R_row_sums"] == ["1"] * 5 + ["2"] * 5
    assert data["horn_inner_product_A"] == -3
    assert data["horn_inner_product_A_prime"] == "-59/20"
    assert data["M0_completely_positive"] is True
    assert all(Fraction(x) > 0 for x in data["M0_diagonal_remainders"])
    assert all(Fraction(x) >= 0 for x in data["M0_cp_offdiag_coefficients"])
    gap = data["explicit_gap_certificate"]
    assert gap["test_function"] == "1_{[3,4]}"
    assert Fraction(gap["a_lower"]) < Fraction(gap["a_upper"])
    assert Fraction(gap["delta_lower"]) > 0
    assert Fraction(gap["gap_exact_lower_bound"]) > Fraction(gap["clean_lower_bound"])
    assert Fraction(gap["clean_lower_bound"]) == Fraction(2, 10**6)
    assert Fraction(gap["flux_lower"]) == Fraction(800, 6341)


def test_multitime_cp_counterexample_certificate():
    data = json.loads(
        (ROOT / "results" / "project_b" / "multitime_cp_counterexample.json")
        .read_text(encoding="utf-8")
    )
    assert data["M_loewner_completely_monotone"] is True
    assert data["M_all_time_completely_positive"] is True
    assert data["hidden_dimension"] == 10
    assert data["Q_diagonal"] == [-1] * 5 + [-1000] * 5
    assert data["V_row_sums"] == ["1"] * 5
    assert data["R_row_sums"] == ["1"] * 5 + ["1000"] * 5
    assert all(Fraction(x) > 0 for x in data["M0_diagonal_dominance_remainders"])
    assert Fraction(data["horn_inner_product_A_prime"]) == Fraction(-59, 20)
    assert Fraction(data["Horn_inner_product_P_K_PT"]) == Fraction(-4476, 15625)
    assert Fraction(data["Horn_inner_product_float"]) < 0
    P = data["compression_P"]
    assert all(x in (0, 1) for row in P for x in row)
    assert sum(sum(row) for row in P) == 10
    assert data["test_measures"]["moments_at_1"] == ["1", "1"]
    assert data["test_measures"]["moments_at_1000"] == ["9/10", "1/10"]


def test_physical_ring_benchmark_certificate():
    data = json.loads(
        (ROOT / "results" / "project_b" / "physical_ring.json")
        .read_text(encoding="utf-8")
    )
    assert data["epsilon"] == 0.05
    assert data["true_sigma_hidden"] > data["observed_R_obs"] > 0.0
    assert data["true_sigma_cond"] > 0.6
    assert data["observed_R_obs"] < 0.01
    assert data["M0_min_eigenvalue"] < 0.0
    assert data["Horn_inner_product_M0"] < 0.0
    assert data["B4i_sigma_cond_lower_bound"] > 0.0003
    assert data["certified_hidden_lower_bound"] > data["observed_R_obs"]
    assert data["relative_improvement_over_R_obs"] > 0.05
    assert all(x > 0 for x in data["fluxes_J_aD"])


def test_project_b_inference_module_basic():
    import numpy as np

    from stochforge.project_b_inference import (
        horn_functional,
        min_eigenvalue,
        b4i_single_window_bound,
    )

    eye = np.eye(5)
    assert horn_functional(eye) == 5.0
    assert min_eigenvalue(eye) == 1.0
    M = lambda t: eye * np.exp(-t)
    out = b4i_single_window_bound(
        M,
        [1.0] * 5,
        window=(0.0, 1.0),
        order=20,
        n_grid=20,
    )
    assert out["Gamma"] > 0.0
    assert np.isfinite(out["bound"])
    assert out["K"].shape == (5, 5)


def test_physical_ring_rigorous_certificate():
    from fractions import Fraction

    data = json.loads(
        (ROOT / "results" / "project_b" / "physical_ring_certificate.json")
        .read_text(encoding="utf-8")
    )
    assert Fraction(data["Delta_lower"]) > 0
    assert Fraction(data["Delta_lower"]) < Fraction(data["Delta_upper"])
    assert Fraction(data["Gamma_upper"]) > 0
    gap = Fraction(data["sigma_cond_lower_bound"])
    clean = Fraction(data["clean_lower_bound"])
    assert gap > clean == Fraction(1, 10000)
    assert all(
        Fraction(x) >= 1 for row in data["ratio_upper_bounds"] for x in row
    )
    assert len(data["fluxes_J_aD"]) == 5

import json

import numpy as np
import pytest
import sympy as sp

from stochforge import (
    BLIND_MAPPING,
    BlindCycleModel,
    entropy_production_rate,
    net_edge_currents,
    observed_kl_rate_semimarkov,
    stationary_distribution,
    symbolic_unidirectional_formulas,
)
def test_default_model_summary_consistency():
    model = BlindCycleModel()
    s = model.summary()
    W = model.generator()
    assert model.mapping.tolist() == [1, 0, 2, 3, 3]
    assert np.array_equal(model.mapping, BLIND_MAPPING)
    assert s["sigma_exact"] == pytest.approx(entropy_production_rate(W), rel=1e-12)
    assert s["observed_kl_rate_exact"] == pytest.approx(
        observed_kl_rate_semimarkov(W, model.mapping)["rate"], rel=1e-12
    )
    assert s["observed_kl_ratio_exact"] == pytest.approx(
        s["observed_kl_rate_exact"] / s["sigma_exact"], rel=1e-12
    )
    assert s["visibility_efficiency_kappa"] == pytest.approx(
        3.0 * (0.9 + 0.1 + 2e-4) / (3.0 * 0.9 + 4.0 * 0.1 + 3.0 * 2e-4), rel=1e-13
    )
    # Blind in currents, visible in observed trajectories.
    assert s["old_mtur_ratio"] < 3e-4
    assert s["old_best_link_ratio"] < 2e-4
    assert s["observed_kl_ratio_exact"] > 0.97
    # JSON serialisable (all plain Python scalars/lists).
    json.dumps(s)


def test_parameter_validation():
    with pytest.raises(ValueError):
        BlindCycleModel(k=0.0)
    with pytest.raises(ValueError):
        BlindCycleModel(a=-0.1)
    with pytest.raises(ValueError):
        BlindCycleModel(a=0.0, b=0.0)
    with pytest.raises(ValueError):
        BlindCycleModel(e=0.0)
    with pytest.raises(ValueError):
        BlindCycleModel(g=-1.0)
    with pytest.raises(ValueError):
        BlindCycleModel(rho=0.0)
    with pytest.raises(ValueError):
        BlindCycleModel(rho=1.0)
    with pytest.raises(ValueError):
        BlindCycleModel(scale=-1.0)
    with pytest.raises(ValueError):
        BlindCycleModel(k=float("nan"))


def test_unidirectional_stationary_matches_generic_solver():
    for pars in (
        {},
        {"a": 0.3, "b": 0.7, "c": 1.7, "d": 0.4, "e": 0.02, "g": 0.03},
        {"a": 2.0, "b": 0.05, "k": 0.5, "e": 0.1, "g": 0.2},
    ):
        model = BlindCycleModel(rho=1e-10, **pars)
        pi_closed = model.stationary_unidirectional()
        pi_num = stationary_distribution(model.generator())
        assert np.all(pi_closed > 0.0)
        assert pi_closed.sum() == pytest.approx(1.0, abs=1e-14)
        assert np.allclose(pi_closed, pi_num, rtol=1e-5, atol=1e-6)


def test_unidirectional_activity_identities():
    for pars in ({}, {"a": 0.2, "b": 0.8, "c": 0.7, "d": 1.3, "e": 0.01, "g": 0.04}):
        model = BlindCycleModel(**pars)
        pi0 = model.stationary_unidirectional()
        W0 = np.zeros((5, 5))
        for (i, j), rate in model.forward_edges.items():
            W0[i, j] += rate
        np.fill_diagonal(W0, -W0.sum(axis=1))
        activity = float(np.sum(pi0[:, None] * (W0 - np.diag(np.diag(W0)))))
        # Forward activity means only forward edges: all off-diagonal entries of W0.
        hidden = model.hidden_activity_unidirectional()
        observed = model.observed_activity_unidirectional()
        assert hidden == pytest.approx(activity, rel=1e-12)
        # The only internal forward jump is 3 -> 4 with stationary flux pi0[3]*scale*c.
        internal = float(pi0[3] * model.scale * model.c)
        assert observed == pytest.approx(hidden - internal, rel=1e-12)
        kappa = model.visibility_efficiency()
        assert kappa == pytest.approx(observed / hidden, rel=1e-12)
        assert 0.75 <= kappa <= 1.0
        assert model.kl_ratio_limit() == pytest.approx(kappa, rel=1e-14)


def test_entropy_production_equals_uniform_affinity_times_net_forward_flux():
    model = BlindCycleModel(a=0.4, b=0.6, e=0.03, g=0.07, rho=0.02, scale=1.7)
    W = model.generator()
    sigma = entropy_production_rate(W)
    pi = stationary_distribution(W)
    J = net_edge_currents(W, pi)
    forward_flux = 0.0
    for (i, j) in model.forward_edges:
        forward_flux += J[i, j]  # J_ij = pi_i W_ij - pi_j W_ji
    expected = np.log(1.0 / model.rho) * forward_flux
    assert sigma == pytest.approx(expected, rel=1e-11)


def test_asymptotic_entropy_production_leading_term():
    model = BlindCycleModel(rho=1e-6)
    sigma = model.entropy_production()
    asymptotic = model.entropy_production_asymptotic()
    # leading ln(1/rho) term with a relative error O(1/ln(1/rho))
    assert asymptotic / sigma == pytest.approx(1.0, abs=0.002)


def test_rho_sweep_converges_to_kappa_with_log_correction():
    model0 = BlindCycleModel()
    kappa = model0.visibility_efficiency()
    ratios = []
    for rho in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        model = BlindCycleModel(rho=rho)
        ratio = model.observed_kl_rate() / model.entropy_production()
        ratios.append(ratio)
        assert ratio <= 1.0 + 1e-9
    assert all(b < a for a, b in zip(ratios, ratios[1:], strict=False))
    assert abs(ratios[-1] - kappa) < 0.005
    # Fit R/sigma = kappa + C/ln(1/rho): intercept close to kappa, R^2 near one.
    rhos = np.array([1e-3, 1e-4, 1e-5, 1e-6])
    x = 1.0 / np.log(1.0 / rhos)
    y = np.array(ratios[1:])
    slope, intercept = np.polyfit(x, y, 1)
    assert abs(intercept - kappa) < 1e-3
    assert slope > 0.0
    assert np.max(np.abs(y - (intercept + slope * x))) < 2e-5


def test_slow_trap_tur_asymptotic_matches_exact_single_link_bound():
    model = BlindCycleModel(e=1e-3, g=1e-3)
    bounds = model.old_bounds()
    predicted = model.single_link_tur_slow_trap_asymptotic()
    assert predicted == pytest.approx(4.1e-3, rel=1e-12)
    assert bounds["best_link_tur_bound"] == pytest.approx(predicted, rel=5e-3)
    # MTUR over all observed links is larger but still linear in eta.
    assert bounds["mtur_bound"] >= bounds["best_link_tur_bound"] - 1e-15
    assert bounds["mtur_bound"] / 1e-3 == pytest.approx(8.2, rel=3e-2)


def test_eta_sweep_current_bounds_vanish_while_kl_ratio_stays_high():
    small = BlindCycleModel(e=1e-4, g=1e-4)
    large = BlindCycleModel(e=1e-3, g=1e-3)
    s_small = small.summary()
    s_large = large.summary()
    # Linear scaling of the old bounds with eta.
    ratio_mtur = s_small["old_mtur_bound"] / s_large["old_mtur_bound"]
    ratio_link = s_small["old_best_link_tur_bound"] / s_large["old_best_link_tur_bound"]
    assert ratio_mtur == pytest.approx(0.1, rel=3e-2)
    assert ratio_link == pytest.approx(0.1, rel=3e-2)
    # Blindness increases, but exact trajectory visibility is nearly unchanged.
    assert s_small["old_mtur_ratio"] < 2e-4
    assert s_small["old_best_link_ratio"] < 1e-4
    assert s_small["observed_kl_ratio_exact"] > 0.97
    assert abs(s_small["observed_kl_ratio_exact"] - s_large["observed_kl_ratio_exact"]) < 1e-3
    assert s_small["sigma_exact"] == pytest.approx(s_large["sigma_exact"], rel=2e-3)


def test_trap_renewal_time_estimates_match_order_of_magnitude():
    model = BlindCycleModel(e=2e-4, g=2e-4)
    pi0 = model.stationary_unidirectional()
    assert model.trap_occupation_unidirectional() == pytest.approx(float(pi0[2]), rel=1e-12)
    # e = g = eta and W_active = 3.1 give trap occupation 1 / (3.1 + 1).
    assert model.trap_occupation_unidirectional() == pytest.approx(1.0 / 4.1, rel=1e-4)
    assert model.mean_trap_time() == pytest.approx(5000.0, rel=1e-12)
    assert model.mean_active_excursion() == pytest.approx(3.1 / 2e-4, rel=1e-12)
    pi_exact = stationary_distribution(model.generator())
    assert pi_exact[2] == pytest.approx(pi0[2], rel=1e-3)


def test_branch_sweep_and_singular_endpoint():
    # For a > 0 the exact KL ratio approaches kappa; at a = 0 the forced
    # internal jump makes the observed-path KL rate recover all of sigma.
    model_regular = BlindCycleModel(a=0.2, b=0.8, rho=1e-8)
    assert abs(model_regular.kl_ratio_limit() - model_regular.visibility_efficiency()) < 1e-14
    assert abs(model_regular.observed_kl_rate() / model_regular.entropy_production()
               - model_regular.kl_ratio_limit()) < 0.05
    model_singular = BlindCycleModel(a=0.0, b=1.0, rho=1e-8)
    assert model_singular.visibility_efficiency() == pytest.approx(0.75, abs=1e-4)
    assert model_singular.kl_ratio_limit() == 1.0
    ratio = model_singular.observed_kl_rate() / model_singular.entropy_production()
    assert ratio == pytest.approx(1.0, rel=1e-7)


def test_symbolic_unidirectional_formulas_match_numeric():
    formulas = symbolic_unidirectional_formulas()
    model = BlindCycleModel(a=0.35, b=0.65, c=1.3, d=0.8, e=0.02, g=0.04, k=1.4)
    subs = {formulas["symbols"][name]: getattr(model, name) for name in ("k", "a", "b", "c", "d", "e", "g")}
    pi_sym = np.array([float(expr.subs(subs)) for expr in formulas["pi"]])
    assert np.allclose(pi_sym, model.stationary_unidirectional(), rtol=1e-12, atol=1e-14)
    assert float(formulas["A_hidden"].subs(subs)) == pytest.approx(
        model.hidden_activity_unidirectional(), rel=1e-12
    )
    assert float(formulas["A_obs"].subs(subs)) == pytest.approx(
        model.observed_activity_unidirectional(), rel=1e-12
    )
    assert float(formulas["kappa"].subs(subs)) == pytest.approx(
        model.visibility_efficiency(), rel=1e-12
    )
    assert float(formulas["W_active"].subs(subs)) == pytest.approx(
        model.active_state_weight(), rel=1e-12
    )
    assert float(formulas["B_link"].subs(subs)) == pytest.approx(
        model.single_link_tur_slow_trap_asymptotic(), rel=1e-12
    )
    # kappa simplifies exactly to 3(a+b+e)/(3a+4b+3e)
    k, a, b, e = (formulas["symbols"][name] for name in ("k", "a", "b", "e"))
    assert sp.simplify(formulas["kappa"] - 3 * (a + b + e) / (3 * a + 4 * b + 3 * e)) == 0


def test_observed_kl_detail_edges_and_stationarity():
    model = BlindCycleModel()
    detail = model.observed_kl_detail()
    edges = detail["edge_states"]
    rho = detail["edge_stationary"]
    assert len(edges) == detail["n_edges"] == 10
    assert rho.shape == (10,)
    assert rho.sum() == pytest.approx(1.0, abs=1e-14)
    assert np.all(rho >= 0.0)
    assert detail["mean_wait"] == pytest.approx(1.0 / detail["observed_jump_rate"], rel=1e-14)
    # hidden activity identity in the unidirectional limit / finite rho
    assert detail["observed_jump_rate"] > 0.0

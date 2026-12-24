import numpy as np
import pytest

from stochforge import (
    BoundResult,
    InferenceError,
    ObservationModel,
    alternating_ring_example,
    current_increments,
    entropy_production_rate,
    evaluate_bounds,
    exact_observed_entropy_production,
    lumped_generator,
    observed_current_increments,
    observed_link_tur_bound,
    observed_mtur_bound,
    random_ctmc_benchmark,
    random_hidden_ctmc,
    wtd_bound,
    wtd_bound_for_model,
)
from stochforge.counting import long_time_cumulants
from stochforge.mtur import long_time_current_covariance, mtur_precision


def test_observed_current_increments_basics_and_errors():
    m = ObservationModel.trivial(4)
    d = observed_current_increments(m, (1, 2))
    assert np.array_equal(d, current_increments(4, 1, 2))
    model = ObservationModel.from_mapping([0, 0, 1, 1, 2])
    d2 = observed_current_increments(model, (0, 1))
    # +1 for block0 -> block1, -1 for block1 -> block0, zero otherwise
    expected = np.zeros((5, 5))
    expected[np.ix_([0, 1], [2, 3])] = 1.0
    expected[np.ix_([2, 3], [0, 1])] = -1.0
    assert np.array_equal(d2, expected)
    assert np.allclose(d2, -d2.T)
    with pytest.raises(InferenceError):
        observed_current_increments(ObservationModel.from_emission([[0.5, 0.2], [0.5, 0.8]]), (0, 1))
    with pytest.raises(InferenceError):
        observed_current_increments(model, (0, 0))
    with pytest.raises(InferenceError):
        observed_current_increments(model, (0, 3))
    with pytest.raises(InferenceError):
        observed_current_increments(model, (0, -1))
    with pytest.raises(InferenceError):
        observed_current_increments("not a model", (0, 1))


def test_bound_result_dataclass_and_tur_link_formula():
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=21, lumpable=False)
    W, model = ex["W"], ex["model"]
    res = observed_link_tur_bound(W, model, (0, 1))
    assert isinstance(res, BoundResult)
    assert res.name == "TUR_link" and res.scope == "sigma_micro"
    d = observed_current_increments(model, (0, 1))
    lt = long_time_cumulants(W, d)
    expected = 2.0 * lt["mean_rate"] ** 2 / lt["variance_rate"]
    assert res.bound == pytest.approx(expected, rel=1e-12)
    assert res.details["mean_rate"] == pytest.approx(lt["mean_rate"])
    assert res.details["variance_rate"] == pytest.approx(lt["variance_rate"])
    dct = res.as_dict()
    assert set(dct) == {"name", "bound", "scope", "details"}
    assert dct["bound"] == res.bound
    # boundary cases: zero mean or zero variance yield a trivial zero bound
    W_eq = np.array([[-1.0, 1.0], [1.0, -1.0]])
    m_eq = ObservationModel.trivial(2)
    assert observed_link_tur_bound(W_eq, m_eq, (0, 1)).bound == pytest.approx(0.0, abs=1e-15)


def test_mtur_bound_single_and_multiple_links():
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=22, lumpable=False)
    W, model = ex["W"], ex["model"]
    links = [(0, 1), (1, 2), (2, 0)]
    single = observed_mtur_bound(W, model, [(0, 1)])
    tur = observed_link_tur_bound(W, model, (0, 1))
    assert single.bound == pytest.approx(tur.bound, rel=1e-12, abs=1e-14)
    res = observed_mtur_bound(W, model, links)
    assert res.name == "MTUR" and res.scope == "sigma_micro"
    ds = [observed_current_increments(model, lk) for lk in links]
    lt = long_time_current_covariance(W, ds)
    assert res.bound == pytest.approx(2.0 * mtur_precision(lt["mean_rate"], lt["covariance_rate"]), rel=1e-12)
    # multi-current MTUR is at least as tight as every individual current bound
    for lk in links:
        assert res.bound >= observed_link_tur_bound(W, model, lk).bound - 1e-10
    # and never exceeds exact sigma
    assert res.bound <= entropy_production_rate(W) + 1e-8
    with pytest.raises(InferenceError):
        observed_mtur_bound(W, model, [])
    with pytest.raises(InferenceError):
        observed_mtur_bound(W, model, [(0, 0)])


def test_bounds_valid_on_random_hidden_chains():
    for seed in range(12):
        ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=100 + seed, lumpable=False)
        W, model = ex["W"], ex["model"]
        sigma = entropy_production_rate(W)
        links = [(0, 1), (1, 2), (0, 2)]
        b_tur = observed_link_tur_bound(W, model, links[0])
        b_mtur = observed_mtur_bound(W, model, links)
        assert 0.0 <= b_tur.bound <= sigma + 1e-8
        assert 0.0 <= b_mtur.bound <= sigma + 1e-8
        assert b_mtur.bound >= b_tur.bound - 1e-10
        out = evaluate_bounds(W, model, link=links[0], links=links, include_wtd=False)
        assert out["best_sigma_micro_bound"] <= sigma + 1e-8
        names = [b.name for b in out["bounds"]]
        assert names == ["TUR_link", "MTUR"]
        assert out["sigma_observed"] is None  # non-lumpable in general
        assert out["best_sigma_observed_bound"] is None


def test_wtd_bound_for_trivial_and_lumped_models():
    # fully observed chain: scope sigma_micro and matches wtd_bound directly
    ex = random_ctmc_benchmark(n=4, seed=4)
    W, model = ex["W"], ex["model"]
    link = (0, 1)
    res = wtd_bound_for_model(W, model, link, n_grid=3000, tail_factor=30.0)
    direct = wtd_bound(W, link, n_grid=3000, tail_factor=30.0)
    assert res.scope == "sigma_micro"
    assert res.name == "WTD"
    assert res.bound == pytest.approx(direct["sigma_L"], rel=1e-13)
    assert res.bound <= entropy_production_rate(W) + 1e-8
    # strongly lumpable nontrivial observation: scope sigma_observed
    exl = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=8, lumpable=True)
    Wl, ml = exl["W"], exl["model"]
    W_obs = lumped_generator(Wl, ml)
    res_l = wtd_bound_for_model(Wl, ml, (0, 1), n_grid=3000, tail_factor=30.0)
    direct_l = wtd_bound(W_obs, (0, 1), n_grid=3000, tail_factor=30.0)
    assert res_l.scope == "sigma_observed"
    assert res_l.bound == pytest.approx(direct_l["sigma_L"], rel=1e-13)
    assert res_l.bound <= entropy_production_rate(W_obs) + 1e-8
    # non-lumpable model cannot use the single-link WTD formula
    exn = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=9, lumpable=False)
    with pytest.raises(InferenceError):
        wtd_bound_for_model(exn["W"], exn["model"], (0, 1))
    # stochastic observation also rejected
    stoch = ObservationModel.from_emission([[0.7, 0.2], [0.3, 0.8]])
    with pytest.raises(InferenceError):
        wtd_bound_for_model(W[:2, :2] if False else np.array([[-1.0, 1.0], [0.5, -0.5]]), stoch, (0, 1))


def test_exact_observed_entropy_and_evaluate_bounds_lumpable():
    ring = alternating_ring_example()
    assert exact_observed_entropy_production(ring["W"], ring["model"]) == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(InferenceError):
        exact_observed_entropy_production(ring["W"], ObservationModel.from_emission([[0.5, 0.2], [0.5, 0.8]]))
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=31, lumpable=True)
    W, model = ex["W"], ex["model"]
    out = evaluate_bounds(W, model, link=(0, 1), links=[(0, 1), (1, 2)], include_wtd=True,
                          wtd_kwargs={"n_grid": 3000, "tail_factor": 30.0})
    assert out["sigma_exact"] == pytest.approx(entropy_production_rate(W), rel=1e-14)
    assert out["sigma_observed"] == pytest.approx(entropy_production_rate(lumped_generator(W, model)), rel=1e-12)
    assert out["wtd_skipped"] is None
    names = [b.name for b in out["bounds"]]
    assert names == ["TUR_link", "MTUR", "WTD"]
    scopes = {b.name: b.scope for b in out["bounds"]}
    assert scopes == {"TUR_link": "sigma_micro", "MTUR": "sigma_micro", "WTD": "sigma_observed"}
    for b in out["bounds"]:
        if b.scope == "sigma_micro":
            assert b.bound <= out["sigma_exact"] + 1e-8
        else:
            assert b.bound <= out["sigma_observed"] + 1e-8
    assert out["best_sigma_micro_bound"] == pytest.approx(max(b.bound for b in out["bounds"] if b.scope == "sigma_micro"))
    assert out["best_sigma_observed_bound"] == pytest.approx(out["sigma_observed"], rel=1e-8)


def test_evaluate_bounds_errors_and_nonlumpable_skip():
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=32, lumpable=False)
    W, model = ex["W"], ex["model"]
    out = evaluate_bounds(W, model, include_wtd=True)
    assert out["wtd_skipped"] is not None
    assert [b.name for b in out["bounds"]] == ["TUR_link", "MTUR"]
    assert out["link"] in [(0, 1), (0, 2), (1, 2)] or out["link"] in [(1, 0), (2, 0), (2, 1)]
    assert out["best_sigma_micro_bound"] <= out["sigma_exact"] + 1e-8
    # stochastic observation / wrong sizes / invalid links
    wrong = ObservationModel.trivial(4)
    with pytest.raises(InferenceError):
        evaluate_bounds(W, wrong)
    with pytest.raises(InferenceError):
        evaluate_bounds(W, model, link=(0, 0))
    stoch = ObservationModel.from_emission(np.array([[0.7, 0.2], [0.3, 0.8]]))
    with pytest.raises(InferenceError):
        evaluate_bounds(np.array([[-1.0, 1.0], [0.5, -0.5]]), stoch)
    # trivial one-state model: no links are evaluated
    W1 = np.zeros((1, 1))
    out1 = evaluate_bounds(W1, ObservationModel.trivial(1), include_wtd=True)
    assert out1["bounds"] == []
    assert out1["wtd_skipped"] == "fewer than two observed states"
    assert out1["sigma_exact"] == 0.0

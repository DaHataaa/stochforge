import numpy as np
import pytest

from stochforge import (
    EstimatorError,
    current_increments,
    estimate_mtur_bound_from_samples,
    estimate_tur_bound_from_samples,
    gillespie_ensemble,
    integrated_current_from_compressed,
    integrated_currents_from_ensemble,
    long_time_cumulants,
    random_ctmc_benchmark,
    tur_sigma_bound,
)
from stochforge.mtur import mtur_precision


def test_integrated_current_from_compressed_and_ensemble():
    compressed = {"counts": np.array([[0, 5, 1], [2, 0, 3], [1, 0, 0]])}
    assert integrated_current_from_compressed(compressed, (0, 1)) == 3.0
    assert integrated_current_from_compressed(compressed, (1, 2)) == 3.0
    assert integrated_current_from_compressed(compressed, (2, 0)) == 0.0
    assert integrated_current_from_compressed(compressed, (1, 0)) == -3.0
    with pytest.raises(EstimatorError):
        integrated_current_from_compressed(compressed, (0, 0))
    with pytest.raises(EstimatorError):
        integrated_current_from_compressed(compressed, (0, 3))
    with pytest.raises(EstimatorError):
        integrated_current_from_compressed({"counts": np.zeros((2, 3))}, (0, 1))
    paths = [{"compressed": compressed}, compressed, {"counts": np.array([[0, 1], [4, 0]])}]
    vals = integrated_currents_from_ensemble(paths, (0, 1))
    assert np.allclose(vals, [3.0, 3.0, -3.0])
    with pytest.raises(EstimatorError):
        integrated_currents_from_ensemble([{"foo": 1}], (0, 1))
    with pytest.raises(EstimatorError):
        integrated_currents_from_ensemble([None], (0, 1))  # type: ignore[list-item]
    assert integrated_currents_from_ensemble([], (0, 1)).size == 0


def test_tur_estimator_on_gaussian_samples():
    rng = np.random.default_rng(0)
    T = 2.0
    mu, var_rate = 0.6, 0.45
    true_bound = 2.0 * mu * mu / var_rate
    n = 30000
    J = rng.normal(loc=mu * T, scale=np.sqrt(var_rate * T), size=n)
    out = estimate_tur_bound_from_samples(J, T, confidence=0.95, n_boot=300, seed=5)
    assert out["estimator"] == "TUR"
    assert out["sigma_bound"] == pytest.approx(true_bound, rel=0.05)
    assert out["ci_low"] <= out["sigma_bound"] <= out["ci_high"]
    assert out["ci_low"] <= true_bound <= out["ci_high"]
    assert out["mean_rate"] == pytest.approx(mu, rel=0.03)
    assert out["variance_rate"] == pytest.approx(var_rate, rel=0.05)
    assert out["n_samples"] == n and out["n_boot"] == 300
    assert out["total_time"] == T and out["confidence"] == 0.95
    # deterministic given the seed
    out2 = estimate_tur_bound_from_samples(J, T, confidence=0.95, n_boot=300, seed=5)
    assert out2 == out
    # single sample edge: constant currents -> zero variance -> zero bound, CI [0, 0]
    const = estimate_tur_bound_from_samples(np.ones(10), 1.0, n_boot=50, seed=1)
    assert const["sigma_bound"] == 0.0
    assert const["ci_low"] == 0.0 and const["ci_high"] == 0.0


def test_tur_estimator_on_simulated_ctmc_paths():
    ex = random_ctmc_benchmark(n=4, seed=6)
    W = ex["W"]
    d = current_increments(4, 0, 1)
    T = 5.0
    ens = gillespie_ensemble(W, ex["pi"], T, n_traj=30000, seed=11, d=d)
    out = estimate_tur_bound_from_samples(ens["current"], T, n_boot=200, seed=3)
    lt = long_time_cumulants(W, d)
    true_asym = tur_sigma_bound(lt["mean_rate"], lt["variance_rate"])
    assert out["mean_rate"] == pytest.approx(lt["mean_rate"], rel=0.03)
    assert out["sigma_bound"] == pytest.approx(true_asym, rel=0.12)
    assert out["ci_low"] <= out["ci_high"]
    # the estimated bound never exceeds exact sigma by more than finite-sample noise here
    assert out["ci_high"] <= ex["sigma_exact"] * 1.5 + 0.5 if ex["sigma_exact"] > 0 else True


def test_tur_estimator_validation():
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0], 1.0)
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0, 2.0], 0.0)
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0, 2.0], -1.0)
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0, 2.0], 1.0, confidence=1.0)
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0, 2.0], 1.0, confidence=0.0)
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0, 2.0], 1.0, n_boot=0)
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0, np.nan], 1.0)
    with pytest.raises(EstimatorError):
        estimate_tur_bound_from_samples([1.0, np.inf], 1.0)


def test_mtur_estimator_bivariate_normal_and_1d_consistency():
    rng = np.random.default_rng(2)
    T = 3.0
    mean = np.array([0.5, -0.3])
    cov_rate = np.array([[0.5, 0.12], [0.12, 0.7]])
    true_bound = 2.0 * mtur_precision(mean, cov_rate)
    n = 40000
    X = rng.multivariate_normal(mean * T, cov_rate * T, size=n)
    out = estimate_mtur_bound_from_samples(X, T, confidence=0.95, n_boot=200, seed=7)
    assert out["estimator"] == "MTUR"
    assert out["n_currents"] == 2 and out["n_samples"] == n
    assert out["sigma_bound"] == pytest.approx(true_bound, rel=0.05)
    assert out["ci_low"] <= true_bound <= out["ci_high"]
    # 1-D input is accepted and agrees with the TUR plug-in bound on the same data
    J = X[:, 0]
    out1 = estimate_mtur_bound_from_samples(J, T, n_boot=50, seed=1)
    tur = estimate_tur_bound_from_samples(J, T, n_boot=50, seed=1)
    assert out1["n_currents"] == 1
    assert out1["sigma_bound"] == pytest.approx(tur["sigma_bound"], rel=1e-12)
    # deterministic bootstrap with same seed
    out2 = estimate_mtur_bound_from_samples(X, T, confidence=0.95, n_boot=200, seed=7)
    assert out2 == out


def test_mtur_estimator_validation():
    with pytest.raises(EstimatorError):
        estimate_mtur_bound_from_samples(np.ones((1, 2)), 1.0)
    with pytest.raises(EstimatorError):
        estimate_mtur_bound_from_samples(np.ones((5, 0)), 1.0)
    with pytest.raises(EstimatorError):
        estimate_mtur_bound_from_samples(np.ones((5, 2)), 0.0)
    with pytest.raises(EstimatorError):
        estimate_mtur_bound_from_samples(np.ones((5, 2)), 1.0, confidence=1.2)
    with pytest.raises(EstimatorError):
        estimate_mtur_bound_from_samples(np.ones((5, 2)), 1.0, n_boot=0)
    bad = np.ones((5, 2))
    bad[0, 0] = np.nan
    with pytest.raises(EstimatorError):
        estimate_mtur_bound_from_samples(bad, 1.0)
    # zero covariance and zero mean: precision 0 -> bound 0
    out = estimate_mtur_bound_from_samples(np.zeros((10, 3)), 1.0, n_boot=20, seed=1)
    assert out["sigma_bound"] == 0.0

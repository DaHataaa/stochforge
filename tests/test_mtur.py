import numpy as np
import pytest

from sttools import (
    current_increments,
    entropy_production_rate,
    finite_time_current_moments,
    long_time_cumulants,
    stationary_distribution,
)
from sttools.mtur import (
    best_current_combination,
    check_mtur,
    finite_time_current_covariance,
    long_time_current_covariance,
    mtur_matrix,
    mtur_precision,
    mtur_ratio,
    mtur_sigma_bound,
)


def random_generator(n=5, seed=1):
    rng = np.random.default_rng(seed)
    W = rng.random((n, n)) + 0.05
    np.fill_diagonal(W, 0.0)
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def ring_generator(affinity: float, n: int = 3) -> np.ndarray:
    kp = np.exp(affinity / (2 * n))
    km = np.exp(-affinity / (2 * n))
    W = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        W[i, j] += kp
        W[j, i] += km
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def test_long_time_covariance_matches_pairwise_combinations():
    W = random_generator(5, seed=4)
    currents = [
        current_increments(5, 0, 1),
        current_increments(5, 1, 2),
        current_increments(5, 2, 0),
    ]
    lt = long_time_current_covariance(W, currents)
    C = lt["covariance_rate"]
    assert C.shape == (3, 3)
    assert np.allclose(C, C.T, atol=1e-14)
    j = lt["mean_rate"]
    for a in range(3):
        la = long_time_cumulants(W, currents[a])
        assert j[a] == pytest.approx(la["mean_rate"], rel=1e-10, abs=1e-12)
        assert C[a, a] == pytest.approx(la["variance_rate"], rel=1e-10, abs=1e-12)
        for b in range(a + 1, 3):
            lab = long_time_cumulants(W, currents[a] + currents[b])
            cov_ab = 0.5 * (lab["variance_rate"] - la["variance_rate"] - long_time_cumulants(W, currents[b])["variance_rate"])
            assert C[a, b] == pytest.approx(cov_ab, rel=1e-9, abs=1e-11)


def test_finite_time_covariance_matches_single_current_and_pairwise_identity():
    W = random_generator(5, seed=5)
    currents = [
        current_increments(5, 0, 1),
        current_increments(5, 1, 2),
        current_increments(5, 2, 0),
    ]
    p0 = stationary_distribution(W)
    t = 2.5
    ft = finite_time_current_covariance(W, currents, t, p0)
    single = finite_time_current_moments(W, currents[0], t, p0)
    assert ft["mean"][0] == pytest.approx(single["mean"], rel=1e-10, abs=1e-12)
    assert ft["covariance"][0, 0] == pytest.approx(single["variance"], rel=1e-9, abs=1e-11)
    assert ft["mgf"] == pytest.approx(1.0, abs=1e-10)
    assert ft["mean"].shape == (3,)
    assert ft["covariance"].shape == (3, 3)
    assert np.allclose(ft["covariance"], ft["covariance"].T, atol=1e-12)
    for a in range(3):
        for b in range(a + 1, 3):
            ab = finite_time_current_moments(W, currents[a] + currents[b], t, p0)
            cov_ab = 0.5 * (
                ab["variance"]
                - finite_time_current_moments(W, currents[a], t, p0)["variance"]
                - finite_time_current_moments(W, currents[b], t, p0)["variance"]
            )
            assert ft["covariance"][a, b] == pytest.approx(cov_ab, rel=1e-8, abs=1e-10)


def test_finite_time_covariance_converges_to_long_time_rate():
    W = random_generator(4, seed=6)
    currents = [current_increments(4, 0, 1), current_increments(4, 1, 2)]
    lt = long_time_current_covariance(W, currents)
    t = 300.0
    ft = finite_time_current_covariance(W, currents, t)
    assert np.allclose(ft["mean"] / t, lt["mean_rate"], atol=1e-3)
    assert np.allclose(ft["covariance"] / t, lt["covariance_rate"], atol=2e-3)


def test_mtur_satisfied_for_single_and_multiple_currents():
    W = random_generator(5, seed=1)
    currents = [
        current_increments(5, 0, 1),
        current_increments(5, 1, 2),
        current_increments(5, 2, 0),
    ]
    sigma = entropy_production_rate(W)
    lt = long_time_current_covariance(W, currents)
    mean, cov = lt["mean_rate"], lt["covariance_rate"]
    res = check_mtur(sigma, mean, cov)
    assert res["satisfied"]
    assert res["matrix_psd"]
    assert res["ratio"] >= 2.0 - 1e-8
    assert res["sigma_bound"] <= sigma + 1e-10
    assert res["ratio"] == pytest.approx(sigma / mtur_precision(mean, cov), rel=1e-12)
    assert mtur_sigma_bound(mean, cov) == pytest.approx(2.0 * mtur_precision(mean, cov), rel=1e-12)
    assert mtur_ratio(sigma, mean, cov) == pytest.approx(res["ratio"], rel=1e-12)
    M = mtur_matrix(mean, cov, sigma)
    assert np.linalg.eigvalsh(M)[0] >= -1e-10
    # The combined MTUR bound is at least as tight as every individual bound:
    # 2 * precision >= 2 * j_a^2 / C_aa  <=>  ratio <= per_current_ratio[a].
    assert res["ratio"] <= min(res["per_current_ratio"]) + 1e-9
    for a in range(3):
        single_prec = mean[a] ** 2 / cov[a, a]
        assert mtur_precision(mean, cov) >= single_prec - 1e-10


def test_best_current_combination_is_optimal():
    W = random_generator(5, seed=8)
    currents = [current_increments(5, i, (i + 1) % 5) for i in range(5)]
    lt = long_time_current_covariance(W, currents)
    mean, cov = lt["mean_rate"], lt["covariance_rate"]
    best = best_current_combination(mean, cov)
    w = best["weights"]
    assert best["precision"] == pytest.approx(mtur_precision(mean, cov), rel=1e-9)
    assert best["precision"] == pytest.approx(best["mean"] ** 2 / best["variance"], rel=1e-8)
    assert best["sigma_bound"] == pytest.approx(mtur_sigma_bound(mean, cov), rel=1e-9)
    # Any random combination cannot beat the optimal one.
    rng = np.random.default_rng(0)
    for _ in range(20):
        v = rng.normal(size=mean.size)
        prec = float((v @ mean) ** 2 / (v @ cov @ v))
        assert prec <= best["precision"] + 1e-10


def test_ring_motor_saturates_tur_near_equilibrium():
    W = ring_generator(1e-2, n=3)
    sigma = entropy_production_rate(W)
    d = current_increments(3, 0, 1)
    lt = long_time_current_covariance(W, [d])
    res = check_mtur(sigma, lt["mean_rate"], lt["covariance_rate"])
    assert res["satisfied"]
    assert res["ratio"] == pytest.approx(2.0, abs=2e-3)

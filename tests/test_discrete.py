import numpy as np
import pytest

from stochforge import current_increments
from stochforge.discrete import (
    dtmc_check_tur,
    dtmc_entropy_production,
    dtmc_finite_time_moments,
    dtmc_long_time_cumulants,
    dtmc_rate_function,
    dtmc_scgf,
    dtmc_sigma_bound,
    dtmc_stationary,
    dtmc_tilted_matrix,
    dtmc_tur_ratio,
    validate_transition_matrix,
)
from stochforge.markov import MarkovChainError


def random_chain(n=4, seed=1):
    rng = np.random.default_rng(seed)
    P = rng.random((n, n)) + 0.05
    P /= P.sum(axis=1, keepdims=True)
    return P


def biased_ring(n=3, p=0.6):
    q = 1.0 - p
    P = np.zeros((n, n))
    for i in range(n):
        P[i, (i + 1) % n] += p
        P[i, (i - 1) % n] += q
    return P


def test_transition_matrix_validation_and_stationary():
    P = np.array([[0.7, 0.3], [0.4, 0.6]])
    validate_transition_matrix(P)
    assert np.allclose(P.sum(axis=1), 1.0)
    pi = dtmc_stationary(P)
    assert pi.sum() == pytest.approx(1.0)
    assert np.allclose(pi @ P, pi, atol=1e-12)
    # Detailed balance: pi_0 * 0.3 == pi_1 * 0.4.
    assert pi[0] * 0.3 == pytest.approx(pi[1] * 0.4, rel=1e-12)
    with pytest.raises(MarkovChainError):
        validate_transition_matrix(np.array([[0.5, 0.4], [0.2, 0.8]]))
    with pytest.raises(MarkovChainError):
        validate_transition_matrix(np.array([[1.2, -0.2], [0.3, 0.7]]))
    # Periodic (deterministic cycle) still has a unique uniform stationary state.
    P3 = np.roll(np.eye(3), -1, axis=1)
    assert np.allclose(dtmc_stationary(P3), np.ones(3) / 3.0, atol=1e-12)


def test_entropy_production_zero_and_positive():
    P = np.array([[0.7, 0.3], [0.4, 0.6]])
    assert dtmc_entropy_production(P) == pytest.approx(0.0, abs=1e-14)
    W = biased_ring(3, 0.6)
    sigma = dtmc_entropy_production(W)
    assert sigma == pytest.approx(0.2 * np.log(0.6 / 0.4), rel=1e-12)
    # Unidirectional cycle has infinite entropy production per step.
    P3 = np.roll(np.eye(3), -1, axis=1)
    assert dtmc_entropy_production(P3) == float("inf")


def test_finite_time_moments_match_brute_recurrence():
    P = random_chain(4, seed=2)
    d = current_increments(4, 0, 1)
    rng = np.random.default_rng(3)
    p0 = rng.random(4)
    p0 /= p0.sum()
    P1 = P * d
    P2 = P * d * d
    for steps in (0, 1, 2, 7, 25):
        a = p0.copy()
        x = np.zeros(4)
        y = np.zeros(4)
        for _ in range(steps):
            y = y @ P + 2.0 * (x @ P1) + a @ P2
            x = x @ P + a @ P1
            a = a @ P
        res = dtmc_finite_time_moments(P, d, steps, p0)
        assert res["mean"] == pytest.approx(float(x.sum()), rel=1e-10, abs=1e-12)
        assert res["variance"] == pytest.approx(float(y.sum() - x.sum() ** 2), rel=1e-8, abs=1e-10)
        assert res["mgf"] == pytest.approx(1.0, abs=1e-10)


def test_long_time_cumulants_match_scgf_derivatives_and_large_n():
    P = random_chain(4, seed=2)
    d = current_increments(4, 0, 1)
    lt = dtmc_long_time_cumulants(P, d)
    h = 1e-4
    fd1 = (dtmc_scgf(P, d, h) - dtmc_scgf(P, d, -h)) / (2 * h)
    fd2 = (dtmc_scgf(P, d, h) - 2 * dtmc_scgf(P, d, 0.0) + dtmc_scgf(P, d, -h)) / h**2
    assert lt["mean_rate"] == pytest.approx(fd1, rel=1e-5)
    assert lt["variance_rate"] == pytest.approx(fd2, rel=1e-3)
    big = dtmc_finite_time_moments(P, d, 5000)
    assert big["mean"] / 5000 == pytest.approx(lt["mean_rate"], rel=1e-8)
    assert big["variance"] / 5000 == pytest.approx(lt["variance_rate"], rel=1e-3)


def test_tilted_matrix_scgf_and_rate_function():
    P = biased_ring(3, 0.6)
    d = current_increments(3, 0, 1)
    M = dtmc_tilted_matrix(P, d, 0.0)
    assert np.allclose(M, P)
    assert dtmc_scgf(P, d, 0.0) == pytest.approx(0.0, abs=1e-12)
    lt = dtmc_long_time_cumulants(P, d)
    I = dtmc_rate_function(P, d, [lt["mean_rate"] - 0.1, lt["mean_rate"], lt["mean_rate"] + 0.1])
    assert I.shape == (3,)
    assert I[1] == pytest.approx(0.0, abs=1e-6)
    assert np.all(I >= 0.0)
    assert I[0] > 0.0 and I[2] > 0.0


def test_discrete_time_tur_and_naive_ratio():
    # Valid embedded-CTMC bound holds on random chains.
    for seed in range(12):
        rng = np.random.default_rng(seed)
        n = int(rng.integers(3, 6))
        P = random_chain(n, seed=seed)
        i, j = rng.choice(n, size=2, replace=False)
        d = current_increments(n, int(i), int(j))
        sigma = dtmc_entropy_production(P)
        lt = dtmc_long_time_cumulants(P, d)
        if abs(lt["mean_rate"]) < 1e-8 or lt["variance_rate"] < 1e-12:
            continue
        res = dtmc_check_tur(sigma, lt["mean_rate"], lt["variance_rate"])
        assert res["satisfied"], seed
        assert res["ratio"] >= 2.0 - 1e-8
        assert res["sigma_bound"] <= sigma + 1e-9
        assert res["ratio"] == pytest.approx(
            dtmc_tur_ratio(sigma, lt["mean_rate"], lt["variance_rate"]), rel=1e-12
        )
        assert dtmc_sigma_bound(lt["mean_rate"], lt["variance_rate"]) == pytest.approx(
            2.0 * lt["mean_rate"] ** 2 / (lt["variance_rate"] + lt["mean_rate"] ** 2)
        )
    # Biased ring: the embedded-CTMC bound is satisfied while the naive
    # per-step product dips below 2.
    P = biased_ring(3, 0.6)
    d = current_increments(3, 0, 1)
    sigma = dtmc_entropy_production(P)
    lt = dtmc_long_time_cumulants(P, d)
    res = dtmc_check_tur(sigma, lt["mean_rate"], lt["variance_rate"])
    assert res["satisfied"]
    assert res["naive_ratio"] < 2.0
    assert res["ratio"] > 2.0

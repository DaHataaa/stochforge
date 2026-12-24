import numpy as np
import pytest

from stochforge import (
    check_tur,
    cumulants_numeric,
    current_increments,
    entropy_production_rate,
    finite_time_current_moments,
    long_time_cumulants,
    scgf,
    stationary_distribution,
    tilted_generator,
    tur_ratio,
    tur_sigma_bound,
)


def random_generator(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    W = rng.random((n, n)) + 0.1
    np.fill_diagonal(W, 0.0)
    W[0, 1] += 2.0
    W[1, 2] += 1.0
    W[2, 0] += 1.5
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


def test_current_increments_and_tilt():
    d = current_increments(3, 0, 1)
    assert d[0, 1] == 1.0 and d[1, 0] == -1.0
    assert np.allclose(np.diag(d), 0.0)
    W = ring_generator(1.0)
    Wt = tilted_generator(W, d, 0.0)
    assert np.allclose(Wt, W)
    assert scgf(W, d, 0.0) == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(ValueError):
        current_increments(3, 1, 1)


def test_finite_time_moments_zero_and_small_time():
    W = random_generator(4, 1)
    d = current_increments(4, 0, 1)
    out0 = finite_time_current_moments(W, d, 0.0)
    assert out0["mean"] == 0.0 and out0["variance"] == 0.0
    out = finite_time_current_moments(W, d, 0.2)
    assert out["mgf"] == pytest.approx(1.0, abs=1e-10)
    assert out["mean"] > 0.0
    assert out["variance"] >= 0.0


def test_long_time_matches_finite_time_and_numeric():
    W = random_generator(4, 2)
    d = current_increments(4, 0, 1)
    lt = long_time_cumulants(W, d)
    num1 = cumulants_numeric(W, d, 1, h=1e-4)[0]
    num2 = cumulants_numeric(W, d, 2, h=1e-3)[0]
    assert lt["mean_rate"] == pytest.approx(num1, rel=1e-4, abs=1e-7)
    assert lt["variance_rate"] == pytest.approx(num2, rel=2e-3, abs=1e-5)
    for t in (500.0, 2000.0):
        ft = finite_time_current_moments(W, d, t)
        assert ft["mean"] / t == pytest.approx(lt["mean_rate"], rel=1e-8, abs=1e-9)
        assert ft["variance"] / t == pytest.approx(lt["variance_rate"], rel=1.5e-3, abs=1e-4)


def test_finite_time_moments_match_monte_carlo_sanity():
    # Deterministic check: for very small t the mean equals t * sum_i p0_i W_ij d_ij + O(t^2)
    W = random_generator(4, 3)
    d = current_increments(4, 1, 2)
    pi = stationary_distribution(W)
    t = 1e-4
    ft = finite_time_current_moments(W, d, t)
    deriv = np.sum(pi[:, None] * W * d)
    assert ft["mean"] == pytest.approx(t * deriv, rel=1e-3, abs=1e-10)


def test_tur_holds_for_random_networks():
    for seed in range(10):
        W = random_generator(4, seed + 10)
        sigma = entropy_production_rate(W)
        for i in range(4):
            for j in range(i + 1, 4):
                d = current_increments(4, i, j)
                lt = long_time_cumulants(W, d)
                if abs(lt["mean_rate"]) < 1e-10:
                    continue
                q = tur_ratio(sigma, lt["mean_rate"], lt["variance_rate"])
                assert q >= 2.0 - 1e-7, (seed, i, j, q)
                chk = check_tur(sigma, lt["mean_rate"], lt["variance_rate"])
                assert chk["satisfied"]
                assert tur_sigma_bound(lt["mean_rate"], lt["variance_rate"]) <= sigma + 1e-8


def test_tur_ring_approaches_two_in_linear_response():
    d = current_increments(3, 0, 1)
    ratios = []
    for affinity in (1.0, 0.2, 0.05):
        W = ring_generator(affinity)
        sigma = entropy_production_rate(W)
        lt = long_time_cumulants(W, d)
        ratios.append(tur_ratio(sigma, lt["mean_rate"], lt["variance_rate"]))
    assert ratios[0] > ratios[1] > ratios[2] > 2.0
    assert ratios[-1] == pytest.approx(2.0, abs=1e-3)


def test_tilted_generator_nonzero_chi_changes_scgf():
    W = ring_generator(2.0)
    d = current_increments(3, 0, 1)
    assert scgf(W, d, 0.5) > scgf(W, d, -0.5)


def test_rate_function_minimum_at_mean_current():
    from stochforge import rate_function

    W = ring_generator(2.0)
    d = current_increments(3, 0, 1)
    lt = long_time_cumulants(W, d)
    mean, var = lt["mean_rate"], lt["variance_rate"]
    j = np.array([mean - 2.0 * np.sqrt(var), mean, mean + 2.0 * np.sqrt(var)])
    I = rate_function(W, d, j, chi_max=12.0)
    assert I.min() == pytest.approx(I[1], abs=1e-6)
    assert I[0] > I[1] - 1e-9 and I[2] > I[1] - 1e-9
    assert I[1] == pytest.approx(0.0, abs=1e-5)
    # rate function grows away from its minimum
    assert I[2] > I[1] + 1e-3
    # near the mean the rate function is approximately quadratic: I ≈ dx^2/(2 var)
    dx = 0.15 * np.sqrt(var)
    I_near = rate_function(W, d, [mean + dx], chi_max=12.0)[0]
    assert I_near == pytest.approx(dx * dx / (2.0 * var), rel=0.02)

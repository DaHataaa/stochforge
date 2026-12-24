import numpy as np
import pytest

from stochforge import first_passage_ensemble, stationary_distribution
from stochforge.first_passage import (
    absorption_probabilities,
    check_first_passage_tur,
    committor,
    first_passage_distribution,
    first_passage_moments,
    first_passage_sigma_bound,
    first_passage_stats,
    first_passage_tur_ratio,
    first_passage_variance,
    mean_first_passage_times,
    mean_return_time,
)


def two_state(a=2.0, b=0.5):
    return np.array([[-a, a], [b, -b]])


def three_state():
    return np.array(
        [
            [-2.0, 1.0, 1.0],
            [0.5, -1.5, 1.0],
            [0.3, 0.2, -0.5],
        ]
    )


def test_two_state_exponential_first_passage_moments():
    a, b = 2.0, 0.5
    W = two_state(a, b)
    m = mean_first_passage_times(W, [1])
    v = first_passage_variance(W, [1])
    assert m[0] == pytest.approx(1.0 / a, rel=1e-12)
    assert v[0] == pytest.approx(1.0 / a**2, rel=1e-12)
    assert m[1] == 0.0 and v[1] == 0.0
    st = first_passage_stats(W, [1], x0=0)
    assert st["mean"] == pytest.approx(1.0 / a)
    assert st["variance"] == pytest.approx(1.0 / a**2)
    assert st["second_moment"] == pytest.approx(2.0 / a**2, rel=1e-12)
    assert st["cv"] == pytest.approx(1.0, rel=1e-12)
    moms = first_passage_moments(W, [1], order=3)
    assert moms.shape == (4, 2)
    # row 0 is the zeroth raw moment: 1 on transient states, 0 on target states
    assert np.allclose(moms[0], [1.0, 0.0])
    assert moms[3, 0] == pytest.approx(6.0 / a**3, rel=1e-10)


def test_first_passage_stats_match_simulation():
    W = three_state()
    res = first_passage_ensemble(W, 0, [2], 80.0, n_traj=40000, seed=3)
    st = first_passage_stats(W, [2], x0=0)
    assert st["mean"] == pytest.approx(res["mean_time"], rel=0.03)
    assert st["std"] == pytest.approx(res["std_time"], rel=0.04)


def test_absorption_probabilities_and_committor():
    W = three_state()
    H = absorption_probabilities(W, [0, 2])
    assert H.shape == (3, 2)
    assert np.allclose(H.sum(axis=1), 1.0, atol=1e-12)
    assert np.allclose(H[0], [1.0, 0.0])
    assert np.allclose(H[2], [0.0, 1.0])
    # Starting from state 1: rate to 0 is 0.5, rate to 2 is 1.0.
    assert np.allclose(H[1], [0.5 / 1.5, 1.0 / 1.5], atol=1e-12)
    row = absorption_probabilities(W, [0, 2], x0=1)
    assert np.allclose(row, H[1])
    # Absorption into the single target 2 happens with probability one.
    assert absorption_probabilities(W, [2], x0=0)[0] == pytest.approx(1.0)

    h = committor(W, [0], [2])
    assert h[0] == 1.0 and h[2] == 0.0
    assert h[1] == pytest.approx(0.5 / 1.5, rel=1e-12)
    # Harmonic equation on transient states: sum_j W_ij (h_j - h_i) = 0.
    for i in (0, 1):
        if i == 1:
            assert float(W[i] @ h) == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(ValueError):
        committor(W, [0], [0, 1])


def test_phase_type_distribution_integrates_to_one():
    W = three_state()
    times = np.linspace(0.0, 40.0, 4001)
    dist = first_passage_distribution(W, [2], 0, times)
    assert dist["survival"][0] == pytest.approx(1.0, abs=1e-12)
    assert dist["cdf"][-1] == pytest.approx(1.0, abs=1e-6)
    assert np.trapezoid(dist["pdf"], times) == pytest.approx(1.0, abs=1e-4)
    assert np.all(np.diff(dist["cdf"]) >= -1e-12)
    st = first_passage_stats(W, [2], x0=0)
    # PDF-derived mean ~ exact mean.
    mean_pdf = np.trapezoid(times * dist["pdf"], times)
    assert mean_pdf == pytest.approx(st["mean"], rel=1e-3)


def test_mean_return_time_kac():
    a, b = 2.0, 0.5
    W = two_state(a, b)
    assert mean_return_time(W, 0) == pytest.approx(1.0 / a + 1.0 / b, rel=1e-12)
    W3 = three_state()
    pi = stationary_distribution(W3)
    assert mean_return_time(W3, 1) == pytest.approx(1.0 / (pi[1] * 1.5), rel=1e-12)


def test_first_passage_tur_functionals():
    sigma, mean, var = 4.0, 2.0, 3.0
    assert first_passage_tur_ratio(sigma, mean, var) == pytest.approx(sigma * var / mean)
    assert first_passage_sigma_bound(mean, var) == pytest.approx(2.0 * mean / var)
    res = check_first_passage_tur(sigma, mean, var)
    assert res["satisfied"] is True
    assert res["ratio"] == pytest.approx(6.0)
    assert check_first_passage_tur(1.0, mean, var)["satisfied"] is False
    assert res["cv2"] == pytest.approx(var / mean**2)

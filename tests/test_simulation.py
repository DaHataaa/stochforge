import numpy as np
import pytest
from scipy.linalg import expm

from stochforge import current_increments, finite_time_current_moments, stationary_distribution
from stochforge.simulation import (
    first_passage_ensemble,
    gillespie_ensemble,
    gillespie_trajectory,
)


W_SMALL = np.array([[-1.0, 1.0, 0.0], [0.2, -0.7, 0.5], [0.0, 0.3, -0.3]])


def test_gillespie_trajectory_basic():
    tr = gillespie_trajectory(W_SMALL, 0, t_max=5.0, seed=1)
    times, states = tr["times"], tr["states"]
    assert times[0] == 0.0
    assert times[-1] == pytest.approx(5.0)
    assert np.all(np.diff(times) >= 0.0)
    assert np.all((states >= 0) & (states < 3))
    assert states[0] == 0
    # piecewise constant: every jump must change the state
    jumps = np.where(np.diff(states) != 0)[0]
    assert len(jumps) > 0
    # different seeds give different trajectories
    tr2 = gillespie_trajectory(W_SMALL, 0, t_max=5.0, seed=2)
    assert not (len(tr2["times"]) == len(times) and np.array_equal(tr2["states"], states))


def test_gillespie_ensemble_matches_exact():
    p0 = np.array([1.0, 0.0, 0.0])
    T = 5.0
    n_traj = 20000
    seed = 3
    d = current_increments(3, 0, 1)
    ens = gillespie_ensemble(W_SMALL, p0, T, n_traj=n_traj, seed=seed, d=d)
    # exact time-averaged occupation via block exponential
    n = 3
    M = np.block([[W_SMALL, np.eye(n)], [np.zeros((n, n)), np.zeros((n, n))]])
    E = expm(M * T)
    exact_occ = p0 @ E[:n, n:] / T
    assert np.allclose(ens["occupation_mean"], exact_occ, atol=0.01)
    # exact finite-time mean current
    exact = finite_time_current_moments(W_SMALL, d, T, p0=p0)
    assert ens["current_mean"] == pytest.approx(exact["mean"], abs=0.02)
    # occupation fractions sum to 1 per trajectory
    assert np.allclose(ens["occupation"].sum(axis=1), 1.0, atol=1e-10)
    # final distribution consistency
    assert np.isclose(ens["final_distribution"].sum(), 1.0)


def test_gillespie_ensemble_stationary_activity():
    pi = stationary_distribution(W_SMALL)
    T = 4.0
    ens = gillespie_ensemble(W_SMALL, pi, T, n_traj=30000, seed=11)
    from stochforge import mean_activity

    exact_activity = mean_activity(W_SMALL, pi)
    assert ens["jump_rate_mean"] == pytest.approx(exact_activity, rel=0.03)


def test_first_passage_two_state_exponential():
    k = 0.8
    W = np.array([[-k, k], [0.0, 0.0]])
    out = first_passage_ensemble(W, 0, [1], t_max=20.0, n_traj=30000, seed=5)
    assert out["hit_fraction"] > 0.999
    # mean of Exp(k) is 1/k
    assert out["mean_time"] == pytest.approx(1.0 / k, rel=0.03)
    assert out["std_time"] == pytest.approx(1.0 / k, rel=0.04)


def test_first_passage_hits_target_at_start():
    W = np.array([[-1.0, 1.0], [0.0, 0.0]])
    out = first_passage_ensemble(W, 1, [1], t_max=1.0, n_traj=100, seed=0)
    assert np.all(out["hit"])
    assert np.all(out["tau"] == 0.0)

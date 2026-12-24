import numpy as np
import pytest

from stochforge.discrete import dtmc_entropy_production, dtmc_stationary
from stochforge.observation import ObservationModel
from stochforge.trajectory_inference import (
    TrajectoryInferenceError,
    best_observed_link_tur_bound_dtmc,
    deterministic_emission,
    estimate_observed_kl_rate,
    observed_kl_ratios,
    observed_link_tur_bound_dtmc,
    reverse_markov_chain,
    sample_hmm_sequences,
)


def random_chain(seed=0, n=4, alpha=1.0):
    rng = np.random.default_rng(seed)
    P = rng.dirichlet(np.full(n, alpha), size=n)
    pi = dtmc_stationary(P)
    return P, pi


def random_mapping(seed=0, n_hidden=5, n_obs=3):
    rng = np.random.default_rng(seed)
    m = rng.integers(0, n_obs, size=n_hidden)
    m[:n_obs] = np.arange(n_obs)
    rng.shuffle(m)
    return m


def test_reverse_markov_chain_properties():
    P, pi = random_chain(seed=1, n=4, alpha=0.7)
    rev = reverse_markov_chain(P, pi)
    Pr = rev["P_rev"]
    assert np.allclose(Pr.sum(axis=1), 1.0, atol=1e-12)
    assert np.all(Pr >= 0.0)
    assert np.allclose(pi @ Pr, pi, atol=1e-10)
    # detailed balance between P and P_rev: pi_i P^R_ij = pi_j P_ji
    assert np.allclose(pi[:, None] * Pr, (pi[:, None] * P).T, atol=1e-12)
    # reversal is an involution
    rev2 = reverse_markov_chain(Pr, pi)
    assert np.allclose(rev2["P_rev"], P, atol=1e-11)
    # reversible chain is invariant
    P_rev = np.array([[0.7, 0.3], [0.4, 0.6]])
    pi_rev = dtmc_stationary(P_rev)
    assert np.allclose(reverse_markov_chain(P_rev, pi_rev)["P_rev"], P_rev, atol=1e-12)
    # pi can be omitted -> stationary distribution is computed
    rev3 = reverse_markov_chain(P)
    assert np.allclose(rev3["pi"], pi, atol=1e-12)
    # errors
    with pytest.raises(TrajectoryInferenceError):
        reverse_markov_chain(P, np.ones(4) / 4)  # not stationary for generic P
    with pytest.raises(TrajectoryInferenceError):
        reverse_markov_chain(np.array([[1.0, 0.0], [0.0, 1.0]]))  # non-ergodic, pi zero


def test_deterministic_emission_matches_observation_model():
    mapping = np.array([0, 1, 0, 2, 1])
    E = deterministic_emission(mapping)
    model = ObservationModel.from_mapping(mapping)
    assert np.array_equal(E, model.emission)
    assert E.shape == (3, 5)
    assert np.allclose(E.sum(axis=0), 1.0)
    assert np.allclose(E[0], [1.0, 0.0, 1.0, 0.0, 0.0])
    with pytest.raises(TrajectoryInferenceError):
        deterministic_emission([0, 2, 0])
    with pytest.raises(TrajectoryInferenceError):
        deterministic_emission([0, -1, 1])
    with pytest.raises(TrajectoryInferenceError):
        deterministic_emission([0, 1, 1], n_hidden=4)
    with pytest.raises(TrajectoryInferenceError):
        deterministic_emission([])


def test_sample_hmm_sequences_shapes_and_statistics():
    P = np.array([[0.8, 0.2], [0.3, 0.7]])
    E = np.eye(2)  # observed == hidden
    pi = np.array([0.4, 0.6])
    out = sample_hmm_sequences(P, E, pi, T=20, n_sequences=3000, seed=5, return_hidden=True)
    obs = out["observations"]
    assert obs.shape == (3000, 20) and obs.dtype == np.int64
    assert np.array_equal(out["hidden"], obs)
    # initial frequency is pi, later frequencies approach stationary (0.6 state 0)
    assert abs(np.mean(obs[:, 0] == 0) - 0.4) < 0.03
    assert abs(np.mean(obs[:, 1:] == 0) - 0.6) < 0.02
    # deterministic given seed
    out2 = sample_hmm_sequences(P, E, pi, T=20, n_sequences=3000, seed=5)
    assert np.array_equal(out["observations"], out2["observations"])
    # zero-length and zero-sequence edge cases
    z = sample_hmm_sequences(P, E, pi, T=0, n_sequences=4, seed=1, return_hidden=True)
    assert z["observations"].shape == (4, 0) and z["hidden"].shape == (4, 0)
    z2 = sample_hmm_sequences(P, E, pi, T=5, n_sequences=0, seed=1)
    assert z2["observations"].shape == (0, 5)
    # stochastic emission is sampled from the right columns
    E_st = np.array([[0.9, 0.1], [0.1, 0.9]])
    out3 = sample_hmm_sequences(P, E_st, pi, T=30, n_sequences=2000, seed=2, return_hidden=True)
    h, o = out3["hidden"], out3["observations"]
    frac0 = np.mean(o[h == 0] == 0)
    frac1 = np.mean(o[h == 1] == 0)
    assert abs(frac0 - 0.9) < 0.02 and abs(frac1 - 0.1) < 0.02
    # validation
    with pytest.raises(TrajectoryInferenceError):
        sample_hmm_sequences(P, E, np.zeros(2), T=5, n_sequences=2)
    with pytest.raises(TrajectoryInferenceError):
        sample_hmm_sequences(P, E, np.ones(3) / 3, T=5, n_sequences=2)
    with pytest.raises(TrajectoryInferenceError):
        sample_hmm_sequences(P, E, pi, T=-1, n_sequences=2)
    with pytest.raises(TrajectoryInferenceError):
        sample_hmm_sequences(P, E, pi, T=5, n_sequences=-2)


def test_kl_ratios_full_observation_and_reversible():
    P, pi = random_chain(seed=3, n=3, alpha=0.8)
    n = P.shape[0]
    E = np.eye(n)
    sigma = dtmc_entropy_production(P, pi)
    sampled = sample_hmm_sequences(P, E, pi, T=80, n_sequences=1500, seed=4)
    seqs = [sampled["observations"][i] for i in range(1500)]
    ratios = observed_kl_ratios(P, E, pi, seqs)
    assert ratios.shape == (1500,)
    # full observation: finite-T KL / (T-1) is a valid estimate of sigma_hidden
    assert ratios.mean() / 79.0 == pytest.approx(sigma, rel=0.03)
    out = estimate_observed_kl_rate(P, E, pi, T=80, n_sequences=1500, seed=4, n_boot=100)
    assert out["sigma_obs"] == pytest.approx(sigma, rel=0.03)
    assert out["lower_bound"] <= sigma + 1e-10
    assert out["ci_low"] <= out["sigma_obs"] <= out["ci_high"]
    # reversible chain: P_rev=P -> all ratios exactly zero
    P2 = np.array([[0.75, 0.25], [0.5, 0.5]])
    pi2 = dtmc_stationary(P2)
    E2 = np.eye(2)
    sampled2 = sample_hmm_sequences(P2, E2, pi2, T=30, n_sequences=20, seed=1)
    ratios2 = observed_kl_ratios(P2, E2, pi2, [sampled2["observations"][i] for i in range(20)])
    assert np.allclose(ratios2, 0.0, atol=1e-12)
    out2 = estimate_observed_kl_rate(P2, E2, pi2, T=30, n_sequences=100, seed=1, n_boot=50)
    assert out2["sigma_obs"] == pytest.approx(0.0, abs=1e-12)
    assert out2["lower_bound"] == 0.0


def test_data_processing_bound_on_hidden_networks():
    for seed in (10, 11, 12):
        P, pi = random_chain(seed=seed, n=5, alpha=0.8)
        mapping = random_mapping(seed=seed, n_hidden=5, n_obs=3)
        E = deterministic_emission(mapping)
        sigma = dtmc_entropy_production(P, pi)
        out = estimate_observed_kl_rate(P, E, pi, T=70, n_sequences=2500, seed=seed + 1, n_boot=120)
        assert out["lower_bound"] <= sigma + 1e-10
        assert out["sigma_obs"] <= sigma + 0.05 * max(1.0, sigma)  # finite-sample tolerance
        # full observation is an upper bound on the hidden-observation estimate in expectation
        full = estimate_observed_kl_rate(P, np.eye(5), pi, T=70, n_sequences=1500, seed=seed + 2, n_boot=60)
        assert out["sigma_obs"] <= full["sigma_obs"] + 0.05


def test_estimate_observed_kl_rate_structure_and_validation():
    P, pi = random_chain(seed=5, n=4, alpha=1.0)
    mapping = np.array([0, 1, 0, 1])
    E = deterministic_emission(mapping)
    out = estimate_observed_kl_rate(P, E, pi, T=40, n_sequences=300, seed=3, n_boot=80, confidence=0.9)
    for key in ("sigma_obs", "lower_bound", "lower_bound_raw", "ci_low", "ci_high",
                "mean_log_ratio", "n_sequences", "T", "confidence", "n_boot", "ratios"):
        assert key in out
    assert out["ratios"].shape == (300,)
    assert out["ci_low"] <= out["lower_bound"] + 1e-12
    assert out["lower_bound"] <= out["sigma_obs"] + 1e-12
    assert out["lower_bound"] >= 0.0
    assert out["n_sequences"] == 300 and out["T"] == 40 and out["n_boot"] == 80
    # deterministic by seed
    out2 = estimate_observed_kl_rate(P, E, pi, T=40, n_sequences=300, seed=3, n_boot=80, confidence=0.9)
    for key in ("sigma_obs", "lower_bound", "lower_bound_raw", "ci_low", "ci_high", "mean_log_ratio"):
        assert out2[key] == out[key]
    assert np.array_equal(out2["ratios"], out["ratios"])
    # pi omitted -> stationary distribution
    out3 = estimate_observed_kl_rate(P, E, None, T=20, n_sequences=50, seed=1, n_boot=10)
    assert np.isfinite(out3["sigma_obs"])
    with pytest.raises(TrajectoryInferenceError):
        estimate_observed_kl_rate(P, E, pi, T=1, n_sequences=10)
    with pytest.raises(TrajectoryInferenceError):
        estimate_observed_kl_rate(P, E, pi, T=5, n_sequences=1)
    with pytest.raises(TrajectoryInferenceError):
        estimate_observed_kl_rate(P, E, np.ones(4) / 4, T=5, n_sequences=10)  # nonstationary
    with pytest.raises(TrajectoryInferenceError):
        estimate_observed_kl_rate(P, E, pi, T=5, n_sequences=10, confidence=1.0)
    with pytest.raises(TrajectoryInferenceError):
        estimate_observed_kl_rate(P, E, pi, T=5, n_sequences=10, n_boot=0)
    with pytest.raises(TrajectoryInferenceError):
        estimate_observed_kl_rate(P, np.ones((3, 4)) / 4, pi, T=5, n_sequences=10)  # bad E


def test_dtmc_observed_link_tur_bound_helper():
    P, pi = random_chain(seed=7, n=4, alpha=0.7)
    sigma = dtmc_entropy_production(P, pi)
    mapping = np.array([0, 1, 2, 0])
    best = best_observed_link_tur_bound_dtmc(P, mapping)
    assert 0.0 <= best["sigma_bound"] <= sigma + 1e-8
    # compare one link with the direct formula
    res = observed_link_tur_bound_dtmc(P, mapping, best["link"])
    assert res["sigma_bound"] == pytest.approx(best["sigma_bound"], rel=1e-12)
    # two observed states: any single link has zero net current -> bound zero
    m2 = np.array([0, 1, 0, 1])
    v = best_observed_link_tur_bound_dtmc(P, m2)
    assert v["sigma_bound"] == 0.0
    assert v["link"] is None
    # errors
    with pytest.raises(TrajectoryInferenceError):
        observed_link_tur_bound_dtmc(P, m2, (0, 0))
    with pytest.raises(TrajectoryInferenceError):
        observed_link_tur_bound_dtmc(P, m2, (0, 2))
    with pytest.raises(TrajectoryInferenceError):
        observed_link_tur_bound_dtmc(P, np.array([0, 1, 2]), (0, 1))  # wrong mapping length

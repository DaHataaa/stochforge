import numpy as np
import pytest
from scipy.linalg import expm

from stochforge import (
    ObservationModel,
    entropy_production_rate,
    random_rate_matrix,
    reversible_generator,
    simulate_observation,
    stationary_distribution,
)
from stochforge.cthmm import (
    CTHMM,
    CTHMMError,
    _BlockEvolver,
    cthmm_log_ratio,
    cthmm_path_loglik,
    estimate_observed_kl_rate_ctmc,
    time_reversed_generator,
)


def random_network(seed=0, n=4, sigma_log=0.8):
    rng = np.random.default_rng(seed)
    W = random_rate_matrix(n, rng=rng, sigma_log=sigma_log)
    pi = stationary_distribution(W)
    return W, pi


def test_time_reversed_generator_properties():
    W, pi = random_network(seed=1, n=4)
    WR = time_reversed_generator(W, pi)
    assert WR.shape == W.shape
    assert np.allclose(WR.sum(axis=1), 0.0, atol=1e-12)
    off = ~np.eye(4, dtype=bool)
    assert np.all(WR[off] >= 0.0)
    # detailed balance between W and WR
    assert np.allclose(pi[:, None] * WR, (pi[:, None] * W).T, atol=1e-12)
    assert np.allclose(pi @ WR, 0.0, atol=1e-12)
    # involution
    assert np.allclose(time_reversed_generator(WR, pi), W, atol=1e-11)
    # reversible chain is invariant
    Wrev = reversible_generator([(0, 1), (1, 2), (2, 0)], [0.0, 1.0, 0.5], 1.0, kind="glauber")
    pi_rev = stationary_distribution(Wrev)
    assert np.allclose(time_reversed_generator(Wrev, pi_rev), Wrev, atol=1e-12)
    # errors
    with pytest.raises(CTHMMError):
        time_reversed_generator(W, np.ones(4) / 4)  # not stationary
    with pytest.raises(CTHMMError):
        time_reversed_generator(W, pi * 1.1)  # not normalised
    with pytest.raises(CTHMMError):
        time_reversed_generator(W, np.array([0.5, 0.5]))  # wrong shape
    bad_pi = pi.copy()
    bad_pi[0] = -0.1
    with pytest.raises(CTHMMError):
        time_reversed_generator(W, bad_pi)


def test_block_evolver_matches_expm_and_defective_fallback():
    rng = np.random.default_rng(2)
    # random subgenerators (may have complex eigenvalues)
    n = 5
    mapping = np.array([0, 0, 1, 2, 2])
    G = random_rate_matrix(n, rng=rng, sigma_log=0.8)
    ev = _BlockEvolver(G, mapping, 3)
    for block in range(3):
        idx = ev.blocks[block]
        A = G[np.ix_(idx, idx)]
        for tau in (0.0, 0.05, 0.7, 3.0):
            for _ in range(3):
                v = rng.random(idx.size)
                got = ev.evolve(block, v, tau)
                ref = v @ expm(A * tau)
                assert np.allclose(got, ref, atol=1e-10, rtol=1e-10)
    # defective Jordan-like block: eigendecomposition is ill-conditioned -> expm fallback
    G_def = np.array(
        [
            [-1.0, 1.0, 0.0, 0.0],
            [0.0, -1.0, 1.0, 0.0],
            [0.0, 0.0, -1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    G_def[0, 0] = -1.0
    # make rows sum to zero within the 3x3 non-diagonal defective block? For evolution test,
    # any matrix is fine; _BlockEvolver only uses diagonal blocks.
    ev_def = _BlockEvolver(G_def, np.array([0, 0, 0, 1]), 2)
    v = np.array([0.3, 0.2, 0.5])
    got = ev_def.evolve(0, v, 1.2)
    ref = v @ expm(G_def[:3, :3] * 1.2)
    assert np.allclose(got, ref, atol=1e-10, rtol=1e-10)


def test_full_observation_ratio_equals_sum_of_transition_log_affinities():
    W, pi = random_network(seed=3, n=4, sigma_log=0.9)
    sigma = entropy_production_rate(W)
    mapping = np.arange(4)
    cm = CTHMM(W, mapping, pi=pi)
    model = ObservationModel.from_mapping(mapping)
    rng = np.random.default_rng(4)
    ratios = []
    T = 12.0
    for i in range(120):
        x0 = int(rng.choice(4, p=pi))
        sim = simulate_observation(W, model, x0, T, seed=100 + i)
        comp = sim["compressed"]
        ratio = cm.log_ratio_compressed(comp)
        # direct sum over observed transitions (full observation -> micro transitions)
        direct = 0.0
        st = comp["states"]
        for a, b in zip(st[:-1], st[1:], strict=True):
            direct += np.log((pi[a] * W[a, b]) / (pi[b] * W[b, a]))
        assert ratio == pytest.approx(direct, rel=1e-9, abs=1e-9)
        ratios.append(ratio)
    ratios = np.asarray(ratios)
    # expectation of the ratio per unit time equals sigma_exact
    assert ratios.mean() / T == pytest.approx(sigma, rel=0.15, abs=0.05)
    # data-processing bound on the finite sample mean
    assert ratios.mean() / T <= sigma + 0.1 * max(1.0, sigma)
    # single-interval / zero-jump full-observation path
    path_ll = cm.loglik_compressed({"states": np.array([0]), "durations": np.array([0.5])})
    assert np.isfinite(path_ll)


def test_reversible_chain_has_zero_observed_ratio():
    W = reversible_generator(
        [(0, 1), (1, 2), (2, 3), (3, 0)],
        [0.0, 0.8, -0.3, 0.5],
        1.2,
        kind="metropolis",
    )
    pi = stationary_distribution(W)
    mapping = np.array([0, 1, 0, 1])
    cm = CTHMM(W, mapping, pi=pi)
    model = ObservationModel.from_mapping(mapping)
    rng = np.random.default_rng(5)
    for i in range(25):
        x0 = int(rng.choice(4, p=pi))
        sim = simulate_observation(W, model, x0, 8.0, seed=200 + i)
        assert abs(cm.log_ratio_compressed(sim["compressed"])) < 1e-10


def test_hidden_ctmc_data_processing_and_estimate():
    for seed in (10, 11, 12):
        rng = np.random.default_rng(seed)
        W = random_rate_matrix(5, rng=rng, sigma_log=0.8)
        pi = stationary_distribution(W)
        sigma = entropy_production_rate(W)
        mapping = np.array([3, 2, 1, 0, 0])
        # fresh path seeds
        out = estimate_observed_kl_rate_ctmc(
            W, mapping, n_paths=120, t_max=15.0, seed=seed + 1, confidence=0.95, n_boot=80
        )
        assert out["sigma_obs"] >= 0.0
        assert out["lower_bound"] >= 0.0
        assert out["lower_bound"] <= out["sigma_obs"] + 1e-12
        assert out["ci_low"] <= out["lower_bound"] + 1e-12
        assert out["ci_low"] <= out["sigma_obs"] <= out["ci_high"]
        assert out["lower_bound"] <= sigma + 1e-8
        assert out["sigma_obs"] <= sigma + 0.08 * max(1.0, sigma)
        assert out["ratios"].shape == (120,)
        assert out["n_paths"] == 120 and out["t_max"] == 15.0
        # deterministic by seed
        out2 = estimate_observed_kl_rate_ctmc(
            W, mapping, n_paths=120, t_max=15.0, seed=seed + 1, confidence=0.95, n_boot=80
        )
        for key in ("sigma_obs", "lower_bound", "ci_low", "ci_high", "mean_log_ratio"):
            assert out2[key] == out[key]
        assert np.array_equal(out2["ratios"], out["ratios"])
    # single observed state: zero jumps observable -> ratio exactly zero
    W, pi = random_network(seed=14, n=3)
    out1 = estimate_observed_kl_rate_ctmc(W, [0, 0, 0], n_paths=20, t_max=5.0, seed=1, n_boot=20)
    assert out1["sigma_obs"] == 0.0 and out1["lower_bound"] == 0.0
    # n_obs=2 observed process has no observed transitions if both blocks are disconnected? skip;
    # general two-block behavior is covered by hidden tests above.


def test_cthmm_path_validation_and_errors():
    W, pi = random_network(seed=20, n=4)
    cm = CTHMM(W, [0, 1, 0, 1], pi=pi)
    # valid path
    ll = cm.loglik([0, 1, 0], [0.5, 0.3, 0.2])
    assert np.isfinite(ll)
    with pytest.raises(CTHMMError):
        cm.loglik([0, 1], [0.5])  # length mismatch
    with pytest.raises(CTHMMError):
        cm.loglik([], [])  # empty
    with pytest.raises(CTHMMError):
        cm.loglik([0, 0], [0.5, 0.5])  # consecutive equal states
    with pytest.raises(CTHMMError):
        cm.loglik([0, 2], [0.5, 0.5])  # observed state out of range
    with pytest.raises(CTHMMError):
        cm.loglik([0, 1], [0.5, -0.1])  # negative duration
    with pytest.raises(CTHMMError):
        cm.loglik([0, 1], [0.5, np.nan])
    with pytest.raises(CTHMMError):
        CTHMM(W, [0, 1, 0], pi=pi)  # mapping length mismatch
    with pytest.raises(CTHMMError):
        CTHMM(W, [0, 1, 0, 3], pi=pi)  # non-contiguous labels
    with pytest.raises(CTHMMError):
        CTHMM(W, [0, 1, 0, 1], pi=np.ones(4) / 4)  # nonstationary pi
    with pytest.raises(CTHMMError):
        CTHMM(None, [0, 1, 0, 1], pi=pi)
    with pytest.raises(CTHMMError):
        cthmm_path_loglik(W, [0, 1, 0, 1], [0, 1], [1.0, 1.0, 0.5], pi=pi)
    # convenience wrappers agree with the class
    states = np.array([0, 1])
    durs = np.array([0.7, 0.4])
    cm2 = CTHMM(W, [0, 1, 0, 1], pi=pi)
    assert cthmm_path_loglik(W, [0, 1, 0, 1], states, durs, pi=pi) == pytest.approx(
        cm2.loglik(states, durs), abs=1e-12
    )
    assert cthmm_log_ratio(W, [0, 1, 0, 1], states, durs, pi=pi) == pytest.approx(
        cm2.log_ratio(states, durs), abs=1e-12
    )
    with pytest.raises(CTHMMError):
        estimate_observed_kl_rate_ctmc(W, [0, 1, 0, 1], n_paths=1, t_max=5.0)
    with pytest.raises(CTHMMError):
        estimate_observed_kl_rate_ctmc(W, [0, 1, 0, 1], n_paths=5, t_max=0.0)
    with pytest.raises(CTHMMError):
        estimate_observed_kl_rate_ctmc(W, [0, 1, 0, 1], n_paths=5, t_max=5.0, confidence=1.0)
    with pytest.raises(CTHMMError):
        estimate_observed_kl_rate_ctmc(W, [0, 1, 0, 1], n_paths=5, t_max=5.0, n_boot=0)

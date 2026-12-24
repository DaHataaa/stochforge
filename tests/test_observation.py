import numpy as np
import pytest
from scipy.linalg import expm

from stochforge import (
    ObservationError,
    ObservationModel,
    alternating_ring_example,
    block_rate_matrix,
    coarse_grained_generator,
    compress_path,
    empirical_occupation,
    is_strongly_lumpable,
    lumpability_error,
    lumped_generator,
    observed_transition_list,
    projected_stationary,
    random_hidden_ctmc,
    simulate_observation,
    waiting_times,
)
from stochforge.markov import stationary_distribution


def test_deterministic_model_basics_and_validation():
    m = ObservationModel.from_mapping([0, 1, 0, 2, 2])
    assert m.n_micro == 5 and m.n_obs == 3
    assert m.is_deterministic
    assert np.array_equal(m.mapping, [0, 1, 0, 2, 2])
    p = np.array([0.1, 0.2, 0.3, 0.15, 0.25])
    q = m.project_distribution(p)
    assert np.allclose(q, [0.4, 0.2, 0.4])
    assert np.allclose(m.posterior_given_obs(p, 0), [0.25, 0.0, 0.75, 0.0, 0.0])
    assert np.allclose(m.project_states([0, 1, 2, 3, 4]), [0, 1, 0, 2, 2])
    with pytest.raises(ObservationError):
        ObservationModel.from_mapping([0, 2, 0])  # non-contiguous labels
    with pytest.raises(ObservationError):
        ObservationModel.from_mapping([0, -1, 1])
    with pytest.raises(ObservationError):
        ObservationModel.from_mapping([0, 1, 1], n_micro=4)
    with pytest.raises(ObservationError):
        ObservationModel(np.array([[0.2, 0.5], [0.3, 0.5]]))  # columns sum to 0.5 and 1.0
    with pytest.raises(ObservationError):
        ObservationModel(np.array([[1.1], [-0.1]]))
    assert ObservationModel.trivial(3).n_obs == 3


def test_stochastic_emission_projection_sampling_and_composition():
    E = np.array([[0.7, 0.2, 0.0], [0.2, 0.5, 0.4], [0.1, 0.3, 0.6]])
    model = ObservationModel.from_emission(E)
    assert not model.is_deterministic
    p = np.array([0.5, 0.3, 0.2])
    assert np.allclose(model.project_distribution(p), E @ p)
    with pytest.raises(ObservationError):
        _ = model.mapping
    with pytest.raises(ObservationError):
        model.project_states([0, 1])
    rng = np.random.default_rng(0)
    ph = model.posterior_given_obs(p, 1)
    assert ph.sum() == pytest.approx(1.0)
    assert np.all(ph >= 0)
    # empirical frequencies of stochastic sampling match the channel
    states = np.zeros(200000, dtype=np.int64)  # microstate 0
    obs = model.sample_observed_micro(states, rng=rng)
    freq = np.bincount(obs, minlength=3) / obs.size
    assert np.allclose(freq, E[:, 0], atol=0.01)
    # deterministic sampling ignores rng
    dm = ObservationModel.from_mapping([1, 0, 1])
    assert np.array_equal(dm.sample_observed_micro([0, 1, 2]), [1, 0, 1])
    # composition: E_outer @ E_inner
    outer = ObservationModel.from_mapping([0, 0, 1])
    comp = model.then(outer)
    assert np.allclose(comp.project_distribution(p), outer.project_distribution(model.project_distribution(p)))
    with pytest.raises(ObservationError):
        model.then(ObservationModel.trivial(2))  # outer.n_micro=2 != model.n_obs=3
    # batch projection
    P = np.array([[0.5, 0.3, 0.2], [0.1, 0.1, 0.8]])
    Q = model.project_distributions(P)
    assert np.allclose(Q.sum(axis=1), 1.0)
    assert np.allclose(Q[0], E @ P[0])


def test_lumpability_and_hidden_dissipation_ring():
    ex = alternating_ring_example()
    W, model = ex["W"], ex["model"]
    assert ex["strongly_lumpable"]
    assert ex["lumpability_error"] < 1e-12
    assert is_strongly_lumpable(W, model)
    Wl = lumped_generator(W, model)
    assert np.allclose(Wl, ex["W_obs"])
    assert ex["sigma_exact"] > 0.5
    assert ex["sigma_observed"] == pytest.approx(0.0, abs=1e-12)
    pi_obs = projected_stationary(W, model)
    assert np.allclose(pi_obs, stationary_distribution(Wl))
    assert np.allclose(pi_obs, ex["pi_obs"])
    # weak average generator equals exact lumped generator for a lumpable chain
    assert np.allclose(coarse_grained_generator(W, model), Wl)
    # B matrix constant on blocks
    B = block_rate_matrix(W, model)
    assert np.allclose(B[0], B[2]) and np.allclose(B[1], B[3])


def test_lumped_chain_marginal_evolution_is_exact_for_nonuniform_initial_state():
    ex = alternating_ring_example(k_plus=3.0, k_minus=0.7)
    W, model, Wl = ex["W"], ex["model"], ex["W_obs"]
    # arbitrary initial distribution, not constant within blocks
    p0 = np.array([0.1, 0.35, 0.4, 0.15])
    t = 1.3
    p_micro_t = p0 @ expm(W * t)
    p_obs_t = model.project_distribution(p0) @ expm(Wl * t)
    assert np.allclose(model.project_distribution(p_micro_t), p_obs_t, atol=1e-12)


def test_nonlumpable_chain_and_coarse_grained_generator():
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=4, lumpable=False)
    W, model = ex["W"], ex["model"]
    assert not is_strongly_lumpable(W, model)
    assert lumpability_error(W, model) > 1e-6
    with pytest.raises(ObservationError):
        lumped_generator(W, model)
    Wcg = coarse_grained_generator(W, model)
    assert np.allclose(Wcg.sum(axis=1), 0.0, atol=1e-12)
    off = Wcg[~np.eye(Wcg.shape[0], dtype=bool)]
    assert np.all(off >= 0.0)
    assert np.allclose(projected_stationary(W, model), ex["pi_obs"])
    assert projected_stationary(W, model).sum() == pytest.approx(1.0)


def test_compress_path_waiting_times_and_occupation():
    # observed labels directly: visits 0 (t=0..1), 1 (1..2.5), 0 (2.5..4), 1 (4..5)
    times = np.array([0.0, 0.4, 1.0, 1.6, 2.5, 3.1, 4.0, 5.0])
    micro = np.array([0, 2, 1, 3, 2, 0, 1, 3])  # mapping [0,1,0,1] -> 0,0,1,1,0,0,1,1
    model = ObservationModel.from_mapping([0, 1, 0, 1])
    comp = compress_path(times, micro, model=model)
    assert np.array_equal(comp["states"], [0, 1, 0, 1])
    assert np.allclose(comp["times"], [0.0, 1.0, 2.5, 4.0])
    assert np.allclose(comp["durations"], [1.0, 1.5, 1.5, 1.0])
    assert comp["n_obs"] == 2 and comp["t_end"] == 5.0
    assert np.array_equal(comp["counts"], [[0, 2], [1, 0]])
    wt = waiting_times(comp)
    assert np.allclose(wt[(0, 1)], [1.0, 1.5])
    assert np.allclose(wt[(1, 0)], [1.5])
    wtc = waiting_times(comp, include_censored=True)
    assert np.allclose(wtc[("censored", 1)], [1.0])
    fr, to, jt = observed_transition_list(comp)
    assert np.array_equal(fr, [0, 1, 0]) and np.array_equal(to, [1, 0, 1])
    assert np.allclose(jt, [1.0, 2.5, 4.0])
    occ = empirical_occupation(comp)
    assert np.allclose(occ, [2.5 / 5.0, 2.5 / 5.0])
    # error cases
    with pytest.raises(ObservationError):
        compress_path([0.0, 2.0, 1.0], [0, 1, 0])
    with pytest.raises(ObservationError):
        compress_path([0.0, 1.0], [0, 1, 1])


def test_compress_path_without_model_and_long_run_merging():
    times = np.linspace(0.0, 3.0, 7)
    states = np.array([1, 1, 1, 0, 0, 2, 2])
    comp = compress_path(times, states)
    assert np.array_equal(comp["states"], [1, 0, 2])
    assert np.allclose(comp["times"], [0.0, 1.5, 2.5])
    assert np.allclose(comp["durations"], [1.5, 1.0, 0.5])
    assert comp["n_obs"] == 3
    assert np.array_equal(comp["counts"], [[0, 0, 1], [1, 0, 0], [0, 0, 0]])


def test_simulate_observation_consistency():
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=7, lumpable=True)
    W, model = ex["W"], ex["model"]
    sim = simulate_observation(W, model, x0=0, t_max=4.0, seed=11)
    raw = sim["times"]
    comp = sim["compressed"]
    assert raw[-1] == pytest.approx(4.0)
    assert comp["t_end"] == pytest.approx(4.0)
    assert np.all(np.diff(comp["times"]) >= 0.0)
    assert np.all(comp["durations"] >= 0.0)
    assert comp["durations"].sum() == pytest.approx(4.0)
    assert np.all((comp["states"] >= 0) & (comp["states"] < model.n_obs))
    assert comp["counts"].shape == (3, 3)
    assert empirical_occupation(comp).sum() == pytest.approx(1.0)
    # observed labels are consistent with the microstate path
    assert np.array_equal(sim["observed_states"], model.project_states(sim["micro_states"]))
    # all observed jump times are subset of micro jump times
    for t in comp["times"]:
        assert np.any(np.isclose(raw, t))

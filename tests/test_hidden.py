import itertools

import numpy as np
import pytest

from stochforge import hidden as hidden_mod
from stochforge.hidden import (
    HiddenMarkovError,
    hmm_backward,
    hmm_forward,
    hmm_forward_backward,
    hmm_forward_batch,
    hmm_sample,
    validate_emission,
    validate_initial,
    validate_observations,
)



def random_model(seed=0, n=3, m=2):
    rng = np.random.default_rng(seed)
    P = rng.random((n, n)) + 0.05
    P /= P.sum(axis=1, keepdims=True)
    E = rng.random((m, n)) + 0.05
    E /= E.sum(axis=0, keepdims=True)
    pi = rng.random(n)
    pi /= pi.sum()
    return P, E, pi


def brute_force(P, E, pi, obs):
    n = P.shape[0]
    T = len(obs)
    ll = 0.0
    gamma = np.zeros((T, n))
    for hs in itertools.product(range(n), repeat=T):
        pr = pi[hs[0]] * E[obs[0], hs[0]] if T else 1.0
        for t in range(1, T):
            pr *= P[hs[t - 1], hs[t]] * E[obs[t], hs[t]]
        ll += pr
        for t in range(T):
            gamma[t, hs[t]] += pr
    return ll, gamma / ll


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("T", [1, 2, 4, 6])
def test_forward_and_forward_backward_against_brute_force(seed, T):
    P, E, pi = random_model(seed=seed, n=3, m=2)
    rng = np.random.default_rng(100 + seed)
    obs = rng.integers(0, 2, size=T)
    fwd = hmm_forward(P, E, pi, obs)
    ll, gamma = brute_force(P, E, pi, obs)
    assert fwd["log_likelihood"] == pytest.approx(np.log(ll), rel=1e-12, abs=1e-12)
    assert fwd["alpha"].shape == (T, 3)
    assert np.allclose(fwd["alpha"].sum(axis=1), 1.0)
    # filtered marginals by brute force at each prefix
    for t in range(T):
        ll_t, _ = brute_force(P, E, pi, obs[: t + 1])
        # compute filtering distribution from the full brute force prefix via forward-backward
        fb_t = hmm_forward_backward(P, E, pi, obs[: t + 1])
        assert fb_t["gamma"][t] == pytest.approx(fwd["alpha"][t], abs=1e-12)
    fb = hmm_forward_backward(P, E, pi, obs)
    assert fb["log_likelihood"] == pytest.approx(fwd["log_likelihood"], abs=1e-12)
    assert np.allclose(fb["gamma"], gamma, atol=1e-12)
    assert np.allclose(fb["gamma"].sum(axis=1), 1.0)
    # alpha * beta is proportional to gamma
    for t in range(T):
        ratio = fb["alpha"][t] * fb["beta"][t]
        assert np.allclose(ratio / ratio.sum(), fb["gamma"][t], atol=1e-12)
    # backward with explicit scales matches
    beta = hmm_backward(P, E, obs, fwd["scales"])
    assert np.allclose(beta, fb["beta"])


def test_forward_empty_and_impossible_sequences():
    P = np.array([[0.7, 0.3], [0.4, 0.6]])
    E = np.array([[0.9, 0.1], [0.1, 0.9]])  # (n_obs=2, n_hidden=2)
    pi = np.array([0.6, 0.4])
    f = hmm_forward(P, E, pi, [])
    assert f["log_likelihood"] == 0.0
    assert f["alpha"].shape == (0, 2)
    # impossible observation sequence under deterministic emission
    P2 = np.eye(2)
    E2 = np.array([[1.0, 0.0], [0.0, 1.0]])
    pi2 = np.array([1.0, 0.0])
    f2 = hmm_forward(P2, E2, pi2, [0, 1])
    assert f2["log_likelihood"] == float("-inf")
    fb2 = hmm_forward_backward(P2, E2, pi2, [0, 1])
    assert fb2["log_likelihood"] == float("-inf")
    assert np.all(fb2["gamma"] == 0.0)
    b = hmm_forward_batch(P2, E2, pi2, [[0, 0, 0], [0, 1], []])
    assert np.isfinite(b["log_likelihood"][0])
    assert b["log_likelihood"][1] == float("-inf")
    assert b["log_likelihood"][2] == 0.0


def test_validation_errors():
    P, E, pi = random_model()
    with pytest.raises(HiddenMarkovError):
        validate_emission(np.array([[0.5, 0.2], [0.5, 0.5]]), 2)  # columns not normalized
    with pytest.raises(HiddenMarkovError):
        validate_emission(np.ones((2, 3)), 2)  # wrong shape
    with pytest.raises(HiddenMarkovError):
        validate_emission(np.array([[-0.1, 0.5], [1.1, 0.5]]), 2)
    with pytest.raises(HiddenMarkovError):
        validate_initial([0.5, 0.0, -0.0], 3) if False else validate_initial([1.0, 2.0], 3)
    with pytest.raises(HiddenMarkovError):
        validate_initial([0.0, 0.0], 2)
    with pytest.raises(HiddenMarkovError):
        validate_observations([0, 2], 2)
    with pytest.raises(HiddenMarkovError):
        validate_observations([0.5, 1.0], 2)
    with pytest.raises(HiddenMarkovError):
        hmm_forward(P, E, pi, [[0, 1]])
    with pytest.raises(HiddenMarkovError):
        hmm_backward(P, E, [0, 1], np.array([1.0]))
    with pytest.raises(HiddenMarkovError):
        hmm_sample(P, E, pi, -1)


def test_hmm_sample_marginals_and_deterministic_case():
    P = np.array([[0.8, 0.2], [0.3, 0.7]])
    E = np.array([[1.0, 0.0], [0.0, 1.0]])  # observed == hidden
    pi = np.array([0.4, 0.6])
    s = hmm_sample(P, E, pi, 50000, seed=3)
    assert s["hidden"].shape == (50000,)
    assert np.array_equal(s["hidden"], s["observations"])
    # stationary frequency of state 0 is 0.6 for this chain (initial pi is 0.4)
    assert abs(np.mean(s["hidden"][1:] == 0) - 0.6) < 0.02
    # the initial state is sampled from pi (check many independent short chains)
    first = np.array([hmm_sample(P, E, pi, 1, seed=s_)["hidden"][0] for s_ in range(2000)])
    assert abs(np.mean(first == 0) - 0.4) < 0.03
    # sampled sequences have finite forward likelihood
    f = hmm_forward(P, E, pi, s["observations"][:8])
    assert np.isfinite(f["log_likelihood"])
    s0 = hmm_sample(P, E, pi, 0, seed=3)
    assert s0["hidden"].size == 0 and s0["observations"].size == 0


def test_forward_batch_native_matches_python(monkeypatch):
    rng = np.random.default_rng(4)
    P = rng.random((5, 5)) + 0.05
    P /= P.sum(axis=1, keepdims=True)
    E = rng.random((3, 5)) + 0.05
    E /= E.sum(axis=0, keepdims=True)
    pi = rng.random(5)
    pi /= pi.sum()
    seqs = [rng.integers(0, 3, size=int(rng.integers(0, 25))) for _ in range(100)]
    res = hmm_forward_batch(P, E, pi, seqs)
    ref = hmm_forward_batch(P, E, pi, seqs, use_native=False)
    assert np.allclose(res["log_likelihood"], ref["log_likelihood"], atol=1e-11, rtol=1e-11)
    if hidden_mod.__dict__.get("native") is not None:
        pass
    from stochforge import native as native_mod

    if native_mod.available():
        assert res["native"] is True
        # explicit disabled path must give same result
        monkeypatch.setenv("STOCHFORGE_DISABLE_NATIVE", "1")
        res2 = hmm_forward_batch(P, E, pi, seqs, use_native=True)
        assert res2["native"] is False
        assert np.allclose(res2["log_likelihood"], ref["log_likelihood"], atol=1e-12)
        monkeypatch.delenv("STOCHFORGE_DISABLE_NATIVE", raising=False)
        # thread counts do not change results
        for nt in (1, 2, 4, 0):
            r = hmm_forward_batch(P, E, pi, seqs, n_threads=nt)
            assert np.allclose(r["log_likelihood"], ref["log_likelihood"], atol=1e-11)
    else:
        assert res["native"] is False


def test_forward_batch_errors():
    P, E, pi = random_model()
    with pytest.raises(HiddenMarkovError):
        hmm_forward_batch(P, E, pi, [[0, 5]])
    with pytest.raises(HiddenMarkovError):
        hmm_forward_batch(P, E, pi, [[0, -1]])
    res = hmm_forward_batch(P, E, pi, [])
    assert res["log_likelihood"].size == 0

import numpy as np
import pytest

from stochforge import (
    alternating_ring_example,
    benchmark_suite,
    coarse_grained_generator,
    is_strongly_lumpable,
    lumpability_error,
    lumped_chain_from_generator,
    lumped_generator,
    projected_stationary,
    random_ctmc_benchmark,
    random_hidden_ctmc,
    random_hmm,
    random_rate_matrix,
    stationary_distribution,
)


def test_random_rate_matrix_properties():
    W1 = random_rate_matrix(5, rng=np.random.default_rng(1))
    W2 = random_rate_matrix(5, rng=np.random.default_rng(1))
    assert np.array_equal(W1, W2)
    assert np.allclose(W1.sum(axis=1), 0.0)
    assert np.all(np.diag(W1) < 0)
    off = W1[~np.eye(5, dtype=bool)]
    assert np.all(off > 0)
    pi = stationary_distribution(W1)
    assert np.all(pi > 0) and pi.sum() == pytest.approx(1.0)
    with pytest.raises(ValueError):
        random_rate_matrix(1)


def test_lumped_chain_is_exactly_lumpable_and_entropy_matches():
    W_obs = random_rate_matrix(4, rng=np.random.default_rng(2), sigma_log=1.2)
    ex = lumped_chain_from_generator(W_obs, n_hidden=3)
    W, model = ex["W"], ex["model"]
    assert W.shape == (12, 12)
    assert model.n_obs == 4 and model.n_micro == 12
    assert ex["strongly_lumpable"]
    assert lumpability_error(W, model) == pytest.approx(0.0, abs=1e-12)
    assert is_strongly_lumpable(W, model)
    Wl = lumped_generator(W, model)
    assert np.allclose(Wl, W_obs, atol=1e-12)
    assert np.allclose(projected_stationary(W, model), ex["pi_obs"], atol=1e-11)
    assert ex["sigma_exact"] == pytest.approx(ex["sigma_observed"], rel=1e-11)
    # micro stationary distribution is constant inside each block
    pi = stationary_distribution(W)
    for a in range(4):
        block = pi[a * 3 : (a + 1) * 3]
        assert np.allclose(block, ex["pi_obs"][a] / 3.0, atol=1e-12)
    assert np.allclose(coarse_grained_generator(W, model), W_obs, atol=1e-12)
    assert ex["sigma_exact"] >= 0.0


def test_alternating_ring_hidden_dissipation():
    ex = alternating_ring_example(k_plus=2.0, k_minus=0.5)
    assert ex["n_obs"] == 2 and ex["n_micro"] == 4
    assert ex["lumpability_error"] < 1e-12
    assert ex["sigma_exact"] > 0.0
    assert ex["sigma_observed"] == pytest.approx(0.0, abs=1e-12)
    assert np.allclose(ex["pi"], [0.25, 0.25, 0.25, 0.25])
    assert np.allclose(ex["pi_obs"], [0.5, 0.5])
    assert np.allclose(lumped_generator(ex["W"], ex["model"]), ex["W_obs"])
    assert np.allclose(projected_stationary(ex["W"], ex["model"]), [0.5, 0.5])
    # equal rates -> equilibrium
    eq = alternating_ring_example(k_plus=1.0, k_minus=1.0)
    assert eq["sigma_exact"] == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(ValueError):
        alternating_ring_example(0.0, 1.0)


def test_random_hidden_ctmc_lumpable_and_nonlumpable():
    ex = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=5, lumpable=True)
    assert ex["strongly_lumpable"] and ex["lumpability_error"] < 1e-12
    assert ex["name"] == "hidden_lumpable"
    ex2 = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=5, lumpable=False)
    assert not ex2["strongly_lumpable"]
    assert ex2["lumpability_error"] > 1e-6
    assert not is_strongly_lumpable(ex2["W"], ex2["model"])
    assert ex2["name"] == "hidden_nonlumpable"
    assert ex2["pi"].sum() == pytest.approx(1.0)
    assert ex2["pi_obs"].sum() == pytest.approx(1.0)
    assert ex2["sigma_exact"] >= 0.0
    assert ex2["W_obs"] is None
    assert ex2["model"].n_micro == 6
    # reproducibility
    ex3 = random_hidden_ctmc(n_obs=3, n_hidden=2, seed=5, lumpable=False)
    assert np.array_equal(ex2["W"], ex3["W"])
    assert np.array_equal(ex2["pi"], ex3["pi"])


def test_random_ctmc_benchmark_and_hmm():
    ex = random_ctmc_benchmark(n=4, seed=9)
    assert ex["W"].shape == (4, 4)
    assert ex["model"].is_deterministic and ex["model"].n_obs == 4
    assert np.allclose(projected_stationary(ex["W"], ex["model"]), ex["pi"])
    assert ex["sigma_exact"] == ex["sigma_observed"]
    h = random_hmm(n_hidden=4, n_obs=3, seed=2)
    P, E, pi = h["P"], h["E"], h["pi"]
    assert P.shape == (4, 4) and E.shape == (3, 4) and pi.shape == (4,)
    assert np.allclose(P.sum(axis=1), 1.0) and np.allclose(E.sum(axis=0), 1.0)
    assert pi.sum() == pytest.approx(1.0)
    assert np.all(P > 0) and np.all(E > 0) and np.all(pi > 0)
    h2 = random_hmm(n_hidden=4, n_obs=3, seed=2)
    assert np.array_equal(P, h2["P"]) and np.array_equal(E, h2["E"])
    with pytest.raises(ValueError):
        random_hmm(n_hidden=0)


def test_benchmark_suite_kinds_and_sizes():
    for kind in ("random_ctmc", "hidden_lumpable", "hidden_nonlumpable", "hmm"):
        cases = benchmark_suite(kind, n_samples=5, seed=3)
        assert len(cases) == 5
        if kind == "hmm":
            assert all("P" in c and "E" in c for c in cases)
        else:
            assert all("W" in c and "model" in c for c in cases)
            if kind == "hidden_nonlumpable":
                assert all(not c["strongly_lumpable"] for c in cases)
            if kind == "hidden_lumpable":
                assert all(c["strongly_lumpable"] for c in cases)
    with pytest.raises(ValueError):
        benchmark_suite("unknown", n_samples=2)

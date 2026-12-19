import numpy as np
import pytest

from sttools import (
    BlindCycleModel,
    SemiMarkovError,
    entropy_production_rate,
    observed_kl_rate,
    observed_kl_rate_semimarkov,
    random_rate_matrix,
    reversible_generator,
)
from sttools.cthmm import estimate_observed_kl_rate_ctmc
from sttools.markov import MarkovChainError


def test_identity_observation_equals_hidden_entropy_production():
    rng = np.random.default_rng(20261219)
    for n in (3, 4, 5, 6):
        for _ in range(2):
            W = random_rate_matrix(n, rng=rng, sigma_log=1.0)
            sigma = entropy_production_rate(W)
            detail = observed_kl_rate_semimarkov(W, np.arange(n))
            assert detail["n_edges"] == n * (n - 1)
            assert detail["rate"] == pytest.approx(sigma, rel=1e-9, abs=1e-12)


def test_reversible_chain_has_zero_observed_kl_rate():
    W = reversible_generator([(0, 1), (1, 2), (2, 0)], [0.0, 1.0, 0.5], 1.0, kind="glauber")
    assert entropy_production_rate(W) == pytest.approx(0.0, abs=1e-14)
    assert observed_kl_rate(W, np.arange(3)) == pytest.approx(0.0, abs=1e-12)


def test_canonical_default_exact_rate_regression():
    model = BlindCycleModel()
    detail = model.observed_kl_detail()
    sigma = model.entropy_production()
    # Exact Markov-renewal values for the canonical parameter set.
    assert detail["rate"] == pytest.approx(6.766329080078659, rel=1e-10, abs=1e-10)
    assert detail["rate"] / sigma == pytest.approx(0.9716000275452624, rel=1e-10)
    assert detail["rate"] <= sigma * (1.0 + 1e-10)
    assert detail["n_edges"] == 10
    assert detail["observed_jump_rate"] == pytest.approx(
        model.observed_activity_unidirectional(), rel=2e-4
    )


def test_semimarkov_rate_matches_direct_monte_carlo():
    model = BlindCycleModel(a=0.8, b=0.2, e=0.05, g=0.05, rho=0.05)
    W = model.generator()
    exact = model.observed_kl_rate()
    est = estimate_observed_kl_rate_ctmc(
        W, model.mapping, n_paths=250, t_max=35.0, seed=11, confidence=0.95, n_boot=80
    )
    se = float(np.std(est["ratios"]) / np.sqrt(250) / 35.0)
    assert abs(est["sigma_obs"] - exact) <= max(4.0 * se, 0.04 * exact)


def test_data_processing_inequality_across_blind_model_parameters():
    rng = np.random.default_rng(7)
    for _ in range(18):
        a = float(rng.uniform(0.05, 2.0))
        b = float(rng.uniform(0.0, 1.0))
        e = float(10.0 ** rng.uniform(-3.0, -0.5))
        g = float(10.0 ** rng.uniform(-3.0, -0.5))
        rho = float(10.0 ** rng.uniform(-3.0, -0.5))
        model = BlindCycleModel(a=a, b=b, e=e, g=g, rho=rho)
        sigma = model.entropy_production()
        kl = model.observed_kl_rate()
        assert np.isfinite(kl) and kl >= 0.0
        assert kl <= sigma * (1.0 + 1e-7) + 1e-9


def test_supported_single_non_singleton_block_three_states():
    W = np.array(
        [
            [-1.0, 0.6, 0.4],
            [0.3, -0.9, 0.6],
            [0.5, 0.2, -0.7],
        ]
    )
    # block {0,1} is non-singleton, its only neighbour {2} is a singleton
    detail = observed_kl_rate_semimarkov(W, np.array([0, 0, 1]))
    sigma = entropy_production_rate(W)
    assert np.isfinite(detail["rate"])
    assert 0.0 <= detail["rate"] <= sigma * (1.0 + 1e-8) + 1e-10


def test_adjacent_non_singleton_blocks_raise():
    W = random_rate_matrix(4, rng=np.random.default_rng(3), sigma_log=0.8)
    with pytest.raises(SemiMarkovError):
        observed_kl_rate_semimarkov(W, np.array([0, 0, 1, 1]))


def test_invalid_inputs_raise_semimarkov_error():
    W = random_rate_matrix(3, rng=np.random.default_rng(4))
    for mapping in (
        np.array([0, 1]),  # wrong length
        np.array([0, 2, 2]),  # non-contiguous labels
        np.array([-1, 0, 1]),  # negative label
    ):
        with pytest.raises(SemiMarkovError):
            observed_kl_rate_semimarkov(W, mapping)
    bad_W = np.array([[-1.0, 2.0, -1.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    with pytest.raises(MarkovChainError):
        observed_kl_rate_semimarkov(bad_W, np.arange(3))


def test_zero_rate_limit_edges_supported():
    model = BlindCycleModel(a=0.0, b=1.0, rho=1e-4)
    detail = model.observed_kl_detail()
    sigma = model.entropy_production()
    assert np.isfinite(detail["rate"])
    assert detail["rate"] == pytest.approx(sigma, rel=1e-9)

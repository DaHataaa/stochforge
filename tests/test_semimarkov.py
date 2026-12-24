import numpy as np
import pytest

from stochforge import (
    BlindCycleModel,
    SemiMarkovError,
    entropy_production_rate,
    observed_dissipation_report,
    observed_kl_rate,
    observed_kl_rate_semimarkov,
    observed_rate_decomposition,
    random_rate_matrix,
    reversible_generator,
    semimarkov_reduction,
)
from stochforge.cthmm import estimate_observed_kl_rate_ctmc
from stochforge.markov import MarkovChainError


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


def test_semimarkov_reduction_exposes_fluxes_and_matches_embedded_chain():
    model = BlindCycleModel()
    W = model.generator()
    red = semimarkov_reduction(W, model.mapping)
    detail = model.observed_kl_detail()
    assert red["n_obs"] == 4
    assert red["n_edges"] == 10
    assert np.isclose(red["observed_activity"], model.observed_activity_unidirectional(), rtol=2e-4)
    assert np.allclose(red["flux_weights"], red["edge_stationary"], atol=1e-8)
    assert np.allclose(red["flux_weights"], detail["edge_stationary"], atol=1e-8)
    assert np.isclose(sum(red["flux"].values()), red["observed_activity"])
    for (a, b), v in red["entry"].items():
        assert np.isclose(np.sum(v), 1.0)
        assert np.all(v >= 0.0)
        assert (a, b) in red["exit"] or b not in red["Q"]
    for b, Q in red["Q"].items():
        assert np.allclose(np.sum(Q, axis=1) + sum(
            red["exit"][(b, c)] for c in range(red["n_obs"]) if (b, c) in red["exit"]
        ), 0.0, atol=1e-12)


def test_rank_one_multistate_block_adjacent_pair_reduction():
    off = np.array(
        [
            [0.0, 0.5, 0.4, 0.8],
            [0.3, 0.0, 0.2, 0.4],
            [0.6, 0.3, 0.0, 0.7],
            [0.3, 0.15, 0.2, 0.0],
        ]
    )
    W = off - np.diag(off.sum(axis=1))
    mapping = np.array([0, 0, 1, 1])
    red = semimarkov_reduction(W, mapping)
    assert red["n_obs"] == 2
    assert red["n_edges"] == 2
    assert red["entry"][(0, 1)] == pytest.approx(
        np.array([0.4, 0.8]) / 1.2, rel=1e-12
    )
    assert red["entry"][(1, 0)] == pytest.approx(
        np.array([0.6, 0.3]) / 0.9, rel=1e-12
    )
    detail = observed_kl_rate_semimarkov(W, mapping)
    sigma = entropy_production_rate(W)
    assert detail["sigma_hidden"] == pytest.approx(sigma, rel=1e-12)
    assert detail["residual"] == pytest.approx(sigma - detail["rate"], rel=1e-12)
    assert -1e-10 <= detail["rate"] <= sigma + 1e-9
    assert detail["residual"] >= -1e-9


def test_identity_and_reversible_residual_zero():
    rng = np.random.default_rng(20261220)
    W = random_rate_matrix(5, rng=rng, sigma_log=0.9)
    detail = observed_kl_rate_semimarkov(W, np.arange(5))
    assert detail["rate"] == pytest.approx(detail["sigma_hidden"], rel=1e-9, abs=1e-12)
    assert abs(detail["residual"]) <= 1e-9
    Wr = reversible_generator([(0, 1), (1, 2), (2, 0)], [0.0, 1.0, 0.5], 1.0, kind="glauber")
    red = semimarkov_reduction(Wr, np.arange(3))
    assert red["n_edges"] == 6
    detail_r = observed_kl_rate_semimarkov(Wr, np.arange(3))
    assert detail_r["rate"] == pytest.approx(0.0, abs=1e-12)
    assert detail_r["residual"] == pytest.approx(0.0, abs=1e-12)


def test_non_renewal_partition_rejected_by_reduction():
    W = random_rate_matrix(4, rng=np.random.default_rng(3), sigma_log=0.8)
    with pytest.raises(SemiMarkovError):
        semimarkov_reduction(W, np.array([0, 0, 1, 1]))


def _random_rank_one_block_generator(rng, sizes):
    n = int(sum(sizes))
    blocks = []
    start = 0
    for size in sizes:
        blocks.append(np.arange(start, start + size))
        start += size
    off = np.zeros((n, n), dtype=float)
    for a, ia in enumerate(blocks):
        for b, ib in enumerate(blocks):
            if a == b:
                for i in ia:
                    for j in ib:
                        if i != j:
                            off[i, j] = float(rng.uniform(0.05, 1.0))
            else:
                vec = rng.uniform(0.05, 1.0, size=len(ib))
                scales = rng.uniform(0.05, 1.0, size=len(ia))
                off[np.ix_(ia, ib)] = scales[:, None] * vec[None, :]
    return off - np.diag(off.sum(axis=1))


def test_random_rank_one_multiblock_models_report_data_processing():
    rng = np.random.default_rng(20261221)
    for sizes in ([2, 2], [2, 3], [3, 2], [1, 3, 2]):
        mapping = np.concatenate([np.full(s, b) for b, s in enumerate(sizes)])
        for _ in range(3):
            W = _random_rank_one_block_generator(rng, sizes)
            report = observed_dissipation_report(W, mapping)
            assert report["data_processing_ok"]
            assert report["residual_nonnegative"]
            assert report["rate"] >= -1e-10
            assert report["residual"] >= -1e-8
            assert np.allclose(report["flux_weights"], report["edge_stationary"], atol=1e-6)
            if report["visibility_kappa"] is not None:
                assert -1e-8 <= report["visibility_kappa"] <= 1.0 + 1e-6


def test_canonical_residual_asymptotic_matches_invisible_internal_flux():
    for rho in (1e-3, 1e-4, 1e-5):
        model = BlindCycleModel(rho=rho)
        detail = observed_kl_rate_semimarkov(model.generator(), model.mapping)
        target = model.hidden_activity_unidirectional() - model.observed_activity_unidirectional()
        scaled = detail["residual"] / np.log(1.0 / rho)
        assert 0.0 <= scaled <= target * 1.1
        assert abs(scaled - target) < 0.01


def test_two_block_shielding_has_positive_hidden_and_zero_observed_rate():
    rng = np.random.default_rng(20261223)
    for sizes in ([1, 2], [2, 1], [2, 2], [1, 3]):
        mapping = np.concatenate([np.full(s, b) for b, s in enumerate(sizes)])
        for _ in range(3):
            W = _random_rank_one_block_generator(rng, sizes)
            report = observed_dissipation_report(W, mapping)
            assert report["sigma_hidden"] > 0.0
            assert report["rate"] == pytest.approx(0.0, abs=1e-9)
            assert report["residual"] == pytest.approx(report["sigma_hidden"], rel=1e-9)
            assert report["data_processing_ok"] and report["residual_nonnegative"]
            if report["visibility_kappa"] is not None:
                assert report["visibility_kappa"] == pytest.approx(0.0, abs=1e-9)


def test_three_block_complete_shielding_explicit_family():
    # Blocks A={0}, B={1}, D={2,3}; D has state-independent exits to A/B
    # and an irreversible internal current, while the observed 3-block
    # process is reversible (detailed balance with equal weights).
    cases = [
        (1 / 3, 2 / 3, 3 / 4, 1 / 4, 1.0, 1.0, 1.0, 1.0),
        (0.2, 0.8, 0.7, 0.3, 2.0, 0.5, 1.0, 1.0),
        (0.6, 0.4, 0.1, 0.9, 0.3, 2.0, 1.0, 1.0),
    ]
    for k2, k3, l2, l3, alpha, beta, rA, rB in cases:
        off = np.zeros((4, 4), dtype=float)
        # A <-> B, A/B -> D, D -> A/B, internal D: 2 -> 3 (alpha), 3 -> 2 (beta)
        off[0, 1] = off[1, 0] = 1.0
        off[0, 2], off[0, 3] = k2, k3
        off[1, 2], off[1, 3] = l2, l3
        off[2, 0], off[2, 1] = rA, rB
        off[3, 0], off[3, 1] = rA, rB
        off[2, 3], off[3, 2] = alpha, beta
        W = off - np.diag(off.sum(axis=1))
        mapping = np.array([0, 1, 2, 2])
        red = semimarkov_reduction(W, mapping)
        assert red["n_obs"] == 3
        assert red["n_edges"] == 6
        report = observed_dissipation_report(W, mapping)
        assert report["sigma_hidden"] > 1e-8
        assert report["rate"] == pytest.approx(0.0, abs=1e-8)
        assert report["residual"] == pytest.approx(report["sigma_hidden"], rel=1e-8)
        assert report["data_processing_ok"] and report["residual_nonnegative"]
        if report["visibility_kappa"] is not None:
            assert report["visibility_kappa"] == pytest.approx(0.0, abs=1e-8)


def test_same_observed_law_admits_zero_and_unbounded_hidden_sigma():
    mapping = np.array([0, 1, 2, 2])

    def build(k2, k3, l2, l3, alpha, beta):
        off = np.zeros((4, 4), dtype=float)
        off[0, 1] = off[1, 0] = 1.0
        off[0, 2], off[0, 3] = k2, k3
        off[1, 2], off[1, 3] = l2, l3
        off[2, 0], off[2, 1] = 1.0, 1.0
        off[3, 0], off[3, 1] = 1.0, 1.0
        off[2, 3], off[3, 2] = alpha, beta
        return off - np.diag(off.sum(axis=1))

    # Reversible lift: all hidden fluxes balance, hidden sigma = 0.
    W_rev = build(1 / 3, 2 / 3, 1 / 3, 2 / 3, 2.0, 1.0)
    # Non-reversible internal/split choices: hidden sigma grows with alpha.
    W_big = build(1 / 3, 2 / 3, 3 / 4, 1 / 4, 1000.0, 1.0)
    rep_rev = observed_dissipation_report(W_rev, mapping)
    rep_big = observed_dissipation_report(W_big, mapping)
    red_rev = semimarkov_reduction(W_rev, mapping)
    red_big = semimarkov_reduction(W_big, mapping)
    # Same observed semi-Markov law: embedded P, flux weights and mean wait agree.
    assert np.allclose(red_rev["P"], red_big["P"], atol=1e-10)
    assert np.allclose(red_rev["flux_weights"], red_big["flux_weights"], atol=1e-10)
    assert red_rev["mean_wait"] == pytest.approx(red_big["mean_wait"], rel=1e-10)
    # Hidden sigma is 0 in the reversible lift and arbitrarily large in the other.
    assert rep_rev["sigma_hidden"] == pytest.approx(0.0, abs=1e-12)
    assert rep_big["sigma_hidden"] > 2.0
    assert rep_rev["rate"] == pytest.approx(0.0, abs=1e-10)
    assert rep_big["rate"] == pytest.approx(0.0, abs=1e-10)
    # Increasing alpha at fixed observed law increases hidden sigma.
    sigmas = [
        observed_dissipation_report(build(1 / 3, 2 / 3, 3 / 4, 1 / 4, a, 1.0), mapping)[
            "sigma_hidden"
        ]
        for a in (1.0, 10.0, 100.0, 1000.0)
    ]
    assert all(sigmas[i] < sigmas[i + 1] for i in range(len(sigmas) - 1))


def test_observed_rate_hierarchy_and_timing_decomposition():
    # Exact decomposition R_obs = R_edge + R_time and 0 <= R_edge <= R_obs <= sigma.
    model = BlindCycleModel()
    dec = observed_rate_decomposition(model.generator(), model.mapping)
    assert dec["R_edge"] >= 0.0
    assert dec["R_time"] >= 0.0
    assert dec["R_edge"] + dec["R_time"] == pytest.approx(dec["R_obs"], rel=1e-12, abs=1e-12)
    assert dec["R_obs"] <= dec["sigma_hidden"] + 1e-9
    assert dec["R_edge"] == pytest.approx(6.765177177812706, rel=1e-8)
    assert dec["R_time"] == pytest.approx(0.0011519022659527423, rel=1e-6)
    assert dec["timing_fraction"] < 0.001

    # Fully observed (all singleton blocks): conditional waiting times are
    # exponential with the destination state's exit rate and have no timing
    # contribution; R_obs = R_edge = sigma_hidden.
    W = np.array([[-3.0, 1.0, 2.0], [4.0, -5.0, 1.0], [2.0, 3.0, -5.0]])
    dec_id = observed_rate_decomposition(W, np.arange(3))
    assert dec_id["R_edge"] == pytest.approx(dec_id["R_obs"], rel=1e-10, abs=1e-12)
    assert dec_id["R_time"] == pytest.approx(0.0, abs=1e-10)
    assert dec_id["R_obs"] == pytest.approx(dec_id["sigma_hidden"], rel=1e-9)

    # Random rank-one multi-block models obey the full hierarchy, and timing
    # can dominate the observed irreversibility.
    rng = np.random.default_rng(123)
    mapping = np.array([0, 0, 1, 1, 2])
    max_timing = 0.0
    for _ in range(40):
        W = _random_rank_one_block_generator(rng, [2, 2, 1])
        d = observed_rate_decomposition(W, mapping)
        if d["R_time"] is None:
            continue
        assert -1e-9 <= d["R_edge"] <= d["R_obs"] + 1e-8
        assert d["R_time"] >= -1e-9
        assert d["R_edge"] + d["R_time"] == pytest.approx(d["R_obs"], rel=1e-8, abs=1e-10)
        assert d["R_obs"] <= d["sigma_hidden"] * (1.0 + 1e-7) + 1e-10
        if d["timing_fraction"] is not None:
            max_timing = max(max_timing, d["timing_fraction"])
    assert max_timing > 0.5


def test_complete_shielding_all_block_counts_two_to_six():
    def build_two(alpha, beta=1.0, reversible=False):
        off = np.zeros((3, 3), dtype=float)
        if reversible:
            off[0, 1], off[0, 2] = 0.5, 0.5
            alpha = beta
        else:
            off[0, 1], off[0, 2] = 1 / 3, 2 / 3
        off[1, 0] = off[2, 0] = 1.0
        off[1, 2], off[2, 1] = alpha, beta
        W = off - np.diag(off.sum(axis=1))
        return W, np.array([0, 1, 1])

    def build_k(k, alpha, beta=1.0, reversible=False):
        n = 4 + max(0, k - 3)
        off = np.zeros((n, n), dtype=float)
        off[0, 1] = off[1, 0] = 1.0
        off[0, 2], off[0, 3] = 1 / 3, 2 / 3
        if reversible:
            off[1, 2], off[1, 3] = 1 / 3, 2 / 3
        else:
            off[1, 2], off[1, 3] = 3 / 4, 1 / 4
        off[2, 0] = off[2, 1] = off[3, 0] = off[3, 1] = 1.0
        off[2, 3], off[3, 2] = alpha, beta
        mapping = [0, 1, 2, 2]
        for m in range(max(0, k - 3)):
            s = 4 + m
            off[0, s] = 1.0
            off[s, 0] = 1.0
            mapping.append(3 + m)
        return off - np.diag(off.sum(axis=1)), np.array(mapping)

    for k in range(2, 7):
        if k == 2:
            W, mapping = build_two(1.0)
        else:
            W, mapping = build_k(k, 1.0)
        red = semimarkov_reduction(W, mapping)
        rep = observed_dissipation_report(W, mapping)
        assert red["n_obs"] == k
        assert rep["sigma_hidden"] > 1e-8
        assert rep["rate"] == pytest.approx(0.0, abs=1e-8)
        assert rep["residual"] == pytest.approx(rep["sigma_hidden"], rel=1e-8)
        assert rep["data_processing_ok"] and rep["residual_nonnegative"]
    # Reversible lifts have zero hidden dissipation at the same observed law.
    for k in range(2, 7):
        if k == 2:
            W0, mapping = build_two(1.0)
            Wrev, _ = build_two(1.0, reversible=True)
        else:
            W0, mapping = build_k(k, 2.0)
            Wrev, _ = build_k(k, 2.0, reversible=True)
        rep0 = observed_dissipation_report(W0, mapping)
        rep_rev = observed_dissipation_report(Wrev, mapping)
        red0 = semimarkov_reduction(W0, mapping)
        red_rev = semimarkov_reduction(Wrev, mapping)
        assert rep0["sigma_hidden"] > 0.0
        assert rep_rev["sigma_hidden"] == pytest.approx(0.0, abs=1e-12)
        assert np.allclose(red0["P"], red_rev["P"], atol=1e-10)
        assert np.allclose(red0["flux_weights"], red_rev["flux_weights"], atol=1e-10)
    # Hidden dissipation grows without bound as alpha -> infinity at fixed
    # observed law (checked for k=2 and k=4).
    for builder in (lambda a: build_two(a), lambda a: build_k(4, a)):
        sigmas = []
        Ps = []
        for alpha in (1.0, 10.0, 100.0):
            W, mapping = builder(alpha)
            rep = observed_dissipation_report(W, mapping)
            red = semimarkov_reduction(W, mapping)
            assert rep["rate"] == pytest.approx(0.0, abs=1e-8)
            sigmas.append(rep["sigma_hidden"])
            Ps.append(red["P"])
        assert sigmas[0] < sigmas[1] < sigmas[2]
        assert np.allclose(Ps[0], Ps[-1], atol=1e-10)


def test_three_block_unbounded_hidden_sigma_asymptotic():
    def build(alpha):
        off = np.zeros((4, 4), dtype=float)
        off[0, 1] = off[1, 0] = 1.0
        off[0, 2], off[0, 3] = 1 / 3, 2 / 3
        off[1, 2], off[1, 3] = 3 / 4, 1 / 4
        off[2, 0] = off[2, 1] = off[3, 0] = off[3, 1] = 1.0
        off[2, 3], off[3, 2] = alpha, 1.0
        return off - np.diag(off.sum(axis=1)), np.array([0, 1, 2, 2])

    const = (9.0 * np.log(3.0) - 4.0 * np.log(2.0)) / 36.0
    for alpha, tol in ((1000.0, 0.02), (10000.0, 0.005)):
        W, mapping = build(alpha)
        rep = observed_dissipation_report(W, mapping)
        assert rep["rate"] == pytest.approx(0.0, abs=1e-8)
        predicted = (13.0 / 36.0) * np.log(alpha) + const
        assert abs(rep["sigma_hidden"] - predicted) < tol
        # Convergence improves as alpha grows.
        assert rep["sigma_hidden"] < predicted


def test_full_visibility_spectrum_fixed_irreversible_observed_law():
    # Theorem A14: four-block cycle with transparent block D={3,4}.
    p, q, v1, beta = 2.0, 1.0, 0.7, 1.0
    v2 = 1.0 - v1
    alpha_star = beta * v2 / v1
    R_obs_theory = (p - q) * np.log(p / q)  # log 2

    def build(alpha):
        W = np.zeros((5, 5), dtype=float)
        W[0, 1] = W[1, 2] = p
        W[1, 0] = W[2, 1] = q
        W[2, 3], W[2, 4] = p * v1, p * v2
        W[3, 0] = W[4, 0] = p
        W[3, 2] = W[4, 2] = q
        W[0, 3], W[0, 4] = q * v1, q * v2
        W[3, 4], W[4, 3] = alpha, beta
        return W - np.diag(W.sum(axis=1)), np.array([0, 1, 2, 3, 3])

    W_ref, mapping = build(alpha_star)
    red_ref = semimarkov_reduction(W_ref, mapping)
    assert red_ref["n_obs"] == 4
    assert red_ref["n_edges"] == 8
    s = p + q
    sigmas = {}
    for alpha in (0.1, alpha_star, 1.0, 10.0, 100.0, 1000.0):
        W, _ = build(alpha)
        red = semimarkov_reduction(W, mapping)
        rep = observed_dissipation_report(W, mapping)
        # Same observed law for every alpha.
        assert np.allclose(red["P"], red_ref["P"], atol=1e-12)
        assert np.allclose(red["flux_weights"], red_ref["flux_weights"], atol=1e-12)
        assert red["mean_wait"] == pytest.approx(red_ref["mean_wait"], rel=1e-12)
        assert rep["rate"] == pytest.approx(R_obs_theory, rel=1e-9, abs=1e-10)
        # Explicit hidden stationary distribution.
        pi_expected = np.array(
            [
                0.25,
                0.25,
                0.25,
                (s * v1 + beta) / (4.0 * (s + alpha + beta)),
                (s * v2 + alpha) / (4.0 * (s + alpha + beta)),
            ]
        )
        assert np.allclose(red["stationary_hidden"], pi_expected, atol=1e-12)
        # Data-processing bound and visibility in (0, 1].
        assert rep["sigma_hidden"] >= rep["rate"] - 1e-9
        assert 0.0 < rep["visibility_kappa"] <= 1.0 + 1e-9
        sigmas[alpha] = rep["sigma_hidden"]
        if alpha == alpha_star:
            assert rep["sigma_hidden"] == pytest.approx(R_obs_theory, rel=1e-9, abs=1e-10)
            assert rep["residual"] == pytest.approx(0.0, abs=1e-9)
            assert rep["visibility_kappa"] == pytest.approx(1.0, abs=1e-9)
        if alpha == 1000.0:
            assert rep["sigma_hidden"] > 4.5
            assert rep["visibility_kappa"] < 0.16
            assert rep["residual"] == pytest.approx(
                rep["sigma_hidden"] - rep["rate"], rel=1e-9
            )
    assert sigmas[alpha_star] == pytest.approx(R_obs_theory, rel=1e-9)
    assert sigmas[1000.0] > 6.0 * sigmas[alpha_star]


def test_dissipation_report_canonical_and_equality_cases():
    model = BlindCycleModel()
    report = observed_dissipation_report(model.generator(), model.mapping)
    assert report["data_processing_ok"] and report["residual_nonnegative"]
    assert report["visibility_kappa"] == pytest.approx(
        report["rate"] / report["sigma_hidden"], rel=1e-12
    )
    W = reversible_generator([(0, 1), (1, 2), (2, 0)], [0.0, 1.0, 0.5], 1.0, kind="glauber")
    rep = observed_dissipation_report(W, np.arange(3))
    assert rep["residual"] == pytest.approx(0.0, abs=1e-12)
    assert rep["visibility_kappa"] is None
    rng = np.random.default_rng(20261222)
    Wr = random_rate_matrix(5, rng=rng, sigma_log=0.9)
    rep_id = observed_dissipation_report(Wr, np.arange(5))
    assert rep_id["visibility_kappa"] == pytest.approx(1.0, rel=1e-8, abs=1e-10)

"""Hard cross-module verification of the complete stochforge toolkit.

These tests intentionally compare different engines against each other and
against independent exact formulas (exhaustive enumeration, block matrix
exponentials, Monte Carlo ensembles).
"""

import itertools

import numpy as np
import pytest
from scipy.linalg import expm

import stochforge
from stochforge import (
    ObservationModel,
    check_mtur,
    dtmc_check_tur,
    dtmc_entropy_production,
    dtmc_finite_time_moments,
    dtmc_long_time_cumulants,
    dtmc_scgf,
    dtmc_stationary,
    empirical_occupation,
    entropy_bounds,
    entropy_production_rate,
    estimate_tur_bound_from_samples,
    evaluate_bounds,
    exact_observed_entropy_production,
    first_passage_moments,
    fokker_planck_generator,
    gibbs_distribution,
    gillespie_ensemble,
    hmm_forward,
    hmm_forward_backward,
    hmm_forward_batch,
    integrated_current_from_compressed,
    is_strongly_lumpable,
    ising_energies,
    ising_generator,
    ising_gibbs,
    long_time_cumulants,
    long_time_current_covariance,
    lumped_generator,
    mean_activity,
    mean_first_passage_times,
    mtur_precision,
    observed_current_increments,
    observed_link_tur_bound,
    observed_mtur_bound,
    random_ctmc_benchmark,
    random_hidden_ctmc,
    random_hmm,
    random_rate_matrix,
    simulate_observation,
    stationary_distribution,
    tur_sigma_bound,
    waiting_times,
    wtd_bound_for_model,
)


def _random_hidden_example(seed, n_obs=3, n_hidden=2, lumpable=False):
    return random_hidden_ctmc(n_obs=n_obs, n_hidden=n_hidden, seed=seed, lumpable=lumpable)


def test_public_api_is_consistent():
    assert len(stochforge.__all__) == len(set(stochforge.__all__))
    for name in stochforge.__all__:
        assert hasattr(stochforge, name), name
    assert isinstance(stochforge.__version__, str) and stochforge.__version__.count(".") == 2


def test_random_ctmc_invariants_stress():
    rng = np.random.default_rng(123)
    for _ in range(25):
        n = int(rng.integers(2, 9))
        W = random_rate_matrix(n, rng=rng, sigma_log=float(rng.uniform(0.2, 1.5)))
        pi = stationary_distribution(W)
        scale = max(1.0, np.max(np.abs(W)))
        assert np.allclose(pi @ W, 0.0, atol=1e-10 * scale)
        assert np.all(pi > 0) and pi.sum() == pytest.approx(1.0, abs=1e-12)
        sigma = entropy_production_rate(W)
        assert np.isfinite(sigma) and sigma >= -1e-12
        # entropy production equals flux * affinity sum over pairs
        F = pi[:, None] * W
        manual = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if F[i, j] > 0 and F[j, i] > 0:
                    manual += (F[i, j] - F[j, i]) * np.log(F[i, j] / F[j, i])
        assert sigma == pytest.approx(max(manual, 0.0), rel=1e-12, abs=1e-12)
        d = np.zeros((n, n))
        d[0, n - 1] = 1.0
        d[n - 1, 0] = -1.0
        lt = long_time_cumulants(W, d)
        assert np.isfinite(lt["mean_rate"]) and np.isfinite(lt["variance_rate"])
        assert lt["variance_rate"] >= -1e-12
        # reversible iff sigma = 0 for lognormal positive rates on complete graph
        J = F - F.T
        rev = np.allclose(J, 0.0, atol=1e-10 * max(1.0, F.max()))
        assert rev == (sigma < 1e-10)


def test_simulation_vs_exact_stress():
    rng = np.random.default_rng(7)
    for trial in range(3):
        n = 4
        W = random_rate_matrix(n, rng=rng, sigma_log=0.7)
        pi = stationary_distribution(W)
        d = np.zeros((n, n))
        d[0, 1], d[1, 0] = 1.0, -1.0
        T = 3.0
        n_traj = 25000
        ens = gillespie_ensemble(W, pi, T, n_traj=n_traj, seed=10 + trial, d=d)
        assert np.allclose(ens["occupation"].sum(axis=1), 1.0, atol=1e-10)
        # exact time-averaged occupation from block exponential
        M = np.block([[W, np.eye(n)], [np.zeros((n, n)), np.zeros((n, n))]])
        E = expm(M * T)
        avg = pi @ E[:n, n:] / T
        assert np.allclose(ens["occupation_mean"], avg, atol=0.012)
        # exact finite-time current mean
        from stochforge import finite_time_current_moments

        exact = finite_time_current_moments(W, d, T, p0=pi)
        assert ens["current_mean"] == pytest.approx(exact["mean"], abs=0.03)
        assert ens["jump_rate_mean"] == pytest.approx(mean_activity(W, pi), rel=0.06)


def test_fokker_planck_gibbs_stress():
    rng = np.random.default_rng(9)
    for _ in range(5):
        N = int(rng.integers(60, 160))
        x = np.linspace(-2.0, 2.0, N)
        V = rng.uniform(0.2, 2.0) * (x**2 - 1.0) ** 2 + rng.uniform(-0.5, 0.5) * x + rng.uniform(-0.2, 0.2) * x**3
        T = float(rng.uniform(0.4, 2.5))
        W = fokker_planck_generator(x, V, T=T)
        pi = stationary_distribution(W)
        gibbs = gibbs_distribution(V, 1.0 / T)
        assert np.allclose(pi, gibbs, atol=1e-9)
        assert np.allclose(pi @ W, 0.0, atol=1e-9)


def test_spin_generator_detailed_balance_stress():
    rng = np.random.default_rng(11)
    for N in (1, 2, 3, 4):
        for periodic in (False, True):
            for rate in ("glauber", "metropolis"):
                T = float(rng.uniform(0.4, 3.0))
                J = float(rng.uniform(-1.5, 1.5))
                h = float(rng.uniform(-1.0, 1.0))
                W = ising_generator(N, T, J=J, h=h, periodic=periodic, rate=rate).toarray()
                E = ising_energies(N, J=J, h=h, periodic=periodic)
                pi = ising_gibbs(N, T, J=J, h=h, periodic=periodic, energies=E)
                assert np.allclose(W.sum(axis=1), 0.0, atol=1e-10 * max(1.0, np.abs(W).max()))
                Jm = pi[:, None] * W
                assert np.allclose(Jm, Jm.T, atol=1e-10 * max(1.0, np.abs(Jm).max()))


def test_hmm_stress_against_bruteforce_and_native():
    rng = np.random.default_rng(13)
    for trial in range(8):
        hmm = random_hmm(n_hidden=int(rng.integers(2, 4)), n_obs=int(rng.integers(2, 4)), seed=100 + trial)
        P, E, pi = hmm["P"], hmm["E"], hmm["pi"]
        n = P.shape[0]
        T = int(rng.integers(1, 6))
        obs = rng.integers(0, E.shape[0], size=T)
        fwd = hmm_forward(P, E, pi, obs)
        ll = 0.0
        gamma = np.zeros((T, n))
        for hs in itertools.product(range(n), repeat=T):
            pr = pi[hs[0]] * E[obs[0], hs[0]]
            for t in range(1, T):
                pr *= P[hs[t - 1], hs[t]] * E[obs[t], hs[t]]
            ll += pr
            for t in range(T):
                gamma[t, hs[t]] += pr
        assert fwd["log_likelihood"] == pytest.approx(np.log(ll), rel=1e-11, abs=1e-11)
        fb = hmm_forward_backward(P, E, pi, obs)
        assert np.allclose(fb["gamma"], gamma / ll, atol=1e-11)
        seqs = [rng.integers(0, E.shape[0], size=int(rng.integers(0, 15))) for _ in range(12)]
        batch = hmm_forward_batch(P, E, pi, seqs)
        ref = np.array([hmm_forward(P, E, pi, s)["log_likelihood"] if len(s) else 0.0 for s in seqs])
        assert np.allclose(batch["log_likelihood"], ref, atol=1e-10)


def test_partial_observation_pipeline_consistency_stress():
    rng = np.random.default_rng(17)
    for trial in range(6):
        n_obs = int(rng.integers(2, 5))
        n_hidden = int(rng.integers(1, 4))
        ex = _random_hidden_example(200 + trial, n_obs=n_obs, n_hidden=n_hidden, lumpable=bool(trial % 2))
        W, model = ex["W"], ex["model"]
        Tmax = float(rng.uniform(2.0, 8.0))
        sim = simulate_observation(W, model, x0=int(rng.integers(0, W.shape[0])), t_max=Tmax, seed=300 + trial)
        comp = sim["compressed"]
        raw_t, raw_s = sim["times"], sim["micro_states"]
        assert raw_t[-1] == pytest.approx(Tmax)
        assert comp["t_end"] == pytest.approx(Tmax)
        assert comp["durations"].sum() == pytest.approx(Tmax, abs=1e-12)
        assert np.all(comp["durations"] >= -1e-14)
        assert np.all(np.diff(comp["times"]) >= -1e-14)
        assert comp["counts"].sum() == max(0, comp["states"].size - 1)
        assert empirical_occupation(comp).sum() == pytest.approx(1.0)
        # waiting time partition matches completed sojourns and censored tail
        wt = waiting_times(comp, include_censored=True)
        total_wait = sum(float(arr.sum()) for arr in wt.values())
        assert total_wait == pytest.approx(Tmax, rel=1e-12)
        # observed integrated current from counts equals micro increment sum
        for a in range(model.n_obs):
            for b in range(a + 1, model.n_obs):
                d = observed_current_increments(model, (a, b))
                micro_sum = float(sum(d[raw_s[k], raw_s[k + 1]] for k in range(raw_s.size - 1)))
                assert integrated_current_from_compressed(comp, (a, b)) == pytest.approx(micro_sum, abs=1e-12)
        # lumpable observations reproduce the exact observed path distribution statistics
        if is_strongly_lumpable(W, model):
            Wl = lumped_generator(W, model)
            p_obs = model.project_distribution(ex["pi"])
            p_obs_t = p_obs @ expm(Wl * Tmax)
            assert np.allclose(p_obs_t.sum(), 1.0)
            assert np.allclose(projected := model.project_distribution(ex["pi"] @ expm(W * Tmax)), p_obs_t, atol=1e-10)
            assert np.allclose(projected, p_obs_t, atol=1e-10)


def test_inference_bounds_stress():
    rng = np.random.default_rng(19)
    for trial in range(24):
        n_obs = int(rng.integers(2, 5))
        n_hidden = int(rng.integers(2, 4))
        lumpable = (trial % 3 == 0)
        ex = _random_hidden_example(400 + trial, n_obs=n_obs, n_hidden=n_hidden, lumpable=lumpable)
        W, model = ex["W"], ex["model"]
        sigma = entropy_production_rate(W)
        links = [(a, b) for a in range(n_obs) for b in range(a + 1, n_obs)]
        out = evaluate_bounds(W, model, link=links[0], links=links, include_wtd=False)
        assert out["sigma_exact"] == pytest.approx(sigma, rel=1e-12)
        assert out["best_sigma_micro_bound"] <= sigma + 1e-7
        assert out["best_sigma_micro_bound"] >= 0.0
        for b in out["bounds"]:
            assert np.isfinite(b.bound) and b.bound >= 0.0
            assert b.scope == "sigma_micro"
        # MTUR at least as tight as each single-link TUR
        mtur = out["bounds"][-1]
        assert mtur.name == "MTUR"
        for lk in links:
            assert mtur.bound >= observed_link_tur_bound(W, model, lk).bound - 1e-9
        if lumpable:
            assert out["sigma_observed"] is not None
            assert out["sigma_observed"] == pytest.approx(exact_observed_entropy_production(W, model), rel=1e-12)
            assert out["best_sigma_observed_bound"] is not None
            # WTD is available on the exact lumped generator
            w = wtd_bound_for_model(W, model, links[0], n_grid=2000, tail_factor=25.0)
            assert w.scope == "sigma_observed"
            assert 0.0 <= w.bound <= out["sigma_observed"] + 1e-7
        else:
            assert not is_strongly_lumpable(W, model)
            assert out["sigma_observed"] is None


def test_wtd_tur_entropy_bounds_stress():
    rng = np.random.default_rng(23)
    for trial in range(8):
        n = int(rng.integers(3, 6))
        W = random_rate_matrix(n, rng=rng, sigma_log=float(rng.uniform(0.5, 1.2)))
        # pick the pair with the highest traffic to keep the WTD bound informative
        pi = stationary_distribution(W)
        traffic = [(pi[i] * W[i, j] + pi[j] * W[j, i], i, j) for i in range(n) for j in range(i + 1, n)]
        _, a, b = max(traffic)
        eb = entropy_bounds(W, (a, b), tail_factor=25.0, n_grid=3000)
        assert eb["both_valid"], (trial, eb["sigma_WTD"], eb["sigma_TUR"], eb["sigma_exact"])
        assert eb["sigma_WTD"] <= eb["sigma_exact"] + 1e-7
        assert eb["sigma_TUR"] <= eb["sigma_exact"] + 1e-7
        # orientation reversal leaves the WTD bound unchanged (up to numerical tolerance)
        eb_rev = entropy_bounds(W, (b, a), tail_factor=25.0, n_grid=3000)
        assert eb_rev["sigma_WTD"] == pytest.approx(eb["sigma_WTD"], rel=1e-5, abs=1e-7)
        assert eb_rev["sigma_TUR"] == pytest.approx(eb["sigma_TUR"], rel=1e-8, abs=1e-10)


def test_dtmc_and_first_passage_stress():
    rng = np.random.default_rng(29)
    for _ in range(6):
        n = int(rng.integers(3, 6))
        P = rng.random((n, n)) + 0.05
        P /= P.sum(axis=1, keepdims=True)
        pi = dtmc_stationary(P)
        assert np.allclose(pi @ P, pi, atol=1e-12)
        sigma = dtmc_entropy_production(P)
        assert sigma >= 0.0
        d = np.zeros((n, n))
        d[0, 1], d[1, 0] = 1.0, -1.0
        assert dtmc_scgf(P, d, 0.0) == pytest.approx(0.0, abs=1e-12)
        lt = dtmc_long_time_cumulants(P, d)
        ft = dtmc_finite_time_moments(P, d, n_steps=6000)
        assert ft["mean"] / 6000 == pytest.approx(lt["mean_rate"], rel=2e-3, abs=1e-5)
        assert ft["variance"] / 6000 == pytest.approx(lt["variance_rate"], rel=2e-2, abs=1e-3)
        chk = dtmc_check_tur(sigma, lt["mean_rate"], lt["variance_rate"])
        if abs(lt["mean_rate"]) > 1e-8:
            assert chk["ratio"] >= 2.0 - 1e-6
            assert chk["sigma_bound"] <= sigma + 1e-7
        # first-passage exact quantities
        target = [int(rng.integers(0, n))]
        W = P - np.eye(n)  # embedded CTMC with unit exit rates (valid generator)
        mean_t = mean_first_passage_times(W, target)
        assert np.all(mean_t >= 0.0) and mean_t[target[0]] == 0.0
        moms = first_passage_moments(W, target, order=2)
        assert np.array_equal(moms[0], (np.arange(n) != target[0]).astype(float))
        assert np.all(moms[2] >= 0.0)


def test_estimator_coverage_and_consistency():
    rng = np.random.default_rng(31)
    T = 1.5
    mu, var_rate = 0.5, 0.35
    true_bound = 2.0 * mu * mu / var_rate
    n = 4000
    covered = 0
    reps = 20
    for rep in range(reps):
        J = rng.normal(mu * T, np.sqrt(var_rate * T), size=n)
        out = estimate_tur_bound_from_samples(J, T, confidence=0.95, n_boot=120, seed=rep)
        assert out["ci_low"] <= out["sigma_bound"] <= out["ci_high"]
        covered += int(out["ci_low"] <= true_bound <= out["ci_high"])
    # percentile bootstrap with 95% nominal coverage should cover in the vast majority of runs
    assert covered >= 17, covered
    # an independent simulated chain estimate agrees with the exact asymptotic bound
    ex = random_ctmc_benchmark(n=4, seed=37)
    d = np.zeros((4, 4))
    d[0, 1], d[1, 0] = 1.0, -1.0
    ens = gillespie_ensemble(ex["W"], ex["pi"], 5.0, n_traj=30000, seed=5, d=d)
    est = estimate_tur_bound_from_samples(ens["current"], 5.0, n_boot=150, seed=1)
    lt = long_time_cumulants(ex["W"], d)
    exact_bound = tur_sigma_bound(lt["mean_rate"], lt["variance_rate"])
    assert est["sigma_bound"] == pytest.approx(exact_bound, rel=0.15)


def test_cross_engine_covariance_and_mtur_consistency():
    rng = np.random.default_rng(41)
    n = 5
    W = random_rate_matrix(n, rng=rng, sigma_log=0.8)
    links = [(0, 1), (1, 2), (2, 3)]
    model = ObservationModel.trivial(n)
    ds = [observed_current_increments(model, lk) for lk in links]
    lt = long_time_current_covariance(W, ds)
    # diagonal covariance matches single-current variance rates and MTUR with one current
    for i, lk in enumerate(links):
        single = long_time_cumulants(W, ds[i])
        assert lt["mean_rate"][i] == pytest.approx(single["mean_rate"], rel=1e-12)
        assert lt["covariance_rate"][i, i] == pytest.approx(single["variance_rate"], rel=1e-12)
        b_mtur = observed_mtur_bound(W, model, [lk])
        b_tur = observed_link_tur_bound(W, model, lk)
        assert b_mtur.bound == pytest.approx(b_tur.bound, rel=1e-12, abs=1e-14)
    b = observed_mtur_bound(W, model, links)
    assert b.bound == pytest.approx(2.0 * mtur_precision(lt["mean_rate"], lt["covariance_rate"]), rel=1e-12)
    chk = check_mtur(entropy_production_rate(W), lt["mean_rate"], lt["covariance_rate"])
    assert chk["satisfied"]
    assert chk["sigma_bound"] <= entropy_production_rate(W) + 1e-8

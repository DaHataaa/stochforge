"""Independent verification tests for the 0.4.0 engines."""

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from stochforge import (
    absorption_probabilities,
    analyze_local_mpemba,
    best_current_combination,
    check_first_passage_tur,
    check_mtur,
    classify_graph_atlas,
    committor,
    counterexample_2601_04039,
    current_increments,
    dtmc_check_tur,
    dtmc_entropy_production,
    dtmc_finite_time_moments,
    dtmc_long_time_cumulants,
    dtmc_rate_function,
    dtmc_scgf,
    dtmc_sigma_bound,
    dtmc_stationary,
    dtmc_tilted_matrix,
    dtmc_tur_ratio,
    entropy_bounds,
    entropy_production_rate,
    finite_time_current_covariance,
    finite_time_current_moments,
    first_passage_distribution,
    first_passage_ensemble,
    first_passage_moments,
    first_passage_sigma_bound,
    first_passage_stats,
    first_passage_tur_ratio,
    first_passage_variance,
    ising_energies,
    ising_generator,
    ising_gibbs,
    local_mpemba_phase,
    local_observable,
    long_time_cumulants,
    long_time_current_covariance,
    mean_first_passage_times,
    mean_return_time,
    mtur_precision,
    mtur_ratio,
    mtur_sigma_bound,
    reversible_generator,
    sparse_spectral_modes,
    spectral_modes,
    stationary_distribution,
    validate_transition_matrix,
    wtd_bound,
)
from stochforge.classification import find_strong_mpemba_for_network
from stochforge.markov import MarkovChainError
from stochforge.search import find_strong_mpemba_example


def random_generator(n=4, seed=0, cycle=0.0):
    rng = np.random.default_rng(seed)
    W = rng.random((n, n)) + 0.05
    np.fill_diagonal(W, 0.0)
    if cycle:
        for i in range(n):
            W[i, (i + 1) % n] += cycle
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


# ---------------------------------------------------------------------------
# MTUR
# ---------------------------------------------------------------------------
def test_mtur_random_antisymmetric_currents_satisfy_bound():
    rng = np.random.default_rng(101)
    for trial in range(20):
        n = int(rng.integers(3, 7))
        W = random_generator(n, seed=500 + trial, cycle=1.0 + 0.5 * (trial % 3))
        currents = []
        for _ in range(int(rng.integers(1, 4))):
            A = rng.normal(size=(n, n))
            currents.append(A - A.T)  # time-antisymmetric current
        sigma = entropy_production_rate(W)
        assert sigma > 1e-8
        lt = long_time_current_covariance(W, currents)
        mean, cov = lt["mean_rate"], lt["covariance_rate"]
        assert np.allclose(cov, cov.T, atol=1e-12)
        eigs = np.linalg.eigvalsh(cov)
        assert eigs[0] >= -1e-10 * max(1.0, np.max(np.abs(cov)))
        # Pairwise covariance identity against the single-current engine.
        k = len(currents)
        for a in range(k):
            la = long_time_cumulants(W, currents[a])
            assert mean[a] == pytest.approx(la["mean_rate"], rel=1e-9, abs=1e-11)
            assert cov[a, a] == pytest.approx(la["variance_rate"], rel=1e-9, abs=1e-11)
            for b in range(a + 1, k):
                lb = long_time_cumulants(W, currents[b])
                lab = long_time_cumulants(W, currents[a] + currents[b])
                assert cov[a, b] == pytest.approx(
                    0.5 * (lab["variance_rate"] - la["variance_rate"] - lb["variance_rate"]),
                    rel=1e-8,
                    abs=1e-10,
                )
        res = check_mtur(sigma, mean, cov)
        assert res["satisfied"], (trial, res)
        assert res["matrix_psd"]
        assert res["ratio"] >= 2.0 - 1e-8
        assert res["sigma_bound"] <= sigma + 1e-8
        assert res["ratio"] == pytest.approx(mtur_ratio(sigma, mean, cov), rel=1e-10)
        assert res["sigma_bound"] == pytest.approx(mtur_sigma_bound(mean, cov), rel=1e-12)
        # The optimal combination is at least as tight as each single current.
        assert res["ratio"] <= min(res["per_current_ratio"]) + 1e-8
        best = best_current_combination(mean, cov)
        assert best["precision"] == pytest.approx(mtur_precision(mean, cov), rel=1e-8)
        assert best["sigma_bound"] == pytest.approx(res["sigma_bound"], rel=1e-8)


def test_mtur_equilibrium_singular_and_edge_cases():
    # Reversible chain: sigma = 0, zero mean current, trivially satisfied.
    E = np.array([0.0, 1.0, -0.5, 0.3])
    edges = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    Wrev = reversible_generator(edges, E, beta=1.2, kind="glauber")
    d = current_increments(4, 0, 1)
    lt = long_time_current_covariance(Wrev, [d])
    sigma = entropy_production_rate(Wrev)
    assert sigma == pytest.approx(0.0, abs=1e-25)
    assert abs(lt["mean_rate"][0]) < 1e-15
    res = check_mtur(sigma, lt["mean_rate"], lt["covariance_rate"])
    assert res["satisfied"] and res["matrix_psd"]
    assert res["precision"] < 1e-25
    assert res["sigma_bound"] < 1e-25
    # Exact-zero precision gives the trivial (ratio = inf / nan) limit.
    assert mtur_ratio(1.0, np.zeros(2), np.eye(2)) == float("inf")
    assert np.isnan(mtur_ratio(0.0, np.zeros(2), np.eye(2)))
    eq_res = check_mtur(0.0, np.zeros(2), np.eye(2))
    assert eq_res["satisfied"] and eq_res["matrix_psd"] and eq_res["ratio"] == float("inf")

    # Proportional currents produce a singular covariance matrix.
    W = random_generator(4, seed=7, cycle=2.0)
    d = current_increments(4, 0, 1)
    currents = [d, 2.0 * d, -d]
    lt = long_time_current_covariance(W, currents)
    sigma = entropy_production_rate(W)
    cov = lt["covariance_rate"]
    assert np.linalg.matrix_rank(cov, tol=1e-10) == 1
    res = check_mtur(sigma, lt["mean_rate"], cov)
    assert res["satisfied"]
    single_prec = lt["mean_rate"][0] ** 2 / cov[0, 0]
    assert res["precision"] == pytest.approx(single_prec, rel=1e-9)
    assert res["sigma_bound"] == pytest.approx(2.0 * single_prec, rel=1e-9)
    best = best_current_combination(lt["mean_rate"], cov)
    assert best["precision"] == pytest.approx(single_prec, rel=1e-8)
    with pytest.raises(ValueError):
        check_mtur(-1.0, lt["mean_rate"], cov)

    # Degenerate cases.
    W1 = np.zeros((1, 1))
    d1 = np.zeros((1, 1))
    lt1 = long_time_current_covariance(W1, [d1])
    assert lt1["mean_rate"].shape == (1,)
    assert np.allclose(lt1["covariance_rate"], 0.0)
    ft0 = finite_time_current_covariance(W, [d, 2.0 * d], 0.0)
    assert ft0["mgf"] == 1.0 and np.allclose(ft0["mean"], 0.0) and np.allclose(ft0["covariance"], 0.0)
    zeros = finite_time_current_covariance(W1, [d1], 5.0)
    assert np.allclose(zeros["mean"], 0.0) and np.allclose(zeros["covariance"], 0.0)


def test_mtur_finite_time_covariance_independent_finite_differences():
    rng = np.random.default_rng(55)
    n = 3
    W = random_generator(n, seed=33, cycle=1.5)
    A1 = rng.normal(size=(n, n))
    A2 = rng.normal(size=(n, n))
    d1 = A1 - A1.T
    d2 = A2 - A2.T
    p0 = rng.dirichlet(np.ones(n))
    t = 1.2
    mask = ~np.eye(n, dtype=bool)
    Wm = W * mask
    B = [Wm * d1, Wm * d2]
    C = [[Wm * da * db for db in (d1, d2)] for da in (d1, d2)]

    def mgf(ch):
        M = W + ch[0] * B[0] + ch[1] * B[1]
        M = M + 0.5 * (
            ch[0] ** 2 * C[0][0] + 2 * ch[0] * ch[1] * C[0][1] + ch[1] ** 2 * C[1][1]
        )
        return float(p0 @ expm(M * t) @ np.ones(n))

    h = 2e-3
    e1, e2 = np.array([h, 0.0]), np.array([0.0, h])
    mean_fd = np.array([
        (mgf(e1) - mgf(-e1)) / (2 * h),
        (mgf(e2) - mgf(-e2)) / (2 * h),
    ])
    second_fd = np.zeros((2, 2))
    for a, ea in enumerate((e1, e2)):
        for b, eb in enumerate((e1, e2)):
            second_fd[a, b] = (
                mgf(ea + eb) - mgf(ea - eb) - mgf(-ea + eb) + mgf(-ea - eb)
            ) / (4 * h * h)
    cov_fd = second_fd - np.outer(mean_fd, mean_fd)
    res = finite_time_current_covariance(W, [d1, d2], t, p0)
    assert np.allclose(res["mean"], mean_fd, rtol=2e-4, atol=1e-5)
    assert np.allclose(res["covariance"], cov_fd, rtol=5e-4, atol=1e-4)
    assert res["mgf"] == pytest.approx(1.0, abs=1e-10)
    # Single-current finite covariance agrees with the established engine.
    single = finite_time_current_moments(W, d1, t, p0)
    assert res["mean"][0] == pytest.approx(single["mean"], rel=1e-10)
    assert res["covariance"][0, 0] == pytest.approx(single["variance"], rel=1e-9)


# ---------------------------------------------------------------------------
# first passage
# ---------------------------------------------------------------------------
def test_first_passage_random_simulation_and_absorption():
    for trial in range(3):
        n = 4
        W = random_generator(n, seed=700 + trial)
        target = [3]
        x0 = 0
        st = first_passage_stats(W, target, x0=x0)
        sim = first_passage_ensemble(
            W, x0, target, t_max=20.0 * st["mean"], n_traj=25000, seed=trial, n_threads=0
        )
        assert sim["hit_fraction"] > 0.999
        assert st["mean"] == pytest.approx(sim["mean_time"], rel=0.05)
        assert st["std"] == pytest.approx(sim["std_time"], rel=0.06)

        targets = [1, 2]
        H = absorption_probabilities(W, targets)
        assert np.allclose(H.sum(axis=1), 1.0, atol=1e-10)
        assert np.all(H >= 0.0)
        h12 = committor(W, [1], [2])
        h21 = committor(W, [2], [1])
        assert np.allclose(h12 + h21, 1.0, atol=1e-10)
        assert h12[1] == 1.0 and h12[2] == 0.0
        assert np.all((h12 >= 0.0) & (h12 <= 1.0))
        # Harmonic equation on the transient states.
        for i in range(n):
            if i not in (1, 2):
                assert float(W[i] @ h12) == pytest.approx(0.0, abs=1e-11)
        # Splitting probabilities: hit 1 before 2 = absorption at 1 when {1,2} absorbing.
        assert np.allclose(h12, H[:, 0], atol=1e-10)
        # Enlarging the target set can only decrease the mean hitting time.
        m_superset = mean_first_passage_times(W, [1, 2, 3])
        assert float(m_superset[0]) <= st["mean"] + 1e-12


def test_first_passage_distribution_and_edge_cases():
    W = np.array([[-2.0, 1.0, 1.0], [0.5, -1.5, 1.0], [0.3, 0.2, -0.5]])
    st = first_passage_stats(W, [2], x0=0)
    moms = first_passage_moments(W, [2], order=3)
    assert moms.shape == (4, 3)
    assert first_passage_variance(W, [2])[0] == pytest.approx(st["variance"], rel=1e-12)
    assert moms[1, 0] == pytest.approx(st["mean"])
    assert moms[2, 0] == pytest.approx(st["second_moment"])
    # Phase-type distribution with a long enough grid reproduces the moments.
    times = np.linspace(0.0, 80.0, 8001)
    dist = first_passage_distribution(W, [2], 0, times)
    assert dist["survival"][0] == pytest.approx(1.0, abs=1e-12)
    assert dist["cdf"][-1] == pytest.approx(1.0, abs=1e-6)
    assert np.trapezoid(dist["pdf"], times) == pytest.approx(1.0, abs=2e-4)
    assert np.trapezoid(times * dist["pdf"], times) == pytest.approx(st["mean"], rel=1e-3)
    assert np.trapezoid(times**2 * dist["pdf"], times) == pytest.approx(st["second_moment"], rel=2e-3)

    # Starting vector with mass on the target: atom at tau = 0.
    p0 = np.array([0.5, 0.3, 0.2])
    d2 = first_passage_distribution(W, [2], p0, np.linspace(0.0, 40.0, 2001))
    assert d2["survival"][0] == pytest.approx(0.8, abs=1e-12)
    assert d2["cdf"][0] == pytest.approx(0.2, abs=1e-12)
    assert np.trapezoid(d2["pdf"], d2["times"]) == pytest.approx(0.8, abs=1e-3)
    # Starting directly in the target.
    d3 = first_passage_distribution(W, [2], 2, np.array([0.0, 1.0, 2.0]))
    assert np.allclose(d3["survival"], 0.0)
    assert np.allclose(d3["cdf"], 1.0)
    assert np.allclose(d3["pdf"], 0.0)
    with pytest.raises(ValueError):
        first_passage_distribution(W, [2], np.array([-0.1, 0.6, 0.5]), [0.0, 1.0])
    with pytest.raises(ValueError):
        first_passage_distribution(W, [2], np.zeros(3), [0.0, 1.0])

    # Target set equal to all states.
    all_states = first_passage_stats(W, [0, 1, 2], x0=0)
    assert all_states["mean"] == 0.0 and all_states["variance"] == 0.0

    # Target unreachable from the communicating class -> singular system.
    Wr = np.array([[-1.0, 1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 0.0, 0.0]])
    with pytest.raises(MarkovChainError):
        mean_first_passage_times(Wr, [2])

    # Kac's mean return time: 1 / (pi_i * exit_rate_i).
    pi = stationary_distribution(W)
    exit_rate = -W[1, 1]
    assert mean_return_time(W, 1) == pytest.approx(1.0 / (pi[1] * exit_rate), rel=1e-12)


def test_first_passage_tur_functionals():
    sigma, mean, var = 5.0, 2.0, 4.0
    assert first_passage_tur_ratio(sigma, mean, var) == pytest.approx(10.0)
    assert first_passage_sigma_bound(mean, var) == pytest.approx(1.0)
    res = check_first_passage_tur(sigma, mean, var)
    assert res["satisfied"] and res["ratio"] == pytest.approx(10.0)
    assert res["sigma_bound"] == pytest.approx(1.0)
    assert not check_first_passage_tur(0.5, mean, var)["satisfied"]
    with pytest.raises(ValueError):
        first_passage_tur_ratio(1.0, 0.0, 1.0)


# ---------------------------------------------------------------------------
# discrete time
# ---------------------------------------------------------------------------
def test_discrete_random_stress_scgf_and_tur():
    rng = np.random.default_rng(41)
    for trial in range(25):
        n = int(rng.integers(3, 7))
        P = rng.random((n, n)) + 0.02
        if trial % 3 == 0:
            P = 0.3 * np.eye(n)
            p = rng.uniform(0.1, 0.5)
            q = rng.uniform(0.1, 0.4)
            for i in range(n):
                P[i, (i + 1) % n] += p
                P[i, (i - 1) % n] += q
        P /= P.sum(axis=1, keepdims=True)
        A = rng.normal(size=(n, n))
        d = A - A.T
        sigma = dtmc_entropy_production(P)
        lt = dtmc_long_time_cumulants(P, d)
        h = 1e-4
        fd1 = (dtmc_scgf(P, d, h) - dtmc_scgf(P, d, -h)) / (2 * h)
        fd2 = (dtmc_scgf(P, d, h) - 2 * dtmc_scgf(P, d, 0.0) + dtmc_scgf(P, d, -h)) / h**2
        assert lt["mean_rate"] == pytest.approx(fd1, rel=2e-4, abs=1e-6)
        assert lt["variance_rate"] == pytest.approx(fd2, rel=3e-3, abs=1e-6)
        if abs(lt["mean_rate"]) > 1e-8 and lt["variance_rate"] > 1e-10:
            res = dtmc_check_tur(sigma, lt["mean_rate"], lt["variance_rate"])
            assert res["satisfied"], (trial, res, sigma, lt)
            assert res["ratio"] >= 2.0 - 1e-8
            assert res["sigma_bound"] <= sigma + 1e-8
            assert res["ratio"] == pytest.approx(
                dtmc_tur_ratio(sigma, lt["mean_rate"], lt["variance_rate"]), rel=1e-12
            )
            assert dtmc_sigma_bound(lt["mean_rate"], lt["variance_rate"]) == pytest.approx(
                2.0 * lt["mean_rate"] ** 2 / (lt["variance_rate"] + lt["mean_rate"] ** 2)
            )
        if trial % 5 == 0:
            N = 4000
            ft = dtmc_finite_time_moments(P, d, N)
            assert ft["mean"] / N == pytest.approx(lt["mean_rate"], rel=1e-7, abs=1e-9)
            assert ft["variance"] / N == pytest.approx(lt["variance_rate"], rel=5e-3, abs=1e-6)
            assert ft["mgf"] == pytest.approx(1.0, abs=1e-8)


def test_discrete_validation_edge_cases_and_diagonal_increments():
    with pytest.raises(MarkovChainError):
        validate_transition_matrix(np.array([[0.5, 0.4], [0.2, 0.8]]))
    with pytest.raises(MarkovChainError):
        validate_transition_matrix(np.array([[1.2, -0.2], [0.3, 0.7]]))
    with pytest.raises(MarkovChainError):
        validate_transition_matrix(np.ones((2, 3)))
    with pytest.raises(MarkovChainError):
        validate_transition_matrix(np.array([[np.nan, 1.0], [0.0, 1.0]]))
    P = np.array([[1.0 + 1e-12, -1e-12], [0.2, 0.8]])
    Ps = validate_transition_matrix(P)
    assert Ps is not P
    assert np.all(Ps >= 0.0) and np.allclose(Ps.sum(axis=1), 1.0, atol=1e-15)
    assert P[0, 1] == pytest.approx(-1e-12)

    # n = 1 chain.
    P1 = np.array([[1.0]])
    assert np.allclose(dtmc_stationary(P1), [1.0])
    assert dtmc_entropy_production(P1) == 0.0
    assert dtmc_finite_time_moments(P1, np.zeros((1, 1)), 5)["mean"] == 0.0
    assert dtmc_long_time_cumulants(P1, np.zeros((1, 1)))["mean_rate"] == 0.0

    # Complex SCGF and tilted matrix.
    P3 = np.zeros((3, 3))
    for i in range(3):
        P3[i, (i + 1) % 3] += 0.5
        P3[i, i] += 0.5
    d3 = current_increments(3, 0, 1)
    assert np.allclose(dtmc_tilted_matrix(P3, d3, 0.0), P3)
    complex_val = dtmc_scgf(P3, d3, 0.3 + 0.2j)
    assert np.iscomplexobj(complex_val) and np.isfinite(complex_val.real)

    # Diagonal increment matrix: brute force comparison with a lazy chain.
    n = 3
    P = 0.5 * np.eye(n) + 0.5 * np.roll(np.eye(n), -1, axis=1)
    d = np.diag([1.0, -2.0, 0.5]) + np.array(
        [[0.0, 1.0, 0.0], [0.0, 0.0, -1.0], [2.0, 0.0, 0.0]]
    )
    P1m = P * d
    P2m = P * d * d
    p0 = np.array([0.2, 0.5, 0.3])
    steps = 23
    a, x, y = p0.copy(), np.zeros(n), np.zeros(n)
    for _ in range(steps):
        y = y @ P + 2.0 * (x @ P1m) + a @ P2m
        x = x @ P + a @ P1m
        a = a @ P
    res = dtmc_finite_time_moments(P, d, steps, p0)
    assert res["mean"] == pytest.approx(float(x.sum()), rel=1e-10)
    assert res["variance"] == pytest.approx(float(y.sum() - x.sum() ** 2), rel=1e-9)
    big = dtmc_finite_time_moments(P, d, 5000)
    lt = dtmc_long_time_cumulants(P, d)
    assert big["mean"] / 5000 == pytest.approx(lt["mean_rate"], rel=1e-8)
    assert big["variance"] / 5000 == pytest.approx(lt["variance_rate"], rel=2e-3)

    # Rate function minimum at the mean current.
    I = dtmc_rate_function(
        P, d, [lt["mean_rate"] - 0.2, lt["mean_rate"], lt["mean_rate"] + 0.2], chi_max=10.0
    )
    assert I[1] == pytest.approx(0.0, abs=1e-5)
    assert I[0] > 0.0 and I[2] > 0.0


# ---------------------------------------------------------------------------
# WTD bounds
# ---------------------------------------------------------------------------
def test_wtd_random_validity_orientation_and_validation():
    rng = np.random.default_rng(51)
    for trial in range(15):
        n = 4
        off = rng.lognormal(0.0, 1.1, size=(n, n))
        np.fill_diagonal(off, 0.0)
        W = off.copy()
        np.fill_diagonal(W, -W.sum(axis=1))
        sigma = entropy_production_rate(W)
        eb = entropy_bounds(W, (0, 3), tail_factor=30.0, n_grid=1500)
        assert eb["both_valid"], (trial, eb)
        assert 0.0 <= eb["sigma_WTD"] <= sigma + 1e-6 * max(1.0, sigma)
        assert 0.0 <= eb["sigma_TUR"] <= sigma + 1e-6 * max(1.0, sigma)
        assert eb["sigma_WTD"] >= 0.0
        b1 = wtd_bound(W, (0, 3), tail_factor=30.0, n_grid=1200)
        b2 = wtd_bound(W, (3, 0), tail_factor=30.0, n_grid=1200)
        assert b1["sigma_L"] == pytest.approx(b2["sigma_L"], rel=1e-10)

    ex = counterexample_2601_04039()
    W, link = ex["W"], ex["link"]
    with pytest.raises(ValueError):
        wtd_bound(W, link, tail_factor=0.0)
    with pytest.raises(ValueError):
        wtd_bound(W, link, n_grid=1)
    with pytest.raises(ValueError):
        wtd_bound(W, link, t_min=-1.0)
    with pytest.raises(ValueError):
        wtd_bound(W, (0, 0))
    with pytest.raises(ValueError):
        wtd_bound(W, (0, 9))
    # Unidirectional observed link is rejected.
    Wu = np.array([[-1.0, 1.0, 0.0], [0.0, -1.0, 1.0], [0.0, 0.0, 0.0]])
    with pytest.raises(ValueError):
        wtd_bound(Wu, (0, 1))


def test_wtd_explicit_example_convergence():
    ex = counterexample_2601_04039()
    W, link = ex["W"], ex["link"]
    b_low = wtd_bound(W, link, tail_factor=30.0, n_grid=1500)
    b_high = wtd_bound(W, link, tail_factor=40.0, n_grid=8000)
    assert b_low["sigma_L"] == pytest.approx(b_high["sigma_L"], rel=5e-6)
    assert b_high["sigma_L"] == pytest.approx(12.204077109, rel=1e-8)
    assert b_high["sigma_l"] == pytest.approx(11.947770708, rel=1e-8)
    assert b_high["sigma_t"] == pytest.approx(0.2563064015, rel=1e-6)
    eb = entropy_bounds(W, link)
    assert eb["both_valid"]
    assert eb["sigma_WTD"] < eb["sigma_TUR"] < eb["sigma_exact"]
    assert not eb["wtd_tighter_than_tur"]


# ---------------------------------------------------------------------------
# spin chains
# ---------------------------------------------------------------------------
def test_spins_detailed_balance_all_sizes_and_n1_periodic():
    for N in (1, 2, 3, 4):
        for periodic in (False, True):
            for rate in ("glauber", "metropolis"):
                for J, h, T in ((1.0, 0.3, 1.0), (-1.0, 0.2, 0.7)):
                    W = ising_generator(N, T, J=J, h=h, periodic=periodic, rate=rate)
                    Wd = W.toarray()
                    pi = ising_gibbs(N, T, J=J, h=h, periodic=periodic)
                    assert np.allclose(Wd.sum(axis=1), 0.0, atol=1e-12)
                    off = Wd.copy()
                    np.fill_diagonal(off, 0.0)
                    assert np.all(off >= 0.0)
                    flux = pi[:, None] * Wd
                    assert np.allclose(flux, flux.T, atol=1e-11)
                    assert np.allclose(pi @ Wd, 0.0, atol=1e-11)
    # N = 1 periodic self-coupling is a constant energy shift only.
    Wp = ising_generator(1, 1.0, J=1.0, h=0.3, periodic=True, rate="glauber").toarray()
    Wo = ising_generator(1, 1.0, J=1.0, h=0.3, periodic=False, rate="glauber").toarray()
    assert np.allclose(Wp, Wo, atol=1e-15)
    with pytest.raises(ValueError):
        ising_generator(2, T=0.0)
    with pytest.raises(ValueError):
        ising_generator(2, T=1.0, rate="bogus")
    E = ising_energies(3, J=1.0, h=0.2, periodic=True)
    assert E.shape == (8,)
    obs = local_observable(3, "domain_wall", periodic=True)
    assert obs.shape == (8,) and obs.min() >= 0.0 and obs.max() <= 1.0


def test_spins_sparse_modes_vs_dense_and_direct_evolution():
    N, J, h, T = 4, -1.0, 0.2, 1.0
    W = ising_generator(N, T, J=J, h=h)
    pi = ising_gibbs(N, T, J=J, h=h)
    modes = sparse_spectral_modes(W, pi=pi, k=5)  # dense branch returns full spectrum
    assert len(modes.eigenvalues) == 1 << N
    dense = spectral_modes(W.toarray())
    assert np.allclose(modes.eigenvalues, dense.eigenvalues, atol=1e-10)
    assert modes.eigenvalues[0] == 0.0
    assert np.all(modes.eigenvalues[1:] < 0.0)
    assert np.allclose(modes.eigenvectors.T @ modes.eigenvectors, np.eye(1 << N), atol=1e-10)
    p0 = ising_gibbs(N, T=2.7, J=J, h=h)
    c = modes.coefficients(p0)
    assert c[0] == pytest.approx(1.0, abs=1e-10)
    for obs_name in ("magnetization", "energy", "correlation", "domain_wall"):
        obs = local_observable(N, obs_name, J=J, h=h)
        for t in (0.03, 0.4, 1.5):
            got = modes.observable_expectation(p0, obs, t)
            ref = float(expm_multiply(W.T * t, p0) @ obs)
            assert got == pytest.approx(ref, rel=1e-9, abs=1e-11)
        # Equilibrium stays at its stationary value.
        assert modes.observable_expectation(pi, obs, 1.2) == pytest.approx(float(pi @ obs), abs=1e-12)
    # Sparse stationary solver (no pi supplied) on a larger chain.
    W6 = ising_generator(6, T=1.1, J=-1.0, h=0.2)
    modes6 = sparse_spectral_modes(W6, pi=None, k=4)
    pi6 = ising_gibbs(6, T=1.1, J=-1.0, h=0.2)
    assert len(modes6.eigenvalues) == 1 << 6  # dense branch
    assert np.allclose(modes6.pi, pi6, atol=1e-12)
    # N = 1 modes.
    W1 = ising_generator(1, T=1.0, J=1.0, h=0.3)
    m1 = sparse_spectral_modes(W1, pi=ising_gibbs(1, 1.0, J=1.0, h=0.3), k=2)
    assert len(m1.eigenvalues) == 2
    assert m1.eigenvalues[0] == 0.0 and m1.eigenvalues[1] < 0.0


def test_spins_local_mpemba_direct_verification_and_edges():
    kwargs = dict(
        T_bath=1.0,
        T_hot=3.505,
        T_cold=1.425,
        J=-1.0,
        h=0.2,
        periodic=False,
        observable="magnetization",
        k_modes=12,
        tol=1e-9,
        t_max=200.0,
        n_grid=400,
    )
    r = analyze_local_mpemba(4, **kwargs)
    assert r["initial_ordered"] and r["has_mpemba"]
    assert r["crossing_time"] is not None and r["crossing_time"] > 0.0
    t = r["crossing_time"]
    W = r["W"]
    obs = r["observable_values"]
    eq = r["observable_equilibrium"]

    def dist(p, time):
        return abs(float(expm_multiply(W.T * time, p) @ obs) - eq)

    before = dist(r["p_hot"], t * 0.9) - dist(r["p_cold"], t * 0.9)
    after = dist(r["p_hot"], t * 1.1) - dist(r["p_cold"], t * 1.1)
    assert before > 0.0 and after < 0.0
    assert abs(dist(r["p_hot"], t) - dist(r["p_cold"], t)) < 1e-10
    # Stored curves agree with direct evolution at several grid points.
    for idx in (1, len(r["times"]) // 3, len(r["times"]) // 2):
        tt = float(r["times"][idx])
        if tt <= 0.0:
            continue
        assert r["D_hot"][idx] == pytest.approx(dist(r["p_hot"], tt), rel=1e-8, abs=1e-11)
        assert r["D_cold"][idx] == pytest.approx(dist(r["p_cold"], tt), rel=1e-8, abs=1e-11)

    # Reversed ordering: no Mpemba and no crossing time.
    r_rev = analyze_local_mpemba(4, **{**kwargs, "T_hot": 1.425, "T_cold": 3.505})
    assert not r_rev["initial_ordered"] and not r_rev["has_mpemba"]
    assert r_rev["crossing_time"] is None

    # Array and named energy observables behave identically.
    obs_energy = local_observable(4, "energy", J=-1.0, h=0.2)
    r_arr = analyze_local_mpemba(
        4, **{**kwargs, "observable": obs_energy, "k_modes": 12}
    )
    r_name = analyze_local_mpemba(4, **{**kwargs, "observable": "energy", "k_modes": 12})
    assert r_arr["observable"] == "custom"
    assert r_arr["has_mpemba"] == r_name["has_mpemba"]
    assert r_arr["D_hot_0"] == pytest.approx(r_name["D_hot_0"])

    # N = 1 and invalid temperatures.
    r1 = analyze_local_mpemba(
        1, T_bath=1.0, T_hot=2.0, T_cold=1.2, J=1.0, h=0.3, periodic=True,
        k_modes=2, n_grid=50,
    )
    assert not r1["has_mpemba"] and r1["crossing_time"] is None
    with pytest.raises(ValueError):
        analyze_local_mpemba(2, T_bath=0.0, T_hot=2.0, T_cold=1.2)

    # Phase scan shape and flags.
    phase = local_mpemba_phase(
        4, 1.0, [1.425, 3.505], [1.425, 3.505], J=-1.0, h=0.2,
        observable="magnetization", k_modes=12, tol=1e-9, t_max=200.0, n_grid=120,
    )
    assert phase["has_mpemba"].shape == (2, 2)
    assert phase["has_mpemba"][1, 0]
    assert not phase["has_mpemba"][0, 1]


def test_classification_reproducible():
    a = classify_graph_atlas(
        n=4, n_energy_samples=2, seed=0, max_graphs=3, min_gap_ratio=3.0, n_grid=400
    )
    b = classify_graph_atlas(
        n=4, n_energy_samples=2, seed=0, max_graphs=3, min_gap_ratio=3.0, n_grid=400
    )
    assert np.array_equal(a["per_graph_hits"], b["per_graph_hits"])
    assert a["n_checked"] == b["n_checked"] == 6
    assert [ex["graph_index"] for ex in a["examples"]] == [
        ex["graph_index"] for ex in b["examples"]
    ]
    ex = find_strong_mpemba_example(seed=3)
    assert ex is not None
    rep = find_strong_mpemba_for_network(
        ex["edges"], ex["energies"], kind=ex["kind"], T_bath=ex["T_bath"]
    )
    assert rep is not None and rep["result"].strong_mpemba

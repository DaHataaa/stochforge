"""Independent verification tests for the core 0.3.x engines."""

import warnings

import mpmath as mp
import numpy as np
import pytest
from scipy.linalg import expm

from stochforge import (
    CTMC,
    cumulants_numeric,
    current_increments,
    mean_activity,
    rates_from_energies,
    rate_function,
    scgf,
    long_time_cumulants,
    stationary_distribution,
    validate_generator,
    finite_time_current_moments,
    gibbs_distribution,
)
from stochforge.markov import MarkovChainError
from stochforge.metrics import (
    chi2_delta,
    chi2_delta_batch,
    chi2_distance,
    hellinger_delta,
    hellinger_delta_batch,
    hellinger_distance,
    l1_delta,
    l1_delta_batch,
    l1_distance,
    l2_delta,
    l2_delta_batch,
    l2_distance,
    max_delta,
    max_delta_batch,
    max_distance,
    relative_entropy,
    relative_entropy_delta,
    relative_entropy_delta_batch,
)
from stochforge.mpemba import spectral_modes, evolve_from_modes


def random_generator(n=4, seed=0, scale=1.0, strong_cycle=False):
    rng = np.random.default_rng(seed)
    W = (rng.random((n, n)) + 0.05) * scale
    np.fill_diagonal(W, 0.0)
    if strong_cycle:
        for i in range(n):
            W[i, (i + 1) % n] += rng.uniform(0.3, 2.0) * scale
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def ring_generator(affinity: float, n: int = 3) -> np.ndarray:
    kp = np.exp(affinity / (2 * n))
    km = np.exp(-affinity / (2 * n))
    W = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        W[i, j] += kp
        W[j, i] += km
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


# ---------------------------------------------------------------------------
# markov / networks / thermodynamics
# ---------------------------------------------------------------------------
def test_validate_generator_sanitises_roundoff_and_is_a_copy():
    W = np.array(
        [
            [-1.0, 1.0, 0.0],
            [0.5, -0.5 - 1e-13, -1e-13],
            [0.0, 0.0, 0.0],
        ]
    )
    V = validate_generator(W)
    assert V is not W
    assert np.all(np.isfinite(V))
    off = V.copy()
    np.fill_diagonal(off, 0.0)
    assert np.all(off >= 0.0)
    assert np.allclose(V.sum(axis=1), 0.0, atol=1e-15)
    assert W[1, 2] == pytest.approx(-1e-13)  # input untouched
    with pytest.raises(MarkovChainError):
        validate_generator(np.array([[np.nan, 1.0], [0.0, 0.0]]))
    with pytest.raises(MarkovChainError):
        validate_generator(np.array([[-1.0, 1.0], [0.5, -0.4]]))
    # Columns/rows are not square.
    with pytest.raises(MarkovChainError):
        validate_generator(np.array([[-1.0, 1.0]]))


def test_ctmc_mean_jump_rate_matches_activity():
    for seed in range(8):
        W = random_generator(4, seed=seed, strong_cycle=True)
        chain = CTMC(W)
        rate = chain.mean_jump_rate()
        assert rate > 0.0
        assert rate == pytest.approx(mean_activity(W), rel=1e-12, abs=1e-14)
        # For a two-state chain the activity is k_01 + k_10 weighted by pi.
        assert np.isclose(chain.entropy_production_rate(), 0.0, atol=1e-12) or chain.entropy_production_rate() >= 0.0


def test_rates_from_energies_all_kinds_extreme_energies():
    E = np.array([0.0, 100.0, 100.0, 50.0, -30.0])
    edges = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    beta = 10.0
    gibbs = gibbs_distribution(E, beta)
    assert np.all(np.isfinite(gibbs)) and gibbs.sum() == pytest.approx(1.0)
    for kind in ("metropolis", "glauber", "heatbath", "heat_bath"):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            W = rates_from_energies(edges, E, beta=beta, kind=kind)
        assert not caught, (kind, [str(w.message) for w in caught])
        assert np.all(np.isfinite(W))
        off = W.copy()
        np.fill_diagonal(off, 0.0)
        assert np.all(off >= 0.0)
        assert np.allclose(W.sum(axis=1), 0.0, atol=1e-12)
        pi = stationary_distribution(W)
        assert np.allclose(pi, gibbs, atol=1e-12)
        flux = pi[:, None] * W
        assert np.allclose(flux, flux.T, atol=1e-14)
    # Duplicate edges add up; self-loops are ignored.
    Wdup = rates_from_energies([(0, 0), (0, 1), (0, 1)], [0.0, 1.0], beta=1.0, kind="glauber")
    Wsingle = rates_from_energies([(0, 1)], [0.0, 1.0], beta=1.0, kind="glauber")
    assert np.allclose(Wdup, 2.0 * Wsingle)
    with pytest.raises(ValueError):
        rates_from_energies([(0, 1)], [0.0, 1.0], beta=1.0, kind="unknown")


def test_gibbs_distribution_stable_for_any_beta_sign():
    E = np.array([0.0, 50.0, -25.0])
    for beta in (-3.0, 0.0, 3.0):
        g = gibbs_distribution(E, beta)
        assert np.all(np.isfinite(g))
        assert g.sum() == pytest.approx(1.0)
        assert np.all(g >= 0.0)
        # Verify against explicit log-weights.
        logw = -beta * E
        ref = np.exp(logw - logw.max())
        ref /= ref.sum()
        assert np.allclose(g, ref, atol=1e-14)
    with pytest.raises(ValueError):
        gibbs_distribution([], 1.0)
    with pytest.raises(ValueError):
        gibbs_distribution(E, float("nan"))


def test_current_increments_validates_indices():
    with pytest.raises(ValueError):
        current_increments(3, 0, 0)
    with pytest.raises(ValueError):
        current_increments(3, -1, 1)
    with pytest.raises(ValueError):
        current_increments(3, 0, 3)
    d = current_increments(3, 2, 1)
    assert d[2, 1] == 1.0 and d[1, 2] == -1.0 and d[0].sum() == 0.0


# ---------------------------------------------------------------------------
# metrics
# ---------------------------------------------------------------------------
def test_metrics_zero_weight_states():
    pi = np.array([1.0, 0.0])
    p = np.array([0.5, 0.5])
    delta = p - pi
    assert relative_entropy(np.array([1.0, 0.0]), pi) == pytest.approx(0.0)
    assert relative_entropy(p, pi) == float("inf")
    assert relative_entropy_delta(delta, pi) == float("inf")
    assert chi2_distance(np.array([1.0, 0.0]), pi) == 0.0
    assert chi2_distance(p, pi) == float("inf")
    assert chi2_delta(delta, pi) == float("inf")
    assert chi2_delta(np.zeros(2), pi) == 0.0
    # Hellinger distance handles zero-weight support: H^2 = 1/2[(sqrt(.5)-1)^2 + .5].
    h_expected = np.sqrt(0.5 * ((np.sqrt(0.5) - 1.0) ** 2 + 0.5))
    assert hellinger_delta(delta, pi) == pytest.approx(h_expected, rel=1e-12)
    assert hellinger_distance(p, pi) == pytest.approx(h_expected, rel=1e-12)
    # Batch versions agree with scalar versions, including zero weights.
    pi3 = np.array([0.4, 0.3, 0.2, 0.1])
    rng = np.random.default_rng(0)
    A = rng.normal(size=(5, 4))
    A -= A.mean(axis=1, keepdims=True)
    delta3 = A * 0.01
    for batch_fn, single_fn in [
        (relative_entropy_delta_batch, relative_entropy_delta),
        (chi2_delta_batch, chi2_delta),
        (hellinger_delta_batch, hellinger_delta),
        (l1_delta_batch, l1_delta),
        (l2_delta_batch, l2_delta),
        (max_delta_batch, max_delta),
    ]:
        got = batch_fn(delta3, pi3)
        ref = np.array([single_fn(d, pi3) for d in delta3])
        assert np.allclose(got, ref, rtol=1e-11, atol=1e-14)
    # Batch zero-weight case.
    zero_pi = np.array([1.0, 0.0])
    dzero = np.array([[0.0, 0.0], [-0.5, 0.5]])
    assert np.allclose(relative_entropy_delta_batch(dzero, zero_pi), [0.0, np.inf])
    assert np.allclose(chi2_delta_batch(dzero, zero_pi), [0.0, np.inf])
    hb = hellinger_delta_batch(dzero, zero_pi)
    assert hb[0] == pytest.approx(0.0)
    assert hb[1] == pytest.approx(h_expected, rel=1e-12)


def test_metrics_direct_vs_delta_consistency():
    rng = np.random.default_rng(9)
    for _ in range(40):
        n = int(rng.integers(2, 7))
        pi = rng.dirichlet(np.ones(n) * 0.8)
        p = rng.dirichlet(np.ones(n) * 0.8)
        delta = p - pi
        assert relative_entropy_delta(delta, pi) == pytest.approx(relative_entropy(p, pi), rel=1e-10, abs=1e-14)
        assert chi2_delta(delta, pi) == pytest.approx(chi2_distance(p, pi), rel=1e-12)
        assert hellinger_delta(delta, pi) == pytest.approx(hellinger_distance(p, pi), rel=1e-10)
        assert l1_delta(delta) == pytest.approx(l1_distance(p, pi))
        assert l2_delta(delta) == pytest.approx(l2_distance(p, pi))
        assert max_delta(delta) == pytest.approx(max_distance(p, pi))


# ---------------------------------------------------------------------------
# spectral modes / counting / rate function
# ---------------------------------------------------------------------------
def test_spectral_modes_nonreversible_and_degenerate():
    rng = np.random.default_rng(13)
    for trial in range(12):
        n = int(rng.integers(3, 8))
        W = random_generator(n, seed=100 + trial, strong_cycle=(trial % 2 == 0))
        if trial % 3 == 0:
            off = W.copy()
            np.fill_diagonal(off, 0.0)
            off[0, n - 1] += 0.7  # extra directed chord
            np.fill_diagonal(off, -off.sum(axis=1))
            W = off
        modes = spectral_modes(W)
        assert np.allclose(modes.left @ modes.right, np.eye(n), atol=1e-9)
        assert modes.eigenvalues[0] == pytest.approx(0.0, abs=1e-10)
        assert np.all(np.diff(modes.eigenvalues.real) <= 1e-9)
        p0 = rng.dirichlet(np.ones(n))
        for t in (0.0, 0.2, 2.5):
            ref = p0 @ expm(W * t)
            got = evolve_from_modes(modes, p0, t)
            assert np.allclose(got, ref, atol=1e-9)
            assert got.sum() == pytest.approx(1.0, abs=1e-9)
    # Degenerate spectrum (complete graph with equal rates) remains consistent.
    n = 5
    W = np.ones((n, n)) - np.eye(n)
    np.fill_diagonal(W, -(n - 1))
    modes = spectral_modes(W)
    assert np.allclose(modes.left @ modes.right, np.eye(n), atol=1e-10)
    p0 = rng.dirichlet(np.ones(n))
    assert np.allclose(evolve_from_modes(modes, p0, 0.7), p0 @ expm(W * 0.7), atol=1e-10)


def test_finite_time_moments_against_independent_block_exponential():
    rng = np.random.default_rng(17)
    for trial in range(8):
        n = int(rng.integers(2, 6))
        W = random_generator(n, seed=200 + trial)
        d = rng.normal(size=(n, n))
        p0 = rng.dirichlet(np.ones(n))
        t = float(rng.uniform(0.05, 2.0))
        mask = ~np.eye(n, dtype=bool)
        B = np.where(mask, W * d, 0.0)
        C = np.where(mask, W * d * d, 0.0)
        # Row-vector ODE: a' = a W, x' = x W + a B, y' = y W + 2 x B + a C.
        M = np.block(
            [
                [W.T, np.zeros((n, n)), np.zeros((n, n))],
                [B.T, W.T, np.zeros((n, n))],
                [C.T, 2.0 * B.T, W.T],
            ]
        )
        u = expm(M * t) @ np.concatenate([p0, np.zeros(n), np.zeros(n)])
        a, x, y = u[:n], u[n : 2 * n], u[2 * n :]
        ref_mean = x.sum() / a.sum()
        ref_var = y.sum() / a.sum() - ref_mean**2
        out = finite_time_current_moments(W, d, t, p0)
        assert out["mean"] == pytest.approx(ref_mean, rel=1e-7, abs=1e-9)
        assert out["variance"] == pytest.approx(ref_var, rel=1e-6, abs=1e-8)
        assert out["mgf"] == pytest.approx(1.0, abs=1e-10)


def test_rate_function_against_direct_supremum():
    W = ring_generator(2.0, n=3)
    d = current_increments(3, 0, 1)
    lt = long_time_cumulants(W, d)
    mean, var = lt["mean_rate"], lt["variance_rate"]
    js = mean + np.array([-2.0, -0.5, 0.0, 0.5, 2.0]) * np.sqrt(var)
    I = rate_function(W, d, js, chi_max=10.0)
    chis = np.linspace(-10.0, 10.0, 4001)
    lams = np.array([scgf(W, d, float(c)) for c in chis])
    for j, val in zip(js, I, strict=True):
        best = float(np.max(chis * j - lams))
        assert val == pytest.approx(max(best, 0.0), abs=2e-3)
    assert I[2] == pytest.approx(0.0, abs=1e-5)


def test_cumulants_numeric_higher_orders():
    mp.mp.dps = 40
    a, b = 0.7, 1.3
    W = np.array([[-a, a], [b, -b]], dtype=float)
    d = np.array([[0.0, 1.0], [0.0, 0.0]])

    def scgf_exact(chi):
        return -(a + b) / 2 + mp.sqrt((a - b) ** 2 + 4 * a * b * mp.exp(chi)) / 2

    for order in (1, 2, 3, 4):
        exact = float(mp.diff(scgf_exact, 0, order))
        h = 1e-4 if order == 1 else (1e-3 if order == 2 else 1e-2)
        val = cumulants_numeric(W, d, order, h=h)[0]
        assert val == pytest.approx(exact, rel=1e-5, abs=1e-8)


def test_simulation_input_validation():
    from stochforge import first_passage_ensemble, gillespie_ensemble, gillespie_trajectory

    W = random_generator(3, seed=1)
    with pytest.raises(ValueError):
        gillespie_ensemble(W, 5, 1.0, n_traj=10)
    with pytest.raises(ValueError):
        gillespie_ensemble(W, -1, 1.0, n_traj=10)
    with pytest.raises(ValueError):
        gillespie_ensemble(W, np.array([0.2, 0.8]), 1.0, n_traj=10)
    with pytest.raises(ValueError):
        gillespie_ensemble(W, np.array([-0.1, 0.6, 0.5]), 1.0, n_traj=10)
    with pytest.raises(ValueError):
        gillespie_ensemble(W, 0, 1.0, n_traj=0)
    with pytest.raises(ValueError):
        gillespie_ensemble(W, 0, -1.0, n_traj=10)
    with pytest.raises(ValueError):
        gillespie_trajectory(W, 0, 1.0, max_jumps=-1)
    with pytest.raises(ValueError):
        first_passage_ensemble(W, 5, [1], 1.0, n_traj=10)
    with pytest.raises(ValueError):
        first_passage_ensemble(W, 0, [], 1.0, n_traj=10)
    with pytest.raises(ValueError):
        first_passage_ensemble(W, 0, [-1], 1.0, n_traj=10)
    with pytest.raises(ValueError):
        first_passage_ensemble(W, 0, [5], 1.0, n_traj=10)
    with pytest.raises(ValueError):
        first_passage_ensemble(W, 0, [1], 1.0, n_traj=0)
    # Valid calls still work.
    ens = gillespie_ensemble(W, 0, 0.5, n_traj=50, seed=1)
    assert ens["occupation"].shape == (50, 3)
    fp = first_passage_ensemble(W, 0, [1, 2], 5.0, n_traj=50, seed=1)
    assert fp["hit"].shape == (50,)


def test_stationary_native_matches_python_on_varied_scales(monkeypatch):
    from stochforge import native as native_mod

    if not native_mod.available():
        pytest.skip("native library unavailable")
    rng = np.random.default_rng(23)
    for _ in range(15):
        n = int(rng.integers(2, 9))
        scale = 10.0 ** rng.uniform(-5, 5)
        W = (rng.random((n, n)) + 0.05) * scale
        np.fill_diagonal(W, 0.0)
        np.fill_diagonal(W, -W.sum(axis=1))
        monkeypatch.delenv("STOCHFORGE_DISABLE_NATIVE", raising=False)
        pi_nat = stationary_distribution(W)
        monkeypatch.setenv("STOCHFORGE_DISABLE_NATIVE", "1")
        pi_py = stationary_distribution(W)
        assert np.allclose(pi_nat, pi_py, atol=1e-10)
        assert np.max(np.abs(pi_nat @ W)) <= 1e-10 * np.max(np.abs(W)) * max(1.0, np.max(pi_nat))
        monkeypatch.delenv("STOCHFORGE_DISABLE_NATIVE", raising=False)

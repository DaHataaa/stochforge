import numpy as np
import pytest
from scipy.linalg import expm

from stochforge import (
    analyze_mpemba,
    crossing_time,
    energy_distance,
    equilibrium_distribution,
    evolve_from_modes,
    get_metric,
    hellinger_distance,
    l1_distance,
    l2_distance,
    relative_entropy,
    spectral_modes,
    stationary_distribution,
)
from stochforge.search import find_strong_mpemba_example, find_weak_mpemba_example


@pytest.fixture(scope="module")
def strong_example():
    ex = find_strong_mpemba_example(seed=3)
    assert ex is not None
    return ex


@pytest.fixture(scope="module")
def weak_example():
    ex = find_weak_mpemba_example(seed=5)
    assert ex is not None
    return ex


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


def test_reversible_spectral_modes_reconstruct_distribution():
    energies = np.array([0.0, 1.2, -0.4, 0.7])
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
    from stochforge import rates_from_energies

    W = rates_from_energies(edges, energies, 1.1, kind="metropolis")
    modes = spectral_modes(W)
    assert modes.reversible
    assert modes.eigenvalues[0] == pytest.approx(0.0, abs=1e-12)
    assert np.all(modes.eigenvalues[1:] <= 1e-10)
    assert np.allclose(modes.right[:, 0], stationary_distribution(W), atol=1e-12)
    assert np.allclose(modes.left[0, :], 1.0, atol=1e-12)
    assert np.allclose(modes.left @ modes.right, np.eye(4), atol=1e-10)
    p0 = np.array([0.5, 0.2, 0.2, 0.1])
    t = 1.7
    assert np.allclose(evolve_from_modes(modes, p0, t), p0 @ expm(W * t), atol=1e-11)


def test_nonreversible_spectral_modes_reconstruct_distribution():
    W = ring_generator(2.5, n=4)
    modes = spectral_modes(W)
    assert not modes.reversible
    assert np.allclose(modes.left @ modes.right, np.eye(4), atol=1e-8)
    p0 = np.array([0.4, 0.3, 0.2, 0.1])
    t = 0.8
    got = evolve_from_modes(modes, p0, t)
    ref = p0 @ expm(W * t)
    assert np.allclose(got, ref, atol=1e-9)
    assert np.isrealobj(got)
    assert np.allclose(got.sum(), 1.0, atol=1e-10)


def test_metrics_basic_properties():
    pi = np.array([0.5, 0.3, 0.2])
    p = np.array([0.2, 0.5, 0.3])
    assert relative_entropy(pi, pi) == pytest.approx(0.0, abs=1e-14)
    assert l1_distance(pi, pi) == 0.0
    assert l2_distance(pi, pi) == 0.0
    assert hellinger_distance(pi, pi) == pytest.approx(0.0, abs=1e-14)
    assert relative_entropy(p, pi) > 0.0
    E = np.array([1.0, 2.0, 4.0])
    m = energy_distance(E)
    assert m(p, pi) > 0.0 and m(pi, pi) == 0.0
    assert get_metric("kl") is relative_entropy
    with pytest.raises(KeyError):
        get_metric("does-not-exist")


def test_strong_mpemba_example(strong_example):
    ex = strong_example
    r = ex["result"]
    assert r.initial_ordered
    assert r.strong_relaxation and r.strong_mpemba and r.has_mpemba
    assert r.slow_overlap_hot < 1e-7
    assert r.slow_overlap_cold > 1e-4
    assert r.crossing_time is not None and r.crossing_time > 0.0
    # Direct check: at the crossing the two distances agree and ordering flipped.
    from stochforge import distances_from_modes

    modes = spectral_modes(ex["W"])
    f = lambda tt: float(distances_from_modes(modes, ex["p_hot"], tt, "kl")) - float(
        distances_from_modes(modes, ex["p_cold"], tt, "kl")
    )
    t = r.crossing_time
    value_at_t = f(t)
    assert abs(value_at_t) <= 1e-8 * max(1.0, abs(float(distances_from_modes(modes, ex["p_hot"], t, "kl"))))
    assert f(t * 0.95) > 0.0
    assert f(t * 1.05) < 0.0


def test_accurate_kl_for_tiny_deviations():
    from stochforge.metrics import relative_entropy_delta

    pi = np.array([0.5, 0.3, 0.2])
    delta = np.array([1e-150, -0.4e-150, -0.6e-150])
    val = relative_entropy_delta(delta, pi)
    expected = 0.5 * np.sum(delta**2 / pi)
    assert val == pytest.approx(expected, rel=1e-6)
    # consistency with the direct formula for moderate deviations
    d2 = np.array([0.05, -0.08, 0.03])
    direct = relative_entropy(pi + d2, pi)
    assert relative_entropy_delta(d2, pi) == pytest.approx(direct, rel=1e-12)


def test_weak_mpemba_example(weak_example):
    r = weak_example["result"]
    assert r.initial_ordered and r.has_mpemba
    assert not r.strong_relaxation
    assert r.crossing_time is not None and r.crossing_time > 0.0


def test_no_mpemba_when_initial_ordering_is_reverse(strong_example):
    ex = strong_example
    r = analyze_mpemba(ex["W"], ex["p_cold"], ex["p_hot"], metric="kl")
    assert not r.initial_ordered
    assert not r.has_mpemba
    assert not r.strong_mpemba
    assert r.crossing_time is None


def test_crossing_time_standalone_matches_analyze(strong_example):
    ex = strong_example
    modes = spectral_modes(ex["W"])
    t = crossing_time(modes, ex["p_hot"], ex["p_cold"], metric="l1")
    assert t is not None
    r = analyze_mpemba(ex["W"], ex["p_hot"], ex["p_cold"], metric="l1")
    assert r.has_mpemba
    assert t == pytest.approx(r.crossing_time, rel=1e-10)


def test_strong_example_crosses_for_other_metrics(strong_example):
    ex = strong_example
    for metric in ("kl", "l1", "l2", "chi2", "hellinger", "max"):
        r = analyze_mpemba(ex["W"], ex["p_hot"], ex["p_cold"], metric=metric)
        assert r.has_mpemba, metric
        assert r.crossing_time is not None


def test_equilibrium_distribution_helper():
    E = np.array([0.0, 1.0, -1.0])
    p = equilibrium_distribution(E, 2.0)
    assert p.sum() == pytest.approx(1.0)
    assert np.allclose(p, np.exp(-E / 2.0) / np.exp(-E / 2.0).sum())

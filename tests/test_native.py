import numpy as np
import pytest

from stochforge import (
    current_increments,
    entropy_production_rate,
    finite_time_current_moments,
    first_passage_ensemble,
    gillespie_ensemble,
    gillespie_trajectory,
    long_time_cumulants,
    stationary_distribution,
)
from stochforge import native as native_mod

pytestmark = pytest.mark.skipif(
    not native_mod.available(), reason="native stochforge_native.dll is not available"
)


def random_generator(n=6, seed=1):
    rng = np.random.default_rng(seed)
    W = rng.random((n, n)) + 0.05
    np.fill_diagonal(W, 0.0)
    W[0, 1] += 2.0
    W[1, 2] += 1.0
    W[2, 0] += 1.5
    np.fill_diagonal(W, -W.sum(axis=1))
    return np.ascontiguousarray(W)


def test_native_info_and_simd_kernels():
    info = native_mod.info()
    assert info["available"]
    assert info["avx2"] == 1
    assert info["threads"] >= 1
    rng = np.random.default_rng(0)
    for n in (1, 3, 7, 8, 9, 15, 16, 17, 31, 32, 33, 1031):
        x = rng.normal(size=n)
        y = rng.normal(size=n)
        out = native_mod.axpy(2.5, x, y)
        assert np.allclose(out, y + 2.5 * x, atol=1e-12, rtol=1e-12)
        assert native_mod.dot(x, y) == pytest.approx(float(x @ y), rel=1e-12, abs=1e-12)


def test_native_exact_kernels_match_python(monkeypatch):
    W = random_generator(6, seed=2)
    d = np.ascontiguousarray(current_increments(6, 0, 1))
    p0 = np.ascontiguousarray(stationary_distribution(W))
    mean_n = long_time_cumulants(W, d)
    stat_n = stationary_distribution(W)
    ft_n = finite_time_current_moments(W, d, 25.0, p0=p0)

    monkeypatch.setenv("STOCHFORGE_DISABLE_NATIVE", "1")
    assert native_mod.get_native() is None
    mean_p = long_time_cumulants(W, d)
    stat_p = stationary_distribution(W)
    ft_p = finite_time_current_moments(W, d, 25.0, p0=p0)

    assert np.allclose(stat_n, stat_p, atol=1e-12)
    assert mean_n["mean_rate"] == pytest.approx(mean_p["mean_rate"], rel=1e-11, abs=1e-13)
    assert mean_n["variance_rate"] == pytest.approx(mean_p["variance_rate"], rel=1e-11, abs=1e-13)
    assert np.allclose(mean_n["r1"], mean_p["r1"], atol=1e-11)
    assert ft_n["mean"] == pytest.approx(ft_p["mean"], rel=1e-10, abs=1e-12)
    assert ft_n["variance"] == pytest.approx(ft_p["variance"], rel=1e-9, abs=1e-11)
    assert ft_n["mgf"] == pytest.approx(ft_p["mgf"], rel=1e-11, abs=1e-12)
    assert entropy_production_rate(W) > 0.0


def test_native_simulation_matches_fallback(monkeypatch):
    W = random_generator(5, seed=3)
    d = np.ascontiguousarray(current_increments(5, 0, 1))
    p0 = stationary_distribution(W)
    T = 4.0
    n_traj = 20000
    res_n = gillespie_ensemble(W, p0, T, n_traj=n_traj, seed=21, d=d)
    fp_n = first_passage_ensemble(W, p0, [2], T, n_traj=n_traj, seed=21)
    assert res_n["native"] is True and fp_n["native"] is True

    monkeypatch.setenv("STOCHFORGE_DISABLE_NATIVE", "1")
    res_p = gillespie_ensemble(W, p0, T, n_traj=n_traj, seed=21, d=d)
    fp_p = first_passage_ensemble(W, p0, [2], T, n_traj=n_traj, seed=21)
    assert res_p["native"] is False and fp_p["native"] is False

    assert np.allclose(res_n["occupation"].sum(axis=1), 1.0, atol=1e-10)
    assert np.allclose(res_n["occupation_mean"], res_p["occupation_mean"], atol=0.012)
    assert res_n["jump_rate_mean"] == pytest.approx(res_p["jump_rate_mean"], rel=0.04)
    assert res_n["current_mean"] == pytest.approx(res_p["current_mean"], abs=0.02)
    assert fp_n["hit_fraction"] == pytest.approx(fp_p["hit_fraction"], abs=0.02)
    assert fp_n["mean_time"] == pytest.approx(fp_p["mean_time"], rel=0.05)


def test_native_path_and_threads(monkeypatch):
    W = random_generator(4, seed=5)
    for nt in (1, 2, 4, 0):
        res = gillespie_ensemble(W, 0, 3.0, n_traj=5000, seed=7, n_threads=nt)
        assert res["native"] is True
        assert res["occupation"].shape == (5000, 4)
        assert np.allclose(res["occupation"].sum(axis=1), 1.0, atol=1e-10)
    tr_n = gillespie_trajectory(W, 0, 3.0, seed=11)
    monkeypatch.setenv("STOCHFORGE_DISABLE_NATIVE", "1")
    tr_p = gillespie_trajectory(W, 0, 3.0, seed=11)
    assert tr_n["times"][0] == 0.0 and tr_n["times"][-1] == pytest.approx(3.0)
    assert tr_p["times"][0] == 0.0 and tr_p["times"][-1] == pytest.approx(3.0)
    assert len(tr_n["states"]) == len(tr_n["times"])
    assert np.all(np.diff(tr_n["times"]) >= 0.0)

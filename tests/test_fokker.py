import numpy as np

from stochforge import (
    analyze_fokker_mpemba,
    asymmetric_double_well,
    distances_from_modes,
    double_well,
    equilibrium_on_grid,
    fokker_planck_generator,
    spectral_modes,
    stationary_distribution,
)

FP_PARAMS = dict(b=0.9598, tilt=-0.4062, cubic=0.4304)
FP_T = dict(T_bath=1.0, T_hot=2.1943, T_cold=1.5031)


def _fokker_example(N=121, n_grid=1000):
    Vf = lambda x: asymmetric_double_well(x, a=1.0, b=FP_PARAMS["b"], tilt=FP_PARAMS["tilt"], cubic=FP_PARAMS["cubic"])
    return analyze_fokker_mpemba(
        Vf, FP_T["T_bath"], FP_T["T_hot"], FP_T["T_cold"], x_min=-2.5, x_max=2.5, N=N, n_grid=n_grid
    )


def test_fokker_planck_generator_stationary_is_gibbs():
    x = np.linspace(-2.5, 2.5, 201)
    V = double_well(x)
    T = 1.3
    W = fokker_planck_generator(x, V, T=T)
    pi = stationary_distribution(W)
    gibbs = equilibrium_on_grid(V, T)
    assert np.allclose(pi, gibbs, atol=1e-11)
    assert np.allclose(pi @ W, 0.0, atol=1e-10)


def test_fokker_planck_asymmetric_example_has_mpemba():
    ex = _fokker_example(N=121)
    r = ex["result"]
    assert r.reversible
    assert r.initial_ordered
    assert r.has_mpemba and not r.strong_relaxation
    assert r.crossing_time is not None
    assert 0.1 < r.crossing_time < 0.4
    modes = spectral_modes(ex["W"])
    Dstar = float(distances_from_modes(modes, ex["p_hot"], r.crossing_time, "kl"))
    assert Dstar > 1e-8  # physically resolved crossing, not roundoff noise
    # crossing check
    f = lambda t: float(distances_from_modes(modes, ex["p_hot"], t, "kl")) - float(
        distances_from_modes(modes, ex["p_cold"], t, "kl")
    )
    assert f(r.crossing_time * 0.9) > 0.0
    assert f(r.crossing_time * 1.1) < 0.0


def test_fokker_planck_grid_convergence():
    ex1 = _fokker_example(N=101, n_grid=800)
    ex2 = _fokker_example(N=161, n_grid=800)
    t1 = ex1["result"].crossing_time
    t2 = ex2["result"].crossing_time
    assert t1 is not None and t2 is not None
    assert abs(t1 - t2) / t1 < 5e-3
    assert abs(ex1["result"].eigenvalues[1] - ex2["result"].eigenvalues[1]) < 1e-3

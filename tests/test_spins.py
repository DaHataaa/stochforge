import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from sttools import spectral_modes, stationary_distribution
from sttools.spins import (
    analyze_local_mpemba,
    ising_energies,
    ising_generator,
    ising_gibbs,
    local_mpemba_phase,
    local_observable,
    sparse_spectral_modes,
    spin_states,
)


def test_spin_states_and_energies():
    states, spins = spin_states(2)
    assert states.tolist() == [0, 1, 2, 3]
    assert spins.tolist() == [[-1, -1], [1, -1], [-1, 1], [1, 1]]
    # Open chain of 2 spins: only bond (0, 1).
    E = ising_energies(2, J=1.0, h=0.0, periodic=False)
    assert np.allclose(E, [-1.0, 1.0, 1.0, -1.0])
    Efield = ising_energies(2, J=0.0, h=0.5, periodic=False)
    assert np.allclose(Efield, [1.0, 0.0, 0.0, -1.0])
    # Periodic 3-spin chain has 3 bonds.
    E3 = ising_energies(3, J=1.0, h=0.0, periodic=True)
    assert E3.min() == pytest.approx(-3.0)
    # A triangle has no configuration with three unsatisfied bonds: max E = +1.
    assert E3.max() == pytest.approx(1.0)


def test_generator_detailed_balance_and_validation():
    for periodic in (False, True):
        for rate in ("glauber", "metropolis"):
            N, J, h, T = 4, -1.0, 0.2, 1.3
            W = ising_generator(N, T, J=J, h=h, periodic=periodic, rate=rate)
            Wd = W.toarray()
            pi = ising_gibbs(N, T, J=J, h=h, periodic=periodic)
            assert np.allclose(Wd.sum(axis=1), 0.0, atol=1e-12)
            off = Wd.copy()
            np.fill_diagonal(off, 0.0)
            assert np.all(off >= 0.0)
            flux = pi[:, None] * Wd
            assert np.allclose(flux, flux.T, atol=1e-11)
            assert np.allclose(pi @ Wd, 0.0, atol=1e-12)
            # Sparse stationary solver (dense branch for small M).
            assert np.allclose(stationary_distribution(Wd), pi, atol=1e-11)
    with pytest.raises(ValueError):
        ising_generator(3, T=0.0)
    with pytest.raises(ValueError):
        ising_generator(3, T=1.0, rate="unknown")


def test_sparse_modes_match_dense_spectral_modes():
    N, J, h, T = 3, 1.0, 0.0, 1.0
    W = ising_generator(N, T, J=J, h=h)
    pi = ising_gibbs(N, T, J=J, h=h)
    modes = sparse_spectral_modes(W, pi=pi, k=8)
    dense = spectral_modes(W.toarray())
    assert np.allclose(modes.eigenvalues, dense.eigenvalues[:8], atol=1e-10)
    assert modes.eigenvalues[0] == pytest.approx(0.0, abs=1e-10)
    assert np.all(modes.eigenvalues[1:] < 0.0)
    assert np.allclose(modes.eigenvectors.T @ modes.eigenvectors, np.eye(8), atol=1e-10)
    # Coefficients reconstruct the initial distribution.
    p0 = ising_gibbs(N, T=2.5, J=J, h=h)
    c = modes.coefficients(p0)
    assert c[0] == pytest.approx(1.0, abs=1e-10)
    # Observable relaxation from modes matches direct sparse matrix evolution.
    obs = local_observable(N, "energy", J=J, h=h)
    t = 0.7
    got = modes.observable_expectation(p0, obs, t)
    pt = expm_multiply(W.T * t, p0)
    assert got == pytest.approx(float(pt @ obs), rel=1e-9, abs=1e-11)
    assert modes.observable_expectation(pi, obs, t) == pytest.approx(float(pi @ obs), abs=1e-12)


def test_local_observables():
    N = 3
    mag = local_observable(N, "magnetization")
    assert mag.shape == (8,)
    assert np.allclose(mag, -mag[::-1])  # state complement flips spins? actually bitmask complement reverses order
    en = local_observable(N, "energy", J=1.0, periodic=False)
    assert np.allclose(en, ising_energies(N, J=1.0, periodic=False))
    corr = local_observable(N, "correlation", periodic=False)
    assert corr.min() >= -1.0 and corr.max() <= 1.0
    dw = local_observable(N, "domain_wall", periodic=True)
    assert np.isclose(dw[0], 0.0) and np.isclose(dw[1], 2.0 / 3.0)
    with pytest.raises(ValueError):
        local_observable(N, "nope")


def test_local_mpemba_antiferromagnetic_chain():
    r = analyze_local_mpemba(
        4,
        T_bath=1.0,
        T_hot=3.505,
        T_cold=1.425,
        J=-1.0,
        h=0.2,
        periodic=False,
        observable="magnetization",
        rate="glauber",
        k_modes=12,
        tol=1e-9,
        t_max=200.0,
        n_grid=200,
    )
    assert r["initial_ordered"] and r["has_mpemba"]
    assert r["crossing_time"] is not None and r["crossing_time"] > 0.0
    assert not r["strong_mpemba"]
    t = r["crossing_time"]
    ev = r["eigenvalues"]
    Dh = abs(np.sum(r["amplitudes_hot"][1:] * np.exp(ev[1:] * t)))
    Dc = abs(np.sum(r["amplitudes_cold"][1:] * np.exp(ev[1:] * t)))
    assert Dh == pytest.approx(Dc, rel=1e-6, abs=1e-10)
    assert r["D_hot_0"] > r["D_cold_0"]
    # Close the loop with an independent direct evolution of the observable.
    W = r["W"]
    p_hot = r["p_hot"]
    obs = r["observable_values"]
    eq = r["observable_equilibrium"]
    before = t * 0.9
    after = t * 1.1
    d_before = abs(float(expm_multiply(W.T * before, p_hot) @ obs) - eq)
    r_cold = analyze_local_mpemba(
        4, 1.0, 3.505, 1.425, J=-1.0, h=0.2, periodic=False,
        observable="magnetization", k_modes=12, tol=1e-9, t_max=200.0, n_grid=200,
    )
    d_before_cold = abs(float(expm_multiply(W.T * before, r_cold["p_cold"]) @ obs) - eq)
    assert d_before > d_before_cold


def test_local_mpemba_reverse_ordering_and_phase():
    r = analyze_local_mpemba(
        4, 1.0, 1.425, 3.505, J=-1.0, h=0.2, observable="magnetization",
        k_modes=12, tol=1e-9, t_max=200.0, n_grid=200,
    )
    assert not r["initial_ordered"]
    assert not r["has_mpemba"]
    phase = local_mpemba_phase(
        4, 1.0, [1.425, 3.505], [1.425, 3.505], J=-1.0, h=0.2,
        observable="magnetization", k_modes=8, tol=1e-9, t_max=200.0, n_grid=100,
    )
    assert phase["has_mpemba"].shape == (2, 2)
    assert phase["has_mpemba"][1, 0]  # T_hot=3.505, T_cold=1.425
    assert not phase["has_mpemba"][0, 1]  # T_cold >= T_hot is not evaluated

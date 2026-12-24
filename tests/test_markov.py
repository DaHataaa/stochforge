import numpy as np
import pytest

from stochforge import (
    CTMC,
    entropy_production_rate,
    mean_activity,
    net_edge_currents,
    stationary_distribution,
    validate_generator,
)
from stochforge.markov import MarkovChainError
from stochforge.networks import (
    connected_graph_atlas,
    rates_from_energies,
    gibbs_distribution,
)


def test_graph_atlas_counts():
    assert len(connected_graph_atlas(3)) == 2
    assert len(connected_graph_atlas(4)) == 6
    assert len(connected_graph_atlas(5)) == 21
    with pytest.raises(ValueError):
        connected_graph_atlas(8)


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


def test_validate_generator_rejects_bad_matrices():
    with pytest.raises(MarkovChainError):
        validate_generator(np.array([[1.0, -1.0], [0.0, 0.0]]))  # negative off-diagonal
    with pytest.raises(MarkovChainError):
        validate_generator(np.array([[0.0, 1.0], [0.0, 1.0]]))  # rows do not sum to zero
    with pytest.raises(MarkovChainError):
        validate_generator(np.zeros((2, 3)))


def test_stationary_distribution_and_ctmc_class():
    W = ring_generator(2.0)
    pi = stationary_distribution(W)
    assert np.all(pi > 0)
    assert np.isclose(pi.sum(), 1.0)
    assert np.allclose(pi @ W, 0.0, atol=1e-12)
    chain = CTMC(W)
    assert np.allclose(chain.propagate(pi, 3.7), pi, atol=1e-12)
    assert not chain.is_reversible()


def test_reversible_chain_and_gibbs():
    energies = np.array([0.0, 1.0, -0.5, 0.3])
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
    W = rates_from_energies(edges, energies, beta=1.3, kind="metropolis")
    pi = stationary_distribution(W)
    assert np.allclose(pi, gibbs_distribution(energies, 1.3), atol=1e-12)
    chain = CTMC(W)
    assert chain.is_reversible()
    assert entropy_production_rate(W) == pytest.approx(0.0, abs=1e-10)


def test_entropy_production_ring():
    affinity = 3.0
    W = ring_generator(affinity)
    sigma = entropy_production_rate(W)
    pi = stationary_distribution(W)
    J = net_edge_currents(W, pi)
    # steady current along each ring edge
    assert np.allclose(J[0, 1], J[1, 2], atol=1e-12)
    assert sigma == pytest.approx(affinity * J[0, 1], rel=1e-12)
    assert mean_activity(W) > 0
    # Reversing all rates flips the current but keeps sigma
    Wr = W.T.copy()
    np.fill_diagonal(Wr, 0.0)
    np.fill_diagonal(Wr, -Wr.sum(axis=1))
    assert entropy_production_rate(Wr) == pytest.approx(sigma, rel=1e-12)


def test_entropy_production_unidirectional_cycle_diverges():
    W = np.array([[-1.0, 1.0, 0.0], [0.0, -1.0, 1.0], [1.0, 0.0, -1.0]])
    assert np.isinf(entropy_production_rate(W))

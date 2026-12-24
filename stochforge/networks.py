"""Graph and generator builders for reversible and random Markov networks."""

from __future__ import annotations

from typing import Iterable, Optional, Sequence

import networkx as nx
import numpy as np


def path_edges(n: int) -> list[tuple[int, int]]:
    return [(i, i + 1) for i in range(n - 1)]


def cycle_edges(n: int, directed: bool = False) -> list[tuple[int, int]]:
    if n < 3:
        raise ValueError("A cycle needs at least three nodes.")
    edges = [(i, (i + 1) % n) for i in range(n)]
    if directed:
        return edges
    return [(min(i, j), max(i, j)) for i, j in edges]


def complete_edges(n: int) -> list[tuple[int, int]]:
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def random_connected_edges(
    n: int,
    extra_edge_prob: float = 0.3,
    rng: Optional[np.random.Generator] = None,
) -> list[tuple[int, int]]:
    """Random connected simple graph: random tree plus extra edges."""
    rng = np.random.default_rng() if rng is None else rng
    if n == 1:
        return []
    perm = rng.permutation(n)
    edges: set[tuple[int, int]] = set()
    for k in range(1, n):
        i = int(perm[k])
        j = int(perm[rng.integers(0, k)])
        edges.add((min(i, j), max(i, j)))
    for i in range(n):
        for j in range(i + 1, n):
            if (i, j) not in edges and rng.random() < extra_edge_prob:
                edges.add((i, j))
    return sorted(edges)


def rates_from_energies(
    edges: Iterable[tuple[int, int]],
    energies: Sequence[float],
    beta: float,
    kind: str = "metropolis",
    base_rate: float = 1.0,
) -> np.ndarray:
    """Build a reversible generator on the undirected graph ``edges``.

    ``kind`` is one of ``metropolis``, ``glauber``, ``heatbath``.
    Energies are in units of ``k_B = 1``; the bolt factor is ``exp(-beta * dE)``.
    """
    E = np.asarray(energies, dtype=float)
    n = E.shape[0]
    W = np.zeros((n, n), dtype=float)
    kind = kind.lower()
    if kind not in ("metropolis", "glauber", "heatbath", "heat_bath"):
        raise ValueError(f"Unknown rate kind {kind!r}.")
    for i, j in edges:
        i, j = int(i), int(j)
        if i == j:
            continue
        dE = E[j] - E[i]
        if kind == "metropolis":
            # Numerically stable Metropolis: avoid exp() overflow for large
            # negative beta*dE (where the acceptance probability is exactly 1).
            if dE <= 0.0:
                wij = base_rate
                wji = base_rate * float(np.exp(beta * dE))
            else:
                wij = base_rate * float(np.exp(-beta * dE))
                wji = base_rate
        else:
            # Glauber (heat-bath) rate: wij = base_rate / (1 + exp(beta*dE)).
            # For a single edge this is also the heat-bath probability
            # p_j / (p_i + p_j) and it is computed with a stable logistic form
            # (no underflow/0-division for extreme energy differences).
            x = beta * dE
            if x >= 0.0:
                e = float(np.exp(-x))
                wij = base_rate * e / (1.0 + e)
            else:
                e = float(np.exp(x))
                wij = base_rate / (1.0 + e)
            wji = base_rate - wij
        W[i, j] += wij
        W[j, i] += wji
    np.fill_diagonal(W, -W.sum(axis=1))
    return W


def reversible_generator(
    edges: Iterable[tuple[int, int]],
    energies: Sequence[float],
    beta: float,
    kind: str = "metropolis",
    base_rate: float = 1.0,
) -> np.ndarray:
    """Alias for :func:`rates_from_energies`."""
    return rates_from_energies(edges, energies, beta, kind=kind, base_rate=base_rate)


def gibbs_distribution(energies: Sequence[float], beta: float) -> np.ndarray:
    """Equilibrium distribution ``pi_i ∝ exp(-beta E_i)``.

    The exponent is shifted by the most favourable energy so that ``exp`` never
    overflows (also for a negative ``beta``).
    """
    E = np.asarray(energies, dtype=float)
    if E.size == 0:
        raise ValueError("energies must be non-empty.")
    if not np.isfinite(beta):
        raise ValueError("beta must be finite.")
    if beta >= 0.0:
        x = -beta * (E - E.min())
    else:
        x = -beta * (E - E.max())
    w = np.exp(np.clip(x, -745.0, 0.0))
    s = w.sum()
    if s <= 0.0 or not np.isfinite(s):
        raise ValueError("Could not normalise the Gibbs distribution.")
    return w / s


def equilibrium_distribution(energies: Sequence[float], T: float) -> np.ndarray:
    """Gibbs distribution at temperature ``T`` (``beta = 1/T``)."""
    if T <= 0:
        raise ValueError("Temperature must be positive.")
    return gibbs_distribution(energies, 1.0 / T)


def connected_graph_atlas(n: int) -> list[list[tuple[int, int]]]:
    """All non-isomorphic connected simple graphs on ``n`` nodes (n <= 7).

    Uses the networkx graph atlas.  Counts: n=3 -> 2, n=4 -> 6, n=5 -> 21,
    n=6 -> 112, n=7 -> 853.  Each graph is returned as a sorted edge list.
    """
    if not (1 <= n <= 7):
        raise ValueError("The graph atlas covers connected graphs with 1 <= n <= 7.")
    out: list[list[tuple[int, int]]] = []
    for G in nx.graph_atlas_g():
        if G.number_of_nodes() != n or not nx.is_connected(G):
            continue
        edges = sorted((min(int(u), int(v)), max(int(u), int(v))) for u, v in G.edges())
        out.append(edges)
    return out

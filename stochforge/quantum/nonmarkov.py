"""Exact classical-telegraph dephasing channels (WP2 non-Markovian noise).

A qubit accumulates a phase ``exp(i g integral_0^t s(tau) dtau)`` where
``s(tau) in {+1, -1}`` is a symmetric two-state Markov (telegraph) process
with switching rate ``lambda``.  The averaged coherence factor is obtained
from the exact 2x2 Feynman-Kac matrix exponential

    M = [[-lambda + i g, lambda], [lambda, -lambda - i g]],
    C(t) = [1, 1] exp(t M) [1/2, 1/2]^T.

The process is non-Markovian at the qubit level: the intermediate dephasing
maps are CPTP iff ``|C(t2) / C(t1)| <= 1`` for all ``t1 < t2``.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
from scipy.linalg import expm

from .channels import QuantumChannel
from .linalg import I2, Z


def telegraph_coherence(t: float, switching_rate: float, coupling: float) -> float:
    """Exact averaged coherence factor ``C(t)`` of symmetric telegraph noise."""
    lam = float(switching_rate)
    g = float(coupling)
    if lam < 0.0:
        raise ValueError("switching_rate must be nonnegative")
    if t < 0.0:
        raise ValueError("t must be nonnegative")
    if t == 0.0 or g == 0.0:
        return 1.0
    matrix = np.array(
        [[-lam + 1.0j * g, lam], [lam, -lam - 1.0j * g]],
        dtype=complex,
    )
    weights = expm(matrix * float(t)) @ np.array([0.5, 0.5], dtype=complex)
    return float(np.real(np.sum(weights)))


def telegraph_dephasing_channel(
    t: float,
    switching_rate: float,
    coupling: float,
) -> QuantumChannel:
    """Qubit dephasing channel with coherence factor ``C(t)``."""
    coherence = telegraph_coherence(t, switching_rate, coupling)
    coherence = float(np.clip(coherence, -1.0, 1.0))
    return QuantumChannel(
        [
            np.sqrt(0.5 * (1.0 + coherence)) * np.eye(2, dtype=complex),
            np.sqrt(0.5 * (1.0 - coherence)) * Z,
        ]
    )


def telegraph_dephasing_path(
    times: Sequence[float],
    switching_rate: float,
    coupling: float,
) -> list[QuantumChannel]:
    return [telegraph_dephasing_channel(float(t), switching_rate, coupling) for t in times]

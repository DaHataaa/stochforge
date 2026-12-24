"""Demo: many-body spin chain (sparse Glauber generator) and local Mpemba.

Uses the antiferromagnetic Ising chain with a small field, where the hot Gibbs
preparation overtakes the cold one in the relaxation of the local
magnetization.  Also checks the sparse spectral solver against direct sparse
matrix evolution for a small chain.
"""

from __future__ import annotations

import os
import sys
import time

import numpy as np
from scipy.sparse.linalg import expm_multiply

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge import (
    analyze_local_mpemba,
    ising_generator,
    ising_gibbs,
    local_observable,
    plot_local_mpemba,
    sparse_spectral_modes,
)

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


def main() -> None:
    # Spectral solver cross-check on N=5.
    N = 5
    W = ising_generator(N, T=1.0, J=-1.0, h=0.2)
    pi = ising_gibbs(N, T=1.0, J=-1.0, h=0.2)
    modes = sparse_spectral_modes(W, pi=pi, k=8)
    p0 = ising_gibbs(N, T=2.5, J=-1.0, h=0.2)
    obs = local_observable(N, "magnetization")
    t = 0.4
    from_modes = modes.observable_expectation(p0, obs, t)
    direct = float(expm_multiply(W.T * t, p0) @ obs)
    print(f"N=5 spectral vs direct <m>(t=0.4): {from_modes:.10f} vs {direct:.10f}")
    print("  leading eigenvalues:", np.round(modes.eigenvalues[:5], 5))

    # Local Mpemba for several chain sizes.
    for N, km, th, tc in [(4, 12, 3.505, 1.425), (6, 12, 3.505, 1.425), (8, 12, 1.6, 1.4)]:
        t0 = time.time()
        r = analyze_local_mpemba(
            N, T_bath=1.0, T_hot=th, T_cold=tc,
            J=-1.0, h=0.2 if N <= 6 else 0.1, periodic=False,
            observable="magnetization", k_modes=km, tol=1e-9, t_max=200.0, n_grid=200,
        )
        print(
            f"N={N}: has_mpemba={r['has_mpemba']} strong={r['strong_mpemba']} "
            f"t*={r['crossing_time']} D_hot(0)={r['D_hot_0']:.5g} "
            f"D_cold(0)={r['D_cold_0']:.5g} leading_mode={r['leading_observable_mode']} "
            f"({time.time() - t0:.2f}s)"
        )
        if N == 4:
            os.makedirs(FIG_DIR, exist_ok=True)
            fig, ax = plot_local_mpemba(
                r, save=os.path.join(FIG_DIR, "local_mpemba_spins.png")
            )
            del fig, ax

    # Larger chain: sparse generator dimensions and a few slow modes.
    N_big = 12
    t0 = time.time()
    W = ising_generator(N_big, T=1.0, J=-1.0, h=0.1)
    pi = ising_gibbs(N_big, T=1.0, J=-1.0, h=0.1)
    modes = sparse_spectral_modes(W, pi=pi, k=6)
    print(
        f"\nN={N_big}: dim={W.shape[0]}, nnz={W.nnz}, slow modes="
        f"{np.round(modes.eigenvalues, 5)} ({time.time() - t0:.2f}s)"
    )
    print("saved figure: examples/figures/local_mpemba_spins.png")


if __name__ == "__main__":
    main()

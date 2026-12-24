"""Benchmark native C/AVX2 DLL vs Python/numba fallbacks.

Run:  python examples/benchmark_native.py
"""

from __future__ import annotations

import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from stochforge import (
    current_increments,
    finite_time_current_moments,
    first_passage_ensemble,
    gillespie_ensemble,
    long_time_cumulants,
    stationary_distribution,
)
from stochforge import native as native_mod


def bench(fn, repeats=1):
    fn()  # warm-up (numba compile, native cache)
    t0 = time.perf_counter()
    for _ in range(repeats):
        fn()
    return (time.perf_counter() - t0) / repeats


def random_generator(n, seed):
    rng = np.random.default_rng(seed)
    W = rng.random((n, n)) + 0.05
    np.fill_diagonal(W, 0.0)
    W[0, 1] += 2.0
    W[1, 2] += 1.0
    W[2, 0] += 1.5
    np.fill_diagonal(W, -W.sum(axis=1))
    return np.ascontiguousarray(W)


def set_native(enabled: bool):
    """Enable or disable the native DLL through the environment switch."""
    os.environ["STOCHFORGE_DISABLE_NATIVE"] = "0" if enabled else "1"


def main() -> None:
    info = native_mod.info()
    print("native:", info)
    if not info.get("available"):
        print("Native DLL is not available; build it with scripts/build_native.py")
        return

    # --- SIMD memory-bandwidth kernels -----------------------------------
    rng = np.random.default_rng(0)
    n = 1 << 20
    x = rng.normal(size=n)
    y = rng.normal(size=n)
    t_axpy = bench(lambda: native_mod.axpy(1.3, x, y), repeats=20)
    t_dot = bench(lambda: native_mod.dot(x, y), repeats=20)
    gb = 2.0 * 8 * n / 1e9  # read x + read/write y (axpy); read x,y (dot)
    print(f"axpy n={n}: {t_axpy*1e3:.3f} ms -> {3*8*n/t_axpy/1e9:.1f} GB/s effective")
    print(f"dot  n={n}: {t_dot*1e3:.3f} ms -> {gb/t_dot:.1f} GB/s, value={native_mod.dot(x,y):.6g}")

    # --- Exact kernels -----------------------------------------------------
    n = 12
    W = random_generator(n, 1)
    d = np.ascontiguousarray(current_increments(n, 0, 1))
    N = 3000
    set_native(False)
    t_stat_n = bench(lambda: stationary_distribution(W), repeats=N)
    t_cum_n = bench(lambda: long_time_cumulants(W, d), repeats=N)
    p0 = stationary_distribution(W)
    set_native(True)
    t_stat_c = bench(lambda: stationary_distribution(W), repeats=N)
    t_cum_c = bench(lambda: long_time_cumulants(W, d), repeats=N)
    print(f"stationary n={n}: native {t_stat_c*1e6:.2f} us, python {t_stat_n*1e6:.2f} us, x{t_stat_n/t_stat_c:.1f}")
    print(f"cumulants  n={n}: native {t_cum_c*1e6:.2f} us, python {t_cum_n*1e6:.2f} us, x{t_cum_n/t_cum_c:.1f}")

    n_big = 40
    Wb = random_generator(n_big, 2)
    db = np.ascontiguousarray(current_increments(n_big, 0, 1))
    p0b = stationary_distribution(Wb)
    T = 20.0
    set_native(False)
    t_ft_p = bench(lambda: finite_time_current_moments(Wb, db, T, p0=p0b), repeats=5)
    set_native(True)
    t_ft_c = bench(lambda: finite_time_current_moments(Wb, db, T, p0=p0b), repeats=5)
    print(f"finite-time moments n={n_big}, t={T}: native {t_ft_c*1e3:.2f} ms, python {t_ft_p*1e3:.2f} ms, x{t_ft_p/t_ft_c:.1f}")

    # --- Gillespie ensemble ------------------------------------------------
    n = 10
    W = random_generator(n, 3)
    d = np.ascontiguousarray(current_increments(n, 0, 1))
    p0 = stationary_distribution(W)
    n_traj = 200_000
    T = 5.0
    set_native(False)
    t_ens_nb = bench(lambda: gillespie_ensemble(W, p0, T, n_traj=n_traj, seed=7, d=d), repeats=3)
    set_native(True)
    t_ens_c = bench(lambda: gillespie_ensemble(W, p0, T, n_traj=n_traj, seed=7, d=d), repeats=3)
    print(f"Gillespie {n_traj} traj, n={n}, T={T}: native {t_ens_c*1e3:.2f} ms, numba {t_ens_nb*1e3:.2f} ms, x{t_ens_nb/t_ens_c:.1f}")
    print(f"   throughput: {n_traj/t_ens_c:,.0f} traj/s native")

    set_native(False)
    t_fp_nb = bench(lambda: first_passage_ensemble(W, p0, [2], T, n_traj=n_traj, seed=7), repeats=3)
    set_native(True)
    t_fp_c = bench(lambda: first_passage_ensemble(W, p0, [2], T, n_traj=n_traj, seed=7), repeats=3)
    print(f"First-passage {n_traj} traj: native {t_fp_c*1e3:.2f} ms, numba {t_fp_nb*1e3:.2f} ms, x{t_fp_nb/t_fp_c:.1f}")


if __name__ == "__main__":
    main()

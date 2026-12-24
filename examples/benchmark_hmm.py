"""Benchmark native HMM forward kernel vs Python fallback.

Run:  python examples/benchmark_hmm.py
"""

from __future__ import annotations

import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from stochforge import hmm_forward_batch


def main() -> None:
    rng = np.random.default_rng(0)
    n_hidden, n_obs, n_seq, T = 24, 6, 400, 120
    P = rng.random((n_hidden, n_hidden)) + 0.02
    P /= P.sum(axis=1, keepdims=True)
    E = rng.random((n_obs, n_hidden)) + 0.02
    E /= E.sum(axis=0, keepdims=True)
    pi = rng.random(n_hidden)
    pi /= pi.sum()
    seqs = [rng.integers(0, n_obs, size=T) for _ in range(n_seq)]

    def run(use_native: bool, repeats: int = 3):
        os.environ["STOCHFORGE_DISABLE_NATIVE"] = "0" if use_native else "1"
        res = hmm_forward_batch(P, E, pi, seqs)  # warm-up
        t0 = time.perf_counter()
        for _ in range(repeats):
            res = hmm_forward_batch(P, E, pi, seqs)
        return res, (time.perf_counter() - t0) / repeats

    res_native, t_native = run(True)
    res_python, t_python = run(False)
    os.environ["STOCHFORGE_DISABLE_NATIVE"] = "0"

    print(f"native={res_native['native']}  python_native_flag={res_python['native']}")
    print(f"n_hidden={n_hidden} n_obs={n_obs} n_seq={n_seq} T={T}")
    print(f"native: {t_native*1e3:.2f} ms  ({n_seq*T/t_native:,.0f} obs-steps/s)")
    print(f"python: {t_python*1e3:.2f} ms  speedup x{t_python/t_native:.1f}")
    print(f"max |dlogL| = {np.max(np.abs(res_native['log_likelihood'] - res_python['log_likelihood'])):.3e}")


if __name__ == "__main__":
    main()

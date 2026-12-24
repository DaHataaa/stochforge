"""ctypes wrapper around the native stochforge_native.dll engine (AVX2/FMA + Win32 threads).

The DLL is optional: every caller falls back to the pure Python/numba
implementation if the library is missing or if STOCHFORGE_DISABLE_NATIVE=1.
"""

from __future__ import annotations

import ctypes
import os
from typing import Optional

import numpy as np

_DLL_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "native", "stochforge_native.dll")
_dll = None
_load_attempted = False
_load_error: Optional[str] = None

_c_int = ctypes.c_int
_c_double = ctypes.c_double
_c_uint64 = ctypes.c_uint64
_c_int64 = ctypes.c_int64
_P = ctypes.POINTER(_c_double)
_I64 = ctypes.POINTER(_c_int64)
_I = ctypes.POINTER(_c_int)
_U8 = ctypes.POINTER(ctypes.c_uint8)


def _configure(lib) -> None:
    lib.st_has_avx2.restype = _c_int
    lib.st_has_avx2.argtypes = []
    lib.st_default_threads.restype = _c_int
    lib.st_default_threads.argtypes = []
    lib.st_axpy_avx2.restype = None
    lib.st_axpy_avx2.argtypes = [_c_int, _c_double, _P, _P]
    lib.st_dot_avx2.restype = _c_double
    lib.st_dot_avx2.argtypes = [_c_int, _P, _P]
    lib.st_stationary.restype = _c_int
    lib.st_stationary.argtypes = [_c_int, _P, _P]
    lib.st_long_time_cumulants.restype = _c_int
    lib.st_long_time_cumulants.argtypes = [_c_int, _P, _P, _P, _P, _P]
    lib.st_finite_time_moments.restype = _c_int
    lib.st_finite_time_moments.argtypes = [_c_int, _P, _P, _P, _c_double, _P, _P, _P]
    lib.st_gillespie_ensemble.restype = _c_int
    lib.st_gillespie_ensemble.argtypes = [
        _c_int, _P, _I64, _c_double, _c_int64, _c_uint64, _P, _P, _I64, _P, _I64, _c_int
    ]
    lib.st_first_passage_ensemble.restype = _c_int
    lib.st_first_passage_ensemble.argtypes = [
        _c_int, _P, _I64, _U8, _c_double, _c_int64, _c_uint64, _P, _I, _c_int
    ]
    lib.st_gillespie_path.restype = _c_int
    lib.st_gillespie_path.argtypes = [
        _c_int, _P, _c_int, _c_double, _c_uint64, _c_int64, _P, _I64, _I64
    ]
    lib.st_hmm_forward_batch.restype = _c_int
    lib.st_hmm_forward_batch.argtypes = [
        _c_int, _c_int, _P, _P, _P, _I64, _c_int64, _c_int64, _I64, _P, _c_int
    ]


def _load_dll():
    global _dll, _load_attempted, _load_error
    if _load_attempted:
        return _dll
    _load_attempted = True
    if os.environ.get("STOCHFORGE_DISABLE_NATIVE", "") not in ("", "0", "false", "False"):
        _load_error = "disabled by STOCHFORGE_DISABLE_NATIVE"
        return None
    if not os.path.exists(_DLL_PATH):
        _load_error = f"DLL not found: {_DLL_PATH}"
        return None
    try:
        lib = ctypes.CDLL(_DLL_PATH)
        _configure(lib)
        _dll = lib
    except Exception as exc:  # pragma: no cover - platform dependent
        _load_error = repr(exc)
        _dll = None
    return _dll


def get_native():
    """Return the loaded DLL object or ``None`` if unavailable/disabled."""
    if os.environ.get("STOCHFORGE_DISABLE_NATIVE", "") not in ("", "0", "false", "False"):
        return None
    return _load_dll()


def available() -> bool:
    return get_native() is not None


def info() -> dict:
    lib = get_native()
    if lib is None:
        return {"available": False, "error": _load_error, "path": _DLL_PATH}
    return {
        "available": True,
        "avx2": int(lib.st_has_avx2()),
        "threads": int(lib.st_default_threads()),
        "path": _DLL_PATH,
    }


def _f64(a, copy: bool = False) -> np.ndarray:
    a = np.asarray(a, dtype=np.float64)
    if copy:
        return np.ascontiguousarray(a).copy()
    return np.ascontiguousarray(a)


def _ptr(a: np.ndarray):
    return a.ctypes.data_as(_P)


def _check(rc: int, what: str) -> None:
    if rc != 0:
        raise RuntimeError(f"native {what} failed with code {rc}")


# ---------------------------------------------------------------------------
# Low-level kernels
# ---------------------------------------------------------------------------
def axpy(alpha: float, x, y=None):
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    x = _f64(x)
    if y is None:
        y = np.zeros_like(x)
    else:
        y = _f64(y, copy=True)
    lib.st_axpy_avx2(x.size, float(alpha), _ptr(x), _ptr(y))
    return y


def dot(x, y) -> float:
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    x = _f64(x)
    y = _f64(y)
    if x.size != y.size:
        raise ValueError("dot: incompatible lengths")
    return float(lib.st_dot_avx2(x.size, _ptr(x), _ptr(y)))


# ---------------------------------------------------------------------------
# Exact kernels
# ---------------------------------------------------------------------------
def stationary(W) -> np.ndarray:
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    W = _f64(W)
    n = W.shape[0]
    pi = np.zeros(n, dtype=np.float64)
    rc = lib.st_stationary(n, _ptr(W), _ptr(pi))
    _check(rc, "stationary")
    return pi


def long_time_cumulants(W, d) -> dict:
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    W = _f64(W)
    d = _f64(d)
    n = W.shape[0]
    mean = _c_double()
    var = _c_double()
    r1 = np.zeros(n, dtype=np.float64)
    rc = lib.st_long_time_cumulants(
        n, _ptr(W), _ptr(d), ctypes.byref(mean), ctypes.byref(var), _ptr(r1)
    )
    _check(rc, "long_time_cumulants")
    return {"mean_rate": float(mean.value), "variance_rate": float(var.value), "r1": r1}


def finite_time_moments(W, d, t: float, p0) -> dict:
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    W = _f64(W)
    d = _f64(d)
    p0 = _f64(p0)
    n = W.shape[0]
    mean = _c_double()
    var = _c_double()
    mgf = _c_double()
    rc = lib.st_finite_time_moments(
        n, _ptr(W), _ptr(d), _ptr(p0), float(t),
        ctypes.byref(mean), ctypes.byref(var), ctypes.byref(mgf),
    )
    _check(rc, "finite_time_moments")
    return {
        "mean": float(mean.value),
        "variance": float(var.value),
        "mgf": float(mgf.value),
        "t": float(t),
    }


# ---------------------------------------------------------------------------
# Simulation kernels
# ---------------------------------------------------------------------------
def gillespie_ensemble(W, x0s, t_max: float, seed: int, d, n_threads: int = 0) -> dict:
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    W = _f64(W)
    d = _f64(d)
    x0s = np.ascontiguousarray(x0s, dtype=np.int64)
    n = W.shape[0]
    n_traj = int(x0s.size)
    occ = np.zeros((n_traj, n), dtype=np.float64)
    jumps = np.zeros(n_traj, dtype=np.int64)
    current = np.zeros(n_traj, dtype=np.float64)
    final_states = np.zeros(n_traj, dtype=np.int64)
    rc = lib.st_gillespie_ensemble(
        n, _ptr(W), x0s.ctypes.data_as(_I64), float(t_max), n_traj,
        ctypes.c_uint64(int(seed) & 0xFFFFFFFFFFFFFFFF), _ptr(d),
        _ptr(occ), jumps.ctypes.data_as(_I64), _ptr(current),
        final_states.ctypes.data_as(_I64), int(n_threads),
    )
    _check(rc, "gillespie_ensemble")
    return {
        "occupation": occ,
        "jumps": jumps,
        "current": current,
        "final_states": final_states,
    }


def first_passage_ensemble(W, x0s, target_mask, t_max: float, seed: int, n_threads: int = 0) -> dict:
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    W = _f64(W)
    x0s = np.ascontiguousarray(x0s, dtype=np.int64)
    mask = np.ascontiguousarray(target_mask, dtype=np.uint8)
    n = W.shape[0]
    n_traj = int(x0s.size)
    tau = np.zeros(n_traj, dtype=np.float64)
    hit = np.zeros(n_traj, dtype=np.int32)
    rc = lib.st_first_passage_ensemble(
        n, _ptr(W), x0s.ctypes.data_as(_I64), mask.ctypes.data_as(_U8),
        float(t_max), n_traj, ctypes.c_uint64(int(seed) & 0xFFFFFFFFFFFFFFFF),
        _ptr(tau), hit.ctypes.data_as(_I), int(n_threads),
    )
    _check(rc, "first_passage_ensemble")
    return {"tau": tau, "hit": hit.astype(bool)}


def hmm_forward_batch(P, E, pi, sequences, n_threads: int = 0) -> np.ndarray:
    """Native scaled forward algorithm: log-likelihoods of many sequences.

    ``E`` has shape ``(n_obs, n_hidden)``; ``sequences`` is a list of 1-D
    integer arrays with observation indices.
    """
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    P = _f64(P)
    E = _f64(E)
    pi = _f64(pi)
    if P.ndim != 2 or P.shape[0] != P.shape[1]:
        raise ValueError("P must be square.")
    n = int(P.shape[0])
    if pi.shape != (n,):
        raise ValueError("pi has incompatible shape.")
    if E.ndim != 2 or E.shape[1] != n:
        raise ValueError("E must have shape (n_obs, n_hidden).")
    m = int(E.shape[0])
    seqs = [np.asarray(s, dtype=np.int64).ravel() for s in sequences]
    n_seq = len(seqs)
    if n_seq == 0:
        return np.zeros(0, dtype=np.float64)
    lengths = np.array([s.size for s in seqs], dtype=np.int64)
    max_len = int(lengths.max())
    if max_len == 0:
        return np.zeros(n_seq, dtype=np.float64)
    padded = np.zeros((n_seq, max_len), dtype=np.int64)
    for i, s in enumerate(seqs):
        if s.size:
            if np.any(s < 0) or np.any(s >= m):
                raise ValueError("observation index out of range.")
            padded[i, : s.size] = s
    loglik = np.zeros(n_seq, dtype=np.float64)
    rc = lib.st_hmm_forward_batch(
        n, m, _ptr(P), _ptr(E), _ptr(pi),
        padded.ctypes.data_as(_I64), n_seq, max_len,
        lengths.ctypes.data_as(_I64), _ptr(loglik), int(n_threads),
    )
    _check(rc, "hmm_forward_batch")
    return loglik


def gillespie_path(W, x0: int, t_max: float, seed: int, max_jumps: int) -> dict:
    lib = get_native()
    if lib is None:
        raise RuntimeError("native library unavailable")
    W = _f64(W)
    n = W.shape[0]
    buf = int(max_jumps) + 2
    times = np.zeros(buf, dtype=np.float64)
    states = np.zeros(buf, dtype=np.int64)
    out_len = ctypes.c_int64(0)
    rc = lib.st_gillespie_path(
        n, _ptr(W), int(x0), float(t_max), ctypes.c_uint64(int(seed) & 0xFFFFFFFFFFFFFFFF),
        int(max_jumps), _ptr(times), states.ctypes.data_as(_I64), ctypes.byref(out_len),
    )
    _check(rc, "gillespie_path")
    k = int(out_len.value)
    return {"times": times[:k].copy(), "states": states[:k].copy()}

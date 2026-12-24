"""Build the native stochforge_native DLL using the zig cc toolchain bundled with pip.

Usage:  python scripts/build_native.py
Requires: python -m pip install ziglang
Output:   stochforge/native/stochforge_native.dll
"""

from __future__ import annotations

import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "csrc", "stochforge_native.c")
OUT_DIR = os.path.join(ROOT, "stochforge", "native")
OUT = os.path.join(OUT_DIR, "stochforge_native.dll")


def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    try:
        import ziglang  # noqa: F401
    except ImportError:
        print("ziglang is not installed; run: python -m pip install ziglang", file=sys.stderr)
        sys.exit(1)
    cmd = [
        sys.executable,
        "-m",
        "ziglang",
        "cc",
        "-O3",
        "-mavx2",
        "-mfma",
        "-mbmi2",
        "-mtune=znver1",
        "-funroll-loops",
        "-fno-math-errno",
        "-fno-trapping-math",
        "-shared",
        "-o",
        OUT,
        SRC,
        "-lm",
    ]
    print(" ".join(cmd))
    t0 = time.time()
    subprocess.run(cmd, check=True, cwd=ROOT)
    print(f"built {OUT} ({os.path.getsize(OUT)} bytes) in {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()

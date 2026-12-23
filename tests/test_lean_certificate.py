import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / "lean" / "BlindCertificate.lean"


def test_lean_certificate_present_and_no_sorry():
    assert CERT.exists()
    text = CERT.read_text(encoding="utf-8")
    assert "native_decide" in text
    assert "sorry" not in text and "admit" not in text
    assert "theorem blindness_sigma_sufficient" in text
    assert "theorem poisson_row_0" in text


def test_lean_certificate_compiles_if_toolchain_available():
    candidates = []
    if os.environ.get("LEAN_BIN"):
        candidates.append(Path(os.environ["LEAN_BIN"]))
    env_home = os.environ.get("ELAN_HOME")
    if env_home:
        candidates.append(Path(env_home) / "bin" / "lean.exe")
    which = shutil.which("lean")
    if which:
        candidates.append(Path(which))
    for legacy in (Path.home() / ".elan", ROOT / ".tools" / "elan" / "home"):
        local = legacy / "bin" / "lean.exe"
        if local.exists():
            candidates.append(local)
    lean = next((p for p in candidates if p.exists()), None)
    if lean is None:
        pytest.skip("Lean toolchain is not installed in this environment.")
    env = os.environ.copy()
    elan_home = lean.parent.parent
    if (elan_home / "toolchains").exists():
        env["ELAN_HOME"] = str(elan_home)
    proc = subprocess.run(
        [str(lean), str(CERT)],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr

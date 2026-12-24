import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "lean_l2"


def test_lean_l2_sources_present_and_no_sorry():
    assert (PROJECT / "lakefile.toml").exists()
    assert (PROJECT / "lean-toolchain").exists()
    assert (PROJECT / "LeanL2" / "FiniteKL.lean").exists()
    assert (PROJECT / "LeanL2" / "HMMStep.lean").exists()
    assert (PROJECT / "LeanL2" / "HMMPath.lean").exists()
    assert (PROJECT / "LeanL2" / "BlindCycle.lean").exists()
    assert (PROJECT / "LeanL2" / "CTMC.lean").exists()
    assert (PROJECT / "LeanL2" / "CTMCIntegral.lean").exists()
    assert (PROJECT / "LeanL2" / "SemiMarkovFull.lean").exists()
    assert (PROJECT / "LeanL2" / "PhaseType.lean").exists()
    assert (PROJECT / "LeanL2" / "CanonicalPhase.lean").exists()
    assert (PROJECT / "LeanL2" / "SemiMarkovHidden.lean").exists()
    assert (PROJECT / "LeanL2" / "CanonicalSemiMarkov.lean").exists()
    assert (PROJECT / "LeanL2" / "ObservedReduction.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectACanonical.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectADissipation.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectASkeleton.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectAResolvent.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectATwoBlock.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectAReversible.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectATiming.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectATransparent.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectAStrictGap.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectATightness.lean").exists()
    assert (PROJECT / "LeanL2" / "ProjectB.lean").exists()
    assert (PROJECT / "LeanL2" / "ObservedAsymptotics.lean").exists()
    assert (PROJECT / "LeanL2" / "DBlockBounds.lean").exists()
    assert (PROJECT / "LeanL2" / "ObservedLimit.lean").exists()
    assert (PROJECT / "LeanL2" / "VisibilityLimit.lean").exists()
    for path in [
        PROJECT / "LeanL2" / "FiniteKL.lean",
        PROJECT / "LeanL2" / "HMMStep.lean",
        PROJECT / "LeanL2" / "HMMPath.lean",
        PROJECT / "LeanL2" / "BlindCycle.lean",
        PROJECT / "LeanL2" / "CTMC.lean",
        PROJECT / "LeanL2" / "CTMCIntegral.lean",
        PROJECT / "LeanL2" / "SemiMarkovFull.lean",
        PROJECT / "LeanL2" / "PhaseType.lean",
        PROJECT / "LeanL2" / "CanonicalPhase.lean",
        PROJECT / "LeanL2" / "SemiMarkovHidden.lean",
        PROJECT / "LeanL2" / "CanonicalSemiMarkov.lean",
        PROJECT / "LeanL2" / "ObservedReduction.lean",
        PROJECT / "LeanL2" / "ProjectACanonical.lean",
        PROJECT / "LeanL2" / "ProjectADissipation.lean",
        PROJECT / "LeanL2" / "ProjectASkeleton.lean",
        PROJECT / "LeanL2" / "ProjectAResolvent.lean",
        PROJECT / "LeanL2" / "ProjectATwoBlock.lean",
        PROJECT / "LeanL2" / "ProjectAReversible.lean",
        PROJECT / "LeanL2" / "ProjectATiming.lean",
        PROJECT / "LeanL2" / "ProjectATransparent.lean",
        PROJECT / "LeanL2" / "ProjectAStrictGap.lean",
        PROJECT / "LeanL2" / "ProjectATightness.lean",
        PROJECT / "LeanL2" / "ProjectB.lean",
        PROJECT / "LeanL2" / "ObservedAsymptotics.lean",
        PROJECT / "LeanL2" / "DBlockBounds.lean",
        PROJECT / "LeanL2" / "ObservedLimit.lean",
        PROJECT / "LeanL2" / "VisibilityLimit.lean",
    ]:
        text = path.read_text(encoding="utf-8")
        assert "sorry" not in text and "admit" not in text


def test_lean_l2_builds_and_axioms_clean_if_toolchain_available():
    candidates = []
    env_bin = os.environ.get("LAKE_BIN")
    if env_bin:
        candidates.append(Path(env_bin))
    env_home = os.environ.get("ELAN_HOME")
    if env_home:
        candidates.append(Path(env_home) / "bin" / "lake.exe")
    which = shutil.which("lake")
    if which:
        candidates.append(Path(which))
    for legacy in (Path.home() / ".elan", ROOT / ".tools" / "elan" / "home"):
        local = legacy / "bin" / "lake.exe"
        if local.exists():
            candidates.append(local)
    lake = next((p for p in candidates if p.exists()), None)
    if lake is None:
        pytest.skip("Lake/Lean toolchain is not installed in this environment.")
    env = os.environ.copy()
    elan_home = lake.parent.parent
    if (elan_home / "toolchains").exists():
        env["ELAN_HOME"] = str(elan_home)
    build = subprocess.run(
        [str(lake), "build", "LeanL2.Axioms"],
        cwd=str(PROJECT),
        env=env,
        capture_output=True,
        text=True,
        timeout=240,
    )
    assert build.returncode == 0, build.stdout + "\n" + build.stderr
    out = build.stdout + "\n" + build.stderr
    assert "sorryAx" not in out

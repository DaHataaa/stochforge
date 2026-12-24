"""Reproducible full verification of the stochforge research/Lean spine.

Checks:
  * all Python modules import, native DLL exists, package version;
  * canonical blind-cycle values and exact semi-Markov hero values;
  * full pytest suite (run sequentially, never concurrently with lake build);
  * Lean L1 certificate compiles;
  * Lean L2/L3 project builds and `LeanL2.Axioms` reports only standard axioms;
  * no `sorry`/`admit` in Lean sources.

Run:
  python scripts/verify_all.py
  python scripts/verify_all.py --skip-pytest
Output:
  results/verification/summary.json and console report.
"""

from __future__ import annotations

import argparse
import importlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))


MODULES = [
    "stochforge", "stochforge.markov", "stochforge.thermodynamics", "stochforge.counting",
    "stochforge.metrics", "stochforge.networks", "stochforge.mpemba", "stochforge.search",
    "stochforge.simulation", "stochforge.fokker", "stochforge.mtur", "stochforge.first_passage",
    "stochforge.discrete", "stochforge.wtd", "stochforge.spins", "stochforge.classification",
    "stochforge.observation", "stochforge.hidden", "stochforge.benchmarks", "stochforge.inference",
    "stochforge.estimators", "stochforge.trajectory_inference", "stochforge.cthmm",
    "stochforge.semimarkov", "stochforge.symmetric_tilt", "stochforge.blind_model",
    "stochforge.native", "stochforge.visualize", "stochforge.lab",
    "stochforge.lab.models", "stochforge.lab.diagnostics", "stochforge.lab.server",
    "stochforge.lab.theorems", "stochforge.lab.lean", "stochforge.lab.artifacts",
    "stochforge.lab.updater", "stochforge.lab.platform", "stochforge.lab.studio",
    "stochforge.lab.desktop", "stochforge.lab.observables",
    "stochforge.lab.r4_lab",
]

ALLOWED_AXIOMS = "[propext, Classical.choice, Quot.sound]"


def _run(cmd, cwd, env=None, timeout=300):
    proc = subprocess.run(
        cmd, cwd=str(cwd), env=env, capture_output=True, text=True, timeout=timeout
    )
    return proc.returncode, proc.stdout, proc.stderr


def check_python() -> dict:
    report = {"modules": {}, "canonical": {}, "heroes": {}}
    for name in MODULES:
        importlib.import_module(name)
    report["n_modules_imported"] = len(MODULES)
    import stochforge
    report["version"] = stochforge.__version__
    report["dll_exists"] = (ROOT / "stochforge" / "native" / "stochforge_native.dll").exists()
    if not report["dll_exists"]:
        raise RuntimeError("stochforge_native.dll missing")

    from stochforge import BlindCycleModel, entropy_production_rate, observed_kl_rate_semimarkov
    from campaign_ct_structured import build_network

    model = BlindCycleModel()
    s = model.summary()
    expected_canonical = {
        "sigma_exact": 6.96410960091646,
        "old_mtur_ratio": 2.3533757559705641e-4,
        "observed_kl_ratio_exact": 0.9716000275452624,
        "visibility_efficiency_kappa": 0.9677481777720441,
    }
    for key, expected in expected_canonical.items():
        got = float(s[key])
        if abs(got - expected) > 1e-10 * max(1.0, abs(expected)):
            raise RuntimeError(f"canonical mismatch {key}: {got} != {expected}")
        report["canonical"][key] = got

    records_path = ROOT / "results" / "campaign_ct_dirichlet_exploit" / "records.jsonl"
    with open(records_path, encoding="utf-8") as fh:
        records = [json.loads(line) for line in fh if line.strip()]
    expected_heroes = {
        352406173: (4.3037297100197485, 0.9757223406622788),
        1356991480: (26.596794237708345, 0.9988192857469423),
    }
    for seed, (sigma_exp, ratio_exp) in expected_heroes.items():
        rec = next(r for r in records if int(r["seed"]) == seed)
        W, _P, mapping = build_network(rec)
        sigma = float(entropy_production_rate(W))
        rate = float(observed_kl_rate_semimarkov(W, mapping)["rate"])
        ratio = rate / sigma
        if abs(sigma - sigma_exp) > 1e-9 * sigma_exp:
            raise RuntimeError(f"hero {seed} sigma mismatch: {sigma} != {sigma_exp}")
        if abs(ratio - ratio_exp) > 1e-9 * ratio_exp:
            raise RuntimeError(f"hero {seed} ratio mismatch: {ratio} != {ratio_exp}")
        if rate > sigma * (1.0 + 1e-9):
            raise RuntimeError(f"DPI violated for hero {seed}")
        report["heroes"][str(seed)] = {
            "sigma": sigma,
            "observed_kl_rate": rate,
            "ratio": ratio,
            "old_mtur_ratio": float(rec["old_ratio"]),
        }
    return report


def _lean_tools():
    lean = None
    lake = None
    elan_home = None
    bases = []
    env_home = os.environ.get("ELAN_HOME")
    if env_home:
        bases.append(Path(env_home))
    which_lean = shutil.which("lean")
    which_lake = shutil.which("lake")
    if which_lean and which_lake:
        lean, lake = Path(which_lean), Path(which_lake)
    if lean is None:
        bases.extend([ROOT / ".tools" / "elan" / "home", Path.home() / ".elan"])
        for base in bases:
            cand_lean = base / "bin" / "lean.exe"
            cand_lake = base / "bin" / "lake.exe"
            if cand_lean.exists() and cand_lake.exists():
                lean, lake, elan_home = cand_lean, cand_lake, base
                break
    if lean is not None and elan_home is None:
        for base in bases + [lean.parent.parent]:
            if (base / "toolchains").exists():
                elan_home = base
                break
    return lean, lake, elan_home


def check_lean() -> dict:
    report = {}
    lean_sources = list((ROOT / "lean").glob("*.lean")) + list(
        (ROOT / "lean_l2" / "LeanL2").glob("*.lean")
    )
    bad = []
    for path in lean_sources:
        text = path.read_text(encoding="utf-8")
        if "sorry" in text or "admit" in text:
            bad.append(str(path.relative_to(ROOT)))
    if bad:
        raise RuntimeError(f"sorry/admit found in {bad}")
    report["lean_sources_checked"] = len(lean_sources)
    lean, lake, elan_home = _lean_tools()
    report["lean_found"] = lean is not None
    if lean is None:
        report["lean_status"] = "skipped (toolchain not found)"
        return report
    env = os.environ.copy()
    if elan_home is not None:
        env["ELAN_HOME"] = str(elan_home)

    rc, out, err = _run([str(lean), str(ROOT / "lean" / "BlindCertificate.lean")],
                        ROOT, env=env, timeout=180)
    if rc != 0:
        raise RuntimeError("Lean L1 failed:\n" + out + err)
    report["lean_l1"] = "compiled"

    # Force re-elaboration of Axioms so #print axioms output is present.
    axioms_olean = ROOT / "lean_l2" / ".lake" / "build" / "lib" / "lean" / "LeanL2" / "Axioms.olean"
    if axioms_olean.exists():
        axioms_olean.unlink()
    rc, out, err = _run([str(lake), "build", "LeanL2.Axioms"],
                        ROOT / "lean_l2", env=env, timeout=300)
    if rc != 0:
        raise RuntimeError("Lean L2/L3 build failed:\n" + out + err)
    report["lean_l2_l3_build"] = "ok"
    axiom_lines = [line for line in (out + "\n" + err).splitlines() if "depends on axioms" in line]
    if not axiom_lines:
        raise RuntimeError("no #print axioms output from LeanL2.Axioms")
    bad_axioms = [line for line in axiom_lines if f"depends on axioms: {ALLOWED_AXIOMS}" not in line]
    if bad_axioms:
        raise RuntimeError("unexpected axioms:\n" + "\n".join(bad_axioms))
    report["axioms_checked"] = len(axiom_lines)
    report["axioms"] = ALLOWED_AXIOMS
    report["lean_l3_names_present"] = all(
        name in (out + err)
        for name in ["sigmaCTMC_uniform", "sigmaCTMC_nonneg", "integral_exp_kl",
                     "observed_skeleton_kl_le_CTMC", "observed_skeleton_kl_le_CTMC_support",
                     "observed_path_kl_le_sigma_support", "semiMarkovRateFull_eq_sigma",
                     "integral_phaseKernel2", "diagonal_phaseType_kernel",
                     "revKernel_involutive", "revKernel_row_stochastic",
                     "reverseW_row_sum", "canonicalQD_row_balance",
                     "canonicalQMat_exp_bilinear", "canonicalPPlus_nonneg",
                     "canonicalPhaseKernel_nonneg",
                     "canonicalPhaseKernel_integral_one_D_block",
                     "canonicalKernelDB_nonneg", "integral_canonicalKernelDB_add_DA",
                     "edgePathWeight_rev", "canonicalPsi_row_integral",
                     "canonicalPsi_revKernel_row_integral", "canonicalRObs",
                     "canonicalStationary_tendsto_pi0", "sigmaCTMC_canonical_asymptotic",
                     "canonicalRObs_eq_split", "canonicalRObs_div_log_tendsto",
                     "canonicalRObs_div_sigma_tendsto",
                     "hornForm_nonneg", "A5_not_completelyPositive",
                     "B4h_horn_compression", "horn_inner_compression_nonneg"]
    )
    return report


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-pytest", action="store_true")
    ap.add_argument("--out", default="results/verification/summary.json")
    args = ap.parse_args()
    t0 = time.perf_counter()
    summary = {"started": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
    summary["python"] = check_python()
    print("python checks: OK", {k: summary["python"][k] for k in
          ("n_modules_imported", "version", "dll_exists")})
    if not args.skip_pytest:
        rc, out, err = _run([sys.executable, "-m", "pytest", "--disable-warnings", "-ra"],
                            ROOT, timeout=600)
        tail = "\n".join((out + "\n" + err).strip().splitlines()[-3:])
        summary["pytest"] = {"returncode": rc, "tail": tail}
        print("pytest:", tail)
        if rc != 0:
            raise RuntimeError("pytest failed:\n" + out + err)
    else:
        summary["pytest"] = "skipped"
    summary["lean"] = check_lean()
    print("lean checks:", {k: summary["lean"][k] for k in summary["lean"] if k != "heroes"})
    summary["elapsed_s"] = time.perf_counter() - t0
    summary["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    out_path = ROOT / args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print("saved", out_path, "elapsed", round(summary["elapsed_s"], 2), "s")


if __name__ == "__main__":
    main()

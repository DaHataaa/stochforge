"""Build local release assets for StochForge.

Outputs into ``dist/`` by default:
  * stochforge-lab-<version>.zip       portable lab bundle (source + UI + data)
  * stochforge-<version>-py3-none-any.whl  installable wheel
  * update_manifest.json            local/GitHub-compatible update manifest
  * SHA256SUMS.txt                  checksums for published assets
  * RELEASE_NOTES.md                human-readable release notes

The script is local-only and does not access the network.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

REPO = "DaHataaa/stochforge"
FEED_URL = f"https://api.github.com/repos/{REPO}/releases/latest"


def _version() -> str:
    from stochforge import __version__

    return str(__version__)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _release_notes(version: str) -> str:
    return f"""# StochForge v{version}

Local-first **desktop** research platform for stochastic thermodynamics, with
Project B phase-type certificates and the open r=4 threshold problem as a
dedicated module.

## Highlights

- Articles refactored for logical reading: Project A v1.8.4 and Project B
  v1.48 add at-a-glance tables, reader guides, grouped theorem subsections,
  and a port-by-port narrative that ends with the exact two-port counterexample
  B4z refuting B4w;
- Quantum computing groundwork: local `stochforge.quantum` toolkit with
  dense circuit/density-matrix simulation, Kraus/Choi channels, Lindblad
  master equations, Spohn entropy production, QEC repetition/5-qubit
  utilities, Project-B moment diagnostics, optional Qiskit/Qiskit-Aer bridge,
  benchmark artifact `results/quantum/quantum_benchmark.json`, and research
  plan `docs/QUANTUM_PLAN.md`;
- Quantum WP1 pilot started: projected-kernel CP moment scan over 1000
  Lindblad models (465 DN, 0 negative witnesses, best +0.00567), CP-divisibility
  and BLP backflow diagnostics, five-qubit syndrome extraction and logical
  Pauli benchmark, results ledger `docs/QUANTUM_RESULTS.md`;
- Quantum WP2: logical channel tomography atlas for the 5-qubit and 3-qubit
  repetition codes (`results/quantum/qec_benchmarks.json`), exact distance-3
  rotated surface-code certificate and code-capacity benchmark over all 4^9
  Pauli errors, plus deterministic Qiskit cross-validation bank
  (`results/quantum/qiskit_crosscheck.json`);
- Quantum WP3: quantum thermodynamic diagnostics (`stochforge/quantum/thermo.py`,
  `results/quantum/thermo_benchmarks.json`): observed/hidden entropy budgets
  with pinching, visibility kappa, coherence residual, thermal-chain Gibbs
  sampler and population/GNS detailed-balance diagnostics;
- Quantum WP4: CPTP projection, coherent information and finite-shot qubit
  process tomography robustness (`stochforge/quantum/tomography.py`,
  `results/quantum/tomography_robustness.json`);
- Quantum WP4 general-dimension (qutrit) process tomography with generalized
  Gell-Mann basis, d^2 probe states and CPTP projection
  (`results/quantum/qutrit_tomography.json`);
- Quantum WP2: exact telegraph dephasing channels, BLP backflow and coded
  logical revivals (`stochforge/quantum/nonmarkov.py`,
  `results/quantum/nonmarkov_qec.json`); circuit-level surface-code memory-Z
  Pauli-frame simulator (`stochforge/quantum/circuit_noise.py`,
  `results/quantum/circuit_level_surface_code.json`) and per-layer idle-noise
  variant (`results/quantum/circuit_level_idle.json`);
- Quantum WP1 extended projected-kernel scan (3000 trials, dims 2-5, 1207 DN,
  0 negative witnesses, `results/quantum/process_moment_scan_large.json`);
- Quantum WP1 vectorized big-bank scan (1000 trials, 3057 witnesses, 465 DN,
  0 negative witnesses, best +0.00567155539107,
  `results/quantum/process_moment_scan_bigbank.json`);
- Quantum WP1 derivative-free optimized searches: 3-level family (10 DE
  restarts, no feasible DN candidate) and dim-2 refinement around pilot trial
  777 (6 DE restarts, best feasible DN witness +0.004563384393688, verified
  against two 3057-witness banks, still positive); negative result recorded in
  `results/quantum/process_moment_optimize*.json`;
- Quantum WP2 collective telegraph dephasing with repetition-code fidelity
  revival and 5-qubit fidelity curve
  (`results/quantum/correlated_nonmarkov_qec.json`);
- Quantum WP3 coherent two-bath thermal bridge with heat currents, entropy
  production and steady-state coherence (`results/quantum/thermal_bridge.json`);
- Quantum formal theorems (`docs/QUANTUM_THEOREMS.md`): exact closed-form
  code-capacity failure polynomials, exact quadratic circuit-level law
  (`c2 = 43867/225` base, `529292/225` with idle noise), general probe-state
  spanning/tomography proposition, collective telegraph CPTP/fidelity theorem
  and incoherent pinching budget proposition;
- Quantum WP6: local Quantum tab and `/api/quantum/summary`,
  `/api/quantum/artifact/<name>` endpoints in the desktop lab (16 artifacts,
  46 checks);
- Desktop application shell (`python -m stochforge.lab desktop`): starts a
  loopback-only local server and opens a dedicated Chrome/Edge app window with
  a local profile; close the window to stop the server. Launchers:
  `start_lab.cmd`, `StochForge.cmd`,
  `StochForge.pyw`.
- **Experiment Studio** for creating rather than only viewing:
  - multi-step experiment pipelines saved as named workspaces in
    `results/lab/workspaces/`;
  - built-in templates for sweeps, blind cycle, Fokker-Planck, Ising/Mpemba,
    Project B r=4, custom CTMC and comparisons;
  - JSON experiment editor, run persistence, and standalone Python script
    export;
  - network builder from directed rates or reversible energies;
  - custom CTMC generator editor;
  - system comparison endpoint and UI integration.
- **Currents & DTMC / Observables Lab**:
  - arbitrary current increment matrices (edge, weighted edges, full matrix) on
    platform presets or custom CTMC generators;
  - long/finite-time cumulants, TUR bounds/ratios, SCGF and large-deviation
    rate function plots;
  - first-passage statistics, absorption probabilities and distribution;
  - arbitrary discrete-time Markov chain (DTMC) analysis with EPR, current
    cumulants, DTMC TUR, SCGF, rate function and spectral gap;
  - new studio steps/templates for currents, first passage and DTMC.
- **Open r=4 problem workbench**:
  - Proposition B4p: one arbitrary-rank spectral atom gives `K=(a a^T)⊗Σ`,
    CP for `r<=4` by Diananda + Kronecker factorization;
  - Proposition B4q: any decomposition into entrywise-nonnegative PSD atoms
    gives a sum of CP matrices, hence CP for `r<=4`;
  - Proposition B4r: exact rational counterexample to the
    decomposition-independent strengthening of B4o
    (`tr(N1 S1)+tr(N2 S2) = -143/100 < 0` while K is CP by B4m);
    Conjecture B4o is corrected to its decomposition-free form;
  - Proposition B4s: block-Diananda sufficient condition (N>=0 and D_P(a)
    PSD for all a>=0); Corollary B4s.1 gives an explicit good decomposition
    for C8;
  - Proposition B4t: block-Diananda decomposition fails in general; exact
    rational dual certificate X in K* ∩ NN_8 with min entry 4047/12500000
    and <C0,X> = -4814275623986347/1250000000000000 < 0 relative to the
    zero-padded Horn matrix C0;
  - Proposition B4u: exact rational four-port counterexample refutes B4o
    (`<C0,K> = -93/2000 < 0`) and gives a valid 8-state phase-type
    realization; full converse fails at r=4;
  - Proposition B4v: exact rational three-port counterexample
    (`<C0,K> = -7/250 < 0`, valid 6-state phase-type realization);
    full converse fails at r=3, minimal threshold in {2,3};
  - Proposition B4x: at r=2 any two arbitrary-rank PSD spectral atoms at
    two rates satisfy the multi-time CP condition (4x4 doubly nonnegative
    reduction), so any r=2 counterexample needs at least three rates;
  - Proposition B4y: at r=2, if every sign-indefinite spectral atom is
    faster than every strictly positive-offdiag atom, the moment matrix is
    CP (allocation into two-rate pairs covered by B4x); hence any r=2
    counterexample must interleave positive slow - negative intermediate -
    positive fast;
  - Proposition B4z: exact rational two-port counterexample refutes
    Conjecture B4w: w0=(3710,160), w1=(3098,-1456), w2=(2317,3787),
    M(t)=exp(-t)S0+exp(-2t)S1+exp(-3t)S2, four test measures at s_i=i ln(3/2),
    min entry K = 159939584/19683 > 0, copositive C_D gives
    <C_D,K> = -3627109816/59049 < 0; minimal port count for automatic
    multi-time CP moment condition is exactly 2;
  - exact verifier `verify_r2_counterexample()` and API
    `GET /api/r4/counterexample_r2`; embedded certificate in lab data;
  - corrected random-CM scan and interleaved searches recorded as history;
  - B4u.1 minimality and lower-port witness-filtering fixes included;
  - cycle copositive witnesses C_n=J_n-2A(C_n) added to `r4_lab.py`;
  - `r4_lab.py`: dense `M(t)>=0` verification, all principal 5x5 Horn
    functionals, cycle copositive witnesses `C_n`, explicit spectral-model
    JSON analysis, structured 3+-mode search, CM log-convexity checker,
    explicit test-value evaluation, and exact rational verification of the
    B4u four-port certificate; APIs `/api/r4/analyze`,
    `/api/r4/scan_spectral`, `/api/r4/evaluate_values`,
    `/api/r4/counterexample` and UI panel in **Open problem r=4**;
  - Corollary B4u.1: the four-port counterexample is minimal (2 atoms,
    2 test measures, sign-indefinite atom necessary);
  - optional lower-port SDP evidence script
    `examples/project_b_low_port_sdp_search.py`: all 217 labeled maximal
    triangle-free graph witnesses on 6 vertices + Horn pads for r=2,3,
    expanded to r=2,m=4,5 and r=3,m=3; all optima positive
    (best_overall ≈ 1.01e-4), no lower-port counterexample.
- Universal stochastic-thermodynamics platform, fully local:
  - model catalog covering CTMC networks, Project A's blind-cycle hidden Markov
    model, overdamped Fokker-Planck double wells and Ising/Glauber spin chains;
  - unified diagnostics: entropy production, activity, stationary state,
    spectral gap, edge currents, MTUR/current bounds, exact semi-Markov
    observed KL, observation/lumpability checks, relaxation curves and Mpemba
    crossing detection;
  - one-parameter sweeps and arbitrary custom CTMC generator evaluation;
  - method toolbox catalog linking the `stochforge` modules.
- Project B module retained: model presets, kernel plots, exact Loewner
  certificates, Horn/B4i diagnostics, finite-affinity ring sweep, custom
  `Q,V,R` editor, theorem ledger, Lean audit, run save/download and r=4
  multi-mode scan.
- Local-first auto-updater:
  - checks the latest GitHub release or a local JSON manifest;
  - update banner and **Updates** tab with release notes and assets;
  - optional auto-check on launch and optional automatic asset download;
  - SHA-256 verification from release digests or `SHA256SUMS.txt`;
  - downloads staged under `results/lab/updates/downloads/` without silently
    replacing the running package.
- No telemetry, no external CDN, no cloud backend. Plotly JS is served
  locally; updates work offline with a local manifest or `file://` URL.
- Portable bundle includes embedded Project B artifacts and the universal
  platform UI; wheel includes the lab web UI, data and `platform.py`.

## Usage

```powershell
python -m stochforge.lab serve --port 8765
python -m stochforge.lab update status
python -m stochforge.lab update check
python -m stochforge.lab update download
```

In the UI open the **Platform** tab for the universal workspace, or the
**Project B** tabs for phase-type analysis and the open r=4 problem.
"""


def _portable_readme(version: str, tag: str) -> str:
    return f"""# StochForge v{version}

Portable local desktop research environment for stochastic thermodynamics
(CTMC networks, hidden Markov / Project A blind cycle, Fokker-Planck
relaxation, Ising/Glauber spin chains), with an Experiment Studio, custom
network builder, Project B phase-type module and local-first auto-updates.

Requires Python 3.10+ with the packages listed in `requirements.txt` (numpy,
scipy, sympy, plotly, matplotlib, numba, networkx) and an installed
Chrome/Edge for the desktop window (or a system browser fallback).

## Run (desktop)

Windows: double-click `start_lab.cmd`, `start_lab.ps1`, or
`StochForge.pyw`. The launcher starts a loopback-only local
server and opens a native-looking application window with a dedicated local
profile.

```powershell
python -m stochforge.lab desktop
# optional server-only mode: python -m stochforge.lab serve --port 8765
```

Use the **Platform** tab for the universal workspace, **Experiment Studio**
for pipelines/workspaces/network building/script export, and the **Project B**
tabs for phase-type kernels, exact Loewner certificates, theorem ledger and
the open r=4 scan. Everything runs locally; no telemetry or external CDN.

## Updates

The lab checks updates only locally unless auto-check is enabled in the
**Updates** tab. The default feed is the public GitHub release API; an
offline manifest path or `file://` URL can be configured instead:

```powershell
python -m stochforge.lab update check
python -m stochforge.lab update download
python -m stochforge.lab update config --auto-check on --auto-download off
```

Downloaded release assets are staged in `results/lab/updates/downloads/` and
checksum-verified when a digest or `SHA256SUMS.txt` is published. The running
installation is never modified silently.

Release: https://github.com/{REPO}/releases/tag/{tag}
"""


def _launcher_cmd(version: str) -> str:
    return (
        "@echo off\r\n"
        "setlocal\r\n"
        "cd /d \"%~dp0\"\r\n"
        "set PYTHONPATH=%~dp0\r\n"
        "set PORT=0\r\n"
        "if not \"%~1\"==\"\" set PORT=%~1\r\n"
        f"echo StochForge v{version}\r\n"
        "echo Opening desktop window (close it to stop the local server)...\r\n"
        "python -m stochforge.lab desktop --host 127.0.0.1 --port %PORT%\r\n"
    ).encode("utf-8")


def _launcher_ps1(version: str) -> str:
    return (
        "param([int]$Port = 0)\n"
        "$ErrorActionPreference = 'Stop'\n"
        "Set-Location -LiteralPath $PSScriptRoot\n"
        "$env:PYTHONPATH = $PSScriptRoot\n"
        f"Write-Host 'StochForge v{version}'\n"
        "Write-Host 'Opening desktop window (close it to stop the local server)...'\n"
        "python -m stochforge.lab desktop --host 127.0.0.1 --port $Port\n"
    ).encode("utf-8")


def _pyw_launcher() -> str:
    return (
        "\"\"\"Double-click desktop launcher for the StochForge.\"\"\"\n"
        "import sys\n"
        "from pathlib import Path\n\n"
        "root = Path(__file__).resolve().parent\n"
        "if str(root) not in sys.path:\n"
        "    sys.path.insert(0, str(root))\n\n"
        "from stochforge.lab.desktop import run_desktop\n\n"
        "if __name__ == \"__main__\":\n"
        "    raise SystemExit(run_desktop())\n"
    ).encode("utf-8")


def _iter_package_files() -> list[Path]:
    files: list[Path] = []
    for path in sorted((ROOT / "stochforge").rglob("*")):
        if not path.is_file():
            continue
        if "__pycache__" in path.parts or path.suffix in (".pyc", ".pyo"):
            continue
        files.append(path)
    return files


def build_portable_zip(version: str, output: Path) -> Path:
    tag = f"v{version}"
    archive = output / f"stochforge-lab-{version}.zip"
    entries: list[tuple[str, bytes]] = []
    for path in _iter_package_files():
        entries.append((path.relative_to(ROOT).as_posix(), path.read_bytes()))
    for directory in ("results/project_b",):
        for path in sorted((ROOT / directory).glob("*.json")):
            entries.append((path.relative_to(ROOT).as_posix(), path.read_bytes()))
    summary = ROOT / "results" / "verification" / "summary.json"
    if summary.exists():
        entries.append(("results/verification/summary.json", summary.read_bytes()))
    for name in ("LICENSE", "requirements.txt"):
        path = ROOT / name
        if path.exists():
            entries.append((name, path.read_bytes()))
    entries.extend(
        [
            ("README_LAB.md", _portable_readme(version, tag).encode("utf-8")),
            ("VERSION", (version + "\n").encode("utf-8")),
            (
                "release_info.json",
                json.dumps(
                    {
                        "version": version,
                        "tag": tag,
                        "release_url": f"https://github.com/{REPO}/releases/tag/{tag}",
                        "feed_url": FEED_URL,
                        "built_at": time.time(),
                    },
                    indent=2,
                ).encode("utf-8"),
            ),
            ("start_lab.cmd", _launcher_cmd(version)),
            ("StochForge.cmd", _launcher_cmd(version)),
            ("start_lab.ps1", _launcher_ps1(version)),
            ("StochForge.pyw", _pyw_launcher()),
        ]
    )
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for arcname, data in entries:
            zf.writestr(arcname, data)
    return archive


def build_wheel(output: Path) -> Path | None:
    try:
        result = subprocess.run(
            [
                sys.executable,
                "-m",
                "pip",
                "wheel",
                str(ROOT),
                "--no-deps",
                "--no-build-isolation",
                "-w",
                str(output),
            ],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
    except Exception as exc:  # pragma: no cover
        print(f"warning: wheel build failed: {exc}", file=sys.stderr)
        return None
    finally:
        for extra in (ROOT / "build", ROOT / "stochforge.egg-info"):
            if extra.exists():
                shutil.rmtree(extra, ignore_errors=True)
    if result.returncode != 0:
        print("warning: wheel build failed:", result.stderr[-1000:], file=sys.stderr)
        return None
    wheels = sorted(output.glob("stochforge-*.whl"))
    return wheels[-1] if wheels else None


def build_release(output: Path | None = None, *, skip_wheel: bool = False) -> dict:
    version = _version()
    tag = f"v{version}"
    out = output or (ROOT / "dist")
    out.mkdir(parents=True, exist_ok=True)
    notes = _release_notes(version)
    zip_path = build_portable_zip(version, out)
    wheel_path = None if skip_wheel else build_wheel(out)

    assets = []
    for path in (zip_path, wheel_path):
        if path is None:
            continue
        assets.append(
            {
                "name": path.name,
                "url": f"https://github.com/{REPO}/releases/download/{tag}/{path.name}",
                "size": path.stat().st_size,
                "sha256": _sha256(path),
            }
        )
    manifest = {
        "version": version,
        "tag": tag,
        "name": f"StochForge v{version}",
        "notes": notes,
        "release_url": f"https://github.com/{REPO}/releases/tag/{tag}",
        "feed_url": FEED_URL,
        "published_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "assets": assets,
    }
    manifest_path = out / "update_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    notes_path = out / "RELEASE_NOTES.md"
    notes_path.write_text(notes, encoding="utf-8")
    checksum_lines = []
    for path in [zip_path, wheel_path, manifest_path]:
        if path is not None:
            checksum_lines.append(f"{_sha256(path)}  {path.name}")
    sums_path = out / "SHA256SUMS.txt"
    sums_path.write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")
    return {
        "version": version,
        "tag": tag,
        "output": str(out),
        "portable_zip": str(zip_path),
        "wheel": str(wheel_path) if wheel_path else None,
        "manifest": str(manifest_path),
        "checksums": str(sums_path),
        "notes": str(notes_path),
        "assets": assets,
    }


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Build local lab release assets")
    parser.add_argument("--output", default=str(ROOT / "dist"))
    parser.add_argument("--skip-wheel", action="store_true")
    args = parser.parse_args(argv)
    result = build_release(Path(args.output), skip_wheel=args.skip_wheel)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

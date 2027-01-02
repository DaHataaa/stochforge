"""Run the local StochForge quantum toolkit benchmark suite.

Writes ``results/quantum/quantum_benchmark.json`` and prints a compact summary.
The suite is fully local: it uses the dense simulator in ``stochforge.quantum``
and optionally Qiskit/Qiskit-Aer for interoperability checks when installed.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum import run_all
OUT = ROOT / "results" / "quantum" / "quantum_benchmark.json"


def main() -> None:
    payload = run_all(write_path=OUT)
    print(json.dumps({
        "output": str(OUT),
        "qiskit": payload["qiskit"],
        "channels": len(payload["channels"]),
        "bell_cases": len(payload["bell"]),
        "qec_cases": len(payload["qec_repetition3"]),
        "thermal_fidelity_to_gibbs": payload["thermal_model"]["steady_fidelity_to_gibbs"],
        "five_qubit_code_dimension": payload["five_qubit_code"]["code_dimension"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

"""WP2: logical channel tomography atlas for small quantum error-correcting codes.

Writes ``results/quantum/qec_benchmarks.json``.  For each single-qubit noise
channel the code sees the independent tensor power, an ideal recovery, and the
resulting logical entanglement fidelity.  Pauli rows are cross-checked against
the exact logical Pauli-error tables.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import qec_noise_atlas

OUT = ROOT / "results" / "quantum" / "qec_benchmarks.json"


def main() -> None:
    payload = qec_noise_atlas()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    five = payload["five_qubit"]
    rep = payload["repetition3"]
    print(json.dumps({
        "output": str(OUT),
        "five_qubit_rows": len(five),
        "repetition3_rows": len(rep),
        "all_pauli_rows_consistent": payload["all_pauli_rows_consistent"],
        "all_repetition_rows_consistent": payload["all_repetition_rows_consistent"],
        "five_qubit_depolarizing_0.01": next(
            r["logical_entanglement_fidelity"] for r in five
            if r["noise"] == "depolarizing" and r["param"] == 0.01
        ),
        "five_qubit_amplitude_damping_0.1": next(
            r["logical_entanglement_fidelity"] for r in five
            if r["noise"] == "amplitude_damping" and r["param"] == 0.1
        ),
        "repetition3_bit_flip_0.05": next(
            r["logical_entanglement_fidelity"] for r in rep
            if r["noise"] == "bit_flip" and r["param"] == 0.05
        ),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

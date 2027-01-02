"""Deterministic Qiskit/Qiskit-Aer cross-validation bank.

Writes ``results/quantum/qiskit_crosscheck.json``.  Statevectors for fixed
circuits and noisy density matrices for single-qubit Kraus channels are
compared against Qiskit's quantum_info implementation.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.validation import qiskit_crosscheck

OUT = ROOT / "results" / "quantum" / "qiskit_crosscheck.json"


def main() -> None:
    payload = qiskit_crosscheck()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(OUT), "available": payload["available"], "all_ok": payload["all_ok"], "statevector_circuits": len(payload["statevector_circuits"]), "noisy_channels": len(payload["noisy_channels"])}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

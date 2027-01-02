"""WP3: quantum thermodynamic diagnostics benchmark.

Writes ``results/quantum/thermo_benchmarks.json`` with finite-time
observed/hidden entropy budgets (nats), visibility, Gibbs-sampler convergence
and population/GNS detailed-balance diagnostics.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import quantum_thermo_benchmark

OUT = ROOT / "results" / "quantum" / "thermo_benchmarks.json"


def main() -> None:
    payload = quantum_thermo_benchmark()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    q = payload["thermal_qubit"]
    c = payload["thermal_chain_3level"]
    print(json.dumps({
        "output": str(OUT),
        "checks": payload["checks"],
        "qubit_diagonal_visibility_t2": q["diagonal_excited"]["records"][3]["visibility"],
        "qubit_coherent_visibility_t2": q["coherent"]["records"][3]["visibility"],
        "chain_pure_coherent_visibility_t2": c["pure_coherent"]["records"][3]["visibility"],
        "chain_gibbs_fidelity_t4": c["pure_coherent"]["gibbs_fidelities"][-1],
        "qubit_gns_defect": payload["detailed_balance_controls"]["thermal_qubit"]["gns_detailed_balance"]["gns_defect_abs"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

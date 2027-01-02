"""WP2: circuit-level depolarizing noise benchmark for the distance-3 surface code.

Writes ``results/quantum/circuit_level_surface_code.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import circuit_level_surface_code_benchmark

OUT = ROOT / "results" / "quantum" / "circuit_level_surface_code.json"


def main() -> None:
    payload = circuit_level_surface_code_benchmark()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "checks_status": payload["checks_status"],
        "fault_counts": payload["fault_counts"],
        "single_fault_stats": payload["single_fault_stats"],
        "rows": [
            {
                "p": row["p"],
                "logical_error_rate": row["logical_error_rate"],
                "logical_error_count": row["logical_error_count"],
                "undecoded_syndrome_fraction": row["undecoded_syndrome_fraction"],
            }
            for row in payload["rows"]
        ],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

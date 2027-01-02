"""WP2: circuit-level surface-code benchmark with per-layer idle noise.

Writes ``results/quantum/circuit_level_idle.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import circuit_level_idle_surface_code_benchmark

OUT = ROOT / "results" / "quantum" / "circuit_level_idle.json"


def main() -> None:
    payload = circuit_level_idle_surface_code_benchmark()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "checks": payload["checks"],
        "rows": payload["rows"],
        "single_fault_stats": {
            key: value for key, value in payload["single_fault_stats"].items()
        },
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

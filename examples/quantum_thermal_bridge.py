"""WP3: coherently coupled two-bath three-level thermal bridge benchmark.

Writes ``results/quantum/thermal_bridge.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import thermal_bridge_benchmark

OUT = ROOT / "results" / "quantum" / "thermal_bridge.json"


def main() -> None:
    payload = thermal_bridge_benchmark()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "checks": payload["checks"],
        "rows": payload["rows"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

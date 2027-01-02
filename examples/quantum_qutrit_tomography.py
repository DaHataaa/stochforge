"""WP4: finite-shot qutrit process tomography with CPTP projection.

Writes ``results/quantum/qutrit_tomography.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import qutrit_tomography_benchmark

OUT = ROOT / "results" / "quantum" / "qutrit_tomography.json"


def main() -> None:
    payload = qutrit_tomography_benchmark()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "checks": payload["checks"],
        "depolarizing_rows": payload["channels"]["depolarizing_0.2_3"]["shots"],
        "identity_rows": payload["channels"]["identity_3"]["shots"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

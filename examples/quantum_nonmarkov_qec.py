"""WP2: non-Markovian telegraph dephasing and QEC logical-fidelity revivals.

Writes ``results/quantum/nonmarkov_qec.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import nonmarkovian_telegraph_qec_benchmark

OUT = ROOT / "results" / "quantum" / "nonmarkov_qec.json"


def main() -> None:
    payload = nonmarkovian_telegraph_qec_benchmark()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "checks": payload["checks"],
        "cp_divisible": payload["cp_divisible"],
        "blp_measure": payload["blp"]["blp_measure"],
        "key_points": payload["key_points"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

"""WP4: finite-shot qubit process tomography robustness and CPTP projection.

Writes ``results/quantum/tomography_robustness.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.benchmarks import tomography_robustness_benchmark

OUT = ROOT / "results" / "quantum" / "tomography_robustness.json"


def main() -> None:
    payload = tomography_robustness_benchmark()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    dep = payload["channels"]["depolarizing_0.05"]["shots"]
    ad = payload["channels"]["amplitude_damping_0.2"]["shots"]
    print(json.dumps({
        "output": str(OUT),
        "checks": payload["checks"],
        "depolarizing_0.05_fidelity_by_shots": {
            str(row["shots"]): row["mean_process_fidelity"] for row in dep
        },
        "amplitude_damping_0.2_fidelity_by_shots": {
            str(row["shots"]): row["mean_process_fidelity"] for row in ad
        },
        "depolarizing_0.05_mean_trace_distance_by_shots": {
            str(row["shots"]): row["mean_choi_trace_distance"] for row in dep
        },
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

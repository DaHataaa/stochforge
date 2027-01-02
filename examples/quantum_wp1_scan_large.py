"""WP1: extended projected-kernel CP moment scan (dims 2-5, 3000 trials).

Writes ``results/quantum/process_moment_scan_large.json``.  This is a broader
finite numerical search than the pilot scan, with a different time grid and a
larger witness bank (including the exact B4z witness).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.process import run_projected_kernel_scan

OUT = ROOT / "results" / "quantum" / "process_moment_scan_large.json"


def main() -> None:
    payload = run_projected_kernel_scan(
        n_trials=3000,
        dims=(2, 3, 4, 5),
        times=(0.25, 1.0, 2.25, 4.0),
        seed=2028,
        n_witnesses=200,
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "n_trials": payload["n_trials"],
        "stats": payload["stats"],
        "best": payload["best"],
        "hypothesis_H1a_found": payload["hypothesis_H1a_found"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

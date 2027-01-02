"""WP1: scan projected quantum kernels for a multi-time CP moment witness.

Writes ``results/quantum/process_moment_scan.json``.  This is a discovery scan
over random 2-4 level Lindblad generators with two orthogonal rank-1 ports
(and non-orthogonal POVM effects in half of the trials).  A negative copositive
witness would be a candidate quantum hidden-memory obstruction; nonnegative
results are recorded as finite evidence, not as a theorem.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.process import run_projected_kernel_scan

OUT = ROOT / "results" / "quantum" / "process_moment_scan.json"


def main() -> None:
    payload = run_projected_kernel_scan(n_trials=1000, seed=2027, n_witnesses=120)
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

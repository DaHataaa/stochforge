"""WP1: vectorized large-witness-bank projected-kernel scan.

Writes ``results/quantum/process_moment_scan_bigbank.json``: 1000 trials on
dimensions 2-4 with 3000 random triangle-free witnesses (plus Horn pads and
the exact B4z witness).  The vectorized batch evaluator makes the large
witness bank practical (einsum over all DN moment matrices and witnesses).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.process import run_projected_kernel_scan_batch

OUT = ROOT / "results" / "quantum" / "process_moment_scan_bigbank.json"


def main() -> None:
    payload = run_projected_kernel_scan_batch(
        n_trials=1000,
        dims=(2, 3, 4),
        times=(0.5, 1.5, 2.5, 3.5),
        seed=2027,
        n_witnesses=3000,
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "n_trials": payload["n_trials"],
        "n_witnesses": payload["n_witnesses"],
        "stats": payload["stats"],
        "best": payload["best"],
        "hypothesis_H1a_found": payload["hypothesis_H1a_found"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

"""WP1: dim-2 differential-evolution refinement around pilot trial 777.

Writes ``results/quantum/process_moment_optimize_dim2.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.optimize import optimize_h1a_dim2

OUT = ROOT / "results" / "quantum" / "process_moment_optimize_dim2.json"


def main() -> None:
    payload = optimize_h1a_dim2(
        n_restarts=6,
        maxiter=45,
        popsize=10,
        seed=2027,
        n_witnesses=120,
        penalty=500.0,
        local_radius=1.0,
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "found_negative_feasible_witness": payload["found_negative_feasible_witness"],
        "base_witness_value": payload["base_witness_value"],
        "best_feasible": payload["best_feasible"],
        "best_overall": payload["best_overall"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

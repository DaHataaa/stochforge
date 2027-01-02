"""WP1: derivative-free optimization search for a negative moment witness.

Writes ``results/quantum/process_moment_optimize.json``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stochforge.quantum.optimize import optimize_h1a_witness

OUT = ROOT / "results" / "quantum" / "process_moment_optimize.json"


def main() -> None:
    payload = optimize_h1a_witness(
        n_restarts=10,
        maxiter=50,
        popsize=8,
        seed=2027,
        n_witnesses=80,
        penalty=200.0,
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "output": str(OUT),
        "found_negative_feasible_witness": payload["found_negative_feasible_witness"],
        "best_feasible": payload["best_feasible"],
        "best_overall": payload["best_overall"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

"""Demo: classification of strong Mpemba quenches on connected graphs n=4."""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from stochforge.classification import classify_graph_atlas


def main() -> None:
    summary = classify_graph_atlas(
        n=4, n_energy_samples=8, seed=0, max_graphs=6, min_gap_ratio=3.0, n_grid=600
    )
    print("Graph atlas classification (n=4, 8 energy samples per graph):")
    print(f"  graphs scanned        = {summary['n_graphs']}")
    print(f"  protocols checked     = {summary['n_checked']}")
    print(f"  strong Mpemba found   = {summary['n_found']}")
    print(f"  hits per graph        = {summary['per_graph_hits'].tolist()}")
    for ex in summary["examples"][:3]:
        r = ex["result"]
        print(
            f"  graph #{ex['graph_index']}: kind={ex['kind']}, T_hot={ex['T_hot']:.4f}, "
            f"T_cold={ex['T_cold']:.4f}, t*={r.crossing_time:.4g}, "
            f"suppressed hot={r.suppressed_modes_hot}"
        )


if __name__ == "__main__":
    main()

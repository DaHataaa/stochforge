"""Exact rational counterexample to Conjecture B4t (block-Diananda decomposition).

Conjecture B4t claimed that every copositive C of order 4(m+1) admits
C = P + N with N >= 0 entrywise and D_P(a) PSD for all a >= 0.  We refute it
at order 8 (m=1, r=4) with an exact rational dual certificate X in K* ∩ NN:

    X = sum_k (a_k ⊗ z_k)(a_k ⊗ z_k)^T,  a_k = (1, r_k) >= 0,

so X belongs to the dual cone K* and is entrywise nonnegative, but
X is not completely positive: for C0 = zero-padded 5x5 Horn matrix on the
first five indices (copositive), one has <C0, X> < 0 exactly.  If C0 = P + N
were a block-Diananda decomposition, <C0, X> = <P, X> + <N, X> >= 0, a
contradiction.

This refutes B4t, not the corrected decomposition-free B4o: the vectors a_k
are not a CM test-value sequence and the corresponding M(t) is not entrywise
nonnegative, so X is not a valid spectral moment matrix.

Writes ``results/project_b/b4t_counterexample.json``.
"""

from __future__ import annotations

import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "project_b" / "b4t_counterexample.json"


def build_certificate():
    z0 = [F("-1.5815"), F("-0.0557"), F("-0.0700"), F("-0.8483")]
    z1 = [F("1.3163"), F("1.7341"), F("0.6172"), F("-0.5636")]
    z2 = [F("0.4802"), F("-0.7463"), F("-1.9187"), F("-1.2467")]
    r = [F("1.1438"), F("0"), F("0.1341")]
    zs = [z0, z1, z2]
    cols = [zs[k] + [r[k] * x for x in zs[k]] for k in range(3)]
    W = [[cols[k][i] for k in range(3)] for i in range(8)]
    X = [[sum(W[i][k] * W[j][k] for k in range(3)) for j in range(8)] for i in range(8)]
    min_entry = min(x for row in X for x in row)
    assert min_entry > 0
    # Exact Horn 5x5 matrix.
    H = [
        [F(1), F(-1), F(1), F(1), F(-1)],
        [F(-1), F(1), F(-1), F(1), F(1)],
        [F(1), F(-1), F(1), F(-1), F(1)],
        [F(1), F(1), F(-1), F(1), F(-1)],
        [F(-1), F(1), F(1), F(-1), F(1)],
    ]
    inner = sum(H[i][j] * X[i][j] for i in range(5) for j in range(5))
    trace = sum(X[i][i] for i in range(8))
    assert inner < 0
    return {
        "z": [[str(x) for x in zk] for zk in zs],
        "r": [str(x) for x in r],
        "W": [[str(x) for x in row] for row in W],
        "X": [[str(x) for x in row] for row in X],
        "min_entry_X": str(min_entry),
        "trace_X": str(trace),
        "horn_inner": str(inner),
        "horn_inner_normalized": str(inner / trace),
        "C0": "zero-padded 5x5 Horn matrix on indices 0..4 (copositive)",
        "conclusion": (
            "C0 is copositive but cannot admit C0=P+N with N>=0 and D_P(a) PSD "
            "for all a>=0, because <C0,X><0 while <P,X>+<N,X>>=0. "
            "B4t is false; the corrected decomposition-free B4o is not refuted "
            "because X is not a valid CM-spectral moment matrix."
        ),
    }


def main():
    payload = build_certificate()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

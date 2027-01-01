"""Theorem ledger exposed by StochForge."""

from __future__ import annotations

THEOREM_LEDGER = [
    {"id": "B1", "kind": "Theorem", "title": "General symmetric-tilt Loewner obstruction", "status": "proved", "certified": "paper"},
    {"id": "B1b", "kind": "Theorem", "title": "Boundary-support version", "status": "proved", "certified": "paper"},
    {"id": "B1c", "kind": "Theorem", "title": "Support-general version", "status": "proved", "certified": "paper"},
    {"id": "B1d", "kind": "Theorem", "title": "Complete-positivity obstruction at t=0", "status": "proved", "certified": "paper"},
    {"id": "B1e", "kind": "Theorem", "title": "Completely positive multi-time moment obstruction", "status": "proved", "certified": "paper"},
    {"id": "B1f", "kind": "Corollary", "title": "Pointwise complete positivity at all times", "status": "proved", "certified": "paper"},
    {"id": "B2", "kind": "Corollary", "title": "Uniform gap from a finite certificate", "status": "proved", "certified": "paper"},
    {"id": "B3", "kind": "Corollary", "title": "Scalar diagonal test", "status": "proved", "certified": "paper+Lean"},
    {"id": "B4", "kind": "Proposition", "title": "One-port sharpness", "status": "proved", "certified": "paper"},
    {"id": "B4b", "kind": "Theorem", "title": "Multi-port sharpness for diagonal hidden blocks", "status": "proved", "certified": "paper"},
    {"id": "B4c", "kind": "Proposition", "title": "Non-diagonal tight lift beyond diagonal class", "status": "proved", "certified": "paper"},
    {"id": "B4d", "kind": "Theorem", "title": "Failure of the full converse for five ports", "status": "proved", "certified": "paper+Lean"},
    {"id": "B4e", "kind": "Theorem", "title": "Explicit five-port gap bound", "status": "proved", "certified": "paper+Lean"},
    {"id": "B4f", "kind": "Theorem", "title": "All-time complete-positivity counterexample", "status": "proved", "certified": "paper"},
    {"id": "B4g", "kind": "Theorem", "title": "Explicit all-time gap", "status": "proved", "certified": "paper"},
    {"id": "B4h", "kind": "Theorem", "title": "Multi-time CP beyond all-time pointwise CP", "status": "proved", "certified": "paper+Lean"},
    {"id": "B4i", "kind": "Theorem", "title": "Quantitative complete-positivity moment obstruction", "status": "proved", "certified": "paper"},
    {"id": "B4j", "kind": "Theorem", "title": "Stability of the CP moment bound", "status": "proved", "certified": "paper"},
    {"id": "B4k", "kind": "Corollary", "title": "Hidden dissipation at zero observed entropy production", "status": "proved", "certified": "paper"},
    {"id": "B4l", "kind": "Corollary", "title": "Failure of the converse for every port count r>=5", "status": "proved", "certified": "paper"},
    {"id": "B4m", "kind": "Proposition", "title": "Two rank-one spectral atoms always pass CP tests", "status": "proved", "certified": "paper+Lean-special-case"},
    {"id": "B4n", "kind": "Proposition", "title": "Diananda reduction for four ports", "status": "proved", "certified": "paper"},
    {"id": "B4o", "kind": "Conjecture", "title": "Diananda positivity / threshold r=4 (refuted by B4u)", "status": "refuted", "certified": "by B4u"},
    {"id": "B4u", "kind": "Proposition", "title": "Exact rational four-port counterexample; threshold <= 4", "status": "proved", "certified": "paper+exact rational+phase-type"},
    {"id": "B4u.1", "kind": "Corollary", "title": "Four-port counterexample is minimal: 2 atoms, 2 test measures, sign-indefinite atom", "status": "proved", "certified": "paper"},
    {"id": "B4v", "kind": "Proposition", "title": "Exact rational three-port counterexample; threshold in {2,3}", "status": "proved", "certified": "paper+exact rational+phase-type"},
    {"id": "B4w", "kind": "Conjecture", "title": "Two-port automaticity (refuted by B4z)", "status": "refuted", "certified": "by B4z"},
    {"id": "B4z", "kind": "Proposition", "title": "Exact rational two-port counterexample; B4w refuted; minimal threshold 2", "status": "proved", "certified": "paper+exact rational"},
    {"id": "B4x", "kind": "Proposition", "title": "Two arbitrary-rank PSD spectral atoms at two ports always pass CP tests", "status": "proved", "certified": "paper"},
    {"id": "B4y", "kind": "Proposition", "title": "Rate-ordered sign principle at two ports: if every sign-indefinite atom is faster than every positive atom, K is CP", "status": "proved", "certified": "paper"},
    {"id": "B4p", "kind": "Proposition", "title": "One arbitrary-rank spectral atom passes CP tests", "status": "proved", "certified": "paper"},
    {"id": "B4q", "kind": "Proposition", "title": "Entrywise nonnegative atomic decompositions pass CP tests", "status": "proved", "certified": "paper"},
    {"id": "B4r", "kind": "Proposition", "title": "Decomposition-independent Diananda positivity is false", "status": "proved", "certified": "paper+exact rational"},
    {"id": "B4s", "kind": "Proposition", "title": "Block-Diananda sufficient condition for corrected B4o", "status": "proved", "certified": "paper"},
    {"id": "B4t", "kind": "Proposition", "title": "Block-Diananda decomposition fails in general (exact rational dual certificate)", "status": "proved", "certified": "paper+exact rational"},
    {"id": "B5", "kind": "Theorem", "title": "Uniform gap on a parameter neighborhood", "status": "proved", "certified": "paper"},
    {"id": "B7", "kind": "Theorem", "title": "Entire canonical family Hankel minor", "status": "proved", "certified": "paper"},
    {"id": "B9", "kind": "Theorem", "title": "Explicit default dimension-free bound", "status": "proved", "certified": "paper"},
    {"id": "B11", "kind": "Theorem", "title": "Explicit non-default two-port bound", "status": "proved", "certified": "paper"},
]


def list_theorems() -> list[dict]:
    return list(THEOREM_LEDGER)

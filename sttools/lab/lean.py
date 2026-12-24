"""Local Lean audit summary for the Project B Research Lab."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def lean_status() -> dict:
    summary_path = ROOT / "results" / "verification" / "summary.json"
    summary = {}
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
        except Exception:
            summary = {}
    lean = summary.get("lean", {}) if isinstance(summary, dict) else {}
    lean_sources = list((ROOT / "lean").glob("*.lean")) + list(
        (ROOT / "lean_l2" / "LeanL2").glob("*.lean")
    )
    bad = [
        str(p.relative_to(ROOT))
        for p in lean_sources
        if ("sorry" in p.read_text(encoding="utf-8") or "admit" in p.read_text(encoding="utf-8"))
    ]
    return {
        "summary_available": bool(lean),
        "lean_found": bool(lean.get("lean_found", False)),
        "lean_l1": lean.get("lean_l1"),
        "lean_l2_l3_build": lean.get("lean_l2_l3_build"),
        "axioms_checked": lean.get("axioms_checked"),
        "axioms": lean.get("axioms"),
        "lean_sources_checked": len(lean_sources),
        "forbidden_sorry_or_admit": bad,
        "project_b_lean_file": (ROOT / "lean_l2" / "LeanL2" / "ProjectB.lean").exists(),
    }

"""Local artifact storage for Project B Research Lab runs."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
RUNS_DIR = ROOT / "results" / "lab" / "runs"


def _slug(text: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", text.strip())[:60].strip("_")
    return s or "run"


def save_run(
    kind: str,
    payload: dict[str, Any],
    name: str | None = None,
    directory: Path | None = None,
) -> str:
    """Persist a run locally and return the relative/absolute path string."""
    base = directory if directory is not None else RUNS_DIR
    base.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    suffix = _slug(name or kind)
    path = base / f"{stamp}_{suffix}.json"
    counter = 1
    while path.exists():
        path = base / f"{stamp}_{suffix}_{counter}.json"
        counter += 1
    record = {
        "kind": kind,
        "name": name or kind,
        "saved_at": time.time(),
        "payload": payload,
    }
    path.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return str(path)


def list_runs(limit: int = 50, directory: Path | None = None) -> list[dict[str, Any]]:
    base = directory if directory is not None else RUNS_DIR
    if not base.exists():
        return []
    files = sorted(base.glob("*.json"), key=lambda p: p.stat().st_mtime, reverse=True)
    out = []
    for path in files[: int(limit)]:
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            out.append(
                {
                    "file": path.name,
                    "path": str(path),
                    "kind": data.get("kind"),
                    "name": data.get("name"),
                    "saved_at": data.get("saved_at"),
                }
            )
        except Exception:
            continue
    return out

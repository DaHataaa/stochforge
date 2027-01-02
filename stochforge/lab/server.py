"""Local HTTP server for StochForge.

Run:
    python -m stochforge.lab serve --port 8765

The server uses only the Python standard library plus the already installed
scientific stack.  It exposes a small JSON API and serves a browser UI from
``stochforge/lab/web``.
"""

from __future__ import annotations

import argparse
import json
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

from stochforge import __version__ as PACKAGE_VERSION

from . import updater
from .artifacts import list_runs, save_run
from .diagnostics import evaluate_model, scan_r4_threshold, sweep_physical_ring
from .lean import lean_status
from .models import get_model, list_models, model_from_dict
from .quantum import quantum_artifact, quantum_summary
from .observables import (
    evaluate_current_fluctuations,
    evaluate_dtmc,
    evaluate_first_passage,
)
from .r4_lab import (
    evaluate_spectral_model,
    evaluate_spectral_values,
    scan_r4_spectral,
    threshold_status,
    verify_r2_counterexample,
    verify_r3_counterexample,
    verify_r4_counterexample,
)
from .platform import (
    evaluate_custom_ctmc,
    evaluate_system,
    list_methods,
    list_systems,
    sweep_system,
)
from .studio import (
    STEP_TYPES,
    compare_systems,
    delete_workspace,
    evaluate_network,
    export_experiment_script,
    list_templates,
    list_workspaces,
    load_workspace,
    run_experiment,
    save_workspace,
)
from .theorems import list_theorems

WEB_DIR = Path(__file__).resolve().parent / "web"
ROOT = Path(__file__).resolve().parents[2]
HISTORY_PATH = ROOT / "results" / "lab" / "history.jsonl"
HISTORY_LOCK = threading.Lock()
_PLOTLY_JS: str | None = None


def _plotly_js() -> str:
    global _PLOTLY_JS
    if _PLOTLY_JS is None:
        import plotly.offline as po

        _PLOTLY_JS = po.get_plotlyjs()
    return _PLOTLY_JS


def _append_history(kind: str, payload: dict[str, Any]) -> None:
    HISTORY_PATH.parent.mkdir(parents=True, exist_ok=True)
    record = {"timestamp": time.time(), "kind": kind, "payload": payload}
    with HISTORY_LOCK:
        with HISTORY_PATH.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(record, ensure_ascii=False) + "\n")


class LabHandler(BaseHTTPRequestHandler):
    server_version = f"StochForge/{PACKAGE_VERSION}"

    def log_message(self, fmt, *args):  # quieter console
        return

    def _send(self, status: int, body: bytes, content_type: str) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj: Any, status: int = 200) -> None:
        self._send(status, json.dumps(obj, ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8")

    def _read_json(self) -> dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        raw = self.rfile.read(length) if length else b"{}"
        return json.loads(raw.decode("utf-8"))

    def do_GET(self) -> None:  # noqa: N802
        path = urlparse(self.path).path
        if path in ("/", "/index.html"):
            html = (WEB_DIR / "index.html").read_bytes()
            self._send(200, html, "text/html; charset=utf-8")
            return
        if path == "/static/plotly.min.js":
            self._send(200, _plotly_js().encode("utf-8"), "application/javascript; charset=utf-8")
            return
        if path == "/api/models":
            self._json({"models": list_models()})
            return
        if path == "/api/theorems":
            self._json({"theorems": list_theorems()})
            return
        if path == "/api/quantum/summary":
            self._json(quantum_summary())
            return
        if path.startswith("/api/quantum/artifact/"):
            name = path.split("/", 4)[4]
            try:
                self._json({"name": name, "artifact": quantum_artifact(name)})
            except KeyError as exc:
                self._json({"error": str(exc)}, status=404)
            except FileNotFoundError as exc:
                self._json({"error": f"artifact not found: {exc}"}, status=404)
            return
        if path == "/api/lean_status":
            self._json(lean_status())
            return
        if path == "/api/runs":
            self._json({"runs": list_runs()})
            return
        if path == "/api/update/status":
            self._json(updater.status_payload())
            return
        if path == "/api/platform/systems":
            self._json({"systems": list_systems(), "methods": list_methods()})
            return
        if path == "/api/platform/methods":
            self._json({"methods": list_methods()})
            return
        if path == "/api/r4/status":
            self._json(threshold_status())
            return
        if path == "/api/r4/counterexample":
            try:
                self._json(verify_r4_counterexample())
            except Exception as exc:
                self._json({"error": f"{type(exc).__name__}: {exc}"}, status=404)
            return
        if path == "/api/r4/counterexample_r2":
            try:
                self._json(verify_r2_counterexample())
            except Exception as exc:
                self._json({"error": f"{type(exc).__name__}: {exc}"}, status=404)
            return
        if path == "/api/r4/counterexample_r3":
            try:
                self._json(verify_r3_counterexample())
            except Exception as exc:
                self._json({"error": f"{type(exc).__name__}: {exc}"}, status=404)
            return
        if path == "/api/studio/templates":
            self._json({"templates": list_templates(), "step_types": STEP_TYPES})
            return
        if path == "/api/studio/workspaces":
            self._json({"workspaces": list_workspaces()})
            return
        if path.startswith("/api/studio/workspace/"):
            workspace_id = path.split("/", 4)[4]
            try:
                self._json(load_workspace(workspace_id))
            except Exception as exc:
                self._json({"error": f"{type(exc).__name__}: {exc}"}, status=404)
            return
        if path.startswith("/api/model/"):
            model_id = path.split("/", 3)[3]
            try:
                self._json({"model": get_model(model_id).to_public_dict()})
            except KeyError as exc:
                self._json({"error": str(exc)}, status=404)
            return
        if path == "/api/history":
            if not HISTORY_PATH.exists():
                self._json({"history": []})
                return
            lines = HISTORY_PATH.read_text(encoding="utf-8").splitlines()[-100:]
            self._json({"history": [json.loads(line) for line in lines if line.strip()]})
            return
        self._json({"error": "not found"}, status=404)

    def do_POST(self) -> None:  # noqa: N802
        path = urlparse(self.path).path
        try:
            body = self._read_json()
        except Exception as exc:
            self._json({"error": f"invalid JSON: {exc}"}, status=400)
            return
        try:
            if path == "/api/platform/evaluate":
                system_id = str(body.get("system", "three_state_ring"))
                result = evaluate_system(
                    system_id,
                    params=body.get("params") or {},
                    include_bounds=bool(body.get("include_bounds", True)),
                    include_relaxation=bool(body.get("include_relaxation", True)),
                    n_times=int(body.get("n_times", 120)),
                )
                _append_history(
                    "platform_evaluate",
                    {"system": system_id, "n_states": result.get("n_states")},
                )
                self._json(result)
                return
            if path == "/api/platform/evaluate_custom":
                result = evaluate_custom_ctmc(
                    body.get("model", body),
                    include_bounds=bool(body.get("include_bounds", True)),
                    include_relaxation=bool(body.get("include_relaxation", True)),
                    n_times=int(body.get("n_times", 120)),
                )
                _append_history("platform_evaluate_custom", {"n_states": result.get("n_states")})
                self._json(result)
                return
            if path == "/api/platform/build_network":
                payload = body.get("network", body)
                result = evaluate_network(
                    payload,
                    include_bounds=bool(body.get("include_bounds", True)),
                    include_relaxation=bool(body.get("include_relaxation", True)),
                    n_times=int(body.get("n_times", 120)),
                )
                _append_history(
                    "platform_build_network",
                    {"n_states": result.get("n_states"), "sigma": result.get("entropy_production")},
                )
                self._json(result)
                return
            if path == "/api/platform/compare":
                result = compare_systems(body.get("items") or [])
                _append_history("platform_compare", {"n_rows": len(result.get("rows", []))})
                self._json(result)
                return
            if path == "/api/observables/currents":
                result = evaluate_current_fluctuations(body)
                _append_history(
                    "observables_currents",
                    {
                        "system": (result.get("source") or {}).get("id"),
                        "mean": (result.get("long_time") or {}).get("mean_rate"),
                    },
                )
                self._json(result)
                return
            if path == "/api/observables/first_passage":
                result = evaluate_first_passage(body)
                _append_history(
                    "observables_first_passage",
                    {"target": result.get("target"), "x0": result.get("x0")},
                )
                self._json(result)
                return
            if path == "/api/observables/dtmc":
                result = evaluate_dtmc(body)
                _append_history(
                    "observables_dtmc",
                    {"n_states": result.get("n_states"), "sigma": result.get("entropy_production")},
                )
                self._json(result)
                return
            if path == "/api/r4/analyze":
                atoms = body.get("atoms")
                if not isinstance(atoms, list) or not atoms:
                    raise ValueError("atoms must be a nonempty list")
                times = body.get("test_times", [0.0, 1.0])
                if not isinstance(times, list) or len(times) != 2:
                    raise ValueError("test_times must be [t0, t1]")
                result = evaluate_spectral_model(
                    atoms,
                    test_times=(float(times[0]), float(times[1])),
                    n_states=int(body.get("n_states", 4)),
                )
                _append_history(
                    "r4_analyze",
                    {
                        "n_atoms": result.get("n_atoms"),
                        "negative": (result.get("horn") or {}).get("negative_witness"),
                    },
                )
                self._json(result)
                return
            if path == "/api/r4/evaluate_values":
                atoms = body.get("atoms")
                values = body.get("test_values")
                if not isinstance(atoms, list) or not atoms:
                    raise ValueError("atoms must be a nonempty list")
                if not isinstance(values, list) or not values:
                    raise ValueError("test_values must be a nonempty 2D list")
                result = evaluate_spectral_values(
                    atoms,
                    values,
                    n_states=int(body.get("n_states", 4)),
                )
                _append_history(
                    "r4_evaluate_values",
                    {
                        "cm_log_convex": result.get("cm_log_convex"),
                        "counterexample": result.get("counterexample_certificate"),
                    },
                )
                self._json(result)
                return
            if path == "/api/r4/scan_spectral":
                result = scan_r4_spectral(
                    n_trials=int(body.get("n_trials", 100)),
                    seed=int(body.get("seed", 0)),
                    atoms_count=int(body.get("atoms_count", 3)),
                    n_states=int(body.get("n_states", 4)),
                )
                _append_history(
                    "r4_scan_spectral",
                    {
                        "n_trials": result.get("n_trials"),
                        "best": result.get("best_normalized_horn"),
                        "counterexample": result.get("counterexample_found"),
                    },
                )
                self._json(result)
                return
            if path == "/api/studio/run":
                definition = body.get("definition") or body
                result = run_experiment(
                    definition,
                    save_result=bool(body.get("save_result", True)),
                )
                _append_history(
                    "studio_run",
                    {
                        "name": result.get("name"),
                        "ok": result.get("ok"),
                        "steps": len(result.get("steps", [])),
                    },
                )
                self._json(result)
                return
            if path == "/api/studio/workspaces/save":
                result = save_workspace(
                    str(body.get("name", "")),
                    body.get("definition", {}),
                    description=str(body.get("description", "")),
                )
                _append_history("studio_workspace_save", {"id": result.get("id")})
                self._json(result)
                return
            if path == "/api/studio/workspaces/load":
                try:
                    self._json(load_workspace(str(body.get("id", ""))))
                except Exception as exc:
                    self._json({"error": f"{type(exc).__name__}: {exc}"}, status=404)
                return
            if path == "/api/studio/workspaces/delete":
                removed = delete_workspace(str(body.get("id", "")))
                _append_history("studio_workspace_delete", {"id": body.get("id"), "removed": removed})
                self._json({"removed": removed})
                return
            if path == "/api/studio/export":
                definition = body.get("definition") or body
                self._json(export_experiment_script(definition))
                return
            if path == "/api/platform/sweep":
                values = body.get("values")
                if values is None:
                    values = body.get("values_text", "")
                if isinstance(values, str):
                    values = [float(x) for x in values.replace(";", ",").split(",") if x.strip()]
                if not isinstance(values, list) or not values:
                    raise ValueError("values must be a nonempty list of numbers")
                if len(values) > 100:
                    raise ValueError("at most 100 sweep values are allowed")
                result = sweep_system(
                    str(body.get("system", "three_state_ring")),
                    str(body.get("param", "affinity")),
                    [float(x) for x in values],
                    params=body.get("params") or {},
                    metrics=body.get("metrics"),
                )
                _append_history(
                    "platform_sweep",
                    {
                        "system": result.get("system"),
                        "param": result.get("parameter"),
                        "n": len(result.get("rows", [])),
                    },
                )
                self._json(result)
                return
            if path == "/api/evaluate":
                model_id = body.get("model", "physical_ring")
                t_max = float(body.get("t_max", 10.0))
                n_times = int(body.get("n_times", 120))
                window = body.get("window", [0.0, 1.0])
                max_order = int(body.get("max_order", 3))
                block_order = int(body.get("block_order", 1))
                result = evaluate_model(
                    model_id,
                    t_max=t_max,
                    n_times=n_times,
                    window=(float(window[0]), float(window[1])),
                    max_order=max_order,
                    block_order=block_order,
                )
                _append_history("evaluate", {"model": model_id, "t_max": t_max, "n_times": n_times})
                self._json(result)
                return
            if path == "/api/search_r4":
                n_trials = int(body.get("n_trials", 500))
                seed = int(body.get("seed", 0))
                modes = int(body.get("modes", 2))
                result = scan_r4_threshold(n_trials=n_trials, seed=seed, modes=modes)
                _append_history("search_r4", {"n_trials": n_trials, "seed": seed, "modes": modes, "best": result["best_normalized_horn"]})
                self._json(result)
                return
            if path == "/api/save_run":
                kind = str(body.get("kind", "evaluation"))
                name = body.get("name", kind)
                payload = body.get("payload", {})
                path_saved = save_run(kind, payload, name=name)
                _append_history("save_run", {"kind": kind, "path": path_saved})
                self._json({"saved": path_saved})
                return
            if path == "/api/update/check":
                result = updater.check_for_update(
                    source=body.get("source"),
                    allow_network=bool(body.get("allow_network", True)),
                )
                _append_history(
                    "update_check",
                    {
                        "status": result.get("status"),
                        "latest_version": result.get("latest_version"),
                        "source": result.get("source"),
                    },
                )
                self._json(result)
                return
            if path == "/api/update/preferences":
                prefs = updater.set_preferences(
                    auto_check=body.get("auto_check"),
                    auto_download=body.get("auto_download"),
                    feed_url=body.get("feed_url"),
                )
                _append_history("update_preferences", prefs)
                self._json({"preferences": prefs, **updater.status_payload()})
                return
            if path == "/api/update/download":
                entry = updater.download_update(
                    asset_name=body.get("asset_name"),
                    version=body.get("version"),
                )
                _append_history(
                    "update_download",
                    {
                        "asset": entry.get("asset"),
                        "version": entry.get("version"),
                        "verified": entry.get("verified"),
                    },
                )
                self._json(entry)
                return
            if path == "/api/sweep_ring":
                eps_values = body.get("eps_values")
                if eps_values is None:
                    eps_values = [0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20]
                window = body.get("window", [0.0, 1.0])
                result = sweep_physical_ring(
                    eps_values=[float(x) for x in eps_values],
                    window=(float(window[0]), float(window[1])),
                )
                _append_history("sweep_ring", {"n": len(eps_values)})
                self._json(result)
                return
            if path == "/api/evaluate_custom":
                model = model_from_dict(body.get("model", {}))
                t_max = float(body.get("t_max", 10.0))
                n_times = int(body.get("n_times", 100))
                window = body.get("window", [0.0, 1.0])
                result = evaluate_model(
                    model,
                    t_max=t_max,
                    n_times=n_times,
                    window=(float(window[0]), float(window[1])),
                    max_order=int(body.get("max_order", 2)),
                    block_order=int(body.get("block_order", 1)),
                )
                _append_history("evaluate_custom", {"n_ports": model.n_ports, "n_hidden": model.n_hidden})
                self._json(result)
                return
            self._json({"error": "not found"}, status=404)
        except Exception as exc:
            self._json({"error": f"{type(exc).__name__}: {exc}"}, status=500)


def create_server(host: str = "127.0.0.1", port: int = 8765) -> ThreadingHTTPServer:
    return ThreadingHTTPServer((host, int(port)), LabHandler)


def _cmd_update(args: argparse.Namespace) -> int:
    action = args.action or "status"
    if action == "config":
        try:
            prefs = updater.set_preferences(
                auto_check=None if args.auto_check is None else args.auto_check == "on",
                auto_download=None if args.auto_download is None else args.auto_download == "on",
                feed_url=args.feed,
            )
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
        if args.json:
            print(json.dumps(prefs, ensure_ascii=False, indent=2))
        else:
            print(f"auto_check={prefs['auto_check']} auto_download={prefs['auto_download']}")
            print(f"feed_url={prefs['feed_url']}")
        return 0
    if action == "status":
        payload = updater.status_payload()
        if args.json:
            print(json.dumps(payload, ensure_ascii=False, indent=2))
        else:
            print(f"current_version: {payload['current_version']}")
            print(f"auto_check: {payload['preferences']['auto_check']}")
            print(f"auto_download: {payload['preferences']['auto_download']}")
            print(f"feed_url: {payload['preferences']['feed_url']}")
            last = payload.get("last_check")
            if last:
                print(f"last_check: {last.get('status')} (latest={last.get('latest_version')})")
            else:
                print("last_check: never")
            for item in payload.get("staged", []):
                print(f"staged: {item.get('asset')} at {item.get('path')}")
        return 0
    if action == "check":
        result = updater.check_for_update(
            source=args.source,
            allow_network=not args.no_network,
        )
        if args.json:
            print(json.dumps(result, ensure_ascii=False, indent=2))
        else:
            print(f"current {result.get('current_version')} -> latest {result.get('latest_version')}")
            print(f"status: {result.get('status')}")
            if result.get("update_available"):
                print(f"release: {result.get('release_url')}")
                recommended = result.get("recommended_asset")
                if recommended:
                    print(f"asset: {recommended.get('name')} ({recommended.get('url')})")
            if result.get("error"):
                print(f"error: {result['error']}")
                return 1
        return 0 if result.get("status") != "error" else 1
    if action == "download":
        try:
            entry = updater.download_update(asset_name=args.asset, version=args.version)
        except Exception as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
        if args.json:
            print(json.dumps(entry, ensure_ascii=False, indent=2))
        else:
            print(f"downloaded {entry['asset']} ({entry['size']} bytes)")
            print(f"saved: {entry['path']}")
            if entry.get("verified"):
                print(f"sha256 verified: {entry['sha256']}")
            else:
                print(f"sha256: {entry['sha256']} (no checksum published)")
        return 0
    print(f"unknown update action: {action}", file=sys.stderr)
    return 2


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="StochForge local server")
    sub = parser.add_subparsers(dest="command")
    serve = sub.add_parser("serve", help="start the local web interface")
    serve.add_argument("--host", default="127.0.0.1")
    serve.add_argument("--port", type=int, default=8765)
    update = sub.add_parser("update", help="status, check, download or configure updates")
    update.add_argument(
        "action",
        nargs="?",
        default="status",
        choices=["status", "check", "download", "config"],
    )
    update.add_argument("--source", help="override feed URL or local manifest path")
    update.add_argument("--no-network", action="store_true", help="forbid network access during check")
    update.add_argument("--asset", help="asset name to download from the last check")
    update.add_argument("--version", help="expected latest version for download")
    update.add_argument("--feed", help="set the feed URL or local manifest path")
    update.add_argument("--auto-check", choices=["on", "off"])
    update.add_argument("--auto-download", choices=["on", "off"])
    update.add_argument("--json", action="store_true")
    desktop = sub.add_parser("desktop", help="launch the local desktop application window")
    desktop.add_argument("--host", default="127.0.0.1")
    desktop.add_argument("--port", type=int, default=0)
    desktop.add_argument("--engine", choices=["auto", "chrome", "edge", "browser"], default="auto")
    desktop.add_argument("--width", type=int, default=1500)
    desktop.add_argument("--height", type=int, default=960)
    args = parser.parse_args(argv)
    if args.command == "update":
        raise SystemExit(_cmd_update(args))
    if args.command == "desktop":
        from .desktop import run_desktop

        raise SystemExit(
            run_desktop(
                args.host,
                args.port,
                engine=args.engine,
                width=args.width,
                height=args.height,
            )
        )
    if args.command != "serve":
        parser.print_help()
        return
    server = create_server(args.host, args.port)
    print(f"StochForge {PACKAGE_VERSION} running at http://{args.host}:{args.port}")
    print("Press Ctrl+C to stop.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()

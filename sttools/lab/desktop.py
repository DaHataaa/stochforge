"""Desktop window host for the Stochastic Thermodynamics Research Lab.

The application logic remains the fully local HTTP server in
:mod:`sttools.lab.server`.  This module launches it on a free loopback port and
opens a native-looking desktop window using an installed Chrome/Edge in
``--app`` mode with a dedicated local profile.  If no Chromium-based browser is
found it falls back to the system browser.

Run:
    python -m sttools.lab desktop

The desktop shell never sends data anywhere; all computations and saved
workspaces stay on the local machine.
"""

from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys
import threading
import time
import webbrowser
from pathlib import Path
from typing import Any, Callable

ROOT = Path(__file__).resolve().parents[2]


def _candidate_paths() -> list[tuple[str, Path]]:
    candidates: list[tuple[str, Path]] = []
    env_browser = os.environ.get("STTOOLS_LAB_BROWSER")
    if env_browser:
        candidates.append(("env", Path(env_browser)))
    for name in ("chrome", "chrome.exe", "msedge", "msedge.exe"):
        found = shutil.which(name)
        if found:
            candidates.append(("path", Path(found)))
    local = os.environ.get("LOCALAPPDATA", "")
    program_files = [
        os.environ.get("PROGRAMFILES", r"C:\Program Files"),
        os.environ.get("PROGRAMFILES(X86)", r"C:\Program Files (x86)"),
    ]
    for base in program_files:
        candidates.extend(
            [
                ("chrome", Path(base) / "Google" / "Chrome" / "Application" / "chrome.exe"),
                ("edge", Path(base) / "Microsoft" / "Edge" / "Application" / "msedge.exe"),
            ]
        )
    if local:
        candidates.extend(
            [
                ("chrome", Path(local) / "Google" / "Chrome" / "Application" / "chrome.exe"),
                ("edge", Path(local) / "Microsoft" / "Edge" / "Application" / "msedge.exe"),
            ]
        )
    for pattern in (
        r"C:\Program Files (x86)\Microsoft\EdgeCore\*\msedge.exe",
        r"C:\Program Files\Microsoft\EdgeCore\*\msedge.exe",
    ):
        for match in sorted(glob.glob(pattern), reverse=True):
            candidates.append(("edge", Path(match)))
    return candidates


def find_app_browser(engine: str = "auto") -> tuple[str, Path] | None:
    """Find an installed Chrome/Edge executable for ``--app`` mode."""
    if engine == "browser":
        return None
    wanted = engine
    for kind, path in _candidate_paths():
        if not path.is_file():
            continue
        lower = path.name.lower()
        if lower not in ("chrome.exe", "msedge.exe"):
            continue
        if wanted == "chrome" and "chrome" not in lower:
            continue
        if wanted == "edge" and "msedge" not in lower:
            continue
        return kind, path
    return None


def profile_dir() -> Path:
    env = os.environ.get("STTOOLS_LAB_PROFILE_DIR")
    if env:
        return Path(env)
    return ROOT / "results" / "lab" / "desktop_profile"


def build_browser_args(
    browser: Path,
    url: str,
    *,
    profile: Path,
    width: int = 1500,
    height: int = 960,
) -> list[str]:
    return [
        str(browser),
        f"--app={url}",
        f"--user-data-dir={profile}",
        f"--window-size={int(width)},{int(height)}",
        "--no-first-run",
        "--no-default-browser-check",
        "--disable-background-mode",
        "--disable-features=Translate,msEdgeTranslate",
        "--disable-extensions",
        url,
    ]


def _terminate_process(proc: Any) -> None:
    try:
        if proc is not None and getattr(proc, "poll", lambda: None)() is None:
            proc.terminate()
    except Exception:
        pass


def run_desktop(
    host: str = "127.0.0.1",
    port: int = 0,
    *,
    engine: str = "auto",
    width: int = 1500,
    height: int = 960,
    profile: str | Path | None = None,
    title: str = "Stochastic Thermodynamics Research Lab",
    _popen: Callable[..., Any] | None = None,
    _webbrowser_open: Callable[[str], Any] | None = None,
) -> int:
    """Start the local server and open a desktop window for it."""
    from .server import create_server

    server = create_server(host, int(port))
    actual_port = server.server_address[1]
    url = f"http://{host}:{actual_port}/"
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()

    popen = _popen or subprocess.Popen
    open_browser = _webbrowser_open or webbrowser.open
    profile_path = Path(profile) if profile is not None else profile_dir()
    profile_path.mkdir(parents=True, exist_ok=True)
    found = find_app_browser(engine)
    proc = None
    try:
        print(f"{title}")
        print(f"Local UI: {url}")
        if found is None:
            if engine not in ("auto", "browser"):
                print(f"No compatible {engine} browser found; using the system browser.")
            open_browser(url)
            print("Opened in the system browser. Press Ctrl+C to stop the local server.")
            try:
                while True:
                    time.sleep(0.5)
            except KeyboardInterrupt:
                print("\nStopping.")
            return 0
        kind, browser = found
        args = build_browser_args(
            browser, url, profile=profile_path, width=width, height=height
        )
        print(f"Opening desktop window with {kind}: {browser}")
        print("Close the application window to stop the local server.")
        proc = popen(args, cwd=str(ROOT))
        try:
            proc.wait()
        except KeyboardInterrupt:
            print("\nStopping desktop window.")
            _terminate_process(proc)
        return 0
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


__all__ = [
    "build_browser_args",
    "find_app_browser",
    "profile_dir",
    "run_desktop",
]

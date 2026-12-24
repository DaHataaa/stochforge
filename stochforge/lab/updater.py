"""Local-first update checker for StochForge.

The lab works fully offline.  Update checks are performed only when the user
(or the optional UI auto-check setting) asks for them, using a configurable
feed.  The default feed is the public GitHub "latest release" endpoint:

    https://api.github.com/repos/DaHataaa/stochforge/releases/latest

A local JSON manifest (path or ``file://`` URL) is also accepted, so release
channels can be tested and used without any network access.

The updater never modifies the running package in place.  It can verify and
download a release asset into ``results/lab/updates/downloads/`` and records
the staged artifact locally; installation remains an explicit user action.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_FEED_URL = "https://api.github.com/repos/DaHataaa/stochforge/releases/latest"
USER_AGENT = "stochforge-lab-updater/1.0"
MAX_DOWNLOAD_BYTES = 250 * 1024 * 1024
DEFAULT_PREFERENCES = {
    "auto_check": True,
    "auto_download": False,
    "feed_url": DEFAULT_FEED_URL,
}


def current_version() -> str:
    """Return the installed package version."""
    from stochforge import __version__

    return str(__version__)


def state_dir(path: str | Path | None = None) -> Path:
    """Return the local update state directory.

    The environment variable ``STOCHFORGE_LAB_STATE_DIR`` overrides the default
    ``results/lab/updates`` location, which is useful for tests and portable
    installations.
    """
    if path is not None:
        return Path(path)
    env = os.environ.get("STOCHFORGE_LAB_STATE_DIR")
    if env:
        return Path(env)
    return ROOT / "results" / "lab" / "updates"


def _config_path(directory: Path) -> Path:
    return directory / "update_config.json"


def _last_check_path(directory: Path) -> Path:
    return directory / "last_check.json"


def _staged_path(directory: Path) -> Path:
    return directory / "staged.json"


def parse_version(value: str | None) -> tuple[int, int, int]:
    """Parse a release tag such as ``v1.74.0`` into a numeric triple."""
    if not value:
        return (0, 0, 0)
    match = re.search(r"(\d+)\.(\d+)(?:\.(\d+))?", str(value))
    if not match:
        return (0, 0, 0)
    return (int(match.group(1)), int(match.group(2)), int(match.group(3) or 0))


def is_newer(latest: str | None, current: str | None = None) -> bool:
    current = current or current_version()
    return parse_version(latest) > parse_version(current)


def _atomic_write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def _read_json(path: Path, default: Any) -> Any:
    if not path.exists():
        return default
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return default


def get_preferences(directory: str | Path | None = None) -> dict[str, Any]:
    directory = state_dir(directory)
    prefs = dict(DEFAULT_PREFERENCES)
    stored = _read_json(_config_path(directory), {})
    if isinstance(stored, dict):
        if isinstance(stored.get("auto_check"), bool):
            prefs["auto_check"] = stored["auto_check"]
        if isinstance(stored.get("auto_download"), bool):
            prefs["auto_download"] = stored["auto_download"]
        if isinstance(stored.get("feed_url"), str) and stored["feed_url"].strip():
            prefs["feed_url"] = stored["feed_url"].strip()
    env_feed = os.environ.get("STOCHFORGE_UPDATE_FEED")
    if env_feed:
        prefs["feed_url"] = env_feed
    return prefs


def set_preferences(
    *,
    auto_check: bool | None = None,
    auto_download: bool | None = None,
    feed_url: str | None = None,
    directory: str | Path | None = None,
) -> dict[str, Any]:
    directory = state_dir(directory)
    prefs = get_preferences(directory)
    if auto_check is not None:
        prefs["auto_check"] = bool(auto_check)
    if auto_download is not None:
        prefs["auto_download"] = bool(auto_download)
    if feed_url is not None:
        url = str(feed_url).strip()
        if not url:
            raise ValueError("feed_url must be nonempty")
        parser = urllib.parse.urlparse(url)
        if parser.scheme not in ("http", "https", "file") and not Path(url).exists():
            raise ValueError("feed_url must be an http(s) URL, file URL, or local manifest path")
        prefs["feed_url"] = url
    _atomic_write_json(_config_path(directory), prefs)
    return prefs


def _read_source(source: str) -> Any:
    parser = urllib.parse.urlparse(str(source))
    if parser.scheme in ("http", "https"):
        req = urllib.request.Request(
            str(source),
            headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
        )
        with urllib.request.urlopen(req, timeout=8) as response:
            return json.loads(response.read().decode("utf-8"))
    if parser.scheme == "file":
        path = Path(urllib.request.url2pathname(parser.path))
        return json.loads(path.read_text(encoding="utf-8"))
    path = Path(str(source))
    if not path.is_absolute() and not path.exists():
        candidate = ROOT / path
        if candidate.exists():
            path = candidate
    return json.loads(path.read_text(encoding="utf-8"))


def _normalize_assets(raw_assets: Any) -> list[dict[str, Any]]:
    assets: list[dict[str, Any]] = []
    if not isinstance(raw_assets, list):
        return assets
    for item in raw_assets:
        if not isinstance(item, dict):
            continue
        name = str(item.get("name") or "").strip()
        url = (
            item.get("browser_download_url")
            or item.get("url")
            or item.get("download_url")
        )
        if not name or not url:
            continue
        digest = str(item.get("digest") or item.get("sha256") or "").strip()
        if digest.lower().startswith("sha256:"):
            digest = digest.split(":", 1)[1]
        digest = digest.lower() if re.fullmatch(r"[0-9a-fA-F]{64}", digest) else ""
        assets.append(
            {
                "name": name,
                "url": str(url),
                "size": item.get("size"),
                "sha256": digest,
            }
        )
    return assets


def _recommended_asset(assets: list[dict[str, Any]], version: str) -> dict[str, Any] | None:
    if not assets:
        return None
    wanted = f"stochforge-lab-{version}.zip".lower()
    for asset in assets:
        if asset["name"].lower() == wanted:
            return asset
    for asset in assets:
        lower = asset["name"].lower()
        if lower.startswith("stochforge-lab-") and lower.endswith(".zip"):
            return asset
    for asset in assets:
        lower = asset["name"].lower()
        if lower.endswith(".whl") and lower.startswith("stochforge-"):
            return asset
    return assets[0]


def _normalize_release(data: Any, source: str) -> dict[str, Any]:
    if not isinstance(data, dict):
        raise ValueError("update feed did not return a JSON object")
    if "tag_name" in data or "assets" in data and "html_url" in data:
        latest = str(data.get("tag_name") or data.get("version") or "")
        if latest.startswith("v"):
            tag = latest
            version = latest[1:]
        else:
            version = latest
            tag = f"v{latest}" if latest else ""
        assets = _normalize_assets(data.get("assets"))
        return {
            "latest_version": version,
            "tag": tag,
            "name": str(data.get("name") or tag or version),
            "release_notes": str(data.get("body") or ""),
            "release_url": str(data.get("html_url") or ""),
            "published_at": data.get("published_at"),
            "prerelease": bool(data.get("prerelease", False)),
            "assets": assets,
            "source": source,
        }
    latest = str(data.get("version") or data.get("latest_version") or "")
    if latest.startswith("v"):
        latest = latest[1:]
    assets = _normalize_assets(data.get("assets"))
    if not assets and data.get("url"):
        assets = _normalize_assets(
            [
                {
                    "name": data.get("asset_name") or Path(str(data["url"]).split("?")[0]).name,
                    "download_url": data["url"],
                    "sha256": data.get("sha256"),
                }
            ]
        )
    return {
        "latest_version": latest,
        "tag": str(data.get("tag") or (f"v{latest}" if latest else "")),
        "name": str(data.get("name") or data.get("tag") or latest),
        "release_notes": str(data.get("notes") or data.get("body") or ""),
        "release_url": str(data.get("release_url") or data.get("html_url") or ""),
        "published_at": data.get("published_at"),
        "prerelease": bool(data.get("prerelease", False)),
        "assets": assets,
        "source": source,
    }


def check_for_update(
    source: str | None = None,
    *,
    allow_network: bool = True,
    directory: str | Path | None = None,
) -> dict[str, Any]:
    """Check a release feed and persist the last result locally.

    ``source`` can be an http(s) URL, a ``file://`` URL, or a local manifest
    path.  If omitted, the configured feed URL is used.  Network errors are
    reported as ``status="error"`` rather than raised.
    """
    directory = state_dir(directory)
    prefs = get_preferences(directory)
    src = str(source or prefs.get("feed_url") or DEFAULT_FEED_URL)
    checked_at = time.time()
    parsed = urllib.parse.urlparse(src)
    network_source = parsed.scheme in ("http", "https")
    current = current_version()
    base = {
        "current_version": current,
        "source": src,
        "checked_at": checked_at,
        "network": network_source,
    }
    if network_source and not allow_network:
        result = {
            **base,
            "status": "error",
            "update_available": False,
            "latest_version": None,
            "error": "network update check is disabled",
        }
        _atomic_write_json(_last_check_path(directory), result)
        return result
    try:
        raw = _read_source(src)
        release = _normalize_release(raw, src)
    except Exception as exc:
        result = {
            **base,
            "status": "error",
            "update_available": False,
            "latest_version": None,
            "error": f"{type(exc).__name__}: {exc}",
        }
        _atomic_write_json(_last_check_path(directory), result)
        return result

    latest = release["latest_version"]
    available = is_newer(latest, current)
    recommended = _recommended_asset(release["assets"], latest)
    result = {
        **base,
        "status": "update_available" if available else "up_to_date",
        "update_available": available,
        "latest_version": latest,
        "tag": release["tag"],
        "name": release["name"],
        "release_notes": release["release_notes"],
        "release_url": release["release_url"],
        "published_at": release["published_at"],
        "prerelease": release["prerelease"],
        "assets": release["assets"],
        "recommended_asset": recommended,
    }
    _atomic_write_json(_last_check_path(directory), result)
    return result


def last_check(directory: str | Path | None = None) -> dict[str, Any] | None:
    directory = state_dir(directory)
    data = _read_json(_last_check_path(directory), None)
    return data if isinstance(data, dict) else None


def list_staged(directory: str | Path | None = None) -> list[dict[str, Any]]:
    directory = state_dir(directory)
    data = _read_json(_staged_path(directory), [])
    return data if isinstance(data, list) else []


def _asset_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _download_bytes(url: str, target: Path) -> None:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme in ("http", "https"):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=30) as response:
            total = 0
            with target.open("wb") as fh:
                while True:
                    chunk = response.read(64 * 1024)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > MAX_DOWNLOAD_BYTES:
                        raise ValueError("download exceeds size limit")
                    fh.write(chunk)
        return
    if parsed.scheme == "file":
        source = Path(urllib.request.url2pathname(parsed.path))
    else:
        source = Path(url)
        if not source.is_absolute() and not source.exists():
            source = ROOT / source
    if not source.is_file():
        raise FileNotFoundError(f"update asset not found: {url}")
    if source.stat().st_size > MAX_DOWNLOAD_BYTES:
        raise ValueError("download exceeds size limit")
    target.write_bytes(source.read_bytes())


def _lookup_checksum(assets: list[dict[str, Any]], filename: str) -> str:
    """Look up a filename in a published SHA256SUMS.txt asset, if present."""
    checksum_asset = next(
        (
            a
            for a in assets
            if str(a.get("name", "")).lower() in ("sha256sums.txt", "sha256sums")
        ),
        None,
    )
    if checksum_asset is None:
        return ""
    try:
        parser = urllib.parse.urlparse(str(checksum_asset["url"]))
        if parser.scheme in ("http", "https"):
            req = urllib.request.Request(
                str(checksum_asset["url"]),
                headers={"User-Agent": USER_AGENT},
            )
            with urllib.request.urlopen(req, timeout=15) as response:
                text = response.read(1024 * 1024).decode("utf-8", errors="replace")
        elif parser.scheme == "file":
            path = Path(urllib.request.url2pathname(parser.path))
            text = path.read_text(encoding="utf-8")
        else:
            path = Path(str(checksum_asset["url"]))
            if not path.is_absolute() and not path.exists():
                path = ROOT / path
            text = path.read_text(encoding="utf-8")
    except Exception:
        return ""
    target = Path(filename).name.lower()
    for line in text.splitlines():
        match = re.match(r"^\s*([0-9a-fA-F]{64})\s+\*?(.+?)\s*$", line)
        if match and Path(match.group(2)).name.lower() == target:
            return match.group(1).lower()
    return ""


def download_update(
    asset_name: str | None = None,
    version: str | None = None,
    directory: str | Path | None = None,
) -> dict[str, Any]:
    """Download and optionally verify an asset from the last update check."""
    directory = state_dir(directory)
    check = last_check(directory)
    if not check:
        raise ValueError("no update check available; run check first")
    assets = check.get("assets") or []
    if asset_name:
        asset = next((a for a in assets if a.get("name") == asset_name), None)
        if asset is None:
            raise ValueError(f"asset not listed by last check: {asset_name}")
    else:
        asset = check.get("recommended_asset")
        if not asset:
            raise ValueError("no downloadable asset in last update check")
    if version and check.get("latest_version") and str(version).lstrip("v") != str(check["latest_version"]):
        raise ValueError("requested version does not match last check")

    safe_name = Path(str(asset["name"])).name
    if not safe_name or safe_name in (".", ".."):
        raise ValueError("invalid asset name")
    downloads = directory / "downloads"
    downloads.mkdir(parents=True, exist_ok=True)
    target = downloads / safe_name
    part = target.with_suffix(target.suffix + ".part")
    if part.exists():
        part.unlink()
    expected = str(asset.get("sha256") or "").lower()
    if not expected:
        expected = _lookup_checksum(assets, safe_name)
    try:
        _download_bytes(str(asset["url"]), part)
        actual_sha = _asset_sha256(part)
        if expected and actual_sha != expected:
            raise ValueError(
                f"sha256 mismatch for {safe_name}: expected {expected}, got {actual_sha}"
            )
        part.replace(target)
    except Exception:
        if part.exists():
            part.unlink()
        raise

    entry = {
        "version": check.get("latest_version"),
        "tag": check.get("tag"),
        "asset": safe_name,
        "url": asset.get("url"),
        "path": str(target),
        "size": target.stat().st_size,
        "sha256": actual_sha,
        "expected_sha256": expected or None,
        "verified": bool(expected),
        "downloaded_at": time.time(),
        "release_url": check.get("release_url"),
    }
    staged = [x for x in list_staged(directory) if x.get("asset") != safe_name]
    staged.insert(0, entry)
    _atomic_write_json(_staged_path(directory), staged)
    return entry


def status_payload(directory: str | Path | None = None) -> dict[str, Any]:
    """Return everything the UI/CLI needs to render update status."""
    directory = state_dir(directory)
    return {
        "current_version": current_version(),
        "preferences": get_preferences(directory),
        "last_check": last_check(directory),
        "staged": list_staged(directory),
        "state_dir": str(directory),
    }


__all__ = [
    "DEFAULT_FEED_URL",
    "DEFAULT_PREFERENCES",
    "check_for_update",
    "current_version",
    "download_update",
    "get_preferences",
    "is_newer",
    "last_check",
    "list_staged",
    "parse_version",
    "set_preferences",
    "state_dir",
    "status_payload",
]

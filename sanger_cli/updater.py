"""Self-update support for sanger-cli across git editable and wheel/zip installs."""

from __future__ import annotations

import os
import platform
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import requests

from . import __version__
from .i18n import t

REPO_OWNER = "Bertan-Y"
REPO_NAME = "Sanger-cli"
MAIN_ZIP_URL = f"https://github.com/{REPO_OWNER}/{REPO_NAME}/archive/refs/heads/main.zip"
LATEST_RELEASE_API = f"https://api.github.com/repos/{REPO_OWNER}/{REPO_NAME}/releases/latest"


def _parse_version_tuple(ver: str) -> Tuple[int, ...]:
    """Parse a semantic version string (e.g. 'v2.0.1') into an integer tuple."""
    cleaned = ver.strip().lstrip("vV")
    parts: List[int] = []
    for token in cleaned.split("."):
        match = re.match(r"^(\d+)", token)
        if not match:
            break
        parts.append(int(match.group(1)))
    return tuple(parts)


def _is_newer_version(current: str, latest: str) -> bool:
    """Return True if *latest* is strictly newer than *current*."""
    cur_t = _parse_version_tuple(current)
    lat_t = _parse_version_tuple(latest)
    if not cur_t or not lat_t:
        return latest.strip().lstrip("vV") != current.strip().lstrip("vV")
    return lat_t > cur_t


def _select_wheel_asset(assets: List[Dict[str, Any]]) -> Optional[str]:
    """Pick the best matching .whl download URL for the current OS and architecture."""
    wheels = [
        asset
        for asset in assets
        if isinstance(asset, dict)
        and str(asset.get("name", "")).lower().endswith(".whl")
        and asset.get("browser_download_url")
    ]
    if not wheels:
        return None

    plat = sys.platform.lower()
    mach = platform.machine().lower()
    is_arm64 = mach in ("arm64", "aarch64")

    for asset in wheels:
        name = str(asset["name"]).lower()
        if plat.startswith("win"):
            arch_tag = "win32" if mach in ("x86", "i386", "i686") else "win_amd64"
            if arch_tag in name:
                return str(asset["browser_download_url"])
        elif plat == "darwin":
            if "macosx" in name and (
                ("arm64" in name and is_arm64)
                or ("x86_64" in name and not is_arm64)
                or "universal2" in name
            ):
                return str(asset["browser_download_url"])
        elif plat.startswith("linux"):
            arch_tag = "aarch64" if is_arm64 else "x86_64"
            if "linux" in name and arch_tag in name:
                return str(asset["browser_download_url"])

    for asset in wheels:
        name = str(asset["name"]).lower()
        if "none-any.whl" in name:
            return str(asset["browser_download_url"])

    return None


def check_latest_version(timeout: int = 10) -> Tuple[Optional[str], Optional[str]]:
    """Query GitHub Releases API for the latest tag and platform-appropriate wheel URL.

    Returns ``(None, None)`` gracefully when offline, rate-limited, or no release exists.
    """
    headers = {
        "Accept": "application/vnd.github+json",
        "User-Agent": f"sanger-cli/{__version__}",
    }
    try:
        resp = requests.get(LATEST_RELEASE_API, timeout=timeout, headers=headers)
        if resp.status_code != 200:
            return None, None
        data = resp.json()
    except (requests.RequestException, ValueError):
        return None, None

    if not isinstance(data, dict):
        return None, None

    raw_tag = str(data.get("tag_name") or "").strip()
    if not raw_tag:
        return None, None
    latest_ver = raw_tag.lstrip("vV")

    assets = data.get("assets")
    wheel_url = _select_wheel_asset(assets) if isinstance(assets, list) else None
    return latest_ver, wheel_url


def detect_install_mode() -> Tuple[str, Optional[Path]]:
    """Detect whether sanger_cli runs from a git checkout or site-packages wheel."""
    pkg_file = Path(__file__).resolve()
    parts_lower = {part.lower() for part in pkg_file.parts}
    if "site-packages" in parts_lower or "dist-packages" in parts_lower:
        return "wheel", None

    repo_root = pkg_file.parent.parent
    if (repo_root / ".git").exists():
        return "git", repo_root

    return "wheel", None


def _verify_installed_version() -> None:
    """Run `python -m sanger_cli --version` to confirm the updated installation."""
    res = subprocess.run(
        [sys.executable, "-m", "sanger_cli", "--version"],
        capture_output=True,
        text=True,
        check=False,
    )
    output = (res.stdout or res.stderr or "").strip()
    if res.returncode == 0 and output:
        print(t("update.verified", version=output))


def run_self_update(
    check_only: bool = False,
    force: bool = False,
    pure_python: bool = False,
    source: Optional[str] = None,
) -> int:
    """Update sanger-cli in the active Python environment without touching user config/cache."""
    if check_only:
        print(t("update.checking", current=__version__))
        latest_ver, _wheel = check_latest_version()
        if latest_ver is None:
            print(t("update.check_failed"), file=sys.stderr)
            return 1
        if _is_newer_version(__version__, latest_ver):
            print(t("update.available", current=__version__, latest=latest_ver))
        else:
            print(t("update.up_to_date", current=__version__))
        return 0

    env = os.environ.copy()
    if pure_python:
        env["SANGER_CLI_PURE_PYTHON"] = "1"

    if source:
        print(t("update.installing_source", source=source))
        cmd = [sys.executable, "-m", "pip", "install", "--upgrade"]
        if force:
            cmd.append("--force-reinstall")
        cmd.append(source)
        res = subprocess.run(cmd, env=env, check=False)
        if res.returncode != 0:
            print(t("update.failed", code=res.returncode), file=sys.stderr)
            return res.returncode or 1
        _verify_installed_version()
        return 0

    mode, repo_root = detect_install_mode()
    if mode == "git" and repo_root is not None:
        status_res = subprocess.run(
            ["git", "-C", str(repo_root), "status", "--porcelain"],
            capture_output=True,
            text=True,
            check=False,
        )
        if status_res.returncode != 0:
            print(t("update.git_failed"), file=sys.stderr)
            return status_res.returncode or 1

        if (status_res.stdout or "").strip() and not force:
            print(t("update.git_dirty", repo=repo_root), file=sys.stderr)
            return 1

        print(t("update.git_pulling", repo=repo_root))
        pull_res = subprocess.run(
            ["git", "-C", str(repo_root), "pull", "--ff-only", "origin", "main"],
            check=False,
        )
        if pull_res.returncode != 0:
            print(t("update.git_pull_failed"), file=sys.stderr)
            return pull_res.returncode or 1

        pip_cmd = [
            sys.executable,
            "-m",
            "pip",
            "install",
            "--upgrade",
            "--no-deps",
            "--no-build-isolation",
            "-e",
            str(repo_root),
        ]
        pip_res = subprocess.run(pip_cmd, env=env, check=False)
        if pip_res.returncode != 0:
            print(t("update.failed", code=pip_res.returncode), file=sys.stderr)
            return pip_res.returncode or 1
        _verify_installed_version()
        return 0

    latest_ver, wheel_url = check_latest_version()
    if latest_ver is not None and not _is_newer_version(__version__, latest_ver) and not force:
        print(t("update.up_to_date", current=__version__))
        return 0

    target = wheel_url or MAIN_ZIP_URL
    print(t("update.installing_target", target=target))
    pip_cmd = [
        sys.executable,
        "-m",
        "pip",
        "install",
        "--upgrade",
        "--force-reinstall",
        target,
    ]
    pip_res = subprocess.run(pip_cmd, env=env, check=False)
    if pip_res.returncode != 0:
        print(t("update.failed", code=pip_res.returncode), file=sys.stderr)
        return pip_res.returncode or 1

    _verify_installed_version()
    return 0

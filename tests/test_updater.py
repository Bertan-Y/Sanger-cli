"""Tests for sanger_cli.updater and `sanger-cli update` CLI subcommand."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from typing import Any, List
from unittest.mock import MagicMock

import pytest
import requests

from sanger_cli import __version__, i18n, updater
from sanger_cli.cli import main as cli_main


@pytest.fixture(autouse=True)
def _reset_lang(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_LANG", raising=False)
    i18n._current_lang = None
    yield
    i18n._current_lang = None


def test_detect_install_mode_git_and_wheel(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    repo = tmp_path / "Sanger-cli"
    (repo / ".git").mkdir(parents=True)
    pkg_dir = repo / "sanger_cli"
    pkg_dir.mkdir()
    fake_file = pkg_dir / "updater.py"
    fake_file.write_text("", encoding="utf-8")

    monkeypatch.setattr(updater, "__file__", str(fake_file))
    mode, root = updater.detect_install_mode()
    assert mode == "git"
    assert root == repo.resolve()

    sp_dir = tmp_path / "venv" / "lib" / "python3.11" / "site-packages" / "sanger_cli"
    sp_dir.mkdir(parents=True)
    sp_file = sp_dir / "updater.py"
    sp_file.write_text("", encoding="utf-8")

    monkeypatch.setattr(updater, "__file__", str(sp_file))
    mode, root = updater.detect_install_mode()
    assert mode == "wheel"
    assert root is None


def test_check_latest_version_success(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(updater.sys, "platform", "linux")
    monkeypatch.setattr(updater.platform, "machine", lambda: "x86_64")

    mock_resp = MagicMock()
    mock_resp.status_code = 200
    mock_resp.json.return_value = {
        "tag_name": "v2.5.0",
        "assets": [
            {
                "name": "sanger_cli-2.5.0-cp39-abi3-manylinux_2_17_x86_64.whl",
                "browser_download_url": "https://example.com/linux_x86_64.whl",
            },
            {
                "name": "sanger_cli-2.5.0-cp39-abi3-win_amd64.whl",
                "browser_download_url": "https://example.com/win_amd64.whl",
            },
        ],
    }
    monkeypatch.setattr(updater.requests, "get", lambda *a, **kw: mock_resp)

    ver, whl = updater.check_latest_version(timeout=5)
    assert ver == "2.5.0"
    assert whl == "https://example.com/linux_x86_64.whl"


def test_check_latest_version_network_error_and_404(monkeypatch: pytest.MonkeyPatch) -> None:
    def _raise_req(*_a: Any, **_kw: Any) -> Any:
        raise requests.ConnectionError("offline")

    monkeypatch.setattr(updater.requests, "get", _raise_req)
    assert updater.check_latest_version() == (None, None)

    resp_404 = MagicMock()
    resp_404.status_code = 404
    monkeypatch.setattr(updater.requests, "get", lambda *a, **kw: resp_404)
    assert updater.check_latest_version() == (None, None)


def test_run_self_update_check_only(monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    monkeypatch.setattr(updater, "check_latest_version", lambda: ("99.0.0", None))
    rc = updater.run_self_update(check_only=True)
    assert rc == 0
    out = capsys.readouterr().out
    assert "99.0.0" in out
    assert __version__ in out

    monkeypatch.setattr(updater, "check_latest_version", lambda: (__version__, None))
    rc = updater.run_self_update(check_only=True)
    assert rc == 0

    monkeypatch.setattr(updater, "check_latest_version", lambda: (None, None))
    rc = updater.run_self_update(check_only=True)
    assert rc == 1


def test_run_self_update_git_dirty_and_clean(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setattr(updater, "detect_install_mode", lambda: ("git", repo))

    calls: List[List[str]] = []

    def _dirty_run(cmd: List[str], **_kw: Any) -> SimpleNamespace:
        calls.append(cmd)
        if "status" in cmd:
            return SimpleNamespace(returncode=0, stdout=" M sanger_cli/cli.py\n", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(updater.subprocess, "run", _dirty_run)
    rc = updater.run_self_update()
    assert rc == 1
    assert len(calls) == 1
    assert "status" in calls[0]

    calls.clear()

    def _clean_run(cmd: List[str], **_kw: Any) -> SimpleNamespace:
        calls.append(cmd)
        if "status" in cmd:
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if "--version" in cmd:
            return SimpleNamespace(returncode=0, stdout=f"sanger-cli {__version__}\n", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(updater.subprocess, "run", _clean_run)
    rc = updater.run_self_update()
    assert rc == 0
    assert any("pull" in c and "--ff-only" in c for c in calls)
    assert any("pip" in c and "-e" in c and str(repo) in c for c in calls)
    assert any("--version" in c for c in calls)


def test_run_self_update_wheel_and_zip_fallback(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(updater, "detect_install_mode", lambda: ("wheel", None))

    recorded: List[tuple[List[str], dict[str, str] | None]] = []

    def _mock_run(cmd: List[str], **kw: Any) -> SimpleNamespace:
        recorded.append((cmd, kw.get("env")))
        if "--version" in cmd:
            return SimpleNamespace(returncode=0, stdout="sanger-cli 9.9.9\n", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(updater.subprocess, "run", _mock_run)

    # Pre-built wheel from release
    monkeypatch.setattr(
        updater,
        "check_latest_version",
        lambda: ("9.9.9", "https://example.com/sanger_cli-9.9.9.whl"),
    )
    rc = updater.run_self_update(pure_python=True)
    assert rc == 0
    pip_cmd, pip_env = recorded[0]
    assert "--upgrade" in pip_cmd
    assert "--force-reinstall" in pip_cmd
    assert "https://example.com/sanger_cli-9.9.9.whl" in pip_cmd
    assert pip_env is not None and pip_env.get("SANGER_CLI_PURE_PYTHON") == "1"

    # Fallback to MAIN_ZIP_URL when no GitHub release exists
    recorded.clear()
    monkeypatch.setattr(updater, "check_latest_version", lambda: (None, None))
    rc = updater.run_self_update()
    assert rc == 0
    pip_cmd, _ = recorded[0]
    assert updater.MAIN_ZIP_URL in pip_cmd

    # Custom --source
    recorded.clear()
    rc = updater.run_self_update(source="/tmp/local_pkg.whl")
    assert rc == 0
    pip_cmd, _ = recorded[0]
    assert "/tmp/local_pkg.whl" in pip_cmd


def test_cli_main_update_check(monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    monkeypatch.setattr(updater, "check_latest_version", lambda: ("9.9.9", None))
    rc = cli_main(["update", "--check"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "9.9.9" in out

"""Tests for Windows compatibility layer in sanger-cli."""

from __future__ import annotations

import os
import sys
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from sanger_cli import i18n
from sanger_cli.cli import (
    _configure_windows_console,
    _menu_folder_explorer,
    _resolve_target_dir,
)


def test_configure_windows_console_reconfigures_stdout_and_stderr(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    fake_stdout = MagicMock()
    fake_stderr = MagicMock()
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "stdout", fake_stdout)
    monkeypatch.setattr(sys, "stderr", fake_stderr)

    _configure_windows_console()

    fake_stdout.reconfigure.assert_called_once_with(encoding="utf-8", errors="replace")
    fake_stderr.reconfigure.assert_called_once_with(encoding="utf-8", errors="replace")


def test_configure_windows_console_noop_on_posix(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    fake_stdout = MagicMock()
    fake_stderr = MagicMock()
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(os, "name", "posix")
    monkeypatch.setattr(sys, "stdout", fake_stdout)
    monkeypatch.setattr(sys, "stderr", fake_stderr)

    _configure_windows_console()

    fake_stdout.reconfigure.assert_not_called()
    fake_stderr.reconfigure.assert_not_called()


def test_configure_windows_console_handles_streams_without_reconfigure(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    class _PlainStream:
        pass

    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "stdout", _PlainStream())
    monkeypatch.setattr(sys, "stderr", _PlainStream())

    _configure_windows_console()


def test_configure_windows_console_skips_pytest_capture_stream(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import io
    from _pytest.capture import EncodedFile

    buf = io.BytesIO()
    stream = EncodedFile(buf, encoding="cp1252", errors="replace")
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "stdout", stream)
    monkeypatch.setattr(sys, "stderr", stream)

    _configure_windows_console()

    assert stream.encoding == "cp1252"


def test_get_config_path_uses_appdata_on_windows(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    appdata_dir = tmp_path / "Roaming"
    monkeypatch.setattr(i18n, "Path", type(tmp_path))
    monkeypatch.setattr(i18n.os, "name", "nt")
    monkeypatch.delenv("SANGER_CLI_CONFIG_DIR", raising=False)
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    monkeypatch.setenv("APPDATA", str(appdata_dir))

    assert i18n.get_config_dir() == appdata_dir / "sanger-cli"
    assert i18n.get_config_path() == appdata_dir / "sanger-cli" / "config.json"


def test_get_config_path_priority_on_windows(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    appdata_dir = tmp_path / "Roaming"
    xdg_dir = tmp_path / "xdg"
    custom_dir = tmp_path / "custom"

    monkeypatch.setattr(i18n, "Path", type(tmp_path))
    monkeypatch.setattr(i18n.os, "name", "nt")
    monkeypatch.setenv("APPDATA", str(appdata_dir))
    monkeypatch.delenv("SANGER_CLI_CONFIG_DIR", raising=False)
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)

    # 3rd priority: APPDATA
    assert i18n.get_config_path() == appdata_dir / "sanger-cli" / "config.json"

    # 2nd priority: XDG_CONFIG_HOME overrides APPDATA
    monkeypatch.setenv("XDG_CONFIG_HOME", str(xdg_dir))
    assert i18n.get_config_path() == xdg_dir / "sanger-cli" / "config.json"

    # 1st priority: SANGER_CLI_CONFIG_DIR overrides everything
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(custom_dir))
    assert i18n.get_config_path() == custom_dir / "config.json"

    # Fallback when all unset: ~/.config/sanger-cli/config.json
    monkeypatch.delenv("SANGER_CLI_CONFIG_DIR", raising=False)
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    monkeypatch.delenv("APPDATA", raising=False)
    expected_home = type(tmp_path).home()
    assert i18n.get_config_path() == expected_home / ".config" / "sanger-cli" / "config.json"


def test_resolve_target_dir_quoted_paths_and_root_parent_safety(
    tmp_path: Path,
) -> None:
    spaced = tmp_path / "My Sanger Samples"
    spaced.mkdir()

    assert _resolve_target_dir(tmp_path, f'"{spaced}"') == spaced.resolve()
    assert _resolve_target_dir(tmp_path, f"'{spaced}'") == spaced.resolve()
    assert _resolve_target_dir(tmp_path, '  "My Sanger Samples"  ') == spaced.resolve()

    # Drive/filesystem root has root.parent == root; resolving '..' must stay at root safely
    root = Path(tmp_path.resolve().anchor)
    assert root.parent == root
    assert _resolve_target_dir(root, "..") == root.resolve()


def test_menu_folder_explorer_parent_at_root_is_safe(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    i18n._current_lang = "en"
    root = Path(tmp_path.resolve().anchor)
    assert root.parent == root

    # Avoid listing the entire real filesystem root by stubbing directory listing
    monkeypatch.setattr(
        "sanger_cli.cli._print_directory_listing",
        lambda _work_dir, show_hidden=False: ([], []),
    )
    answers = iter(["2", "..", "0"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(answers))

    try:
        result = _menu_folder_explorer(root)
    finally:
        i18n._current_lang = None

    assert result == root.resolve()
    out = capsys.readouterr().out
    assert "Already at root directory" in out


def test_install_windows_ps1_launchers_and_github_wheel_fallback() -> None:
    script_path = Path(__file__).resolve().parent.parent / "install_windows.ps1"
    content = script_path.read_text(encoding="utf-8")

    # 1. Both .cmd launchers must invoke python -m sanger_cli directly (no .exe lock)
    assert '`"$VenvPython`" -m sanger_cli %*' in content
    assert "$VenvExe" not in content
    assert "sanger-cli.cmd" in content
    assert "sangercli.cmd" in content

    # 2. GitHub Releases wheel download before pure-Python fallback
    assert "https://api.github.com/repos/Bertan-Y/Sanger-cli/releases/latest" in content
    assert "Invoke-RestMethod" in content
    assert "-TimeoutSec 10" in content
    assert "win_amd64" in content
    assert "win32" in content
    assert "none-any.whl" in content
    assert '$InstalledMode = "github-wheel"' in content
    assert '$InstalledMode = "python-fallback"' in content
    assert content.index("github-wheel") < content.index("python-fallback")

    # 3. Basic balanced brace/paren check
    assert content.count("{") == content.count("}")
    assert content.count("(") == content.count(")")


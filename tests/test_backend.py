"""Tests for backend selection and routing in ``sanger_cli._backend``."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from sanger_cli import _backend, i18n
from sanger_cli.cli import main as cli_main


@pytest.mark.parametrize(
    ("raw_value", "expected"),
    [
        ("", "auto"),
        ("   ", "auto"),
        ("auto", "auto"),
        ("rust", "rust"),
        ("python", "python"),
        ("RUST", "rust"),
        ("Python", "python"),
        ("  AuTo  ", "auto"),
    ],
)
def test_get_backend_mode_normalization(
    monkeypatch: pytest.MonkeyPatch,
    raw_value: str,
    expected: str,
) -> None:
    """``get_backend_mode`` normalizes case/whitespace and defaults empty to ``auto``."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, raw_value)
    assert _backend.get_backend_mode() == expected


def test_get_backend_mode_unset_defaults_to_auto(monkeypatch: pytest.MonkeyPatch) -> None:
    """Unset ``SANGER_CLI_BACKEND`` defaults to ``auto``."""
    monkeypatch.delenv(_backend.BACKEND_ENV_VAR, raising=False)
    assert _backend.get_backend_mode() == "auto"


def test_get_backend_mode_invalid_raises_value_error(monkeypatch: pytest.MonkeyPatch) -> None:
    """Invalid ``SANGER_CLI_BACKEND`` values raise ``ValueError``."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "invalid")
    with pytest.raises(ValueError, match="SANGER_CLI_BACKEND"):
        _backend.get_backend_mode()


def test_rust_mode_raises_runtime_error_when_core_unavailable(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """``SANGER_CLI_BACKEND=rust`` raises ``RuntimeError`` if ``_core`` cannot be imported."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "rust")
    monkeypatch.setattr(_backend, "_import_core", lambda: None)
    with pytest.raises(RuntimeError, match="sanger_cli._core"):
        _backend.get_core_module()


def test_auto_mode_falls_back_to_python_when_core_unavailable(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """``SANGER_CLI_BACKEND=auto`` falls back to ``python`` if ``_core`` is missing."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "auto")
    monkeypatch.setattr(_backend, "_import_core", lambda: None)

    assert _backend.get_core_module() is None
    assert _backend.get_backend_name() == "python"
    assert _backend.is_rust_active() is False
    assert _backend.get_backend_version_tag() == "python"


def test_python_mode_returns_python_without_importing_core(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """``SANGER_CLI_BACKEND=python`` never imports ``_core``."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "python")

    def _fail_import() -> None:
        raise AssertionError("_import_core should not be called in python mode")

    monkeypatch.setattr(_backend, "_import_core", _fail_import)
    assert _backend.get_core_module() is None
    assert _backend.get_backend_name() == "python"
    assert _backend.is_rust_active() is False
    assert _backend.get_backend_version_tag() == "python"


def test_rust_mode_reports_rust_and_version_tag(monkeypatch: pytest.MonkeyPatch) -> None:
    """``SANGER_CLI_BACKEND=rust`` reports ``rust`` and includes core version tag."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "rust")
    dummy_core = SimpleNamespace(core_version=lambda: "2.0.0-test")
    monkeypatch.setattr(_backend, "_import_core", lambda: dummy_core)

    assert _backend.get_core_module() is dummy_core
    assert _backend.get_backend_name() == "rust"
    assert _backend.is_rust_active() is True
    assert _backend.get_backend_version_tag() == "rust (sanger-core 2.0.0-test)"


@pytest.mark.parametrize(
    ("backend_mode", "expected_tag"),
    [
        ("python", "[python]"),
        ("rust", "[rust]"),
    ],
)
def test_cli_version_shows_active_backend(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    backend_mode: str,
    expected_tag: str,
) -> None:
    """``cli_main(['--version'])`` prints the active backend tag."""
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("SANGER_CLI_LANG", "en")
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, backend_mode)
    i18n._current_lang = None

    try:
        with pytest.raises(SystemExit) as exc_info:
            cli_main(["--version"])
        assert exc_info.value.code == 0
    finally:
        i18n._current_lang = None

    captured = capsys.readouterr()
    output = captured.out + captured.err
    assert expected_tag in output

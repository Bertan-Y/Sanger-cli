"""Adaptive PEP 517 build backend for sanger-cli.

Uses `maturin` to compile the Rust PyO3 extension (`sanger_cli._core`) when
`cargo` is available and `SANGER_CLI_PURE_PYTHON=1` is not set. Otherwise,
transparently falls back to `setuptools.build_meta` for a pure-Python install.
"""

from __future__ import annotations

import os
import shutil
from typing import Any


_MATURIN_REQUIREMENT = "maturin>=1.4,<2.0"


def _use_maturin() -> bool:
    """Return True when the Rust/maturin build path should be used."""
    pure_python = os.environ.get("SANGER_CLI_PURE_PYTHON", "").strip().lower()
    if pure_python in {"1", "true", "yes"}:
        return False
    return shutil.which("cargo") is not None


def _backend() -> Any:
    """Import and return the active PEP 517 backend module."""
    if _use_maturin():
        import maturin

        return maturin
    import setuptools.build_meta as setuptools_meta

    return setuptools_meta


def get_requires_for_build_wheel(
    config_settings: dict[str, Any] | None = None,
) -> list[str]:
    if _use_maturin():
        return [_MATURIN_REQUIREMENT]
    return []


def get_requires_for_build_editable(
    config_settings: dict[str, Any] | None = None,
) -> list[str]:
    if _use_maturin():
        return [_MATURIN_REQUIREMENT]
    return []


def get_requires_for_build_sdist(
    config_settings: dict[str, Any] | None = None,
) -> list[str]:
    if _use_maturin():
        return [_MATURIN_REQUIREMENT]
    return []


def prepare_metadata_for_build_wheel(
    metadata_directory: str,
    config_settings: dict[str, Any] | None = None,
) -> str:
    return _backend().prepare_metadata_for_build_wheel(
        metadata_directory, config_settings=config_settings
    )


def prepare_metadata_for_build_editable(
    metadata_directory: str,
    config_settings: dict[str, Any] | None = None,
) -> str:
    return _backend().prepare_metadata_for_build_editable(
        metadata_directory, config_settings=config_settings
    )


def build_wheel(
    wheel_directory: str,
    config_settings: dict[str, Any] | None = None,
    metadata_directory: str | None = None,
) -> str:
    return _backend().build_wheel(
        wheel_directory,
        config_settings=config_settings,
        metadata_directory=metadata_directory,
    )


def build_editable(
    wheel_directory: str,
    config_settings: dict[str, Any] | None = None,
    metadata_directory: str | None = None,
) -> str:
    return _backend().build_editable(
        wheel_directory,
        config_settings=config_settings,
        metadata_directory=metadata_directory,
    )


def build_sdist(
    sdist_directory: str,
    config_settings: dict[str, Any] | None = None,
) -> str:
    return _backend().build_sdist(
        sdist_directory, config_settings=config_settings
    )

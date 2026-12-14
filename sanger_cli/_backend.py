"""Backend selection and Rust core routing for sanger-cli."""

from __future__ import annotations

import importlib
import os
from types import ModuleType
from typing import Optional

BACKEND_ENV_VAR = "SANGER_CLI_BACKEND"
VALID_MODES = ("auto", "rust", "python")


def get_backend_mode() -> str:
    """Return normalized backend mode from ``SANGER_CLI_BACKEND`` (default ``auto``)."""
    raw = os.environ.get(BACKEND_ENV_VAR, "")
    mode = raw.strip().lower()
    if not mode:
        return "auto"
    if mode not in VALID_MODES:
        raise ValueError(
            f"Invalid {BACKEND_ENV_VAR}={raw!r}; expected one of: {', '.join(VALID_MODES)}."
        )
    return mode


def _import_core() -> Optional[ModuleType]:
    """Attempt to import ``sanger_cli._core``, returning ``None`` if unavailable."""
    try:
        return importlib.import_module("sanger_cli._core")
    except ImportError:
        return None


def get_core_module() -> Optional[ModuleType]:
    """Return the compiled ``sanger_cli._core`` module if active, else ``None``.

    Raises ``RuntimeError`` when ``SANGER_CLI_BACKEND=rust`` and ``_core`` cannot be imported.
    """
    mode = get_backend_mode()
    if mode == "python":
        return None
    core = _import_core()
    if core is None and mode == "rust":
        raise RuntimeError(
            f"{BACKEND_ENV_VAR}='rust' is set, but 'sanger_cli._core' could not be imported. "
            "Build the Rust extension (e.g. with maturin) or use SANGER_CLI_BACKEND=python/auto."
        )
    return core


def get_backend_name() -> str:
    """Return the active backend name: ``'rust'`` or ``'python'``."""
    return "rust" if get_core_module() is not None else "python"


def is_rust_active() -> bool:
    """Return ``True`` when the Rust extension backend is active."""
    return get_backend_name() == "rust"


def get_backend_version_tag() -> str:
    """Return a human-readable backend version tag (e.g. ``'rust (sanger-core 2.0.0-alpha.1)'``)."""
    core = get_core_module()
    if core is None:
        return "python"
    core_version_fn = getattr(core, "core_version", None)
    version = core_version_fn() if callable(core_version_fn) else "unknown"
    return f"rust (sanger-core {version})"

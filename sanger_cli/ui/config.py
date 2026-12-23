"""Persistent UI view mode configuration (basic vs complex)."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

from ..i18n import load_config, save_config, t

SUPPORTED_UI_MODES = ("basic", "complex")
DEFAULT_UI_MODE = "basic"

_MODE_ALIASES = {
    "1": "basic",
    "basic": "basic",
    "basit": "basic",
    "simple": "basic",
    "2": "complex",
    "complex": "complex",
    "kompleks": "complex",
    "advanced": "complex",
    "detailed": "complex",
    "detayli": "complex",
    "detaylı": "complex",
}

_current_ui_mode: Optional[str] = None


def _normalize_ui_mode(raw: str) -> str:
    """Normalize a user-provided UI mode string or menu index."""
    cleaned = str(raw).strip().lower()
    if cleaned in _MODE_ALIASES:
        return _MODE_ALIASES[cleaned]
    raise ValueError(
        f"Unsupported UI mode: {raw!r}. Expected one of {SUPPORTED_UI_MODES}."
    )


def get_configured_ui_mode() -> Optional[str]:
    """Return the persisted UI mode from config.json if valid, else None."""
    raw = str(load_config().get("ui_mode", "")).strip().lower()
    if raw in SUPPORTED_UI_MODES:
        return raw
    return None


def save_ui_mode(mode: str) -> Path:
    """Persist the selected UI mode into config.json."""
    normalized = _normalize_ui_mode(mode)
    cfg = load_config()
    cfg["ui_mode"] = normalized
    return save_config(cfg)


def set_ui_mode(mode: str, persist: bool = False) -> str:
    """Set active UI mode for the current process, optionally persisting it."""
    global _current_ui_mode
    normalized = _normalize_ui_mode(mode)
    _current_ui_mode = normalized
    if persist:
        save_ui_mode(normalized)
    return normalized


def get_ui_mode() -> str:
    """Return the active UI mode ('basic' or 'complex')."""
    if _current_ui_mode in SUPPORTED_UI_MODES:
        return _current_ui_mode
    env_mode = os.environ.get("SANGER_CLI_UI_MODE", "").strip().lower()
    if env_mode in _MODE_ALIASES:
        return _MODE_ALIASES[env_mode]
    cfg_mode = get_configured_ui_mode()
    if cfg_mode in SUPPORTED_UI_MODES:
        return cfg_mode
    return DEFAULT_UI_MODE


def init_ui_mode(cli_mode: Optional[str] = None) -> str:
    """Initialize active UI mode from CLI flag, env var, config.json, or default."""
    global _current_ui_mode
    if cli_mode:
        return set_ui_mode(cli_mode, persist=False)
    _current_ui_mode = None
    return get_ui_mode()


def toggle_ui_mode(persist: bool = True) -> str:
    """Toggle between 'basic' and 'complex' view modes."""
    next_mode = "complex" if get_ui_mode() == "basic" else "basic"
    return set_ui_mode(next_mode, persist=persist)


def prompt_ui_mode_selection() -> str:
    """Interactively prompt the user to select Basic or Complex UI mode."""
    current = get_ui_mode()
    current_label = t(f"settings.ui.mode.{current}")
    print(t("settings.ui.title"))
    print(t("settings.ui.current", mode=current_label))
    print(t("settings.ui.opt1"))
    print(t("settings.ui.opt2"))
    while True:
        try:
            raw = input(t("settings.ui.prompt")).strip()
        except EOFError:
            return current
        if not raw or raw == "0":
            return current
        try:
            chosen = _normalize_ui_mode(raw)
        except ValueError:
            print(t("settings.ui.invalid"))
            continue
        return set_ui_mode(chosen, persist=True)

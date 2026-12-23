"""ANSI color palette, stripping, alignment, and terminal capability helpers."""

from __future__ import annotations

import os
import re
import shutil
import sys
from typing import Dict, Optional, TextIO

ANSI_RE = re.compile(r"\x1b\[[0-9;]*m")
_RESET = "\x1b[0m"

PALETTE: Dict[str, str] = {
    # Calm matte palette for Basic mode
    "title": "1;38;5;111",
    "accent": "38;5;111",
    "muted": "38;5;244",
    "divider": "38;5;239",
    "high": "38;5;78",
    "medium": "38;5;221",
    "low": "38;5;210",
    "selected": "48;5;235;38;5;255",
    # Richer structured palette for Complex mode
    "cx_brand": "1;38;5;44",
    "cx_border": "38;5;240",
    "cx_badge_rust": "38;5;42",
    "cx_badge_lang": "38;5;75",
    "cx_cyan": "38;5;81",
    "cx_selected": "48;5;236;38;5;255",
    "cx_fail_row": "48;5;52;38;5;255",
    # 4-channel Sanger DNA colors
    "base_A": "38;5;78",
    "base_T": "38;5;203",
    "base_G": "38;5;220",
    "base_C": "38;5;75",
    "base_N": "1;38;5;213",
}

_TRUTHY = frozenset({"1", "true", "yes", "on"})


def strip_ansi(text: str) -> str:
    """Remove ANSI SGR escape sequences from text."""
    return ANSI_RE.sub("", text)


def visible_len(text: str) -> int:
    """Return printable character length ignoring ANSI escape sequences."""
    return len(strip_ansi(text))


def enable_windows_ansi() -> None:
    """Enable virtual terminal ANSI processing on Windows consoles."""
    if sys.platform != "win32":
        return
    try:
        import ctypes

        kernel32 = ctypes.windll.kernel32  # type: ignore[attr-defined]
        handle = kernel32.GetStdHandle(-11)  # STD_OUTPUT_HANDLE
        mode = ctypes.c_uint32()
        if kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
            kernel32.SetConsoleMode(handle, mode.value | 0x0004)
    except Exception:
        pass


def colors_enabled(stream: Optional[TextIO] = None) -> bool:
    """Return True if ANSI colors should be emitted for the target stream."""
    if os.environ.get("NO_COLOR", "") != "":
        return False
    if os.environ.get("SANGER_CLI_NO_COLOR", "").strip().lower() in _TRUTHY:
        return False
    if os.environ.get("TERM", "").strip().lower() == "dumb":
        return False
    if os.environ.get("SANGER_CLI_COLOR", "").strip().lower() in _TRUTHY:
        return True
    if os.environ.get("FORCE_COLOR", "").strip().lower() in _TRUTHY:
        return True
    target = stream if stream is not None else sys.stdout
    isatty = getattr(target, "isatty", None)
    if callable(isatty):
        try:
            return bool(isatty())
        except Exception:
            return False
    return False


def style(
    text: str,
    token: str,
    *,
    bold: bool = False,
    use_color: Optional[bool] = None,
) -> str:
    """Wrap text with ANSI SGR styling for the named palette token."""
    enabled = colors_enabled() if use_color is None else use_color
    if not enabled or not text:
        return text
    code = PALETTE.get(token, "")
    if not code:
        return text
    if bold and not code.startswith("1;"):
        code = f"1;{code}"
    return f"\x1b[{code}m{text}{_RESET}"


def pad_visible(text: str, width: int, align: str = "left") -> str:
    """Pad text to a target visible width ignoring ANSI escape sequences."""
    gap = width - visible_len(text)
    if gap <= 0:
        return text
    if align == "right":
        return (" " * gap) + text
    if align == "center":
        left = gap // 2
        right = gap - left
        return (" " * left) + text + (" " * right)
    return text + (" " * gap)


def truncate_plain(text: str, max_len: int) -> str:
    """Truncate a plain string cleanly with an ellipsis if it exceeds max_len."""
    if max_len <= 0:
        return ""
    if len(text) <= max_len:
        return text
    if max_len <= 3:
        return text[:max_len]
    return text[: max_len - 3] + "..."


def get_terminal_width(default: int = 96) -> int:
    """Return current terminal width clamped to at least 76 columns."""
    cols = shutil.get_terminal_size((default, 30)).columns
    return max(76, int(cols))

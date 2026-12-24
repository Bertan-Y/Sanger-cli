"""Rotating DNA double-helix terminal spinner for long-running CLI tasks."""

from __future__ import annotations

import os
import sys
import threading
from typing import Optional, TextIO, Tuple

# Fixed-width (15-char) Unicode/ASCII DNA double-helix rotation frames.
DNA_HELIX_FRAMES: Tuple[str, ...] = (
    "(A═T)─×─(C≡G)─×",
    "(A─T)╱ ╲(C─G)╱ ",
    "│T─A│   │G≡C│  ",
    "(T─A)╲ ╱(G─C)╲ ",
    "(T═A)─×─(G≡C)─×",
    "(T─A)╱ ╲(G─C)╱ ",
    "│A─T│   │C≡G│  ",
    "(A─T)╲ ╱(C─G)╲ ",
    "×─(A═T)─×─(C≡G)",
    " ╲(A─T)╱ ╲(C─G)",
)


class DnaSpinner:
    """Thread-safe rotating DNA double-helix spinner context manager.

    Animates in-place using ``\\r\\x1b[2K`` only when ``stream.isatty()`` is
    True (or when ``SANGER_CLI_SPINNER=1`` is set in the environment). In
    non-TTY environments (pipes, redirects, pytest ``capsys``), animation is
    suppressed while ``write_line`` still prints clean newline-terminated text.
    """

    def __init__(
        self,
        message: str = "",
        interval: float = 0.12,
        stream: Optional[TextIO] = None,
    ) -> None:
        self._message = message
        self._interval = max(0.01, float(interval))
        self._stream: TextIO = stream if stream is not None else sys.stderr
        self._lock = threading.RLock()
        self._stop_event = threading.Event()
        self._thread: Optional[threading.Thread] = None
        self._frame_idx = 0
        self._enabled = self._is_enabled()

    def _is_enabled(self) -> bool:
        if os.environ.get("SANGER_CLI_JSON") == "1":
            return False
        if os.environ.get("SANGER_CLI_SPINNER") == "1":
            return True
        isatty = getattr(self._stream, "isatty", None)
        if callable(isatty):
            try:
                return bool(isatty())
            except Exception:
                return False
        return False

    def _format_line(self, frame: str) -> str:
        if self._message:
            return f"{frame} {self._message}"
        return frame

    def _render_locked(self) -> None:
        if not self._enabled:
            return
        frame = DNA_HELIX_FRAMES[self._frame_idx % len(DNA_HELIX_FRAMES)]
        try:
            self._stream.write(f"\r\x1b[2K{self._format_line(frame)}")
            self._stream.flush()
        except Exception:
            pass

    def _clear_locked(self) -> None:
        if not self._enabled:
            return
        try:
            self._stream.write("\r\x1b[2K")
            self._stream.flush()
        except Exception:
            pass

    def _run(self) -> None:
        with self._lock:
            self._render_locked()
        while not self._stop_event.wait(self._interval):
            with self._lock:
                if self._stop_event.is_set():
                    break
                self._frame_idx = (self._frame_idx + 1) % len(DNA_HELIX_FRAMES)
                self._render_locked()

    def update(self, message: str) -> None:
        """Dynamically update the spinner status text."""
        with self._lock:
            self._message = message
            if self._enabled and not self._stop_event.is_set():
                self._render_locked()

    def write_line(self, text: str) -> None:
        """Clear the spinner line, print ``text``, and redraw the spinner below."""
        with self._lock:
            if self._enabled:
                self._clear_locked()
            try:
                self._stream.write(f"{text}\n")
                self._stream.flush()
            except Exception:
                pass
            if self._enabled and not self._stop_event.is_set():
                self._render_locked()

    def __enter__(self) -> "DnaSpinner":
        if self._enabled:
            self._stop_event.clear()
            self._thread = threading.Thread(target=self._run, daemon=True)
            self._thread.start()
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> bool:
        self._stop_event.set()
        if self._thread is not None:
            self._thread.join(timeout=max(1.0, self._interval * 5))
            self._thread = None
        with self._lock:
            self._clear_locked()
        return False

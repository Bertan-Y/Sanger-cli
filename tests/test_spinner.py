"""Tests for sanger_cli.spinner.DnaSpinner and DNA_HELIX_FRAMES."""

from __future__ import annotations

import io
import threading
import time

import pytest

from sanger_cli.spinner import DNA_HELIX_FRAMES, DnaSpinner


class _FakeTTY(io.StringIO):
    """Thread-safe StringIO subclass simulating an interactive TTY."""

    def __init__(self, tty: bool = True) -> None:
        super().__init__()
        self._tty = tty
        self._io_lock = threading.Lock()

    def isatty(self) -> bool:
        return self._tty

    def write(self, s: str) -> int:
        with self._io_lock:
            return super().write(s)

    def getvalue(self) -> str:
        with self._io_lock:
            return super().getvalue()


def test_dna_helix_frames_fixed_width() -> None:
    assert 8 <= len(DNA_HELIX_FRAMES) <= 12
    widths = {len(frame) for frame in DNA_HELIX_FRAMES}
    assert len(widths) == 1
    assert next(iter(widths)) > 0


def test_spinner_tty_renders_frames_update_write_line_and_clears(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("SANGER_CLI_SPINNER", raising=False)
    tty = _FakeTTY(tty=True)

    with DnaSpinner("Başlatılıyor...", interval=0.02, stream=tty) as sp:
        assert sp._thread is not None
        assert sp._thread.is_alive()
        deadline = time.monotonic() + 1.0
        while time.monotonic() < deadline:
            if sum(1 for f in DNA_HELIX_FRAMES if f in tty.getvalue()) >= 2:
                break
            time.sleep(0.02)
        sp.update("Güncel durum")
        sp.write_line("[1/2] Örnek sorgulanıyor")
        deadline = time.monotonic() + 1.0
        while time.monotonic() < deadline:
            if "Güncel durum" in tty.getvalue():
                break
            time.sleep(0.02)

    assert sp._thread is None
    out = tty.getvalue()
    rendered_frames = [f for f in DNA_HELIX_FRAMES if f in out]
    assert len(rendered_frames) >= 2
    assert "\r\x1b[2K" in out
    assert "Başlatılıyor..." in out
    assert "Güncel durum" in out
    assert "\r\x1b[2K[1/2] Örnek sorgulanıyor\n" in out
    assert out.endswith("\r\x1b[2K")


def test_spinner_tty_cleans_up_on_exception(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("SANGER_CLI_SPINNER", raising=False)
    tty = _FakeTTY(tty=True)

    with pytest.raises(RuntimeError, match="boom"):
        with DnaSpinner("Çalışıyor...", interval=0.02, stream=tty) as sp:
            worker = sp._thread
            time.sleep(0.05)
            raise RuntimeError("boom")

    assert sp._thread is None
    assert worker is not None and not worker.is_alive()
    assert tty.getvalue().endswith("\r\x1b[2K")


def test_spinner_non_tty_emits_no_animation(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("SANGER_CLI_SPINNER", raising=False)
    pipe = _FakeTTY(tty=False)

    with DnaSpinner("Sessiz mod", interval=0.02, stream=pipe) as sp:
        assert sp._thread is None
        time.sleep(0.06)
        sp.update("Değişti")
        sp.write_line("[1/1] Tamamlandı")

    out = pipe.getvalue()
    assert "\r" not in out
    assert "\x1b[2K" not in out
    assert out == "[1/1] Tamamlandı\n"


def test_spinner_env_override_forces_animation(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("SANGER_CLI_SPINNER", "1")
    pipe = _FakeTTY(tty=False)

    with DnaSpinner("Env override", interval=0.02, stream=pipe) as sp:
        assert sp._thread is not None
        time.sleep(0.08)

    out = pipe.getvalue()
    assert "\r\x1b[2K" in out
    assert "Env override" in out
    assert out.endswith("\r\x1b[2K")

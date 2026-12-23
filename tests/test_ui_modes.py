"""Tests for dual-mode UI (basic default + complex), live preview, and Settings option 5."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from sanger_cli import i18n
from sanger_cli.cli import _menu_settings, main as cli_main, run_interactive
from sanger_cli.qc import QCThresholds, evaluate_sample
from sanger_cli.ui import (
    DEFAULT_UI_MODE,
    classify_quality_tier,
    get_ui_mode,
    init_ui_mode,
    render_main_screen,
    render_qc_screen,
    save_ui_mode,
    set_ui_mode,
    strip_ansi,
)
from tests.conftest import write_synthetic_ab1


@pytest.fixture(autouse=True)
def _isolate_ui_and_i18n(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_UI_MODE", raising=False)
    monkeypatch.delenv("SANGER_CLI_LANG", raising=False)
    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.delenv("SANGER_CLI_COLOR", raising=False)
    i18n._current_lang = "tr"
    init_ui_mode(None)
    yield
    i18n._current_lang = None
    init_ui_mode(None)


def test_default_ui_mode_is_basic_and_priority(monkeypatch: pytest.MonkeyPatch) -> None:
    assert DEFAULT_UI_MODE == "basic"
    assert get_ui_mode() == "basic"

    # Persist complex to config.json
    cfg_path = save_ui_mode("complex")
    data = json.loads(cfg_path.read_text(encoding="utf-8"))
    assert data["ui_mode"] == "complex"
    assert init_ui_mode(None) == "complex"

    # Env var overrides config.json
    monkeypatch.setenv("SANGER_CLI_UI_MODE", "basic")
    assert get_ui_mode() == "basic"

    # CLI flag overrides env var without leaking on next init_ui_mode(None)
    assert init_ui_mode("complex") == "complex"
    assert get_ui_mode() == "complex"
    assert init_ui_mode(None) == "basic"


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_menu_settings_option_5_persists_ui_mode(
    lang: str,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    i18n.set_lang(lang)
    answers = iter(["5", "2", "5", "1", "0"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(answers))

    _menu_settings()
    out = capsys.readouterr().out
    assert get_ui_mode() == "basic"
    if lang == "tr":
        assert "Görünüm Modu (Basit / Kompleks)" in out
        assert "Kompleks" in out
        assert "Basit" in out
    else:
        assert "View Mode (Basic / Complex)" in out
        assert "Complex" in out
        assert "Basic" in out


@pytest.mark.parametrize("mode", ["basic", "complex"])
@pytest.mark.parametrize("lang", ["tr", "en"])
def test_render_main_screen_backward_compat(tmp_path: Path, mode: str, lang: str) -> None:
    i18n.set_lang(lang)
    text = render_main_screen(
        tmp_path,
        QCThresholds(),
        counts={"total_files": 4, "ab1": 3, "fastq": 1, "fasta": 0},
        ui_mode=mode,
        backend_name="python",
        version="2.0.0",
        use_color=False,
    )
    line_4 = [ln for ln in text.splitlines() if ln.strip().startswith("4 ")][0]
    assert "BLAST" in line_4
    assert "NCBI BLAST" not in line_4

    line_6 = [ln for ln in text.splitlines() if ln.strip().startswith("6 ")][0]
    assert ("Ayarlar" if lang == "tr" else "Settings") in line_6

    if lang == "tr":
        assert "Klasör Gezgini (İçeriği Gör / Klasör Değiştir)" in text
    else:
        assert "Folder Explorer (List Contents / Change Directory)" in text


def test_run_interactive_toggle_v_and_advanced_g(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    answers = iter(["v", "g", "0", "v", "0"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(answers))

    rc = run_interactive(tmp_path)
    assert rc == 0
    assert get_ui_mode() == "basic"
    out = capsys.readouterr().out
    assert "Gelişmiş Araçlar" in out
    assert "1. KALİTE & İNCELEME" in out


def test_qc_screen_basic_and_complex_sequence_preview_and_colors(tmp_path: Path) -> None:
    high_ab1 = write_synthetic_ab1(
        tmp_path / "plate_A01_F.ab1",
        sample_id="A01_HIGH",
        length=620,
        qualities=[38] * 620,
        seed=1,
    )
    med_ab1 = write_synthetic_ab1(
        tmp_path / "plate_B02_F.ab1",
        sample_id="B02_MED",
        length=560,
        qualities=[24] * 560,
        seed=2,
    )
    low_ab1 = write_synthetic_ab1(
        tmp_path / "plate_C03_F.ab1",
        sample_id="C03_LOW",
        length=300,
        qualities=[25 if i < 30 else 10 for i in range(300)],
        secondary_peak_indices=list(range(30, 300, 2)),
        seed=3,
    )

    th = QCThresholds()
    results = [evaluate_sample(p, th) for p in (high_ab1, med_ab1, low_ab1)]
    assert [classify_quality_tier(r, th) for r in results] == ["high", "medium", "low"]

    # Basic mode with color
    basic_colored = render_qc_screen(results, th, selected_idx=2, ui_mode="basic", use_color=True)
    assert "\x1b[38;5;78m" in basic_colored  # high green
    assert "\x1b[38;5;221m" in basic_colored  # medium amber
    assert "\x1b[38;5;210m" in basic_colored  # low red
    assert "plate_C03_F.ab1" in strip_ansi(basic_colored)
    assert any(ch in strip_ansi(basic_colored) for ch in "▁▂▃▄▅▆▇█")

    # Switching selected_idx updates preview filename
    basic_first = strip_ansi(render_qc_screen(results, th, selected_idx=0, ui_mode="basic", use_color=False))
    assert "Seçili Dizi: plate_A01_F.ab1" in basic_first
    assert "\x1b[" not in basic_first

    # Complex mode renders KPI cards, sparkbars, 4-channel trace, and 96-well plate grid
    cx_plain = strip_ansi(render_qc_screen(results, th, selected_idx=2, ui_mode="complex", use_color=False))
    assert "TOPLAM ÖRNEK" in cx_plain
    assert "[PASS]" in cx_plain
    assert "[WARN]" in cx_plain
    assert "[FAIL]" in cx_plain
    assert "96-Kuyucuk Plaka Özeti" in cx_plain
    assert "◎" in cx_plain
    assert "█" in cx_plain


def test_cli_trace_and_ui_flag(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    ab1 = write_synthetic_ab1(
        tmp_path / "trace_A01.ab1",
        sample_id="T1",
        length=180,
        qualities=[35] * 180,
        seed=9,
    )
    rc_basic = cli_main(["trace", str(ab1), "--start", "10", "--width", "20"])
    assert rc_basic == 0
    out_basic = capsys.readouterr().out
    assert "Seçili Dizi: trace_A01.ab1" in out_basic

    rc_cx = cli_main(["--ui", "complex", "trace", str(ab1), "--width", "20"])
    assert rc_cx == 0
    out_cx = capsys.readouterr().out
    assert "Kromatogram: trace_A01.ab1" in out_cx

    rc_missing = cli_main(["trace", str(tmp_path / "missing.ab1")])
    assert rc_missing == 1

    # FASTQ trace works cleanly too
    fq = tmp_path / "read.fastq"
    fq.write_text("@read\n" + ("ACGT" * 20) + "\n+\n" + ("I" * 80) + "\n", encoding="utf-8")
    assert cli_main(["trace", str(fq)]) == 0

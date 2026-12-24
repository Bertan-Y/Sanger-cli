"""Tests for interactive folder inspection and directory navigation in sanger-cli."""

from __future__ import annotations

from pathlib import Path

import pytest

from sanger_cli import i18n
from sanger_cli.cli import (
    _format_size,
    _list_directory_contents,
    _menu_folder_explorer,
    _resolve_target_dir,
    run_interactive,
)


@pytest.fixture(autouse=True)
def _isolate_i18n(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Isolate i18n config and reset language before each test."""
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_LANG", raising=False)
    i18n._current_lang = "tr"
    yield
    i18n._current_lang = None


def _feed_inputs(monkeypatch: pytest.MonkeyPatch, answers: list[str]) -> None:
    it = iter(answers)

    def _fake_input(_prompt: str = "") -> str:
        return next(it)

    monkeypatch.setattr("builtins.input", _fake_input)


def test_format_size_units() -> None:
    assert _format_size(512) == "512 B"
    assert _format_size(1536) == "1.5 KB"
    assert _format_size(3 * 1024 * 1024) == "3.0 MB"


def test_list_directory_contents_and_hidden_toggle(tmp_path: Path) -> None:
    (tmp_path / "zeta_dir").mkdir()
    (tmp_path / "alpha_dir").mkdir()
    (tmp_path / ".hidden_dir").mkdir()

    (tmp_path / "sample.ab1").write_bytes(b"A" * 2048)
    (tmp_path / "reads.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    (tmp_path / "seq.fasta").write_text(">s1\nACGT\n", encoding="utf-8")
    (tmp_path / "report.xlsx").write_bytes(b"X" * 100)
    (tmp_path / "notes.txt").write_text("hello", encoding="utf-8")
    (tmp_path / "raw.bin").write_bytes(b"B" * 10)
    (tmp_path / ".secret.ab1").write_bytes(b"S" * 50)

    subdirs, files = _list_directory_contents(tmp_path, show_hidden=False)
    assert [d.name for d in subdirs] == ["alpha_dir", "zeta_dir"]
    assert [f.name for f in files] == [
        "notes.txt",
        "raw.bin",
        "reads.fastq",
        "report.xlsx",
        "sample.ab1",
        "seq.fasta",
    ]
    by_name = {f.name: f for f in files}
    assert by_name["sample.ab1"].file_type == "AB1"
    assert by_name["sample.ab1"].size_human == "2.0 KB"
    assert by_name["reads.fastq"].file_type == "FASTQ"
    assert by_name["seq.fasta"].file_type == "FASTA"
    assert by_name["report.xlsx"].file_type == "XLSX"
    assert by_name["notes.txt"].file_type == "TXT"
    assert by_name["raw.bin"].file_type == "OTHER"
    assert by_name["raw.bin"].size_human == "10 B"

    subdirs_h, files_h = _list_directory_contents(tmp_path, show_hidden=True)
    assert [d.name for d in subdirs_h] == [".hidden_dir", "alpha_dir", "zeta_dir"]
    assert any(f.name == ".secret.ab1" for f in files_h)


def test_resolve_target_dir_variants(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    sub = tmp_path / "sub folder"
    nested = sub / "nested"
    nested.mkdir(parents=True)
    a_file = tmp_path / "file.txt"
    a_file.write_text("x", encoding="utf-8")

    fake_home = tmp_path / "fake_home"
    fake_home.mkdir()
    monkeypatch.setenv("HOME", str(fake_home))
    monkeypatch.setenv("USERPROFILE", str(fake_home))
    monkeypatch.delenv("HOMEDRIVE", raising=False)
    monkeypatch.delenv("HOMEPATH", raising=False)

    assert _resolve_target_dir(tmp_path, "~") == fake_home.resolve()
    assert _resolve_target_dir(nested, "..") == sub.resolve()
    assert _resolve_target_dir(tmp_path, f'"{sub}"') == sub.resolve()
    assert _resolve_target_dir(tmp_path, f"'{nested}'") == nested.resolve()
    assert _resolve_target_dir(tmp_path, "sub folder/nested") == nested.resolve()
    assert _resolve_target_dir(tmp_path, "") is None
    assert _resolve_target_dir(tmp_path, "does_not_exist") is None
    assert _resolve_target_dir(tmp_path, str(a_file)) is None


def test_menu_folder_explorer_navigation_and_mkdir(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    i18n.set_lang("en")
    sub = tmp_path / "samples_run1"
    sub.mkdir()
    (sub / ".hidden.ab1").write_bytes(b"H" * 16)
    (sub / "s1.ab1").write_bytes(b"A" * 1024)

    # Sequence:
    # 1 -> enter subfolder '1' (samples_run1)
    # 6 -> toggle hidden files ON (shows .hidden.ab1)
    # 2 -> go to parent (..)
    # 5 -> create new folder 'new_batch', enter it ('y')
    # 0 -> return with new_batch
    _feed_inputs(monkeypatch, ["1", "1", "6", "2", "5", "new_batch", "y", "0"])
    result_dir = _menu_folder_explorer(tmp_path)

    assert result_dir == (tmp_path / "new_batch").resolve()
    assert result_dir.is_dir()

    out = capsys.readouterr().out
    assert "Folder Explorer" in out
    assert ".hidden.ab1" in out
    assert "Hidden files: Shown" in out
    assert "Folder created:" in out


def test_menu_folder_explorer_direct_d_shortcut_and_path_tr(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    i18n.set_lang("tr")
    d1 = tmp_path / "alt_klasor"
    d2 = tmp_path / "diger_klasor"
    d1.mkdir()
    d2.mkdir()

    # 'd1' enters alt_klasor directly, '3' jumps to quoted d2, '0' returns
    _feed_inputs(monkeypatch, ["d1", "3", f'"{d2}"', "0"])
    result_dir = _menu_folder_explorer(tmp_path)

    assert result_dir == d2.resolve()
    out = capsys.readouterr().out
    assert "Klasör Gezgini" in out
    assert "Çalışma klasörü değiştirildi" in out


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_run_interactive_option_7_and_shortcuts(
    lang: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    i18n.set_lang(lang)
    sub_a = tmp_path / "batch_a"
    sub_b = tmp_path / "batch_b"
    sub_a.mkdir()
    sub_b.mkdir()
    (sub_a / "read1.ab1").write_bytes(b"A" * 512)
    (sub_b / "read2.fastq").write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")

    # 1) 'ls' lists current dir (tmp_path)
    # 2) '7' opens folder explorer -> 'd1' enters batch_a -> '0' returns to main menu with batch_a
    # 3) '..' jumps back to tmp_path
    # 4) 'cd "<sub_b>"' changes directly to batch_b (quoted drag-and-drop)
    # 5) 'cd nonexistent_dir' prints localized error and stays in batch_b
    # 6) '0' exits
    _feed_inputs(
        monkeypatch,
        [
            "ls",
            "7",
            "d1",
            "0",
            "..",
            f'cd "{sub_b}"',
            "cd nonexistent_dir",
            "0",
        ],
    )
    rc = run_interactive(tmp_path)
    assert rc == 0

    out = capsys.readouterr().out
    if lang == "tr":
        assert "Klasör Gezgini (İçeriği Gör / Klasör Değiştir)" in out
        assert "Klasör bulunamadı veya geçersiz yol" in out
    else:
        assert "Folder Explorer (List Contents / Change Directory)" in out
        assert "Folder not found or invalid path" in out

    assert str(sub_a.resolve()) in out
    assert str(sub_b.resolve()) in out
    assert "read2.fastq" in out or str(sub_b.resolve()) in out

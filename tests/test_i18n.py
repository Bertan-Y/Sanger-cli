"""Tests for Turkish/English internationalization (i18n) in sanger-cli."""

from __future__ import annotations

import json
from pathlib import Path

import openpyxl
import pytest

from sanger_cli import i18n
from sanger_cli.blast_excel import BlastHit, SampleBlastResult, export_blast_excel
from sanger_cli.cli import main as cli_main
from sanger_cli.qc import QCThresholds, SampleQC, format_qc_report, write_qc_reports


@pytest.fixture(autouse=True)
def _reset_i18n(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Isolate config dir and reset active language for every test."""
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_LANG", raising=False)
    i18n._current_lang = None
    yield
    i18n._current_lang = None


def test_non_interactive_defaults_to_tr() -> None:
    lang = i18n.init_lang(cli_lang=None, interactive=False)
    assert lang == "tr"
    assert i18n.get_lang() == "tr"
    assert not i18n.get_config_path().exists()


def test_first_run_interactive_prompt_persists_choice(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr("builtins.input", lambda _prompt="": "2")
    lang = i18n.init_lang(cli_lang=None, interactive=True)
    assert lang == "en"
    assert i18n.get_lang() == "en"

    cfg_path = i18n.get_config_path()
    assert cfg_path.is_file()
    data = json.loads(cfg_path.read_text(encoding="utf-8"))
    assert data["lang"] == "en"

    # Subsequent run without flag/env loads persisted language without prompting
    i18n._current_lang = None
    monkeypatch.setattr("builtins.input", lambda _prompt="": (_ for _ in ()).throw(AssertionError("should not prompt")))
    assert i18n.init_lang(cli_lang=None, interactive=True) == "en"


def test_qc_reports_localized_en(tmp_path: Path) -> None:
    i18n.set_lang("en")
    bad = SampleQC(
        filename="bad.ab1",
        sample_id="bad",
        path=tmp_path / "bad.ab1",
        is_recalled=False,
        length=100,
        mean_qv=12.0,
        median_qv=11.0,
        q20_bp=20,
        q20_pct=20.0,
        q30_bp=5,
        q30_pct=5.0,
        crl20=15,
        gc_pct=50.0,
        n_count=2,
        clean_peak_pct=40.0,
        spac=11.0,
        sn_min=5,
        passed=False,
        fail_reasons=[i18n.t("qc.fail.len", min_len=300, length=100)],
    )
    txt = format_qc_report([bad], out_dir=tmp_path, thresholds=QCThresholds())
    assert "QUALITY CONTROL REPORT" in txt
    assert "FAIL" in txt

    all_p, bad_p = write_qc_reports([bad], tmp_path)
    assert all_p.name == "qc_report_all_samples.txt"
    assert bad_p.name == "qc_report_failed_samples.txt"
    assert "FAILED SANGER SAMPLES QUALITY REPORT" in bad_p.read_text(encoding="utf-8")


def test_blast_excel_localized_en(tmp_path: Path) -> None:
    i18n.set_lang("en")
    sample = SampleBlastResult(
        sample_name="S1",
        seq_length=500,
        mean_qv=35.0,
        q20_pct=92.0,
        crl20=450,
        clean_peak_pct=88.0,
        qc_status="PASS",
        hits=[
            BlastHit(
                rank=1,
                accession="NR_123456.1",
                species="Aspergillus niger",
                strain="ATCC 16888",
                identity_pct=99.5,
                query_cover_pct=98.0,
                evalue="0.0",
                bit_score=900.0,
                align_len=490,
                mismatches=0,
                gaps=0,
                hit_def="Aspergillus niger strain ATCC 16888",
            )
        ],
    )
    out_xlsx = tmp_path / "blast_en.xlsx"
    export_blast_excel([sample], out_xlsx)

    wb = openpyxl.load_workbook(str(out_xlsx))
    assert "Summary" in wb.sheetnames
    ws_sum = wb["Summary"]
    assert ws_sum.cell(1, 1).value == "Sample Name"
    ws_s1 = wb["S1"]
    assert "Sample: S1" in str(ws_s1.cell(1, 1).value)
    assert ws_s1.cell(3, 1).value == "Rank"


def test_cli_lang_flag_en_help(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as exc:
        cli_main(["--lang", "en", "--help"])
    assert exc.value.code == 0
    out = capsys.readouterr().out
    assert "Interactive Mode:" in out
    assert "Subcommands:" in out

"""Unit tests for Phase 5 Part 2: HTML/SVG report, SQLite BLAST cache, Session, NCBI_API_KEY, and taxonomic warnings."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict

import openpyxl
import pytest

from sanger_cli.blast_excel import (
    BlastHit,
    _build_sample_result,
    _poll_qblast,
    _submit_qblast,
    compute_taxonomic_warning,
    export_blast_excel,
)
from sanger_cli.blast_providers import (
    _get_http_session,
    clear_blast_cache,
    get_ncbi_api_key,
    query_provider,
)
from sanger_cli.report import extract_well_position, generate_html_report
from tests.conftest import write_synthetic_ab1


def test_extract_well_position_and_html_report(tmp_path: Path) -> None:
    assert extract_well_position("sample_A01_F.ab1") == "A01"
    assert extract_well_position("plate1-e12-R.ab1") == "E12"
    assert extract_well_position("B3_seq.ab1") == "B03"
    assert extract_well_position("no_well_here.ab1") is None

    f1 = tmp_path / "sample_A01_F.ab1"
    f2 = tmp_path / "sample_E12_R.ab1"
    f3 = tmp_path / "plain_sample.ab1"
    write_synthetic_ab1(f1, sample_id="S_A01", length=600, qualities=[35] * 600)
    write_synthetic_ab1(f2, sample_id="S_E12", length=200, qualities=[12] * 200)
    write_synthetic_ab1(f3, sample_id="S_PLAIN", length=550, qualities=[28] * 550)

    out_html = tmp_path / "out" / "plate_report.html"
    written = generate_html_report([f1, f2, f3], out_html, max_traces=2)
    assert written == out_html
    assert out_html.exists()

    content = out_html.read_text(encoding="utf-8")
    assert "<!DOCTYPE html>" in content
    assert 'data-well="A01"' in content
    assert 'data-well="E12"' in content
    assert 'data-well="A02"' in content  # plain_sample placed sequentially
    assert "http://" not in content and "https://" not in content  # strictly offline
    assert 'id="chromSvg"' in content
    assert '"has_trace":true' in content
    assert '"has_trace":false' in content  # 3rd sample exceeds max_traces=2


def test_sqlite_blast_cache_hit_bypass_and_clear(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_NO_CACHE", raising=False)

    call_count = 0

    def _fake_bold(seq: str, database: str = "COX1", hitlist_size: int = 10, timeout: int = 45):
        nonlocal call_count
        call_count += 1
        return [
            BlastHit(
                rank=1,
                accession="BOLD123",
                species="Apis mellifera",
                strain="-",
                identity_pct=99.5,
                query_cover_pct=100.0,
                evalue="0",
                bit_score=500.0,
                align_len=100,
                mismatches=0,
                gaps=0,
                hit_def="Apis mellifera",
            )
        ]

    monkeypatch.setattr("sanger_cli.blast_providers.query_bold", _fake_bold)

    seq = "ACGT" * 20
    hits1 = query_provider(seq, provider="bold", database="COX1", hitlist_size=5)
    hits2 = query_provider(seq, provider="bold", database="COX1", hitlist_size=5)
    assert len(hits1) == 1
    assert hits1 == hits2
    assert call_count == 1  # second call served from SQLite cache

    # Bypass cache when SANGER_CLI_NO_CACHE=1
    monkeypatch.setenv("SANGER_CLI_NO_CACHE", "1")
    query_provider(seq, provider="bold", database="COX1", hitlist_size=5)
    assert call_count == 2

    monkeypatch.delenv("SANGER_CLI_NO_CACHE", raising=False)
    removed = clear_blast_cache()
    assert removed == 1

    query_provider(seq, provider="bold", database="COX1", hitlist_size=5)
    assert call_count == 3


def test_http_session_and_ncbi_api_key(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    s1 = _get_http_session()
    s2 = _get_http_session()
    assert s1 is s2

    monkeypatch.setenv("NCBI_API_KEY", "test_ncbi_key_123")
    assert get_ncbi_api_key() == "test_ncbi_key_123"

    captured_post: Dict[str, Any] = {}
    captured_get: Dict[str, Any] = {}

    class _Resp:
        def __init__(self, text: str) -> None:
            self.text = text

        def raise_for_status(self) -> None:
            return None

    def _fake_post(_url: str, data: Dict[str, Any], **_kw: Any) -> _Resp:
        captured_post.update(data)
        return _Resp("RID = RIDKEY99\nRTOE = 5\n")

    def _fake_get(_url: str, params: Dict[str, Any], **_kw: Any) -> _Resp:
        captured_get.update(params)
        return _Resp("<?xml version=\"1.0\"?><BlastOutput/>")

    monkeypatch.setattr("sanger_cli.blast_excel.requests.post", _fake_post)
    monkeypatch.setattr("sanger_cli.blast_excel.requests.get", _fake_get)
    monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)

    rid, _ = _submit_qblast("ACGT" * 25)
    assert rid == "RIDKEY99"
    assert captured_post.get("api_key") == "test_ncbi_key_123"

    xml_out = _poll_qblast(rid, initial_wait=1)
    assert "<BlastOutput/>" in xml_out
    assert captured_get.get("api_key") == "test_ncbi_key_123"


def test_taxonomic_warning_in_result_and_excel(tmp_path: Path) -> None:
    hits = [
        BlastHit(1, "ACC1", "Aspergillus niger", "-", 99.5, 100.0, "0", 500.0, 500, 2, 0, "Aspergillus niger"),
        BlastHit(2, "ACC2", "Aspergillus welwitschiae", "-", 99.1, 100.0, "0", 495.0, 500, 4, 0, "Aspergillus welwitschiae"),
        BlastHit(3, "ACC3", "Penicillium chrysogenum", "-", 94.0, 98.0, "1e-100", 400.0, 490, 20, 0, "Penicillium chrysogenum"),
    ]
    warn = compute_taxonomic_warning(hits)
    assert warn.startswith("Species complex / ambiguous (")
    assert "Aspergillus niger" in warn
    assert "Aspergillus welwitschiae" in warn
    assert "Penicillium chrysogenum" not in warn  # > 1.0% lower

    res = _build_sample_result("sample1", "ACGT" * 20, hits, None, None)
    assert res.taxonomic_warning == warn

    out_xlsx = tmp_path / "blast_warn.xlsx"
    export_blast_excel([res], out_xlsx)
    wb = openpyxl.load_workbook(out_xlsx)
    ws = wb.active
    row2 = [cell.value for cell in ws[2]]
    assert warn in row2

"""Regression tests for CodeReviewer audit fixes."""

from __future__ import annotations

import concurrent.futures
import subprocess
from pathlib import Path
from typing import Any, List

import openpyxl
import pytest

from sanger_cli.blast_excel import (
    BlastHit,
    SampleBlastResult,
    _build_sample_result,
    export_blast_excel,
    run_blast_batch,
    sanitize_sheet_name,
)
from sanger_cli.blast_providers import (
    _get_http_session,
    _make_cache_key,
    _parse_blast6_tsv,
    _parse_json_hits,
    query_local_db,
)
from sanger_cli.cli import (
    _menu_assemble,
    _menu_blast,
    _menu_convert,
    _menu_qc,
    _menu_report,
    _menu_variant,
    _parse_1based_index,
    _parse_float,
    _parse_int,
    run_interactive,
)
from sanger_cli.i18n import set_lang
from sanger_cli.qc import QCThresholds, SampleQC


def test_parse_blast6_tsv_uses_query_len_for_coverage() -> None:
    """Fix #1: _parse_blast6_tsv divides aligned query span by query_len, not align_len."""
    tsv = (
        "query\tSH1144123.09FU_KY101733_reps|k__Fungi;s__Aspergillus_niger"
        "\t99.0\t100\t1\t0\t1\t100\t1\t100\t1e-45\t180.5\n"
    )
    hits = _parse_blast6_tsv(tsv, provider="unite", max_hits=5, query_len=400)
    assert len(hits) == 1
    assert hits[0].query_cover_pct == 25.0
    assert hits[0].species == "Aspergillus niger"


def test_cache_key_includes_entrez_query_and_ncbi_batch_uses_cache(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fix #2: entrez_query differentiates cache keys and NCBI batch queries use SQLite cache."""
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_NO_CACHE", raising=False)

    seq = "ACGT" * 25
    k_none = _make_cache_key("ncbi", "nt", seq, 10, entrez_query=None)
    k_fungi = _make_cache_key("ncbi", "nt", seq, 10, entrez_query="Fungi[Organism]")
    k_bact = _make_cache_key("ncbi", "nt", seq, 10, entrez_query="Bacteria[Organism]")
    assert k_none != k_fungi
    assert k_fungi != k_bact

    calls: List[str] = []

    def _fake_blast_sequence(sequence: str, **kwargs: Any) -> List[BlastHit]:
        entrez = kwargs.get("entrez_query") or ""
        calls.append(entrez)
        return [
            BlastHit(
                rank=1,
                accession="ACC1",
                species=f"Org {entrez or 'all'}",
                strain="-",
                identity_pct=99.0,
                query_cover_pct=100.0,
                evalue="0.0",
                bit_score=200.0,
                align_len=len(sequence),
                mismatches=1,
                gaps=0,
                hit_def="Org hit",
            )
        ]

    monkeypatch.setattr("sanger_cli.blast_excel.blast_sequence", _fake_blast_sequence)

    # First batch run populates cache
    run_blast_batch(
        [("S1", seq)],
        out_xlsx=tmp_path / "out1.xlsx",
        database="nt",
        entrez_query="Fungi[Organism]",
        provider="ncbi",
    )
    assert calls == ["Fungi[Organism]"]

    # Second identical run hits SQLite cache (no extra blast_sequence call)
    res2, _ = run_blast_batch(
        [("S1", seq)],
        out_xlsx=tmp_path / "out2.xlsx",
        database="nt",
        entrez_query="Fungi[Organism]",
        provider="ncbi",
    )
    assert calls == ["Fungi[Organism]"]
    assert res2[0].hits[0].species == "Org Fungi[Organism]"

    # Different entrez_query misses cache and calls blast_sequence again
    res3, _ = run_blast_batch(
        [("S1", seq)],
        out_xlsx=tmp_path / "out3.xlsx",
        database="nt",
        entrez_query="Bacteria[Organism]",
        provider="ncbi",
    )
    assert calls == ["Fungi[Organism]", "Bacteria[Organism]"]
    assert res3[0].hits[0].species == "Org Bacteria[Organism]"


def test_sanitize_sheet_name_strips_edge_quotes_and_case_insensitive_dedup() -> None:
    """Fix #3: sanitize_sheet_name strips edge single quotes and deduplicates case-insensitively."""
    used: set[str] = set()
    s1 = sanitize_sheet_name("'SampleA'", used)
    assert s1 == "SampleA"
    assert not s1.startswith("'") and not s1.endswith("'")

    s2 = sanitize_sheet_name("samplea", used)
    assert s2.lower() != s1.lower()
    assert s2 == "samplea_2"

    s3 = sanitize_sheet_name("'''", used)
    assert s3 == "Ornek"

    # Truncation boundary leaving a trailing quote
    s4 = sanitize_sheet_name("A" * 30 + "'B", used)
    assert not s4.endswith("'")
    assert len(s4) <= 31


def test_safe_numeric_parsing_in_interactive_menus(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fix #4: invalid numeric inputs in interactive menus fall back to defaults cleanly."""
    assert _parse_int("abc", 40) == 40
    assert _parse_int("", 40) == 40
    assert _parse_int("25", 40) == 25
    assert _parse_float("xyz", 0.75) == 0.75
    assert _parse_float("", 0.75) == 0.75
    assert _parse_float("0.85", 0.75) == 0.85

    # _menu_convert (FASTA -> FASTQ with invalid default_q)
    fa = tmp_path / "sample.fasta"
    fa.write_text(">s1\n" + "ACGT" * 10 + "\n", encoding="utf-8")
    inputs_conv = iter(["3", "1", "not_a_number", "h"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_conv))
    _menu_convert(tmp_path)
    assert (tmp_path / "fastq" / "sample.fastq").exists()

    # _menu_assemble (invalid overlap & identity)
    called_asm: dict[str, Any] = {}

    def _fake_batch_assemble(work_dir: Path, **kwargs: Any) -> list[Any]:
        called_asm.update(kwargs)
        return []

    monkeypatch.setattr("sanger_cli.cli.batch_assemble", _fake_batch_assemble)
    inputs_asm = iter(["1", "bad_int", "bad_float", ""])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_asm))
    _menu_assemble(tmp_path)
    assert called_asm["min_overlap"] == 20
    assert called_asm["min_identity"] == 0.75

    # _menu_report (invalid max_traces)
    called_rep: dict[str, Any] = {}

    def _fake_generate_html_report(work_dir: Path, out_html: Path, **kwargs: Any) -> Path:
        called_rep.update(kwargs)
        return out_html

    monkeypatch.setattr("sanger_cli.cli.generate_html_report", _fake_generate_html_report)
    inputs_rep = iter(["out.html", "invalid_num"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_rep))
    _menu_report(tmp_path, QCThresholds())
    assert called_rep["max_traces"] == 96


def test_zero_index_does_not_wrap_around(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fix #5: entering '0' does not wrap around to index -1 in _menu_qc or _menu_blast."""
    assert _parse_1based_index("0", 5) is None
    assert _parse_1based_index("-1", 5) is None
    assert _parse_1based_index("6", 5) is None
    assert _parse_1based_index("1", 5) == 0
    assert _parse_1based_index("5", 5) == 4

    # _menu_qc option 3 with "0"
    (tmp_path / "a.fastq").write_text("@a\n" + "ACGT" * 20 + "\n+\n" + "I" * 80 + "\n", encoding="utf-8")
    (tmp_path / "b.fastq").write_text("@b\n" + "ACGT" * 20 + "\n+\n" + "I" * 80 + "\n", encoding="utf-8")
    inputs_qc = iter(["3", "", "0"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_qc))
    res = _menu_qc(tmp_path, QCThresholds())
    assert res == []

    # _menu_blast with "0" for provider and "0" for NCBI sub-db -> falls back to ncbi + nt
    captured_blast: dict[str, Any] = {}

    def _fake_run_blast_batch(samples: Any, out_xlsx: Path, **kwargs: Any) -> tuple[list[Any], Path]:
        captured_blast.update(kwargs)
        return [], out_xlsx

    monkeypatch.setattr(
        "sanger_cli.cli._collect_sequences_for_blast",
        lambda _wd, th=None: ([("S1", "ACGT" * 25)], {}),
    )
    monkeypatch.setattr("sanger_cli.cli.run_blast_batch", _fake_run_blast_batch)
    # provider="0" -> ncbi, subdb="0" -> nt, org="1", hits="5", out="", save_txt="h"
    inputs_blast = iter(["0", "0", "1", "5", "", "h"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_blast))
    _menu_blast(tmp_path, QCThresholds())
    assert captured_blast["provider"] == "ncbi"
    assert captured_blast["database"] == "nt"


def test_get_http_session_is_per_thread() -> None:
    """Fix #6: _get_http_session returns the same session per thread and distinct across threads."""
    main_s1 = _get_http_session()
    main_s2 = _get_http_session()
    assert main_s1 is main_s2

    def _worker() -> tuple[int, int]:
        a = _get_http_session()
        b = _get_http_session()
        assert a is b
        return id(a), id(b)

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        f1 = pool.submit(_worker)
        f2 = pool.submit(_worker)
        id1, _ = f1.result()
        id2, _ = f2.result()

    assert id1 != id(main_s1)
    assert id2 != id(main_s1)


def test_blast_excel_uses_i18n_strings_in_english(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fix #7: blast_excel uses localized no_match and qc.status strings instead of hardcoded TR."""
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    set_lang("en")
    try:
        qc_pass = SampleQC(
            filename="p.ab1",
            sample_id="p",
            path=tmp_path / "p.ab1",
            is_recalled=False,
            length=500,
            mean_qv=35.0,
            median_qv=36.0,
            q20_bp=475,
            q20_pct=95.0,
            q30_bp=450,
            q30_pct=90.0,
            crl20=450,
            gc_pct=50.0,
            n_count=0,
            clean_peak_pct=98.0,
            spac=11.5,
            sn_min=40,
            passed=True,
            fail_reasons=[],
        )
        qc_fail = SampleQC(
            filename="f.ab1",
            sample_id="f",
            path=tmp_path / "f.ab1",
            is_recalled=False,
            length=100,
            mean_qv=10.0,
            median_qv=10.0,
            q20_bp=20,
            q20_pct=20.0,
            q30_bp=5,
            q30_pct=5.0,
            crl20=30,
            gc_pct=45.0,
            n_count=10,
            clean_peak_pct=40.0,
            spac=11.5,
            sn_min=10,
            passed=False,
            fail_reasons=["low qv"],
        )
        r_pass = _build_sample_result("PassSample", "ACGT" * 25, [], None, qc_pass)
        r_fail = _build_sample_result("FailSample", "ACGT" * 25, [], None, qc_fail)
        assert r_pass.qc_status == "PASS"
        assert r_fail.qc_status == "FAIL"

        out_xlsx = tmp_path / "en_blast.xlsx"
        export_blast_excel([r_pass, r_fail], out_xlsx)
        wb = openpyxl.load_workbook(str(out_xlsx))
        ws_pass = wb["PassSample"]
        assert ws_pass.cell(row=4, column=3).value == "No match found"
    finally:
        set_lang("tr")


def test_menu_variant_discovers_fas_files(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fix #8: _menu_variant auto-discovers .fas files via FASTA_EXTENSIONS."""
    ref = tmp_path / "ref.fasta"
    ref.write_text(">ref\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    fas = tmp_path / "sample1.fas"
    fas.write_text(">sample1\n" + "ACGT" * 20 + "\n", encoding="utf-8")

    seen_files: list[Path] = []

    def _fake_call_variants(src: Path, ref_path: Path) -> list[Any]:
        seen_files.append(src)
        return []

    monkeypatch.setattr("sanger_cli.cli.call_variants_from_file", _fake_call_variants)
    monkeypatch.setattr("sanger_cli.cli.export_variants_tsv", lambda *a, **kw: None)
    monkeypatch.setattr("sanger_cli.cli.export_variants_vcf", lambda *a, **kw: None)
    monkeypatch.setattr("sanger_cli.cli.export_variants_excel", lambda *a, **kw: None)

    inputs = iter([str(ref), "", "tsv", ""])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs))
    _menu_variant(tmp_path)
    assert fas in seen_files


def test_parse_json_hits_preserves_explicit_zero_coverage() -> None:
    """Fix #9: _parse_json_hits preserves explicit 0.0 coverage instead of defaulting to 100.0."""
    records = [
        {"accession": "A1", "species": "Escherichia coli", "identity_pct": 98.0, "query_cover_pct": 0.0},
        {"accession": "A2", "species": "Bacillus subtilis", "identity_pct": 97.0, "coverage": 0.0},
        {"accession": "A3", "species": "Pseudomonas putida", "identity_pct": 96.0},
    ]
    hits = _parse_json_hits(records, qlen=200, hitlist_size=5)
    assert hits[0].query_cover_pct == 0.0
    assert hits[1].query_cover_pct == 0.0
    assert hits[2].query_cover_pct == 100.0


def test_query_local_db_blastn_parses_unite_taxonomy_headers(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fix #10: local blastn XML hits for UNITE/SILVA/GTDB apply parse_fasta_header."""
    db_fa = tmp_path / "unite.fasta"
    db_fa.write_text(">SH1144123.09FU|k__Fungi;s__Aspergillus_niger\n" + "ACGT" * 25 + "\n", encoding="utf-8")

    mock_xml = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_query-len>100</BlastOutput_query-len>
  <BlastOutput_iterations><Iteration><Iteration_hits>
    <Hit>
      <Hit_id>gnl|BL_ORD_ID|0</Hit_id>
      <Hit_def>SH1144123.09FU_KY101733_reps|k__Fungi;p__Ascomycota;g__Aspergillus;s__Aspergillus_niger</Hit_def>
      <Hit_accession>0</Hit_accession>
      <Hit_hsps><Hsp>
        <Hsp_bit-score>180.0</Hsp_bit-score>
        <Hsp_evalue>1e-50</Hsp_evalue>
        <Hsp_query-from>1</Hsp_query-from>
        <Hsp_query-to>100</Hsp_query-to>
        <Hsp_identity>99</Hsp_identity>
        <Hsp_gaps>0</Hsp_gaps>
        <Hsp_align-len>100</Hsp_align-len>
      </Hsp></Hit_hsps>
    </Hit>
  </Iteration_hits></Iteration></BlastOutput_iterations>
</BlastOutput>"""

    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda name: "/usr/bin/blastn" if name == "blastn" else None)
    monkeypatch.setattr(
        "sanger_cli.blast_providers.subprocess.run",
        lambda *_a, **_kw: subprocess.CompletedProcess(args=[], returncode=0, stdout=mock_xml, stderr=""),
    )

    hits = query_local_db("ACGT" * 25, provider="unite", db_path=str(db_fa), hitlist_size=5)
    assert len(hits) == 1
    assert hits[0].accession == "SH1144123.09FU_KY101733_reps"
    assert hits[0].species == "Aspergillus niger"


def test_run_interactive_handles_keyboard_interrupt_and_eof(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fix #11: run_interactive exits cleanly with return code 0 on Ctrl+C / EOF."""
    def _raise_kb(_prompt: str = "") -> str:
        raise KeyboardInterrupt

    def _raise_eof(_prompt: str = "") -> str:
        raise EOFError

    monkeypatch.setattr("builtins.input", _raise_kb)
    assert run_interactive(tmp_path) == 0

    monkeypatch.setattr("builtins.input", _raise_eof)
    assert run_interactive(tmp_path) == 0

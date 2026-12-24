"""Phase 2 parity tests for Rust ABIF, FASTX, Trim (Mott + primers), and Rayon QC."""

from __future__ import annotations

from pathlib import Path
from typing import Dict

import pytest

from sanger_cli import _backend, i18n
from sanger_cli.ab1_io import (
    ab1_to_fasta,
    ab1_to_fastq,
    batch_ab1_to_fasta,
    batch_ab1_to_fastq,
    mott_trim,
    parse_fasta,
    parse_fastq,
    read_ab1,
    trim_primers,
)
from sanger_cli.cli import main as cli_main
from sanger_cli.qc import QCThresholds, analyze_files, compute_crl20
from tests.conftest import write_synthetic_ab1


@pytest.mark.parametrize("backend", ["rust", "python"])
def test_mott_trim_and_trim_primers_parity(
    monkeypatch: pytest.MonkeyPatch,
    backend: str,
) -> None:
    """Modified Mott trimming and barcode primer trimming produce identical results in both backends."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, backend)

    quals = [5] * 8 + [35] * 25 + [5] * 8
    seq = "A" * len(quals)
    ts, tq = mott_trim(seq, quals, cutoff=0.05)
    assert ts == "A" * 25
    assert tq == [35] * 25

    # 27F (with IUPAC M->A) at 5' and RC of 1492R at 3'
    p27f = "AGAGTTTGATCATGGCTCAG"
    core = "GATTACAGATTACAGATTACA"
    rc_1492r = "AAGTCGTAACAAGGTAACCGTA"
    full_seq = f"TT{p27f}{core}{rc_1492r}GG"
    full_q = [30] * len(full_seq)
    ps, pq = trim_primers(full_seq, full_q, max_mismatches=2)
    assert ps == core
    assert pq == [30] * len(core)


@pytest.mark.parametrize("backend", ["rust", "python"])
def test_qc_parallel_and_i18n_fail_reasons_parity(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    backend: str,
) -> None:
    """analyze_files produces identical metrics and i18n fail_reasons across rust and python backends."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, backend)
    monkeypatch.setenv("SANGER_CLI_LANG", "en")
    i18n._current_lang = None

    ab1_pass = write_synthetic_ab1(
        tmp_path / "pass.ab1",
        sample_id="PASS_1",
        sequence="GATC" * 150,
        qualities=[35] * 600,
        spacing=11.5,
        seed=1,
    )
    ab1_fail = write_synthetic_ab1(
        tmp_path / "fail.ab1",
        sample_id="FAIL_1",
        sequence="ACGT" * 20,
        qualities=[10] * 80,
        spacing=11.0,
        seed=2,
    )

    th = QCThresholds(min_len=500, min_mean_qv=20.0, min_q20_pct=50.0, min_crl20=200)
    try:
        results, _ = analyze_files([ab1_pass, ab1_fail], thresholds=th, write_txt=False)
    finally:
        i18n._current_lang = None

    assert len(results) == 2
    assert results[0].passed is True
    assert results[0].length == 600
    assert results[0].crl20 == compute_crl20([35] * 600)

    assert results[1].passed is False
    assert results[1].length == 80
    assert any("Length < 500 bp" in r for r in results[1].fail_reasons)
    assert any("Mean QV < 20.0" in r for r in results[1].fail_reasons)


def test_convert_cli_mott_and_primers_flags(
    ab1_copies: Dict[str, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """CLI convert subcommand supports --trim-method mott and --trim-primers."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "rust")
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("SANGER_CLI_LANG", "en")
    i18n._current_lang = None

    b12 = ab1_copies["B12"]
    work = tmp_path / "work"
    work.mkdir()
    target = work / "B12.ab1"
    target.write_bytes(b12.read_bytes())

    try:
        rc = cli_main(["convert", "ab12fasta", str(target), "--trim-method", "mott", "--trim-primers"])
        assert rc == 0
    finally:
        i18n._current_lang = None

    out_fa = work / "fasta" / "B12.fasta"
    assert out_fa.is_file()
    recs = parse_fasta(out_fa.read_text(encoding="utf-8"))
    assert len(recs) == 1
    assert len(recs[0][2]) > 0


def test_batch_conversions_rust_vs_python_parity(
    ab1_copies: Dict[str, Path],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """batch_ab1_to_fasta and batch_ab1_to_fastq produce identical outputs in rust and python."""
    src_dir = tmp_path / "ab1s"
    src_dir.mkdir()
    for name in ("E12", "B12"):
        (src_dir / f"{name}.ab1").write_bytes(ab1_copies[name].read_bytes())

    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "rust")
    rust_fa = batch_ab1_to_fasta(src_dir, out_dir=tmp_path / "rust_fa", min_q=20)
    rust_fq = batch_ab1_to_fastq(src_dir, out_dir=tmp_path / "rust_fq")

    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "python")
    py_fa = batch_ab1_to_fasta(src_dir, out_dir=tmp_path / "py_fa", min_q=20)
    py_fq = batch_ab1_to_fastq(src_dir, out_dir=tmp_path / "py_fq")

    assert len(rust_fa) == len(py_fa) == 2
    assert len(rust_fq) == len(py_fq) == 2
    for r_p, p_p in zip(rust_fa, py_fa):
        assert parse_fasta(r_p.read_text(encoding="utf-8")) == parse_fasta(p_p.read_text(encoding="utf-8"))
    for r_p, p_p in zip(rust_fq, py_fq):
        assert parse_fastq(r_p.read_text(encoding="utf-8")) == parse_fastq(p_p.read_text(encoding="utf-8"))

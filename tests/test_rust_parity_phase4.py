"""Phase 4 parity, correctness, and performance tests for Rust local FASTA search."""

from __future__ import annotations

import gzip
import random
import time
from pathlib import Path

import openpyxl
import pytest

from sanger_cli import _backend

_core = pytest.importorskip("sanger_cli._core", reason="Rust extension _core not installed")
from sanger_cli.blast_excel import run_blast_batch
from sanger_cli.blast_providers import (
    _match_fasta_python,
    _match_fasta_rust,
    _reverse_complement,
    match_fasta_batch,
    query_local_db,
)
from sanger_cli.qc import SampleQC


def _make_random_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_plain_and_gz_fasta_forward_and_rc(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rng = random.Random(42)
    seq_ecoli = _make_random_dna(rng, 180)
    seq_bsub = _make_random_dna(rng, 180)
    seq_fungi = _make_random_dna(rng, 180)

    fasta_text = (
        f">AB001724.1.1500 Bacteria;Proteobacteria;Escherichia coli\n{seq_ecoli}\n"
        f">NR_112116.2 Bacillus subtilis strain 168 16S ribosomal RNA\n{seq_bsub}\n"
        f">SH1144123.09FU_KY101733_reps|k__Fungi;s__Aspergillus_niger\n{seq_fungi}\n"
    )
    plain_fa = tmp_path / "db.fasta"
    plain_fa.write_text(fasta_text, encoding="utf-8")

    gz_fa = tmp_path / "db.fasta.gz"
    with gzip.open(gz_fa, "wt", encoding="utf-8") as fh:
        fh.write(fasta_text)

    # Direct PyO3 index & helper functions
    idx_plain = _core.PyLocalFastaIndex.from_file(str(plain_fa))
    idx_gz = _core.PyLocalFastaIndex.from_file(str(gz_fa))
    assert len(idx_plain) == 3
    assert idx_gz.len() == 3

    rc_bsub = _reverse_complement(seq_bsub)
    single_hits = _core.search_fasta_single_py(rc_bsub, str(gz_fa), hitlist_size=3)
    assert single_hits
    assert "Bacillus subtilis" in single_hits[0]["header"]
    assert single_hits[0]["identity_pct"] == 100.0
    assert single_hits[0]["is_reverse"] is True

    # Provider header parsing through query_local_db
    hits_silva = query_local_db(seq_ecoli, provider="silva", db_path=str(plain_fa), hitlist_size=3)
    assert hits_silva
    assert hits_silva[0].accession == "AB001724.1.1500"
    assert hits_silva[0].species == "Escherichia coli"
    assert hits_silva[0].identity_pct == 100.0

    hits_unite = query_local_db(
        _reverse_complement(seq_fungi),
        provider="unite",
        db_path=str(gz_fa),
        hitlist_size=3,
    )
    assert hits_unite
    assert hits_unite[0].species == "Aspergillus niger"
    assert hits_unite[0].identity_pct == 100.0


def test_smith_waterman_indel_and_mismatch_alignment(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rng = random.Random(101)
    ref_seq = _make_random_dna(rng, 220)
    # Create query with a 3-bp deletion at pos 80 and 2 SNPs
    q_list = list(ref_seq[:80] + ref_seq[83:])
    q_list[30] = "A" if q_list[30] != "A" else "C"
    q_list[150] = "G" if q_list[150] != "G" else "T"
    query_seq = "".join(q_list)

    fa = tmp_path / "indel_db.fasta"
    fa.write_text(f">REF_INDEL Pseudomona aeruginosa strain PAO1\n{ref_seq}\n", encoding="utf-8")

    rust_hits = _match_fasta_rust(query_seq, fa, provider="local", hitlist_size=5)
    py_hits = _match_fasta_python(query_seq, fa, provider="local", hitlist_size=5)

    assert rust_hits and py_hits
    rh = rust_hits[0]
    assert rh.accession == "REF_INDEL"
    assert rh.gaps == 3
    assert rh.mismatches == 2
    assert rh.identity_pct > 95.0
    assert rh.query_cover_pct > 95.0
    assert rh.bit_score > 0.0
    assert rh.align_len == 220


def test_run_blast_batch_local_fasta_excel(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    # Ensure blastn/vsearch are not used so local FASTA Rust batch path runs
    monkeypatch.setattr("shutil.which", lambda _name: None)

    rng = random.Random(777)
    s1 = _make_random_dna(rng, 200)
    s2 = _make_random_dna(rng, 200)
    s3 = _make_random_dna(rng, 200)

    db_fa = tmp_path / "local_16s.fasta.gz"
    with gzip.open(db_fa, "wt", encoding="utf-8") as fh:
        fh.write(f">NR_001.1 Escherichia coli strain K-12\n{s1}\n")
        fh.write(f">NR_002.1 Staphylococcus aureus strain NCTC8325\n{s2}\n")
        fh.write(f">NR_003.1 Pseudomonas putida strain KT2440\n{s3}\n")

    samples = [
        ("sample_1", s1),
        ("sample_2", _reverse_complement(s2)),
        ("sample_3", s3),
    ]
    qc_map = {
        "sample_1": SampleQC("s1.ab1", "sample_1", tmp_path / "s1.ab1", False, 200, 42.0, 43.0, 200, 100.0, 195, 97.5, 200, 50.0, 0, 99.0, 12.0, 60, True, []),
        "sample_2": SampleQC("s2.ab1", "sample_2", tmp_path / "s2.ab1", False, 200, 38.0, 39.0, 190, 95.0, 180, 90.0, 190, 48.0, 0, 96.0, 12.1, 45, True, []),
        "sample_3": SampleQC("s3.ab1", "sample_3", tmp_path / "s3.ab1", False, 200, 18.0, 18.0, 50, 25.0, 20, 10.0, 40, 52.0, 5, 70.0, 11.5, 10, False, ["low_mean_qv"]),
    }
    progress_events = []
    out_xlsx = tmp_path / "batch_report.xlsx"

    results, xlsx_path = run_blast_batch(
        samples=samples,
        out_xlsx=out_xlsx,
        provider="local",
        db_path=str(db_fa),
        hitlist_size=3,
        qc_map=qc_map,
        progress_cb=lambda cur, tot, name: progress_events.append((cur, tot, name)),
    )

    assert xlsx_path.is_file()
    assert len(results) == 3
    assert results[0].hits and results[0].hits[0].species == "Escherichia coli"
    assert results[1].hits and results[1].hits[0].species == "Staphylococcus aureus"
    assert results[2].hits and results[2].hits[0].species == "Pseudomonas putida"
    assert results[0].qc_status in ("PASS", "GOOD", "IYI")
    assert results[2].qc_status in ("FAIL", "POOR", "KOTU", "ZAYIF", "DUSUK")
    assert progress_events == [(1, 3, "sample_1"), (2, 3, "sample_2"), (3, 3, "sample_3")]

    wb = openpyxl.load_workbook(xlsx_path)
    assert len(wb.sheetnames) >= 1
    ws = wb.active
    assert ws.max_row >= 4


def test_large_synthetic_fasta_speed_rust_vs_python(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rng = random.Random(2026)
    n_seqs = 5000
    seq_len = 300
    db_fa = tmp_path / "large_5000.fasta"

    chosen_seqs = []
    with db_fa.open("w", encoding="utf-8") as fh:
        for i in range(n_seqs):
            seq = _make_random_dna(rng, seq_len)
            if i % 250 == 0 and len(chosen_seqs) < 20:
                chosen_seqs.append((f"ACC_{i:05d}", seq))
            fh.write(f">ACC_{i:05d} Synthetic species_{i} strain S{i}\n{seq}\n")

    queries = [seq for _, seq in chosen_seqs]
    assert len(queries) == 20

    # Warm / time Rust batch
    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    assert _backend.is_rust_active()
    t0 = time.perf_counter()
    rust_res = match_fasta_batch(queries, db_fa, provider="local", hitlist_size=3)
    rust_dt = time.perf_counter() - t0

    # Time Python batch
    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    assert not _backend.is_rust_active()
    t1 = time.perf_counter()
    py_res = match_fasta_batch(queries, db_fa, provider="local", hitlist_size=3)
    py_dt = time.perf_counter() - t1

    assert len(rust_res) == 20
    assert len(py_res) == 20
    for (expected_acc, _), r_hits, p_hits in zip(chosen_seqs, rust_res, py_res):
        assert r_hits and r_hits[0].accession == expected_acc
        assert p_hits and p_hits[0].accession == expected_acc

    # Rust should be substantially faster than Python on 5000 seqs x 20 queries
    assert rust_dt < py_dt

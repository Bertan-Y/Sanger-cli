"""Golden Master (Parity) tests and lightweight performance benchmarks.

These tests establish a deterministic reference baseline for the Python
implementations of ABIF I/O, QC metrics, and base re-calling so that future
native/Rust extensions can be verified for 1:1 parity and speedup.
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path
from typing import Dict, List

import pytest
from Bio import SeqIO

from sanger_cli.ab1_io import ab1_to_fasta, ab1_to_fastq, read_ab1
from sanger_cli.qc import QCThresholds, compute_crl20, evaluate_sample
from sanger_cli.recall import RecallParams, recall_ab1
from tests.conftest import write_synthetic_ab1


# ---------------------------------------------------------------------------
# 1. Golden Master (Parity) Tests
# ---------------------------------------------------------------------------


class TestGoldenMasterParity:
    """Deterministic parity tests for core Sanger algorithms."""

    def test_abif_dual_reader_parity(self, ab1_copies: Dict[str, Path]) -> None:
        """Verify sanger_cli.read_ab1() and Bio.SeqIO.read(..., 'abi') agree on all core fields."""
        for key in ("E12", "B12"):
            ab1_path = ab1_copies[key]
            rec = read_ab1(ab1_path)
            bio_rec = SeqIO.read(str(ab1_path), "abi")

            assert rec.sequence == str(bio_rec.seq)
            assert rec.qualities == list(bio_rec.letter_annotations["phred_quality"])
            assert rec.sample_id == bio_rec.name

            raw_abi = bio_rec.annotations["abif_raw"]
            assert rec.fwo == raw_abi["FWO_1"].decode("ascii")
            assert rec.peak_locations == list(raw_abi["PLOC2"])
            for idx, ch_num in enumerate((9, 10, 11, 12)):
                assert rec.raw_traces[idx] == list(raw_abi[f"DATA{ch_num}"])

    def test_read_ab1_exact_known_record_parity(self, tmp_path: Path) -> None:
        """Verify exact tag decoding on a minimal deterministic synthetic .ab1."""
        seq = "GATC" * 6  # 24 bp
        quals = [40, 38, 35, 30, 25, 20] * 4
        ab1_path = write_synthetic_ab1(
            tmp_path / "golden_24bp.ab1",
            sample_id="GOLDEN_24",
            sequence=seq,
            qualities=quals,
            spacing=11.5,
            start_point=100,
            tail_bases=0,
            secondary_peak_indices=[3, 11],
            secondary_ratio=0.5,
            primary_amp=1000,
            noise_level=10,
            sn_ratio=(50, 51, 52, 53),
            seed=7,
        )

        rec = read_ab1(ab1_path)
        assert rec.version == 101
        assert rec.sample_id == "GOLDEN_24"
        assert rec.fwo == "GATC"
        assert rec.sequence == seq
        assert rec.qualities == quals
        assert rec.spac1 == pytest.approx(11.5, abs=1e-4)
        assert rec.sn_ratio == (50, 51, 52, 53)
        assert rec.noise == (10.0, 10.0, 10.0, 10.0)
        assert len(rec.peak_locations) == 24
        assert rec.peak_locations[0] == 100
        assert rec.peak_locations[1] == 112  # round(100 + 11.5)
        assert len(rec.p1am) == 24
        assert len(rec.p2am) == 24
        assert len(rec.p2ba) == 24
        # Secondary peaks planted at indices 3 and 11 should have ratio >= 0.45
        assert rec.p2am[3] / rec.p1am[3] >= 0.45
        assert rec.p2am[11] / rec.p1am[11] >= 0.45

    def test_fasta_and_fastq_conversion_parity(self, ab1_copies: Dict[str, Path], tmp_path: Path) -> None:
        """Verify ab1_to_fasta and ab1_to_fastq match read_ab1 sequence/qualities."""
        b12 = ab1_copies["B12"]
        rec = read_ab1(b12)

        fa_all = ab1_to_fasta(b12, out_path=tmp_path / "b12_q0.fasta", min_q=0)
        fa_q20 = ab1_to_fasta(b12, out_path=tmp_path / "b12_q20.fasta", min_q=20)
        fq_out = ab1_to_fastq(b12, out_path=tmp_path / "b12.fastq")

        fa_all_rec = SeqIO.read(str(fa_all), "fasta")
        fa_q20_rec = SeqIO.read(str(fa_q20), "fasta")
        fq_rec = SeqIO.read(str(fq_out), "fastq")

        assert str(fa_all_rec.seq) == rec.sequence
        expected_q20_len = sum(1 for q in rec.qualities if q >= 20)
        assert len(fa_q20_rec.seq) == expected_q20_len
        assert str(fq_rec.seq) == rec.sequence
        assert list(fq_rec.letter_annotations["phred_quality"]) == rec.qualities

    @pytest.mark.parametrize(
        ("qualities", "expected_crl20"),
        [
            ([], 0),
            ([25] * 10, 10),
            ([19] * 10, 0),
            ([20] * 20, 20),
            ([30] * 35 + [5] * 10 + [30] * 50, 58),  # window enters 8 bases before second block (8*5+12*30=400)
            ([10] * 15 + [25] * 25 + [10] * 15, 37),  # window spans 6 bases into each flank (6*10+14*25=410)
        ],
    )
    def test_compute_crl20_golden_cases(self, qualities: List[int], expected_crl20: int) -> None:
        """Verify compute_crl20 produces exact deterministic boundary values."""
        assert compute_crl20(qualities, window=20, min_avg_q=20.0) == expected_crl20

    def test_evaluate_sample_golden_metrics(self, ab1_copies: Dict[str, Path]) -> None:
        """Verify evaluate_sample returns exact deterministic QC metrics for E12 (PASS) and B12 (FAIL)."""
        e12_qc = evaluate_sample(ab1_copies["E12"], thresholds=QCThresholds())
        assert e12_qc.length == 700
        assert e12_qc.q20_bp == 700
        assert e12_qc.q20_pct == pytest.approx(100.0)
        assert e12_qc.q30_bp == 700
        assert e12_qc.q30_pct == pytest.approx(100.0)
        assert e12_qc.crl20 == 700
        assert e12_qc.mean_qv >= 35.0
        assert e12_qc.clean_peak_pct is not None and e12_qc.clean_peak_pct >= 99.0
        assert e12_qc.spac == pytest.approx(11.5, abs=0.01)
        assert e12_qc.sn_min == 52
        assert e12_qc.passed is True
        assert e12_qc.fail_reasons == []

        b12_qc = evaluate_sample(ab1_copies["B12"], thresholds=QCThresholds())
        assert b12_qc.length == 420
        assert b12_qc.q20_bp == 60
        assert b12_qc.q20_pct == pytest.approx(14.29, abs=0.01)
        assert b12_qc.crl20 == 65
        assert b12_qc.mean_qv < 20.0
        assert b12_qc.sn_min == 10
        assert b12_qc.passed is False
        assert len(b12_qc.fail_reasons) >= 3

    def test_recall_ab1_after_last_called_golden_parity(
        self, ab1_copies: Dict[str, Path], tmp_path: Path
    ) -> None:
        """Verify after_last_called mode is deterministic, preserves prefix, and rescues tail."""
        src = ab1_copies["E12"]
        orig = read_ab1(src)
        params = RecallParams(
            start_mode="after_last_called",
            curv_weight=2.0,
            target_spacing=11.5,
            min_amp=25,
        )

        res1 = recall_ab1(src, params=params, out_dir=tmp_path / "run1")
        res2 = recall_ab1(src, params=params, out_dir=tmp_path / "run2")

        assert res1.original_len == len(orig.sequence) == 700
        assert res1.rescued_len > 0
        assert res1.recalled_len == res1.original_len + res1.rescued_len
        assert res1.estimated_spacing == pytest.approx(11.5, abs=0.01)

        rec1 = read_ab1(res1.recalled_ab1)
        rec2 = read_ab1(res2.recalled_ab1)
        assert rec1.sequence == rec2.sequence
        assert rec1.qualities == rec2.qualities
        assert rec1.peak_locations == rec2.peak_locations
        assert rec1.sequence[: orig_len(orig)] == orig.sequence

        # Biopython parity on recalled .ab1
        bio_rec = SeqIO.read(str(res1.recalled_ab1), "abi")
        assert str(bio_rec.seq) == rec1.sequence
        assert list(bio_rec.letter_annotations["phred_quality"]) == rec1.qualities

    def test_recall_ab1_full_trace_golden_parity(self, tmp_path: Path) -> None:
        """Verify full_trace mode recovers a known planted sequence deterministically."""
        planted_seq = "GATCACGTGACTAGCTAGCTGATC"  # 24 bp
        ab1_path = write_synthetic_ab1(
            tmp_path / "planted_full.ab1",
            sample_id="PLANTED_FULL",
            sequence=planted_seq,
            spacing=11.5,
            start_point=100,
            tail_bases=0,
            primary_amp=1500,
            noise_level=8,
            seed=99,
        )

        params = RecallParams(
            start_mode="full_trace",
            start_point=100,
            end_point=380,
            target_spacing=11.5,
            curv_weight=1.5,
            min_amp=30,
        )
        res1 = recall_ab1(ab1_path, params=params, out_dir=tmp_path / "ft1")
        res2 = recall_ab1(ab1_path, params=params, out_dir=tmp_path / "ft2")

        assert res1.rescued_fasta is None
        rec1 = read_ab1(res1.recalled_ab1)
        rec2 = read_ab1(res2.recalled_ab1)
        assert rec1.sequence == rec2.sequence
        assert rec1.qualities == rec2.qualities
        assert rec1.sequence[: len(planted_seq)] == planted_seq


def orig_len(rec) -> int:
    return len(rec.sequence)


# ---------------------------------------------------------------------------
# 2. Lightweight Performance Benchmark Baseline (Zero Skips)
# ---------------------------------------------------------------------------


class TestPerformanceBaseline:
    """Non-skipping perf_counter benchmarks for single-file and batch workloads."""

    @staticmethod
    def _timing_multiplier() -> float:
        return 3.0 if sys.platform == "win32" else (2.0 if os.environ.get("CI") else 1.0)

    def test_single_file_performance_baseline(
        self, ab1_copies: Dict[str, Path], tmp_path: Path
    ) -> None:
        """Measure single-file read_ab1, evaluate_sample, and recall_ab1 latencies."""
        e12 = ab1_copies["E12"]
        mult = self._timing_multiplier()

        t0 = time.perf_counter()
        rec = read_ab1(e12)
        dt_read = time.perf_counter() - t0
        assert len(rec.sequence) == 700
        assert dt_read < 0.5 * mult

        t0 = time.perf_counter()
        qc = evaluate_sample(e12)
        dt_qc = time.perf_counter() - t0
        assert qc.passed is True
        assert dt_qc < 0.5 * mult

        t0 = time.perf_counter()
        res_after = recall_ab1(
            e12,
            params=RecallParams(start_mode="after_last_called"),
            out_dir=tmp_path / "bench_after",
        )
        dt_recall_after = time.perf_counter() - t0
        assert res_after.recalled_len >= res_after.original_len
        assert dt_recall_after < 2.0 * mult

        t0 = time.perf_counter()
        res_full = recall_ab1(
            e12,
            params=RecallParams(start_mode="full_trace"),
            out_dir=tmp_path / "bench_full",
        )
        dt_recall_full = time.perf_counter() - t0
        assert res_full.recalled_len > 0
        assert dt_recall_full < 2.0 * mult

    def test_batch_10_ab1_performance_baseline(self, tmp_path: Path) -> None:
        """Measure batch read_ab1, evaluate_sample, and recall_ab1 across 10 synthetic .ab1 files."""
        mult = self._timing_multiplier()
        batch_dir = tmp_path / "batch10"
        files: List[Path] = [
            write_synthetic_ab1(
                batch_dir / f"sample_{i:02d}.ab1",
                sample_id=f"SAMPLE_{i:02d}",
                length=500,
                tail_bases=60,
                seed=1000 + i,
            )
            for i in range(10)
        ]

        t0 = time.perf_counter()
        records = [read_ab1(f) for f in files]
        dt_read_batch = time.perf_counter() - t0
        assert len(records) == 10
        assert dt_read_batch < 2.0 * mult

        t0 = time.perf_counter()
        qcs = [evaluate_sample(f) for f in files]
        dt_qc_batch = time.perf_counter() - t0
        assert all(q.passed for q in qcs)
        assert dt_qc_batch < 2.0 * mult

        t0 = time.perf_counter()
        recalls = [
            recall_ab1(
                f,
                params=RecallParams(start_mode="after_last_called"),
                out_dir=tmp_path / "batch_recall" / f.stem,
            )
            for f in files
        ]
        dt_recall_batch = time.perf_counter() - t0
        assert len(recalls) == 10
        assert all(r.recalled_len >= r.original_len for r in recalls)
        assert dt_recall_batch < 5.0 * mult

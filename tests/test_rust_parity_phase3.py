"""Phase 3 parity & performance tests for Rust base re-calling, signal processing, and IUPAC."""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path
from typing import Dict

import pytest

from sanger_cli import _backend, i18n
from sanger_cli.ab1_io import (
    ETYPE_SHORT,
    read_ab1,
    write_updated_ab1,
)
from sanger_cli.cli import main as cli_main
from sanger_cli.recall import RecallParams, batch_recall_ab1, recall_ab1
from tests.conftest import write_synthetic_ab1


@pytest.mark.parametrize("start_mode", ["after_last_called", "full_trace"])
def test_recall_classic_mode_rust_python_parity(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    start_mode: str,
) -> None:
    """Classic mode (signal options off) produces 100% identical results in Rust and Python."""
    src = write_synthetic_ab1(
        tmp_path / "sample.ab1",
        sample_id="PARITY_1",
        length=120,
        spacing=11.5,
        start_point=80,
        tail_bases=60,
        seed=101,
    )
    params = RecallParams(start_mode=start_mode)

    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "python")
    py_res = recall_ab1(src, params=params, out_dir=tmp_path / "out_py")

    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "rust")
    rs_res = recall_ab1(src, params=params, out_dir=tmp_path / "out_rs")

    assert rs_res.original_len == py_res.original_len
    assert rs_res.recalled_len == py_res.recalled_len
    assert rs_res.rescued_len == py_res.rescued_len
    assert rs_res.estimated_spacing == py_res.estimated_spacing
    assert rs_res.mixed_peak_count == py_res.mixed_peak_count == 0

    py_rec = read_ab1(py_res.recalled_ab1)
    rs_rec = read_ab1(rs_res.recalled_ab1)
    assert rs_rec.sequence == py_rec.sequence
    assert rs_rec.qualities == py_rec.qualities
    assert rs_rec.peak_locations == py_rec.peak_locations

    assert rs_res.recalled_fasta.read_text(encoding="utf-8") == py_res.recalled_fasta.read_text(
        encoding="utf-8"
    )
    assert rs_res.recalled_fastq.read_text(encoding="utf-8") == py_res.recalled_fastq.read_text(
        encoding="utf-8"
    )
    if start_mode == "after_last_called":
        assert py_res.rescued_fasta is not None and rs_res.rescued_fasta is not None
        assert rs_res.rescued_fasta.read_text(encoding="utf-8") == py_res.rescued_fasta.read_text(
            encoding="utf-8"
        )
    else:
        assert py_res.rescued_fasta is None and rs_res.rescued_fasta is None


@pytest.mark.parametrize("backend", ["rust", "python"])
def test_recall_mixed_peak_iupac_codes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    backend: str,
) -> None:
    """--mixed-peak-ratio 0.35 assigns IUPAC ambiguity codes (R/Y/S/W/K/M)."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, backend)

    # Craft a trace with all 6 heterozygote pairs:
    # A+G->R, C+T->Y, G+C->S, A+T->W, G+T->K, A+C->M (FWO = GATC -> ch 0=G, 1=A, 2=T, 3=C)
    base_ab1 = write_synthetic_ab1(
        tmp_path / "base.ab1",
        sample_id="IUPAC_TEST",
        sequence="GATC" * 10,
        spacing=12.0,
        start_point=50,
        tail_bases=20,
        seed=7,
    )
    rec = read_ab1(base_ab1)
    n = len(rec.raw_traces[0])
    ch = [[5] * n for _ in range(4)]
    pairs = [
        (1, 0),  # A + G -> R
        (3, 2),  # C + T -> Y
        (0, 3),  # G + C -> S
        (1, 2),  # A + T -> W
        (0, 2),  # G + T -> K
        (1, 3),  # A + C -> M
    ]
    for idx, (c1, c2) in enumerate(pairs):
        pos = 50 + idx * 12
        ch[c1][pos] = 800
        ch[c1][pos - 1] = 400
        ch[c1][pos + 1] = 400
        ch[c2][pos] = 500
        ch[c2][pos - 1] = 250
        ch[c2][pos + 1] = 250

    mixed_ab1 = tmp_path / "mixed.ab1"
    write_updated_ab1(
        base_ab1,
        mixed_ab1,
        {
            ("DATA", 9): (ETYPE_SHORT, ch[0]),
            ("DATA", 10): (ETYPE_SHORT, ch[1]),
            ("DATA", 11): (ETYPE_SHORT, ch[2]),
            ("DATA", 12): (ETYPE_SHORT, ch[3]),
        },
    )

    params = RecallParams(
        start_mode="full_trace",
        start_point=50,
        end_point=50 + 6 * 12,
        mixed_peak_ratio=0.35,
    )
    res = recall_ab1(mixed_ab1, params=params, out_dir=tmp_path / f"out_{backend}")
    recalled = read_ab1(res.recalled_ab1)
    assert recalled.sequence[:6] == "RYSWKM"
    assert res.mixed_peak_count == 6


def test_recall_smooth_and_baseline_subtract_parity_and_cli(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """--smooth and --baseline-subtract produce identical results in Rust & Python and work via CLI."""
    base_ab1 = write_synthetic_ab1(
        tmp_path / "noisy.ab1",
        sample_id="NOISY_1",
        length=40,
        spacing=11.5,
        start_point=60,
        tail_bases=30,
        seed=55,
    )
    rec = read_ab1(base_ab1)
    # Add a +200 DC baseline offset to all 4 channels
    shifted = [[v + 200 for v in tr] for tr in rec.raw_traces]
    noisy_ab1 = tmp_path / "shifted.ab1"
    write_updated_ab1(
        base_ab1,
        noisy_ab1,
        {
            ("DATA", 9): (ETYPE_SHORT, shifted[0]),
            ("DATA", 10): (ETYPE_SHORT, shifted[1]),
            ("DATA", 11): (ETYPE_SHORT, shifted[2]),
            ("DATA", 12): (ETYPE_SHORT, shifted[3]),
        },
    )

    params = RecallParams(
        start_mode="full_trace",
        baseline_subtract=True,
        smooth=True,
        mixed_peak_ratio=0.35,
    )

    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "python")
    py_res = recall_ab1(noisy_ab1, params=params, out_dir=tmp_path / "py_out")

    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "rust")
    rs_res = recall_ab1(noisy_ab1, params=params, out_dir=tmp_path / "rs_out")

    py_rec = read_ab1(py_res.recalled_ab1)
    rs_rec = read_ab1(rs_res.recalled_ab1)
    assert rs_rec.sequence == py_rec.sequence
    assert rs_rec.qualities == py_rec.qualities
    assert rs_res.mixed_peak_count == py_res.mixed_peak_count

    # CLI flags smoke test
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("SANGER_CLI_LANG", "en")
    i18n._current_lang = None
    try:
        rc = cli_main(
            [
                "recall",
                str(noisy_ab1),
                "--mode",
                "full_trace",
                "--smooth",
                "--baseline-subtract",
                "--mixed-peak-ratio",
                "0.35",
                "-o",
                str(tmp_path / "cli_out"),
            ]
        )
        assert rc == 0
    finally:
        i18n._current_lang = None

    assert (tmp_path / "cli_out" / "shifted_recalled.ab1").exists()


def test_batch_recall_96_plate_rust_under_1s(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """96 synthetic .ab1 files full_trace batch_recall_ab1 completes in < 1.0s with Rust."""
    monkeypatch.setenv(_backend.BACKEND_ENV_VAR, "rust")

    plate_dir = tmp_path / "plate96"
    plate_dir.mkdir()
    paths = [
        write_synthetic_ab1(
            plate_dir / f"well_{i:02d}.ab1",
            sample_id=f"WELL_{i:02d}",
            length=600,
            spacing=11.5,
            start_point=80,
            tail_bases=100,
            seed=1000 + i,
        )
        for i in range(96)
    ]

    params = RecallParams(start_mode="full_trace")
    out_dir = tmp_path / "plate_out"

    t0 = time.perf_counter()
    results = batch_recall_ab1(paths, params=params, out_dir=out_dir)
    elapsed = time.perf_counter() - t0

    assert len(results) == 96
    assert all(r.recalled_len > 500 for r in results)
    limit = 5.0 if sys.platform == "win32" else (2.5 if os.environ.get("CI") else 1.0)
    assert elapsed < limit, f"96-plate Rust batch recall took {elapsed:.3f}s (>= {limit:.1f}s)"

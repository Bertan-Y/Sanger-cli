"""Tests for new bioinformatic workflow features (pipeline, screen, deconvolve, plate, export, doctor, variant --cds)."""

from __future__ import annotations

import json
from pathlib import Path

import openpyxl
import pytest

from sanger_cli.cli import main as cli_main
from sanger_cli.deconvolve import deconvolve_ab1
from sanger_cli.doctor import collect_diagnostics, generate_completion_script
from sanger_cli.export_pkg import export_multifasta_bundle, orient_sequence
from sanger_cli.pipeline import run_pipeline
from sanger_cli.plate import apply_renames, export_resequence_list, plan_renames
from sanger_cli.qc import QCThresholds, evaluate_sample
from sanger_cli.screen import screen_file, trim_custom_primers
from sanger_cli.variant import VariantCall, annotate_cds_variants, parse_cds_spec
from tests.conftest import write_synthetic_ab1

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _rc(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def test_pipeline_cloning_preset_and_manifest(tmp_path: Path) -> None:
    full = (
        "ACGTACGTACGTTAGCTAGCTAGCATCGATCG"
        "GGCCAAATTTCCCGGGAAATTTCCCTTTGGG"
        "ATGCTAGCTAGCATCGATCGATCGATGCATGC" * 7
    )
    fwd_seq = full[:360]
    rev_seq = _rc(full[240:600])
    write_synthetic_ab1(tmp_path / "S1_27F.ab1", sample_id="S1_27F", sequence=fwd_seq, qualities=[38] * len(fwd_seq), seed=1)
    write_synthetic_ab1(tmp_path / "S1_1492R.ab1", sample_id="S1_1492R", sequence=rev_seq, qualities=[38] * len(rev_seq), seed=2)
    write_synthetic_ab1(tmp_path / "S2_bad.ab1", sample_id="S2_bad", length=180, qualities=[10] * 180, seed=3)

    out_dir = tmp_path / "pipe_out"
    summary = run_pipeline(tmp_path, preset="cloning", out_dir=out_dir)
    assert summary.total_samples == 3
    assert summary.passed_samples == 2
    assert summary.failed_samples == 1
    assert summary.manifest_path is not None and summary.manifest_path.is_file()
    manifest = json.loads(summary.manifest_path.read_text(encoding="utf-8"))
    assert manifest["preset"]["key"] == "cloning"
    assert summary.report_html is not None and summary.report_html.is_file()
    assert summary.assembled_pairs >= 1


def test_screen_primers_dye_blob_mixed_and_vector(tmp_path: Path) -> None:
    # Custom primer trimming
    seq = "GGTTACCTTGTTACGACTT" + ("ATGC" * 30) + _rc("GGTTACCTTGTTACGACTT")
    trimmed, quals, hits = trim_custom_primers(seq, [40] * len(seq), [("U1", "GGTTACCTTGTTACGACTT")])
    assert trimmed == "ATGC" * 30
    assert len(quals) == len(trimmed)
    assert len(hits) == 2

    # Vector + mixed template + dye blob detection on synthetic AB1
    vec_seq = "CGCCAGGGTTTTCCCAGTCACGAC" + ("ACGT" * 50)
    bad_ab1 = write_synthetic_ab1(
        tmp_path / "vec_mixed.ab1",
        sample_id="VM1",
        sequence=vec_seq,
        qualities=[8] * 12 + [35] * (len(vec_seq) - 12),
        secondary_peak_indices=list(range(0, len(vec_seq), 2)),
        secondary_ratio=0.60,
        seed=5,
    )
    res = screen_file(bad_ab1)
    assert "DYE_BLOB" in res.flags
    assert "MIXED_TEMPLATE" in res.flags
    assert "VECTOR_HIT" in res.flags

    # CLI convert --primers
    prim_fa = tmp_path / "primers.fasta"
    prim_fa.write_text(">P1\nCGCCAGGGTTTTCCCAGTCACGAC\n", encoding="utf-8")
    rc = cli_main(["convert", "ab12fasta", str(bad_ab1), "--primers", str(prim_fa)])
    assert rc == 0
    out_fa = tmp_path / "fasta" / "vec_mixed.fasta"
    assert out_fa.is_file()
    body = "".join(ln.strip() for ln in out_fa.read_text(encoding="utf-8").splitlines() if not ln.startswith(">"))
    assert not body.startswith("CGCCAGGGTTTTCCCAGTCACGAC")


def test_deconvolve_detects_frameshift(tmp_path: Path) -> None:
    ab1 = write_synthetic_ab1(
        tmp_path / "het_frameshift.ab1",
        sample_id="HET1",
        length=120,
        qualities=[35] * 120,
        secondary_peak_indices=list(range(40, 100)),
        secondary_ratio=0.65,
        seed=17,
    )
    res = deconvolve_ab1(ab1, ratio_threshold=0.35, min_het_run=8)
    assert res.has_frameshift is True
    assert res.shift_pos is not None
    assert 38 <= res.shift_pos <= 45
    assert res.mixed_peak_count >= 50


def test_variant_cds_annotation() -> None:
    # ATG (Met) GAA (Glu) TGG (Trp) TTT (Phe)
    ref = "ATGGAATGGTTT"
    start, end, strand = parse_cds_spec("1:12:+")
    assert (start, end, strand) == (1, 12, "+")

    calls = [
        VariantCall(pos=6, ref_base="A", alt_base="G", var_type="SNP", qual=40, clean_peak=True, support_ratio=1.0),  # GAA->GAG (Glu=Glu)
        VariantCall(pos=5, ref_base="A", alt_base="T", var_type="SNP", qual=40, clean_peak=True, support_ratio=1.0),  # GAA->GTA (Glu->Val)
        VariantCall(pos=8, ref_base="G", alt_base="A", var_type="SNP", qual=40, clean_peak=True, support_ratio=1.0),  # TGG->TAG (Trp->Ter)
        VariantCall(pos=3, ref_base="G", alt_base="GA", var_type="INS", qual=40, clean_peak=True, support_ratio=1.0),  # +1 frameshift
    ]
    ann = annotate_cds_variants(calls, ref, start, end, strand)
    assert [a.effect for a in ann] == ["synonymous", "missense", "nonsense", "frameshift"]
    assert ann[0].hgvs_p == "p.Glu2="
    assert ann[1].hgvs_p == "p.Glu2Val"
    assert ann[2].hgvs_p == "p.Trp3*"


def test_plate_rename_dry_run_apply_and_reseq(tmp_path: Path) -> None:
    f1 = write_synthetic_ab1(tmp_path / "260412_A01_raw.ab1", sample_id="A01", length=600, qualities=[38] * 600, seed=1)
    f2 = write_synthetic_ab1(tmp_path / "260412_B02_raw.ab1", sample_id="B02", length=180, qualities=[10] * 180, seed=2)
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text("Well,SampleID,Primer,Project\nA1,Plant1,27F,ProjX\nB02,Plant2,1492R,ProjX\n", encoding="utf-8")

    plans = plan_renames(tmp_path, sheet)
    assert len(plans) == 2
    assert apply_renames(plans, dry_run=True) == 0
    assert f1.exists()

    assert apply_renames(plans, dry_run=False) == 2
    assert (tmp_path / "Plant1_27F_A01.ab1").exists()
    assert (tmp_path / "Plant2_1492R_B02.ab1").exists()

    results = [evaluate_sample(tmp_path / "Plant1_27F_A01.ab1"), evaluate_sample(tmp_path / "Plant2_1492R_B02.ab1")]
    reseq_xlsx = tmp_path / "reseq.xlsx"
    export_resequence_list(results, reseq_xlsx)
    wb = openpyxl.load_workbook(str(reseq_xlsx))
    ws = wb.active
    assert ws.max_row == 2  # header + 1 failed


def test_export_orient_and_templates(tmp_path: Path) -> None:
    ref = "ACGTACGTACGTTAGCTAGCTAGCATCGATCGGGCCAAATTTCCCGGGAAATTTCCCTTTGGG"
    oriented, was_rc = orient_sequence(_rc(ref), ref)
    assert was_rc is True
    assert oriented == ref

    (tmp_path / "s1.fasta").write_text(f">S1\n{ref}\n", encoding="utf-8")
    (tmp_path / "s2.fasta").write_text(f">S2\n{_rc(ref)}\n", encoding="utf-8")
    bundle = export_multifasta_bundle(tmp_path, tmp_path / "out", template="bankit")
    assert bundle.count == 2
    assert bundle.revcomp_count == 1
    assert bundle.fasta_path.is_file()
    assert bundle.metadata_path.is_file()
    assert bundle.template_path is not None and bundle.template_path.is_file()


def test_doctor_strict_qc_json_and_completion(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    info = collect_diagnostics()
    assert "version" in info and "dependencies" in info
    assert cli_main(["doctor", "--json"]) == 0
    doc_payload = json.loads(capsys.readouterr().out)
    assert doc_payload["ui_mode"] == "basic"

    # Completion scripts
    for sh in ("bash", "zsh", "fish"):
        script = generate_completion_script(sh)
        assert "sanger-cli" in script
        assert cli_main(["completion", sh]) == 0
        assert "pipeline" in capsys.readouterr().out

    # qc --json --strict returns 2 when any FAIL exists
    write_synthetic_ab1(tmp_path / "bad.ab1", sample_id="BAD", length=150, qualities=[10] * 150, seed=4)
    rc_strict = cli_main(["qc", "-d", str(tmp_path), "--no-txt", "--json", "--strict"])
    assert rc_strict == 2
    qc_payload = json.loads(capsys.readouterr().out)
    assert qc_payload["failed"] == 1

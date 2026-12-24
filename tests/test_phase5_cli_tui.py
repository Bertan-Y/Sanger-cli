"""CLI subcommand and interactive TUI tests for Phase 5 (assemble, variant, report)."""

from __future__ import annotations

from pathlib import Path
from typing import List

import openpyxl
import pytest

from sanger_cli import i18n
from sanger_cli.cli import main as cli_main, run_interactive
from tests.conftest import write_synthetic_ab1

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _feed_inputs(monkeypatch: pytest.MonkeyPatch, answers: List[str]) -> None:
    it = iter(answers)
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(it))


def _make_pair_sequences() -> tuple[str, str, str]:
    """Return (full_seq, fwd_seq, rev_seq) with a 50 bp 100%-identical overlap."""
    full_seq = (
        "ACGTACGTACGTTAGCTAGCTAGCATCGATCG"
        "GGCCAAATTTCCCGGGAAATTTCCCTTTGGG"
        "ATGCTAGCTAGCATCGATCGATCGATGCATGC"
        "TGCATGCATGCAATTGGCCAATTGGCCAAT"
    )
    fwd_seq = full_seq[:85]
    rev_seq = _revcomp(full_seq[35:])
    return full_seq, fwd_seq, rev_seq


def test_cli_assemble_pair_and_batch(tmp_path: Path) -> None:
    """``cli_main(['assemble', ...])`` assembles 27F/1492R pairs into FASTA/FASTQ."""
    work_dir = tmp_path / "reads"
    work_dir.mkdir()
    full_seq, fwd_seq, rev_seq = _make_pair_sequences()

    fwd_ab1 = work_dir / "S1_27F.ab1"
    rev_ab1 = work_dir / "S1_1492R.ab1"
    write_synthetic_ab1(
        fwd_ab1,
        sample_id="S1_27F",
        sequence=fwd_seq,
        qualities=[40] * len(fwd_seq),
        tail_bases=0,
        seed=11,
    )
    write_synthetic_ab1(
        rev_ab1,
        sample_id="S1_1492R",
        sequence=rev_seq,
        qualities=[40] * len(rev_seq),
        tail_bases=0,
        seed=12,
    )

    out_batch = tmp_path / "out_batch"
    rc = cli_main(["assemble", "-d", str(work_dir), "-o", str(out_batch)])
    assert rc == 0

    fasta_p = out_batch / "S1_consensus.fasta"
    fastq_p = out_batch / "S1_consensus.fastq"
    assert fasta_p.is_file()
    assert fastq_p.is_file()
    assert full_seq in fasta_p.read_text(encoding="utf-8").replace("\n", "")
    assert full_seq in fastq_p.read_text(encoding="utf-8")

    out_pair = tmp_path / "out_pair"
    rc_pair = cli_main(
        [
            "assemble",
            fwd_ab1.name,
            rev_ab1.name,
            "-d",
            str(work_dir),
            "-o",
            str(out_pair),
        ]
    )
    assert rc_pair == 0
    assert (out_pair / "S1_consensus.fasta").is_file()
    assert (out_pair / "S1_consensus.fastq").is_file()


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_tui_assemble_option_8(
    lang: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Interactive TUI option 8 assembles F+R pairs in both tr and en."""
    i18n.set_lang(lang)
    _, fwd_seq, rev_seq = _make_pair_sequences()
    write_synthetic_ab1(
        tmp_path / "S2_27F.ab1",
        sample_id="S2_27F",
        sequence=fwd_seq,
        qualities=[38] * len(fwd_seq),
        tail_bases=0,
        seed=21,
    )
    write_synthetic_ab1(
        tmp_path / "S2_1492R.ab1",
        sample_id="S2_1492R",
        sequence=rev_seq,
        qualities=[38] * len(rev_seq),
        tail_bases=0,
        seed=22,
    )

    _feed_inputs(monkeypatch, ["8", "1", "", "", "", "0"])
    rc = run_interactive(tmp_path)
    assert rc == 0

    assert (tmp_path / "consensus" / "S2_consensus.fasta").is_file()
    assert (tmp_path / "consensus" / "S2_consensus.fastq").is_file()

    out = capsys.readouterr().out
    if lang == "tr":
        assert "F+R Konsensüs Birleştirme (assemble)" in out
        assert "çift birleştirildi" in out
    else:
        assert "F+R Consensus Assembly (assemble)" in out
        assert "Assembled 1 pair(s)" in out


def test_tui_assemble_option_8_manual_pair(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Interactive TUI option 8 mode 2 (manual F+R pair) produces consensus."""
    i18n.set_lang("en")
    full_seq, fwd_seq, rev_seq = _make_pair_sequences()
    write_synthetic_ab1(
        tmp_path / "M1_27F.ab1",
        sample_id="M1_27F",
        sequence=fwd_seq,
        qualities=[40] * len(fwd_seq),
        tail_bases=0,
        seed=23,
    )
    write_synthetic_ab1(
        tmp_path / "M1_1492R.ab1",
        sample_id="M1_1492R",
        sequence=rev_seq,
        qualities=[40] * len(rev_seq),
        tail_bases=0,
        seed=24,
    )

    _feed_inputs(monkeypatch, ["8", "2", "", "", "manual_out", "M1_27F.ab1", "M1_1492R.ab1", "0"])
    rc = run_interactive(tmp_path)
    assert rc == 0

    fasta_p = tmp_path / "manual_out" / "M1_consensus.fasta"
    assert fasta_p.is_file()
    assert full_seq in fasta_p.read_text(encoding="utf-8").replace("\n", "")
    out = capsys.readouterr().out
    assert "Consensus generated:" in out
    assert "100.0%" in out


def test_cli_variant_all_formats(tmp_path: Path) -> None:
    """``cli_main(['variant', ..., '-r', ref, '--format', 'all'])`` produces TSV/VCF/XLSX."""
    ref_seq = (
        "ACGTACGTACGTTAGCTAGCTAGCATCGATCG"
        "GGCCAAATTTCCCGGGAAATTTCCCTTTGGG"
        "ATGCTAGCTAGCATCGATCGATCGATGCATGC"
    )
    ref_fasta = tmp_path / "ref.fasta"
    ref_fasta.write_text(f">REF1\n{ref_seq}\n", encoding="utf-8")

    mutated = list(ref_seq)
    mutated[25] = "T" if mutated[25] != "T" else "A"
    mutated[60] = "G" if mutated[60] != "G" else "C"
    sample_seq = "".join(mutated)

    sample_ab1 = tmp_path / "sampleA.ab1"
    write_synthetic_ab1(
        sample_ab1,
        sample_id="sampleA",
        sequence=sample_seq,
        qualities=[40] * len(sample_seq),
        tail_bases=0,
        seed=31,
    )

    out_dir = tmp_path / "var_out"
    rc = cli_main(
        [
            "variant",
            sample_ab1.name,
            "-d",
            str(tmp_path),
            "-r",
            str(ref_fasta),
            "--format",
            "all",
            "-o",
            str(out_dir),
        ]
    )
    assert rc == 0

    tsv_p = out_dir / "sampleA_variants.tsv"
    vcf_p = out_dir / "sampleA_variants.vcf"
    xlsx_p = out_dir / "variants_report.xlsx"
    assert tsv_p.is_file()
    assert vcf_p.is_file()
    assert xlsx_p.is_file()

    tsv_lines = [ln for ln in tsv_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(tsv_lines) >= 3  # header + 2 SNPs
    vcf_text = vcf_p.read_text(encoding="utf-8")
    assert "##fileformat=VCFv4.2" in vcf_text
    assert "#CHROM\tPOS\tID\tREF\tALT" in vcf_text

    wb = openpyxl.load_workbook(xlsx_p)
    assert len(wb.sheetnames) >= 1


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_tui_variant_option_9(
    lang: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Interactive TUI option 9 calls variants and writes TSV/VCF/XLSX in tr and en."""
    i18n.set_lang(lang)
    ref_seq = (
        "ACGTACGTACGTTAGCTAGCTAGCATCGATCG"
        "GGCCAAATTTCCCGGGAAATTTCCCTTTGGG"
        "ATGCTAGCTAGCATCGATCGATCGATGCATGC"
    )
    (tmp_path / "ref.fasta").write_text(f">REF1\n{ref_seq}\n", encoding="utf-8")

    mutated = list(ref_seq)
    mutated[20] = "C" if mutated[20] != "C" else "G"
    sample_seq = "".join(mutated)
    write_synthetic_ab1(
        tmp_path / "sampleB.ab1",
        sample_id="sampleB",
        sequence=sample_seq,
        qualities=[38] * len(sample_seq),
        tail_bases=0,
        seed=41,
    )

    _feed_inputs(monkeypatch, ["9", "ref.fasta", "sampleB.ab1", "all", "", "0"])
    rc = run_interactive(tmp_path)
    assert rc == 0

    assert (tmp_path / "variants" / "sampleB_variants.tsv").is_file()
    assert (tmp_path / "variants" / "sampleB_variants.vcf").is_file()
    assert (tmp_path / "variants" / "variants_report.xlsx").is_file()

    captured = capsys.readouterr()
    out = captured.out
    combined = captured.out + captured.err
    if lang == "tr":
        assert "Varyant Çağırma (variant)" in out
        assert "varyant çağrıldı" in combined
    else:
        assert "Variant Calling (variant)" in out
        assert "variant(s) called" in combined


def test_cli_report_html_svg(tmp_path: Path) -> None:
    """``cli_main(['report', '-d', ..., '-o', out_html])`` generates offline HTML/SVG."""
    write_synthetic_ab1(
        tmp_path / "plate_A01_F.ab1",
        sample_id="A01",
        length=400,
        qualities=[35] * 400,
        seed=51,
    )
    write_synthetic_ab1(
        tmp_path / "plate_B02_R.ab1",
        sample_id="B02",
        length=350,
        qualities=[28] * 350,
        seed=52,
    )

    out_html = tmp_path / "out" / "plate_report.html"
    rc = cli_main(["report", "-d", str(tmp_path), "-o", str(out_html)])
    assert rc == 0
    assert out_html.is_file()

    html = out_html.read_text(encoding="utf-8")
    assert "<!DOCTYPE html>" in html
    assert 'id="chromSvg"' in html
    assert 'data-well="A01"' in html
    assert 'data-well="B02"' in html
    assert "http://" not in html and "https://" not in html


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_tui_report_option_10(
    lang: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Interactive TUI option 10 generates HTML/SVG report in both tr and en."""
    i18n.set_lang(lang)
    write_synthetic_ab1(
        tmp_path / "plate_C03_F.ab1",
        sample_id="C03",
        length=350,
        qualities=[34] * 350,
        seed=61,
    )

    _feed_inputs(monkeypatch, ["10", "tui_report.html", "24", "0"])
    rc = run_interactive(tmp_path)
    assert rc == 0

    report_path = tmp_path / "tui_report.html"
    assert report_path.is_file()
    assert 'data-well="C03"' in report_path.read_text(encoding="utf-8")

    out = capsys.readouterr().out
    if lang == "tr":
        assert "Etkileşimli HTML/SVG Rapor (report)" in out
        assert "HTML/SVG raporu oluşturuldu" in out
    else:
        assert "Interactive HTML/SVG Report (report)" in out
        assert "HTML/SVG report generated" in out

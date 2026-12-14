"""Comprehensive unit and integration tests for sanger_cli."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path
from typing import List

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import openpyxl
import pytest
from Bio import SeqIO

from sanger_cli.ab1_io import (
    AbifRecord,
    ab1_to_fasta,
    ab1_to_fastq,
    batch_ab1_to_fasta,
    batch_ab1_to_fastq,
    batch_fasta_to_fastq,
    fasta_to_fastq,
    read_ab1,
)
from sanger_cli.blast_excel import (
    BlastHit,
    SampleBlastResult,
    _parse_blast_xml,
    export_blast_excel,
    parse_species_and_strain,
    run_blast_batch,
)
from sanger_cli.cli import (
    _extract_samples_and_qc,
    _find_matching_qc_source,
    _scan_blast_candidates,
    main as cli_main,
    parse_multi_selection,
    prompt_save_txt,
)
from sanger_cli.qc import QCThresholds, analyze_directory, analyze_fastq, analyze_files, evaluate_sample, format_qc_report
from sanger_cli.recall import RecallParams, recall_ab1

REAL_E12 = Path("/home/bertanyurteri/Masaüstü/Araştırmalar/CEH/CEH/E12+57-27F.ab1")
REAL_B12 = Path("/home/bertanyurteri/Masaüstü/Araştırmalar/CEH/CEH/B12+35-27F.ab1")


@pytest.fixture
def ab1_copies(tmp_path: Path) -> dict[str, Path]:
    """Copy real .ab1 files into a temporary directory without touching originals."""
    if not REAL_E12.exists() or not REAL_B12.exists():
        pytest.skip("Reference .ab1 files not found on disk.")
    e12_dst = tmp_path / REAL_E12.name
    b12_dst = tmp_path / REAL_B12.name
    shutil.copy2(REAL_E12, e12_dst)
    shutil.copy2(REAL_B12, b12_dst)
    return {"E12": e12_dst, "B12": b12_dst, "dir": tmp_path}


# ---------------------------------------------------------------------------
# 1. ab1_io tests
# ---------------------------------------------------------------------------


class TestAb1IO:
    """Tests for ABIF reading and FASTA/FASTQ conversions."""

    def test_read_ab1_e12_and_b12(self, ab1_copies: dict[str, Path]) -> None:
        for key in ("E12", "B12"):
            rec = read_ab1(ab1_copies[key])
            assert isinstance(rec, AbifRecord)
            assert rec.version >= 100
            assert len(rec.fwo) == 4
            assert len(rec.sequence) > 0
            assert len(rec.qualities) == len(rec.sequence)
            assert len(rec.peak_locations) == len(rec.sequence)
            assert set(rec.traces.keys()) == {"G", "A", "T", "C"}
            assert len(rec.raw_traces) == 4
            assert all(len(t) > 0 for t in rec.raw_traces)

    def test_ab1_to_fasta_min_q(self, ab1_copies: dict[str, Path], tmp_path: Path) -> None:
        b12 = ab1_copies["B12"]
        fa_0 = ab1_to_fasta(b12, out_path=tmp_path / "b12_q0.fasta", min_q=0)
        fa_20 = ab1_to_fasta(b12, out_path=tmp_path / "b12_q20.fasta", min_q=20)

        assert fa_0.exists()
        assert fa_20.exists()

        rec_0 = SeqIO.read(str(fa_0), "fasta")
        rec_20 = SeqIO.read(str(fa_20), "fasta")
        abif = read_ab1(b12)

        assert len(rec_0.seq) == len(abif.sequence)
        assert 0 < len(rec_20.seq) <= len(rec_0.seq)

    def test_ab1_to_fastq_phred33(self, ab1_copies: dict[str, Path], tmp_path: Path) -> None:
        b12 = ab1_copies["B12"]
        fq_path = ab1_to_fastq(b12, out_path=tmp_path / "b12.fastq")
        assert fq_path.exists()

        lines = fq_path.read_text(encoding="utf-8").splitlines()
        assert len(lines) == 4
        assert lines[0].startswith("@")
        assert lines[2] == "+"
        assert len(lines[1]) == len(lines[3])

        abif = read_ab1(b12)
        expected_q = "".join(chr(max(0, min(93, q)) + 33) for q in abif.qualities)
        assert lines[3] == expected_q

        parsed = SeqIO.read(str(fq_path), "fastq")
        assert str(parsed.seq) == lines[1]

    def test_fasta_to_fastq_single_and_multi(self, tmp_path: Path) -> None:
        single_fa = tmp_path / "single.fasta"
        single_fa.write_text(">seq1 sample one\nACGTACGT\n", encoding="utf-8")

        single_fq = fasta_to_fastq(single_fa, default_q=35)
        assert single_fq == tmp_path / "fastq" / "single.fastq"
        assert single_fq.exists()
        s_lines = single_fq.read_text(encoding="utf-8").splitlines()
        assert len(s_lines) == 4
        assert s_lines[0] == "@seq1 sample one"
        assert s_lines[1] == "ACGTACGT"
        assert s_lines[3] == chr(35 + 33) * 8

        multi_fa = tmp_path / "multi.fasta"
        multi_fa.write_text(
            ">seqA\nAAAACCCC\n>seqB desc\nGGGGTTTTAA\n",
            encoding="utf-8",
        )
        multi_fq = fasta_to_fastq(
            multi_fa,
            out_path=tmp_path / "multi_custom.fastq",
            default_q=25,
        )
        assert multi_fq.exists()
        records = list(SeqIO.parse(str(multi_fq), "fastq"))
        assert len(records) == 2
        assert str(records[0].seq) == "AAAACCCC"
        assert records[0].letter_annotations["phred_quality"] == [25] * 8
        assert str(records[1].seq) == "GGGGTTTTAA"
        assert records[1].letter_annotations["phred_quality"] == [25] * 10

    def test_default_subfolders_and_batch_conversions(self, ab1_copies: dict[str, Path]) -> None:
        work_dir = ab1_copies["dir"]
        b12 = ab1_copies["B12"]

        default_fa = ab1_to_fasta(b12)
        assert default_fa == work_dir / "fasta" / f"{b12.stem}.fasta"
        assert default_fa.exists()

        default_fq = ab1_to_fastq(b12)
        assert default_fq == work_dir / "fastq" / f"{b12.stem}.fastq"
        assert default_fq.exists()

        # fasta_to_fastq on a file inside fasta/ places fastq/ as sibling
        sibling_fq = fasta_to_fastq(default_fa, default_q=30)
        assert sibling_fq == work_dir / "fastq" / f"{b12.stem}.fastq"
        assert sibling_fq.exists()

        # Batch conversions
        fa_outs = batch_ab1_to_fasta(work_dir)
        assert len(fa_outs) == 2
        assert all(p.parent == work_dir / "fasta" and p.exists() for p in fa_outs)

        fq_outs = batch_ab1_to_fastq(work_dir)
        assert len(fq_outs) == 2
        assert all(p.parent == work_dir / "fastq" and p.exists() for p in fq_outs)

        # batch_fasta_to_fastq falls back to work_dir/fasta/ when no fasta in work_dir
        fa2fq_outs = batch_fasta_to_fastq(work_dir, default_q=35)
        assert len(fa2fq_outs) == 2
        assert all(p.parent == work_dir / "fastq" and p.exists() for p in fa2fq_outs)


# ---------------------------------------------------------------------------
# 2. qc tests
# ---------------------------------------------------------------------------


class TestQC:
    """Tests for Sanger QC analysis and report generation."""

    def test_analyze_directory_pass_fail_and_reports(self, ab1_copies: dict[str, Path]) -> None:
        work_dir = ab1_copies["dir"]
        results, reports = analyze_directory(
            work_dir,
            thresholds=QCThresholds(),
            write_reports=True,
        )

        assert len(results) == 2
        by_name = {r.filename: r for r in results}

        e12_qc = by_name[REAL_E12.name]
        b12_qc = by_name[REAL_B12.name]

        assert e12_qc.passed is False
        assert len(e12_qc.fail_reasons) > 0
        assert b12_qc.passed is True
        assert b12_qc.fail_reasons == []

        assert reports is not None
        all_report, bad_report = reports
        assert all_report.name == "kalite_raporu_tum_ornekler.txt"
        assert bad_report.name == "kotu_kaliteli_ornekler.txt"
        assert all_report.exists()
        assert bad_report.exists()

        all_text = all_report.read_text(encoding="utf-8")
        bad_text = bad_report.read_text(encoding="utf-8")

        assert REAL_E12.name in all_text
        assert REAL_B12.name in all_text
        assert REAL_E12.name in bad_text
        assert REAL_B12.name not in bad_text


# ---------------------------------------------------------------------------
# 3. recall tests
# ---------------------------------------------------------------------------


class TestRecall:
    """Tests for base re-calling in after_last_called and full_trace modes."""

    @pytest.mark.parametrize("mode", ["after_last_called", "full_trace"])
    def test_recall_ab1_modes(
        self,
        ab1_copies: dict[str, Path],
        tmp_path: Path,
        mode: str,
    ) -> None:
        src = ab1_copies["E12"]
        expected_dir = tmp_path / "base_recall"
        params = RecallParams(
            start_mode=mode,
            curv_weight=2.0,
            target_spacing=11.5,
            min_amp=25,
        )

        res = recall_ab1(src, params=params)

        assert res.estimated_spacing == pytest.approx(11.5, abs=0.01)
        assert res.recalled_ab1.parent == expected_dir
        assert res.recalled_fasta.parent == expected_dir / "fasta"
        assert res.recalled_fastq.parent == expected_dir / "fastq"
        assert res.recalled_ab1.exists()
        assert res.recalled_fasta.exists()
        assert res.recalled_fastq.exists()

        if mode == "after_last_called":
            assert res.rescued_fasta is not None
            assert res.rescued_fasta.parent == expected_dir / "fasta"
            assert res.rescued_fasta.exists()
            assert res.rescued_fasta.name.endswith("_kurtarilan_kisim.fasta")
            assert res.recalled_len >= res.original_len
        else:
            assert res.rescued_fasta is None
            assert res.recalled_len > 0

        bio_rec = SeqIO.read(str(res.recalled_ab1), "abi")
        quals = bio_rec.letter_annotations.get("phred_quality", [])
        assert len(bio_rec.seq) == len(quals)
        assert len(bio_rec.seq) == res.recalled_len


# ---------------------------------------------------------------------------
# 4. blast_excel tests
# ---------------------------------------------------------------------------


def _build_mock_blast_xml(query_len: int = 1000) -> str:
    """Build a realistic NCBI BLAST XML document with 10 diverse hits."""
    hit_specs = [
        ("NR_042817", "Bacillus subtilis strain IAM 12118 16S ribosomal RNA, partial sequence", 995, 1000, 0, 1, 1000, "0.0", 1840.5),
        ("MT123456", "Bacillus velezensis isolate Bv-2024 16S ribosomal RNA gene, partial sequence", 988, 1000, 2, 1, 998, "1e-175", 1790.0),
        ("KX987654", "Bacillus amyloliquefaciens voucher KACC 15865 16S ribosomal RNA gene", 980, 1000, 1, 5, 995, "2e-170", 1750.2),
        ("MN555111", "PREDICTED: Bacillus sp. clone C42 small subunit ribosomal RNA gene", 970, 990, 3, 10, 990, "5e-165", 1700.0),
        ("OL333222", "Bacillus siamensis strain KCTC 13613 16S rRNA, complete sequence", 965, 995, 4, 1, 980, "1e-160", 1680.5),
        ("CP011122", "Bacillus halotolerans strain ATCC 25096 chromosome, complete genome", 950, 985, 2, 15, 975, "3e-155", 1640.0),
        ("HQ777888", "Uncultured Bacillus sp. isolate DGGE_band_7 16S ribosomal RNA gene", 940, 980, 5, 20, 970, "8e-150", 1590.3),
        ("AB222333", "Bacillus licheniformis cultivar BL-99 16S ribosomal RNA gene", 930, 975, 3, 25, 960, "2e-145", 1550.0),
        ("EF444555", "Bacillus pumilus strain NBRC 12092 16S ribosomal RNA, partial sequence", 920, 970, 4, 30, 955, "5e-140", 1510.8),
        ("GU666777", "Bacillus cereus voucher BC-12 16S ribosomal RNA gene, partial sequence", 910, 965, 6, 40, 950, "1e-135", 1470.1),
    ]

    hits_xml: List[str] = []
    for idx, (acc, hdef, ident, alen, gaps, qfrom, qto, evalue, bscore) in enumerate(hit_specs, 1):
        hits_xml.append(
            f"""
            <Hit>
              <Hit_num>{idx}</Hit_num>
              <Hit_id>gi|100{idx}|gb|{acc}.1|</Hit_id>
              <Hit_def>{hdef}</Hit_def>
              <Hit_accession>{acc}</Hit_accession>
              <Hit_len>1500</Hit_len>
              <Hit_hsps>
                <Hsp>
                  <Hsp_num>1</Hsp_num>
                  <Hsp_bit-score>{bscore}</Hsp_bit-score>
                  <Hsp_evalue>{evalue}</Hsp_evalue>
                  <Hsp_query-from>{qfrom}</Hsp_query-from>
                  <Hsp_query-to>{qto}</Hsp_query-to>
                  <Hsp_identity>{ident}</Hsp_identity>
                  <Hsp_gaps>{gaps}</Hsp_gaps>
                  <Hsp_align-len>{alen}</Hsp_align-len>
                </Hsp>
              </Hit_hsps>
            </Hit>
            """
        )

    return f"""<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_program>blastn</BlastOutput_program>
  <BlastOutput_query-len>{query_len}</BlastOutput_query-len>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_hits>
        {''.join(hits_xml)}
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>
"""


class TestBlastExcel:
    """Tests for BLAST XML parsing and Excel workbook export."""

    def test_parse_blast_xml_and_species_strain(self) -> None:
        xml_text = _build_mock_blast_xml(query_len=1000)
        hits = _parse_blast_xml(xml_text, max_hits=10)

        assert len(hits) == 10
        assert all(isinstance(h, BlastHit) for h in hits)

        # Hit 1: strain IAM 12118
        assert hits[0].accession == "NR_042817"
        assert hits[0].species == "Bacillus subtilis"
        assert hits[0].strain == "IAM 12118"
        assert hits[0].identity_pct == pytest.approx(99.5)
        assert hits[0].query_cover_pct == pytest.approx(100.0)

        # Hit 2: isolate Bv-2024 (followed by '16S' stop word)
        assert hits[1].accession == "MT123456"
        assert hits[1].species == "Bacillus velezensis"
        assert hits[1].strain == "Bv-2024"
        assert hits[1].identity_pct == pytest.approx(98.8)
        assert hits[1].query_cover_pct == pytest.approx(99.8)

        # Hit 3: voucher KACC 15865
        assert hits[2].species == "Bacillus amyloliquefaciens"
        assert hits[2].strain == "KACC 15865"

        # Hit 4: PREDICTED prefix + sp. + clone
        assert hits[3].species == "Bacillus sp. clone"
        assert hits[3].strain == "C42"

        # Hit 7: Uncultured prefix
        sp7, st7 = parse_species_and_strain(hits[6].hit_def)
        assert sp7 == "Uncultured Bacillus sp."
        assert st7 == "DGGE_band_7"

    def test_export_blast_excel_multiple_samples_and_sanitization(self, tmp_path: Path) -> None:
        hits = _parse_blast_xml(_build_mock_blast_xml(query_len=1000), max_hits=10)

        long_special_1 = "Sample/One\\With?Special*Chars[1]:VeryLongNameExceeding31Chars"
        long_special_2 = "Sample/One\\With?Special*Chars[1]:DuplicatePrefixNameHere"
        normal_sample = "B12+35-27F"

        sample_results = [
            SampleBlastResult(
                sample_name=long_special_1,
                seq_length=1000,
                hits=hits,
                mean_qv=38.45,
                q20_pct=96.2,
                crl20=940,
                clean_peak_pct=92.5,
                qc_status="IYI",
            ),
            SampleBlastResult(sample_name=long_special_2, seq_length=980, hits=hits),
            SampleBlastResult(
                sample_name=normal_sample,
                seq_length=950,
                hits=hits,
                mean_qv=14.2,
                q20_pct=31.0,
                crl20=80,
                clean_peak_pct=55.0,
                qc_status="KOTU",
            ),
        ]

        out_xlsx = tmp_path / "blast_results.xlsx"
        written = export_blast_excel(sample_results, out_xlsx)
        assert written.exists()

        wb = openpyxl.load_workbook(str(written))
        sheet_names = wb.sheetnames

        # 'Özet' + 3 unique valid sample sheets
        assert sheet_names[0] == "Özet"
        assert len(sheet_names) == 4
        assert len(set(sheet_names)) == 4

        # Spaces are allowed in Excel sheet names, only \ / ? * [ ] : are forbidden
        forbidden_chars = set(r"\/?* []:") - {" "}
        for sname in sheet_names:
            assert 1 <= len(sname) <= 31
            assert not any(ch in forbidden_chars for ch in sname)

        ws_summary = wb["Özet"]
        assert ws_summary.max_row == 4  # 1 header + 3 samples
        summary_headers = [ws_summary.cell(row=1, column=c).value for c in range(1, 15)]
        assert summary_headers == [
            "Örnek Adı",
            "Uzunluk (bp)",
            "Ort. QV",
            "Q>=20 (%)",
            "CRL (Q20)",
            "Temiz Pik (%)",
            "QC Durumu",
            "Top-1 NCBI Kodu",
            "Top-1 Tür Adı",
            "Top-1 Strain / İzolat",
            "Top-1 Benzerlik (%)",
            "Top-1 Kapsama (%)",
            "Top-1 E-value",
            "Hata",
        ]
        # Row 2 has quality metrics
        assert ws_summary.cell(row=2, column=3).value == pytest.approx(38.45)
        assert ws_summary.cell(row=2, column=4).value == pytest.approx(96.2)
        assert ws_summary.cell(row=2, column=5).value == 940
        assert ws_summary.cell(row=2, column=6).value == pytest.approx(92.5)
        assert ws_summary.cell(row=2, column=7).value == "IYI"
        # Row 3 has default '-' when quality is unavailable
        assert ws_summary.cell(row=3, column=3).value == "-"
        assert ws_summary.cell(row=3, column=7).value == "-"

        # Sample sheet 1 banner & Top-10 table
        ws1 = wb[sheet_names[1]]
        banner1 = str(ws1.cell(row=1, column=1).value)
        assert "Ort. QV: 38.45" in banner1
        assert "Q>=20: 96.2%" in banner1
        assert "CRL20: 940 bp" in banner1
        assert "Temiz Pik: 92.5%" in banner1
        assert "Durum: IYI" in banner1

        # Sample sheet 2 banner with '-' fallback
        ws2 = wb[sheet_names[2]]
        banner2 = str(ws2.cell(row=1, column=1).value)
        assert "Ort. QV: -" in banner2
        assert "Q>=20: -" in banner2
        assert "CRL20: -" in banner2
        assert "Temiz Pik: -" in banner2
        assert "Durum: -" in banner2

        for sname in sheet_names[1:]:
            ws = wb[sname]
            assert ws.max_row == 13  # 1 banner + 1 blank + 1 header + 10 hits
            assert ws.cell(row=3, column=1).value == "Sıra"
            ranks = [ws.cell(row=r, column=1).value for r in range(4, 14)]
            assert ranks == list(range(1, 11))

    def test_run_blast_batch_with_qc_map(
        self,
        ab1_copies: dict[str, Path],
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        hits = _parse_blast_xml(_build_mock_blast_xml(query_len=1000), max_hits=10)
        monkeypatch.setattr("sanger_cli.blast_excel.blast_sequence", lambda *_a, **_kw: hits)

        e12_path = ab1_copies["E12"]
        qc_e12 = evaluate_sample(e12_path)
        seq_e12 = read_ab1(e12_path).sequence

        out_xlsx = tmp_path / "batch_qc.xlsx"
        results, saved = run_blast_batch(
            [(e12_path.stem, seq_e12)],
            out_xlsx=out_xlsx,
            qc_map={e12_path.stem: qc_e12},
        )
        assert saved.exists()
        assert len(results) == 1
        assert results[0].mean_qv == pytest.approx(qc_e12.mean_qv)
        assert results[0].q20_pct == pytest.approx(qc_e12.q20_pct)
        assert results[0].crl20 == qc_e12.crl20
        assert results[0].clean_peak_pct == pytest.approx(qc_e12.clean_peak_pct)
        assert results[0].qc_status in ("IYI", "KOTU")


# ---------------------------------------------------------------------------
# 5. cli tests
# ---------------------------------------------------------------------------


class TestCLI:
    """Tests for CLI multi-selection parser."""

    def test_parse_multi_selection(self) -> None:
        assert parse_multi_selection("1,3,5", total_count=6) == [0, 2, 4]
        assert parse_multi_selection("1-3", total_count=6) == [0, 1, 2]
        assert parse_multi_selection("hepsi", total_count=4) == [0, 1, 2, 3]
        assert parse_multi_selection("kotuler", total_count=6, bad_indices=[1, 4, 1]) == [1, 4]
        assert parse_multi_selection("", total_count=5) == []

    def test_analyze_fastq_and_analyze_files(self, ab1_copies: dict[str, Path], tmp_path: Path) -> None:
        fq_path = tmp_path / "sample_good.fastq"
        seq = ("ACGT" * 150) + "NN"  # 602 bp, 2 N
        quals = "I" * len(seq)  # Phred 40
        fq_path.write_text(f"@sample_good\n{seq}\n+\n{quals}\n", encoding="utf-8")

        fq_qc = analyze_fastq(fq_path, thresholds=QCThresholds())
        assert fq_qc.length == 602
        assert fq_qc.mean_qv == 40.0
        assert fq_qc.median_qv == 40.0
        assert fq_qc.q20_bp == 602
        assert fq_qc.q30_bp == 602
        assert fq_qc.crl20 == 602
        assert fq_qc.n_count == 2
        assert fq_qc.clean_peak_pct is None
        assert fq_qc.spac is None
        assert fq_qc.passed is True

        results, reports = analyze_files(
            [ab1_copies["E12"], fq_path],
            out_dir=tmp_path,
            write_txt=True,
        )
        assert len(results) == 2
        assert results[0].clean_peak_pct is not None
        assert results[0].spac is not None
        assert results[1].clean_peak_pct is None
        assert results[1].spac is None
        assert reports is not None

        report_text = format_qc_report(results, out_dir=tmp_path)
        assert "sample_good.fastq" in report_text
        fq_line = next(line for line in report_text.splitlines() if "sample_good.fastq" in line)
        assert f"{'-':>8} {'-':>7}" in fq_line

    def test_prompt_save_txt(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        # 1. Default filename (press Enter for confirmation and Enter for filename)
        inputs_default = iter(["", ""])
        monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_default))
        saved_default = prompt_save_txt("varsayilan rapor\n", tmp_path, "varsayilan.txt")
        assert saved_default == tmp_path / "varsayilan.txt"
        assert saved_default.read_text(encoding="utf-8") == "varsayilan rapor\n"

        # 2. Custom filename without .txt extension
        inputs_yes = iter(["e", "ozet_cikti"])
        monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_yes))
        saved_custom = prompt_save_txt("merhaba rapor\n", tmp_path, "varsayilan.txt")
        assert saved_custom == tmp_path / "ozet_cikti.txt"
        assert saved_custom.read_text(encoding="utf-8") == "merhaba rapor\n"

        # 3. Skipping with 'h'
        inputs_no = iter(["h"])
        monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_no))
        declined = prompt_save_txt("merhaba rapor\n", tmp_path, "varsayilan.txt")
        assert declined is None

    def test_cli_qc_files_flag(self, ab1_copies: dict[str, Path], tmp_path: Path) -> None:
        fq_path = tmp_path / "one.fastq"
        fq_path.write_text("@one\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
        rc = cli_main(["--dir", str(tmp_path), "--qc-files", str(ab1_copies["B12"]), "one.fastq"])
        assert rc == 0

        all_report = tmp_path / "kalite_raporu_tum_ornekler.txt"
        bad_report = tmp_path / "kotu_kaliteli_ornekler.txt"
        assert all_report.exists()
        assert bad_report.exists()

        all_text = all_report.read_text(encoding="utf-8")
        assert ab1_copies["B12"].name in all_text
        assert "one.fastq" in all_text

        rc_missing = cli_main(["--dir", str(tmp_path), "--qc-files", "nonexistent.fastq"])
        assert rc_missing == 1

    def test_blast_candidate_scanning_and_qc_matching(
        self,
        ab1_copies: dict[str, Path],
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        work_dir = ab1_copies["E12"].parent
        fasta_dir = work_dir / "fasta"
        fasta_dir.mkdir(exist_ok=True)
        fasta_e12 = ab1_to_fasta(ab1_copies["E12"], fasta_dir / f"{ab1_copies['E12'].stem}.fasta")

        # Also create a plain FASTA without any matching .ab1/.fastq
        plain_fasta = fasta_dir / "plain_orphan.fas"
        plain_fasta.write_text(">plain_orphan\n" + ("ACGT" * 20) + "\n", encoding="utf-8")

        candidates = _scan_blast_candidates(work_dir)
        assert ab1_copies["E12"] in candidates
        assert fasta_e12 in candidates
        assert plain_fasta in candidates

        matched = _find_matching_qc_source(fasta_e12, work_dir)
        assert matched == ab1_copies["E12"]
        assert _find_matching_qc_source(plain_fasta, work_dir) is None

        samples, qc_map = _extract_samples_and_qc([fasta_e12, plain_fasta], work_dir)
        e12_sample_id = read_ab1(ab1_copies["E12"]).sample_id
        names = [n for n, _ in samples]
        assert e12_sample_id in names
        assert "plain_orphan" in names
        assert e12_sample_id in qc_map
        assert "plain_orphan" not in qc_map

        # Test --blast CLI flag end-to-end with mocked BLAST
        hits = _parse_blast_xml(_build_mock_blast_xml(query_len=1000), max_hits=10)
        monkeypatch.setattr("sanger_cli.blast_excel.blast_sequence", lambda *_a, **_kw: hits)
        monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)
        rc = cli_main(["--dir", str(work_dir), "--blast", "--db", "its_refseq_fungi", "--out-xlsx", "cli_blast.xlsx"])
        assert rc == 0
        out_wb = openpyxl.load_workbook(str(work_dir / "cli_blast.xlsx"))
        ws_sum = out_wb["Özet"]
        assert ws_sum.cell(row=2, column=3).value != "-"

    @pytest.mark.parametrize(
        ("argv", "expected_tokens"),
        [
            (["--help"], ["Alt Komutlar:", "qc", "recall", "convert", "blast", "Örnekler:"]),
            (["qc", "--help"], ["sanger-cli qc", "--min-len", "--min-qv", "--min-q20", "--min-crl", "--no-txt"]),
            (["recall", "--help"], ["sanger-cli recall", "--mode", "--spacing", "--curv-weight", "--min-amp", "--out-dir"]),
            (["convert", "--help"], ["sanger-cli convert", "ab12fasta", "ab12fastq", "fasta2fastq", "--min-q", "--default-q"]),
            (["blast", "--help"], ["sanger-cli blast", "--db", "--entrez", "--hits", "--out"]),
        ],
    )
    def test_cli_help_outputs(
        self,
        argv: List[str],
        expected_tokens: List[str],
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        with pytest.raises(SystemExit) as exc_info:
            cli_main(argv)
        assert exc_info.value.code == 0
        out = capsys.readouterr().out
        for token in expected_tokens:
            assert token in out

    def test_cli_subcommand_qc(
        self,
        ab1_copies: dict[str, Path],
        tmp_path: Path,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        work_dir = ab1_copies["dir"]

        # 1. Folder QC with --no-txt should not write standard reports
        rc = cli_main(["qc", "-d", str(work_dir), "--min-len", "200", "--min-qv", "20.0", "--no-txt"])
        assert rc == 0
        out = capsys.readouterr().out
        assert REAL_E12.name in out
        assert REAL_B12.name in out
        assert not (work_dir / "kalite_raporu_tum_ornekler.txt").exists()

        # 2. Specific file QC with report writing enabled
        fq_path = work_dir / "sub_test.fastq"
        fq_path.write_text("@sub_test\n" + ("ACGT" * 60) + "\n+\n" + ("I" * 240) + "\n", encoding="utf-8")
        rc2 = cli_main(["qc", "-d", str(work_dir), str(ab1_copies["B12"]), "sub_test.fastq", "--min-q20", "40", "--min-crl", "100"])
        assert rc2 == 0
        assert (work_dir / "kalite_raporu_tum_ornekler.txt").exists()
        assert (work_dir / "kotu_kaliteli_ornekler.txt").exists()

    def test_cli_subcommand_convert(self, ab1_copies: dict[str, Path]) -> None:
        work_dir = ab1_copies["dir"]

        # ab12fasta (directory mode with --min-q)
        rc1 = cli_main(["convert", "ab12fasta", "-d", str(work_dir), "--min-q", "15"])
        assert rc1 == 0
        fa_files = list((work_dir / "fasta").glob("*.fasta"))
        assert len(fa_files) == 2

        # ab12fastq (single file mode)
        rc2 = cli_main(["convert", "ab12fastq", "-d", str(work_dir), ab1_copies["B12"].name])
        assert rc2 == 0
        assert (work_dir / "fastq" / f"{ab1_copies['B12'].stem}.fastq").exists()

        # fasta2fastq (directory mode using work_dir/fasta/)
        rc3 = cli_main(["convert", "fasta2fastq", "-d", str(work_dir), "--default-q", "35"])
        assert rc3 == 0
        fq_files = list((work_dir / "fastq").glob("*.fastq"))
        assert len(fq_files) == 2

    def test_fas_extension_discovery_convert_and_blast(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        from sanger_cli.cli import _classify_file_type

        fas_file = tmp_path / "A12+50-27F.fas"
        fas_file.write_text(">A12+50-27F\n" + ("ACGT" * 25) + "\n", encoding="utf-8")

        # Folder Explorer classification
        assert _classify_file_type(fas_file) == "FASTA"

        # batch_fasta_to_fastq & convert subcommand discovery
        fq_outs = batch_fasta_to_fastq(tmp_path, default_q=32)
        assert len(fq_outs) == 1
        assert fq_outs[0] == tmp_path / "fastq" / "A12+50-27F.fastq"
        assert fq_outs[0].exists()

        # _scan_blast_candidates discovery
        candidates = _scan_blast_candidates(tmp_path)
        assert fas_file in candidates

        # blast subcommand discovery for .fas files
        hits = _parse_blast_xml(_build_mock_blast_xml(query_len=100), max_hits=5)
        monkeypatch.setattr("sanger_cli.blast_excel.blast_sequence", lambda *_a, **_kw: hits)
        monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)
        rc = cli_main(["blast", "-d", str(tmp_path), "--out-xlsx", "fas_blast.xlsx"])
        assert rc == 0
        assert (tmp_path / "fas_blast.xlsx").exists()




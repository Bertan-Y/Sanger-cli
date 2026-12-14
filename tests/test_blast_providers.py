"""Tests for multi-database BLAST providers, parallel batch execution, and i18n."""

from __future__ import annotations

import threading
import time
from pathlib import Path
from typing import Any, Dict, List

import openpyxl
import pytest

from sanger_cli import i18n
from sanger_cli.blast_excel import run_blast_batch
from sanger_cli.blast_providers import (
    PROVIDERS,
    add_custom_database,
    compute_workers,
    get_all_providers,
    get_provider_description,
    get_provider_label,
    get_saved_db_path,
    load_custom_databases,
    parse_fasta_header,
    query_bold,
    query_ddbj,
    query_ebi,
    query_ezbiocloud,
    query_local_db,
    remove_custom_database,
    save_db_path,
)
from sanger_cli.cli import _menu_settings, main as cli_main


_SAMPLE_BLAST_XML = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_program>blastn</BlastOutput_program>
  <BlastOutput_query-len>120</BlastOutput_query-len>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_hits>
        <Hit>
          <Hit_id>ENA|LC123456|LC123456.1</Hit_id>
          <Hit_def>Bacillus subtilis strain 168 16S ribosomal RNA gene</Hit_def>
          <Hit_accession>LC123456</Hit_accession>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>210.5</Hsp_bit-score>
              <Hsp_evalue>1e-55</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>120</Hsp_query-to>
              <Hsp_identity>118</Hsp_identity>
              <Hsp_gaps>0</Hsp_gaps>
              <Hsp_align-len>120</Hsp_align-len>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>
"""


@pytest.fixture(autouse=True)
def _isolate_config(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_LANG", raising=False)
    monkeypatch.delenv("EZBIOCLOUD_API_KEY", raising=False)
    for spec in PROVIDERS:
        monkeypatch.delenv(f"SANGER_CLI_DB_{spec.key.upper()}", raising=False)
    i18n._current_lang = None
    yield
    i18n._current_lang = None


class _FakeResponse:
    def __init__(self, text: str = "", json_data: Any = None, status_code: int = 200):
        self.text = text
        self._json = json_data
        self.status_code = status_code

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def json(self) -> Any:
        return self._json


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_menu_option_4_is_blast_and_all_8_providers_localized(
    lang: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr("builtins.input", lambda _prompt="": "0")
    rc = cli_main(["--lang", lang, str(tmp_path)])
    assert rc == 0
    out = capsys.readouterr().out
    menu_line_4 = [ln for ln in out.splitlines() if ln.strip().startswith("4 ")][0]
    assert "BLAST" in menu_line_4
    assert "NCBI BLAST" not in menu_line_4

    menu_line_6 = [ln for ln in out.splitlines() if ln.strip().startswith("6 ")][0]
    if lang == "tr":
        assert "Ayarlar" in menu_line_6
    else:
        assert "Settings" in menu_line_6

    assert len(PROVIDERS) == 8
    assert "local" not in [spec.key for spec in PROVIDERS]
    for spec in PROVIDERS:
        label = get_provider_label(spec.key)
        desc = get_provider_description(spec.key)
        assert label and label != spec.name_key
        assert desc and desc != spec.desc_key


def test_interactive_blast_lists_all_8_providers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    fasta_file = tmp_path / "sample1.fasta"
    fasta_file.write_text(">S1\n" + ("ACGT" * 20) + "\n", encoding="utf-8")

    db_file = tmp_path / "unite.fasta"
    db_file.write_text(
        ">SH1144123.09FU_KY101733_reps|k__Fungi;p__Ascomycota;g__Aspergillus;s__Aspergillus_niger\n"
        + ("ACGT" * 20)
        + "\n",
        encoding="utf-8",
    )

    # Menu: 4 (BLAST) -> 1 (All FASTA) -> 5 (UNITE) -> db_file -> n (save cfg) -> 10 (hits) -> out.xlsx -> n (save txt) -> 0 (Exit)
    answers = iter(["4", "1", "5", str(db_file), "n", "10", "unite_out.xlsx", "n", "0"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(answers))

    rc = cli_main(["--lang", "en", str(tmp_path)])
    assert rc == 0
    out = capsys.readouterr().out
    for idx, spec in enumerate(PROVIDERS, 1):
        expected_line = f"{idx}. {get_provider_label(spec.key)} ({get_provider_description(spec.key)})"
        assert expected_line in out
    assert (tmp_path / "unite_out.xlsx").is_file()


def test_query_bold_xml_and_json(monkeypatch: pytest.MonkeyPatch) -> None:
    xml_body = """<?xml version="1.0"?>
    <bold_records>
      <record>
        <ID>BOLD12345</ID>
        <taxonomicidentification>Apis mellifera</taxonomicidentification>
        <similarity>0.992</similarity>
        <sequencedescription>COI-5P</sequencedescription>
        <specimen><catalognum>BIOUG01</catalognum></specimen>
      </record>
    </bold_records>"""
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.get",
        lambda *_a, **_kw: _FakeResponse(text=xml_body),
    )
    hits = query_bold("ACGT" * 20, database="COX1")
    assert len(hits) == 1
    assert hits[0].accession == "BOLD12345"
    assert hits[0].species == "Apis mellifera"
    assert hits[0].strain == "BIOUG01"
    assert hits[0].identity_pct == pytest.approx(99.2)

    json_data = {
        "top_matched_records": [
            {
                "ID": "BOLD999",
                "taxonomicidentification": "Bombus terrestris",
                "similarity": 98.5,
                "catalognum": "VOUCH-2",
            }
        ]
    }
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.get",
        lambda *_a, **_kw: _FakeResponse(text="{...}", json_data=json_data),
    )
    hits_json = query_bold("ACGT" * 20, database="COX1_SPECIES")
    assert len(hits_json) == 1
    assert hits_json[0].species == "Bombus terrestris"
    assert hits_json[0].identity_pct == pytest.approx(98.5)


def test_query_ebi_submit_poll_result(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("sanger_cli.blast_providers.time.sleep", lambda _s: None)
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text="ncbiblast-R20261215-001"),
    )
    statuses = iter(["RUNNING", "FINISHED"])

    def _fake_get(url: str, **_kw: Any) -> _FakeResponse:
        if "/status/" in url:
            return _FakeResponse(text=next(statuses))
        if "/result/" in url:
            return _FakeResponse(text=_SAMPLE_BLAST_XML)
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.get", _fake_get)
    hits = query_ebi("ACGT" * 25, database="ena_sequence", poll_interval=0)
    assert len(hits) == 1
    assert hits[0].accession == "LC123456"
    assert hits[0].species == "Bacillus subtilis"
    assert hits[0].strain == "168"


def test_query_ddbj_xml_and_error(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text=_SAMPLE_BLAST_XML),
    )
    hits = query_ddbj("ACGT" * 25, database="ddbjall")
    assert len(hits) == 1
    assert hits[0].accession == "LC123456"

    def _fail_post(*_a: Any, **_kw: Any) -> _FakeResponse:
        raise RuntimeError("DDBJ API unavailable")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.post", _fail_post)
    with pytest.raises(RuntimeError, match="DDBJ"):
        query_ddbj("ACGT" * 25, database="16S")


def test_query_ezbiocloud_api_and_local_fallback(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(
            text="{}",
            json_data={
                "hits": [
                    {
                        "accession": "EZ_001",
                        "taxon_name": "Escherichia coli",
                        "strain": "K-12",
                        "similarity": 99.8,
                        "coverage": 100.0,
                    }
                ]
            },
        ),
    )
    hits = query_ezbiocloud("ACGT" * 25, api_key="secret-key")
    assert len(hits) == 1
    assert hits[0].accession == "EZ_001"
    assert hits[0].species == "Escherichia coli"
    assert hits[0].strain == "K-12"

    # Local 16S FASTA fallback when no API key is given
    local_16s = tmp_path / "ez16s.fasta"
    seq = "ACTGACTGACTGACTGACTGACTGACTGACTG"
    local_16s.write_text(f">EZ_LOC1 Pseudomonas aeruginosa strain PAO1\n{seq}\n", encoding="utf-8")
    hits_local = query_ezbiocloud(seq, db_path=str(local_16s))
    assert len(hits_local) == 1
    assert hits_local[0].species == "Pseudomonas aeruginosa"
    assert hits_local[0].identity_pct == pytest.approx(100.0)


@pytest.mark.parametrize(
    ("provider", "header", "exp_acc", "exp_species"),
    [
        (
            "unite",
            "SH1144123.09FU_KY101733_reps|k__Fungi;p__Ascomycota;g__Aspergillus;s__Aspergillus_niger",
            "SH1144123.09FU_KY101733_reps",
            "Aspergillus niger",
        ),
        (
            "silva",
            "AB001724.1.1500 Bacteria;Proteobacteria;Gammaproteobacteria;Escherichia coli",
            "AB001724.1.1500",
            "Escherichia coli",
        ),
        (
            "gtdb",
            "RS_GCF_000005845.2 d__Bacteria;p__Proteobacteria;g__Escherichia;s__Escherichia_coli",
            "RS_GCF_000005845.2",
            "Escherichia coli",
        ),
        (
            "local",
            "NR_123456.1 Bacillus subtilis strain 168 16S ribosomal RNA",
            "NR_123456.1",
            "Bacillus subtilis",
        ),
    ],
)
def test_local_fasta_matching_and_taxonomy_parsing(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    provider: str,
    header: str,
    exp_acc: str,
    exp_species: str,
) -> None:
    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    acc, species, _strain, _hd = parse_fasta_header(header, provider=provider)
    assert acc == exp_acc
    assert species == exp_species

    target_seq = "ATGCGATGCGATGCGATGCGATGCGATGCGATGCGATGCG"
    other_seq = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"
    db_fasta = tmp_path / f"{provider}.fasta"
    db_fasta.write_text(
        f">{header}\n{target_seq}\n>OTHER_1 Unrelated organism\n{other_seq}\n",
        encoding="utf-8",
    )

    hits = query_local_db(target_seq, provider=provider, db_path=str(db_fasta), hitlist_size=5)
    assert len(hits) >= 1
    assert hits[0].accession == exp_acc
    assert hits[0].species == exp_species
    assert hits[0].identity_pct == pytest.approx(100.0)


def test_db_path_config_and_env_persistence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    p = tmp_path / "unite.fasta"
    save_db_path("unite", str(p))
    assert get_saved_db_path("unite") == str(p)

    monkeypatch.setenv("SANGER_CLI_DB_UNITE", "/override/unite.fasta")
    assert get_saved_db_path("unite") == "/override/unite.fasta"


def test_parallel_run_blast_batch_preserves_order_and_uses_workers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("sanger_cli.blast_providers.os.cpu_count", lambda: 4)
    assert compute_workers("unite", 6) == 4
    assert compute_workers("ncbi", 10) == 4
    assert compute_workers("ncbi", 2) == 2

    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    db_fasta = tmp_path / "silva.fasta"
    seqs = [
        ("S1", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
        ("S2", "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"),
        ("S3", "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"),
        ("S4", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"),
    ]
    db_fasta.write_text(
        "\n".join(f">ACC_{n} Bacteria;{n} species\n{s}" for n, s in seqs),
        encoding="utf-8",
    )

    seen_threads: set[int] = set()
    lock = threading.Lock()
    orig_local = query_local_db

    def _slow_first(sequence: str, **kwargs: Any):
        with lock:
            seen_threads.add(threading.get_ident())
        if sequence.startswith("AAAA"):
            time.sleep(0.08)
        return orig_local(sequence, **kwargs)

    monkeypatch.setattr("sanger_cli.blast_providers.query_local_db", _slow_first)

    progress_calls: List[tuple[int, int, str]] = []
    out_xlsx = tmp_path / "parallel.xlsx"
    i18n.set_lang("en")
    results, saved = run_blast_batch(
        seqs,
        out_xlsx=out_xlsx,
        provider="silva",
        db_path=str(db_fasta),
        workers=4,
        progress_cb=lambda idx, total, name: progress_calls.append((idx, total, name)),
    )

    assert saved.is_file()
    assert [r.sample_name for r in results] == ["S1", "S2", "S3", "S4"]
    assert len(progress_calls) == 4
    assert sorted(c[0] for c in progress_calls) == [1, 2, 3, 4]
    assert len(seen_threads) >= 2

    wb = openpyxl.load_workbook(str(saved))
    banner = str(wb["S1"].cell(1, 1).value)
    assert "Provider: SILVA" in banner


def test_cli_blast_subcommand_with_provider_and_workers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
    (tmp_path / "q1.fasta").write_text(f">q1\n{seq}\n", encoding="utf-8")
    db_file = tmp_path / "gtdb.fasta"
    db_file.write_text(
        f">RS_GCF_1 d__Bacteria;g__Bacillus;s__Bacillus_cereus\n{seq}\n",
        encoding="utf-8",
    )

    rc = cli_main(
        [
            "--lang",
            "en",
            "blast",
            "-d",
            str(tmp_path),
            "--provider",
            "gtdb",
            "--db-path",
            str(db_file),
            "--workers",
            "2",
            "-o",
            "gtdb_res.xlsx",
        ]
    )
    assert rc == 0
    assert (tmp_path / "gtdb_res.xlsx").is_file()


def test_custom_database_crud_and_run_blast_batch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    db_file = tmp_path / "mylab_its.fasta"
    seq = "ATGCGATGCGATGCGATGCGATGCGATGCGATGCGATGCG"
    db_file.write_text(f">MYLAB_1 Aspergillus flavus strain NRRL3357\n{seq}\n", encoding="utf-8")

    entry = add_custom_database(
        name="MyLab ITS",
        description="Özel Mantar Referansı",
        db_path=str(db_file),
    )
    assert entry["id"] == "custom_mylab_its"

    loaded = load_custom_databases()
    assert len(loaded) == 1
    assert loaded[0]["name"] == "MyLab ITS"

    all_provs = get_all_providers()
    assert len(all_provs) == 9
    assert all_provs[-1].key == "custom_mylab_its"
    assert get_provider_label("custom_mylab_its") == "MyLab ITS"
    assert get_provider_description("custom_mylab_its") == "Özel Mantar Referansı"

    i18n.set_lang("en")
    out_xlsx = tmp_path / "custom_res.xlsx"
    results, saved = run_blast_batch(
        [("S1", seq)],
        out_xlsx=out_xlsx,
        provider="custom_mylab_its",
        hitlist_size=5,
    )
    assert saved.is_file()
    assert len(results) == 1
    assert results[0].hits[0].species == "Aspergillus flavus"

    wb = openpyxl.load_workbook(str(saved))
    assert "Provider: MyLab ITS" in str(wb["S1"].cell(1, 1).value)

    assert remove_custom_database("custom_mylab_its") is True
    assert remove_custom_database("custom_mylab_its") is False
    assert load_custom_databases() == []
    assert len(get_all_providers()) == 8


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_menu_settings_language_switch_and_add_custom_db(
    lang: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    i18n.set_lang(lang)
    db_file = tmp_path / "custom_ref.fasta"
    seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
    db_file.write_text(f">REF1 Bacillus cereus strain ATCC14579\n{seq}\n", encoding="utf-8")

    # 1 -> switch language to 'en' (2) or 'tr' (1)
    # 2 -> add custom DB: name, desc, path
    # 3 -> manage: 0 (cancel)
    # 4 -> back to main menu
    target_lang_choice = "2" if lang == "tr" else "1"
    expected_new_lang = "en" if lang == "tr" else "tr"
    answers = iter(
        [
            "1",
            target_lang_choice,
            "2",
            "LabRef 16S",
            "Custom 16S",
            str(db_file),
            "3",
            "0",
            "4",
        ]
    )
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(answers))

    _menu_settings()
    out = capsys.readouterr().out
    assert i18n.get_lang() == expected_new_lang
    assert "custom_labref_16s" in out

    loaded = load_custom_databases()
    assert len(loaded) == 1
    assert loaded[0]["id"] == "custom_labref_16s"

    # Now select custom DB (#9) in interactive BLAST menu
    (tmp_path / "sample.fasta").write_text(f">Q1\n{seq}\n", encoding="utf-8")
    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    blast_answers = iter(["4", "1", "9", "5", "custom_interactive.xlsx", "n", "0"])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(blast_answers))

    rc = cli_main([str(tmp_path)])
    assert rc == 0
    assert (tmp_path / "custom_interactive.xlsx").is_file()

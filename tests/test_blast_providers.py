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
    DEFAULT_BLAST_EMAIL,
    PROVIDERS,
    PROVIDER_MAP,
    _snap_ebi_limit,
    add_custom_database,
    compute_workers,
    get_all_providers,
    get_provider_description,
    get_provider_label,
    get_saved_db_path,
    get_saved_email,
    has_custom_email,
    load_custom_databases,
    parse_fasta_header,
    query_bold,
    query_ddbj,
    query_ebi,
    query_ezbiocloud,
    query_local_db,
    query_provider,
    query_rnacentral,
    remove_custom_database,
    save_db_path,
    save_email,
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
    monkeypatch.setattr("sys.stdin.isatty", lambda: True)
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
    monkeypatch.setattr("sys.stdin.isatty", lambda: True)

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
    captured_posts: List[Dict[str, Any]] = []

    def _fake_post(url: str, data: Dict[str, Any], **_kw: Any) -> _FakeResponse:
        captured_posts.append({"url": url, "data": data})
        return _FakeResponse(text="ncbiblast-R20261215-001")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.post", _fake_post)
    statuses = iter(["RUNNING", "FINISHED"])

    def _fake_get(url: str, **_kw: Any) -> _FakeResponse:
        if "/status/" in url:
            return _FakeResponse(text=next(statuses))
        if "/result/" in url:
            return _FakeResponse(text=_SAMPLE_BLAST_XML)
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.get", _fake_get)
    hits = query_ebi("ACGT" * 25, database="em_all", hitlist_size=7, poll_interval=0, submit_delay=0)
    assert len(hits) == 1
    assert hits[0].accession == "LC123456"
    assert hits[0].species == "Bacillus subtilis"
    assert hits[0].strain == "168"
    assert captured_posts[0]["data"]["database"] == "em_all"
    assert captured_posts[0]["data"]["task"] == "megablast"
    assert captured_posts[0]["data"]["alignments"] == "10"
    assert captured_posts[0]["data"]["scores"] == "10"


def test_ebi_provider_databases_and_legacy_aliases(monkeypatch: pytest.MonkeyPatch) -> None:
    ebi_spec = PROVIDER_MAP["ebi"]
    assert ebi_spec.default_db == "em_ncr_std_pro"
    assert ebi_spec.sub_dbs == (
        "em_ncr_std_pro",
        "em_std_pro",
        "em_ncr_std_fun",
        "em_std_fun",
        "em_std_pln",
        "em_all",
    )

    monkeypatch.setattr("sanger_cli.blast_providers.time.sleep", lambda _s: None)
    submitted_dbs: List[str] = []

    def _fake_post(_url: str, data: Dict[str, Any], **_kw: Any) -> _FakeResponse:
        submitted_dbs.append(data["database"])
        assert data["task"] == "megablast"
        return _FakeResponse(text="ncbiblast-R20261215-002")

    def _fake_get(url: str, **_kw: Any) -> _FakeResponse:
        if "/status/" in url:
            return _FakeResponse(text="FINISHED")
        if "/result/" in url:
            return _FakeResponse(text=_SAMPLE_BLAST_XML)
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.post", _fake_post)
    monkeypatch.setattr("sanger_cli.blast_providers.requests.get", _fake_get)

    for legacy, expected in [
        ("ena_sequence", "em_all"),
        ("ena_rRNA", "em_ncr_std"),
        ("em_rel_std", "em_all"),
        ("em_pro", "em_pro"),
        ("em_fun", "em_fun"),
        ("em_pln", "em_pln"),
        ("em_ncr_std", "em_ncr_std"),
        ("em_ncr_std_pro", "em_ncr_std_pro"),
    ]:
        query_ebi("ACGT" * 25, database=legacy, poll_interval=0, submit_delay=0)
        assert submitted_dbs[-1] == expected


def test_query_ebi_poll_recovers_from_transient_read_timeout(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import inspect
    import requests as _requests

    sig = inspect.signature(query_ebi)
    assert sig.parameters["timeout"].default == 60
    assert sig.parameters["max_wait_seconds"].default == 600

    monkeypatch.setattr("sanger_cli.blast_providers.time.sleep", lambda _s: None)
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text="ncbiblast-R20261216-POLL"),
    )

    # 3 consecutive transient errors, then RUNNING, then FINISHED -> recovers cleanly
    poll_events = iter(
        [
            _requests.exceptions.ReadTimeout("timed out 1"),
            _requests.exceptions.ConnectionError("conn reset 2"),
            _requests.exceptions.ReadTimeout("timed out 3"),
            _FakeResponse(text="RUNNING"),
            _requests.exceptions.ReadTimeout("timed out after reset"),
            _FakeResponse(text="FINISHED"),
        ]
    )

    def _fake_get(url: str, **_kw: Any) -> _FakeResponse:
        if "/status/" in url:
            ev = next(poll_events)
            if isinstance(ev, Exception):
                raise ev
            return ev
        if "/result/" in url:
            return _FakeResponse(text=_SAMPLE_BLAST_XML)
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.get", _fake_get)
    hits = query_ebi("ACGT" * 25, poll_interval=0, submit_delay=0)
    assert len(hits) == 1
    assert hits[0].accession == "LC123456"

    # 4 consecutive ReadTimeout errors -> fails by re-raising ReadTimeout
    def _always_timeout(url: str, **_kw: Any) -> _FakeResponse:
        if "/status/" in url:
            raise _requests.exceptions.ReadTimeout("persistent timeout")
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.get", _always_timeout)
    with pytest.raises(_requests.exceptions.ReadTimeout, match="persistent timeout"):
        query_ebi("ACGT" * 25, poll_interval=0, submit_delay=0)


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        (-5, "5"),
        (0, "5"),
        (1, "5"),
        (5, "5"),
        (6, "10"),
        (10, "10"),
        (11, "20"),
        (20, "20"),
        (25, "50"),
        (50, "50"),
        (101, "150"),
        (500, "500"),
        (751, "1000"),
        (1000, "1000"),
        (2500, "1000"),
    ],
)
def test_snap_ebi_limit(raw: int, expected: str) -> None:
    assert _snap_ebi_limit(raw) == expected


def test_query_ebi_xml_error_description_extraction(monkeypatch: pytest.MonkeyPatch) -> None:
    err_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        "<error><description>Invalid parameters: database [bad_db]</description></error>"
    )
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text=err_xml, status_code=400),
    )
    with pytest.raises(RuntimeError, match=r"EMBL-EBI BLAST HTTP 400: Invalid parameters: database \[bad_db\]"):
        query_ebi("ACGT" * 25, database="bad_db", poll_interval=0, submit_delay=0)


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
    assert compute_workers("ebi", 10) == 1
    assert compute_workers("ebi", 2) == 1
    assert compute_workers("ebi", 10, workers=3) == 3
    assert compute_workers("rnacentral", 10) == 2
    assert compute_workers("rnacentral", 1) == 1

    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    monkeypatch.setattr("sanger_cli._backend.is_rust_active", lambda: False)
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
            "0",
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
    monkeypatch.setattr("sys.stdin.isatty", lambda: True)

    rc = cli_main([str(tmp_path)])
    assert rc == 0
    assert (tmp_path / "custom_interactive.xlsx").is_file()


def test_query_bold_offline_html_raises(monkeypatch: pytest.MonkeyPatch) -> None:
    from sanger_cli.blast_providers import BOLD_API_URL

    assert BOLD_API_URL == "https://v4.boldsystems.org/index.php/API_Public/sequence"

    html_offline = (
        "<!DOCTYPE html><html><head><title>BOLD Public Offline</title></head>"
        "<body><h1>BOLD Public Offline</h1><p>v4->v5 migration</p></body></html>"
    )
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.get",
        lambda *_a, **_kw: _FakeResponse(text=html_offline),
    )
    with pytest.raises(RuntimeError, match="offline"):
        query_bold("ACGT" * 20, database="COX1")

    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.get",
        lambda *_a, **_kw: _FakeResponse(text="<html><body>Maintenance</body></html>"),
    )
    with pytest.raises(RuntimeError, match="BOLD Systems"):
        query_bold("ACGT" * 20, database="COX1")


def test_query_ddbj_ssl_and_request_error(monkeypatch: pytest.MonkeyPatch) -> None:
    import requests as _requests

    def _raise_ssl(*_a: Any, **_kw: Any) -> _FakeResponse:
        raise _requests.exceptions.SSLError("certificate verify failed")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.post", _raise_ssl)
    with pytest.raises(RuntimeError, match="unreachable"):
        query_ddbj("ACGT" * 25, database="ddbjall")

    def _raise_conn(*_a: Any, **_kw: Any) -> _FakeResponse:
        raise _requests.exceptions.ConnectionError("connection refused")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.post", _raise_conn)
    with pytest.raises(RuntimeError, match="DDBJ BLAST API is currently unreachable"):
        query_ddbj("ACGT" * 25, database="ddbjall")


def test_blast_email_config_and_ebi_submission(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.delenv("SANGER_CLI_EMAIL", raising=False)
    assert get_saved_email() == DEFAULT_BLAST_EMAIL
    assert not has_custom_email()

    assert save_email("researcher@lab.org") == "researcher@lab.org"
    assert get_saved_email() == "researcher@lab.org"
    assert has_custom_email()

    captured_email: Dict[str, str] = {}

    def _fake_post(_url: str, data: Dict[str, Any], **_kw: Any) -> _FakeResponse:
        captured_email["ebi"] = str(data.get("email", ""))
        return _FakeResponse(text="EBI-JOB-EMAIL-1")

    def _fake_get(url: str, **_kw: Any) -> _FakeResponse:
        if "/status/" in url:
            return _FakeResponse(text="FINISHED")
        return _FakeResponse(text=_SAMPLE_BLAST_XML)

    monkeypatch.setattr("sanger_cli.blast_providers.requests.post", _fake_post)
    monkeypatch.setattr("sanger_cli.blast_providers.requests.get", _fake_get)
    hits = query_ebi("ACGT" * 25, poll_interval=0, submit_delay=0)
    assert len(hits) == 1
    assert captured_email["ebi"] == "researcher@lab.org"

    assert save_email("") == DEFAULT_BLAST_EMAIL
    assert get_saved_email() == DEFAULT_BLAST_EMAIL
    assert not has_custom_email()

    with pytest.raises(ValueError):
        save_email("invalid-email")


def test_ncbi_submit_qblast_uses_saved_email(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import _submit_qblast

    monkeypatch.delenv("SANGER_CLI_EMAIL", raising=False)
    save_email("ncbi-user@lab.org")

    captured: Dict[str, Any] = {}

    def _fake_post(_url: str, data: Dict[str, Any], **_kw: Any) -> _FakeResponse:
        captured.update(data)
        return _FakeResponse(text="RID = TESTRID123\nRTOE = 5\n")

    monkeypatch.setattr("sanger_cli.blast_excel.requests.post", _fake_post)
    rid, rtoe = _submit_qblast("ACGT" * 25)
    assert rid == "TESTRID123"
    assert rtoe == 5
    assert captured["EMAIL"] == "ncbi-user@lab.org"


@pytest.mark.parametrize("lang", ["tr", "en"])
def test_menu_settings_email_option_4(
    lang: str,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.delenv("SANGER_CLI_EMAIL", raising=False)
    i18n.set_lang(lang)

    answers = iter(
        [
            "4",
            "not-an-email",
            "4",
            "bio@institute.edu",
            "4",
            "auto",
            "0",
        ]
    )
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(answers))

    _menu_settings()
    out = capsys.readouterr().out
    assert DEFAULT_BLAST_EMAIL in out
    assert "bio@institute.edu" in out
    assert get_saved_email() == DEFAULT_BLAST_EMAIL
    if lang == "tr":
        assert "Otomatik" in out
        assert "Geçersiz e-posta" in out
    else:
        assert "Automatic" in out
        assert "Invalid email" in out


def test_clean_dna_sequence_and_iupac_complement() -> None:
    from sanger_cli.blast_excel import clean_dna_sequence
    from sanger_cli.blast_providers import _clean_sequence, _reverse_complement

    raw = "acgtu n ry sw km bd hv - 123\n"
    cleaned = clean_dna_sequence(raw)
    assert cleaned == "ACGTTNNNNNNNNNNN"
    assert len(cleaned) == 16
    assert _clean_sequence(raw + "AAAA") == "ACGTTNNNNNNNNNNNAAAA"
    assert _reverse_complement("ACGTURYWSKMBDHVN") == "NBDHVKMSWRYAACGT"


def test_run_blast_batch_uses_rust_with_explicit_workers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from sanger_cli import _backend

    if not _backend.is_rust_active():
        pytest.skip("Rust extension not active")

    monkeypatch.setattr("sanger_cli.blast_providers.shutil.which", lambda _b: None)
    db_fasta = tmp_path / "silva.fasta"
    seqs = [
        ("S1", "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"),
        ("S2", "TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA"),
    ]
    db_fasta.write_text(
        "\n".join(f">ACC_{n} Bacteria;{n} species\n{s}" for n, s in seqs),
        encoding="utf-8",
    )

    called = {"rust": 0}
    from sanger_cli import blast_providers

    orig_match = blast_providers.match_fasta_batch

    def _spy_match(*args: Any, **kwargs: Any):
        called["rust"] += 1
        return orig_match(*args, **kwargs)

    monkeypatch.setattr("sanger_cli.blast_providers.match_fasta_batch", _spy_match)
    out_xlsx = tmp_path / "rust_workers.xlsx"
    results, saved = run_blast_batch(
        seqs,
        out_xlsx=out_xlsx,
        provider="silva",
        db_path=str(db_fasta),
        workers=4,
    )
    assert saved.is_file()
    assert called["rust"] == 1
    assert [r.sample_name for r in results] == ["S1", "S2"]


def test_batch_ab1_mott_and_primer_trimming_uses_rust(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from sanger_cli import _backend, ab1_io

    core = _backend.get_core_module()
    if core is None:
        pytest.skip("Rust extension not active")

    ab1_dir = tmp_path / "ab1"
    ab1_dir.mkdir()
    ab1_file = ab1_dir / "sample1.ab1"
    # Create a minimal valid AB1 via Rust helper if available, or test spy on core wrapper
    ab1_file.write_bytes(b"ABIF")

    calls: List[tuple[str, str, bool]] = []

    def _fake_fasta_py(srcs, dsts, min_q=0, trim_method="edge", trim_primers=False):
        calls.append(("fasta", trim_method, trim_primers))
        for dst in dsts:
            Path(dst).parent.mkdir(parents=True, exist_ok=True)
            Path(dst).write_text(">s1\nACGT\n", encoding="utf-8")
        return dsts

    def _fake_fastq_py(srcs, dsts, trim_method="none", trim_primers=False):
        calls.append(("fastq", trim_method, trim_primers))
        for dst in dsts:
            Path(dst).parent.mkdir(parents=True, exist_ok=True)
            Path(dst).write_text("@s1\nACGT\n+\nIIII\n", encoding="utf-8")
        return dsts

    monkeypatch.setattr(core, "batch_ab1_to_fasta_py", _fake_fasta_py)
    monkeypatch.setattr(core, "batch_ab1_to_fastq_py", _fake_fastq_py)

    ab1_io.batch_ab1_to_fasta(ab1_dir, out_dir=tmp_path / "fa", trim_method="mott", trim_primers=True)
    ab1_io.batch_ab1_to_fastq(ab1_dir, out_dir=tmp_path / "fq", trim_method="mott", trim_primers=True)

    assert calls == [
        ("fasta", "mott", True),
        ("fastq", "mott", True),
    ]


def test_blast_sequence_preserves_length_for_iupac_and_uracil(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import blast_sequence

    submitted: List[str] = []

    def _fake_submit(seq: str, **_kwargs: Any) -> tuple[str, int]:
        submitted.append(seq)
        return ("RID123", 1)

    monkeypatch.setattr("sanger_cli.blast_excel._submit_qblast", _fake_submit)
    monkeypatch.setattr("sanger_cli.blast_excel._poll_qblast", lambda *_a, **_kw: "<BlastOutput/>")
    monkeypatch.setattr("sanger_cli.blast_excel._parse_blast_xml", lambda *_a, **_kw: [])

    # 25 bases: ACGT + U + all 10 IUPAC ambiguity codes (R,Y,S,W,K,M,B,D,H,V) + lowercase + ACGTACGTAC
    raw = "ACGTURYSWKMBDHVacgtacgtac"
    hits = blast_sequence(raw)
    assert hits == []
    assert len(submitted) == 1
    assert len(submitted[0]) == len(raw)
    assert submitted[0] == "ACGTTNNNNNNNNNNACGTACGTAC"


def test_batch_ab1_mott_and_primer_trimming_rust_python_parity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.conftest import write_synthetic_ab1
    from sanger_cli import _backend, ab1_io

    core = _backend.get_core_module()
    if core is None:
        pytest.skip("Rust extension not active")

    ab1_dir = tmp_path / "ab1"
    ab1_dir.mkdir()
    primer_27f = "AGAGTTTGATCATGGCTCAG"
    core_seq = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    seq = f"NNNN{primer_27f}{core_seq}NNNN"
    quals = [2] * 4 + [36] * (len(primer_27f) + len(core_seq)) + [2] * 4

    write_synthetic_ab1(
        ab1_dir / "sample1.ab1",
        sample_id="SAMPLE_1",
        sequence=seq,
        qualities=quals,
    )

    rust_calls: List[str] = []
    orig_fa = core.batch_ab1_to_fasta_py
    orig_fq = core.batch_ab1_to_fastq_py

    def _spy_fa(*args: Any, **kwargs: Any):
        rust_calls.append("fasta")
        return orig_fa(*args, **kwargs)

    def _spy_fq(*args: Any, **kwargs: Any):
        rust_calls.append("fastq")
        return orig_fq(*args, **kwargs)

    monkeypatch.setattr(core, "batch_ab1_to_fasta_py", _spy_fa)
    monkeypatch.setattr(core, "batch_ab1_to_fastq_py", _spy_fq)

    rust_fa_dir = tmp_path / "rust_fa"
    rust_fq_dir = tmp_path / "rust_fq"
    ab1_io.batch_ab1_to_fasta(ab1_dir, out_dir=rust_fa_dir, trim_method="mott", trim_primers=True)
    ab1_io.batch_ab1_to_fastq(ab1_dir, out_dir=rust_fq_dir, trim_method="mott", trim_primers=True)
    assert rust_calls == ["fasta", "fastq"]

    # Force pure-Python fallback
    monkeypatch.setattr(_backend, "get_core_module", lambda: None)
    py_fa_dir = tmp_path / "py_fa"
    py_fq_dir = tmp_path / "py_fq"
    ab1_io.batch_ab1_to_fasta(ab1_dir, out_dir=py_fa_dir, trim_method="mott", trim_primers=True)
    ab1_io.batch_ab1_to_fastq(ab1_dir, out_dir=py_fq_dir, trim_method="mott", trim_primers=True)

    rust_fa = (rust_fa_dir / "sample1.fasta").read_text(encoding="utf-8")
    py_fa = (py_fa_dir / "sample1.fasta").read_text(encoding="utf-8")
    assert rust_fa == py_fa
    assert core_seq in rust_fa
    assert primer_27f not in rust_fa

    rust_fq = (rust_fq_dir / "sample1.fastq").read_text(encoding="utf-8")
    py_fq = (py_fq_dir / "sample1.fastq").read_text(encoding="utf-8")
    assert rust_fq == py_fq
    assert core_seq in rust_fq
    assert primer_27f not in rust_fq


def test_packaging_build_backend_dockerfile_release_sanity(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import importlib.util

    root = Path(__file__).resolve().parent.parent
    backend_path = root / "build_backend.py"
    dockerfile_path = root / "Dockerfile"
    release_path = root / ".github" / "workflows" / "release.yml"

    assert backend_path.is_file()
    assert dockerfile_path.is_file()
    assert release_path.is_file()

    spec = importlib.util.spec_from_file_location("build_backend", backend_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    monkeypatch.setenv("SANGER_CLI_PURE_PYTHON", "1")
    assert mod._use_maturin() is False
    assert mod.get_requires_for_build_wheel() == []

    monkeypatch.delenv("SANGER_CLI_PURE_PYTHON", raising=False)
    monkeypatch.setattr(mod.shutil, "which", lambda _cmd: "/usr/bin/cargo")
    assert mod._use_maturin() is True
    assert mod.get_requires_for_build_wheel() == [mod._MATURIN_REQUIREMENT]

    dockerfile_text = dockerfile_path.read_text(encoding="utf-8")
    assert "build_backend.py" in dockerfile_text
    assert "COPY crates ./crates" in dockerfile_text

    release_text = release_path.read_text(encoding="utf-8")
    assert "aarch64" in release_text
    assert "./build_backend.py" in release_text


def test_query_ebi_rate_limiter_spaces_submissions(monkeypatch: pytest.MonkeyPatch) -> None:
    import sanger_cli.blast_providers as bp

    sleeps: List[float] = []
    now = [100.0]

    def _fake_monotonic() -> float:
        return now[0]

    def _fake_sleep(secs: float) -> None:
        sleeps.append(secs)
        now[0] += secs

    monkeypatch.setattr(bp.time, "monotonic", _fake_monotonic)
    monkeypatch.setattr(bp.time, "sleep", _fake_sleep)
    monkeypatch.setattr(bp, "_EBI_LAST_SUBMIT_TS", 0.0)

    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text="EBI-JOB-RL-1"),
    )
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.get",
        lambda url, **_kw: _FakeResponse(text="FINISHED" if "/status/" in url else _SAMPLE_BLAST_XML),
    )

    query_ebi("ACGT" * 25, poll_interval=0, submit_delay=3.0)
    assert sleeps == []

    now[0] += 0.5
    query_ebi("ACGT" * 25, poll_interval=0, submit_delay=3.0)
    assert len(sleeps) == 1
    assert sleeps[0] == pytest.approx(2.5)


def test_query_ebi_retries_on_fair_use_block_then_succeeds(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import sanger_cli.blast_providers as bp

    sleeps: List[float] = []
    monkeypatch.setattr(bp.time, "sleep", lambda s: sleeps.append(s))
    monkeypatch.setattr(bp, "_EBI_LAST_SUBMIT_TS", 0.0)

    block_xml = (
        "<error><description>You have been temporarily blocked from submitting new "
        "sequence analysis jobs due to fair-use-policy</description></error>"
    )
    responses = iter(
        [
            _FakeResponse(text=block_xml, status_code=400),
            _FakeResponse(text="Too many requests", status_code=429),
            _FakeResponse(text="EBI-JOB-RETRY-OK", status_code=200),
        ]
    )

    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: next(responses),
    )
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.get",
        lambda url, **_kw: _FakeResponse(text="FINISHED" if "/status/" in url else _SAMPLE_BLAST_XML),
    )

    hits = query_ebi(
        "ACGT" * 25,
        poll_interval=0,
        submit_delay=0,
        max_retries=2,
        retry_delay=5.0,
    )
    assert len(hits) == 1
    assert sleeps == [5.0, 10.0]


def test_query_ebi_raises_rate_limit_error_after_retries_with_email_hint(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import sanger_cli.blast_providers as bp
    from sanger_cli.blast_providers import EbiRateLimitError

    sleeps: List[float] = []
    monkeypatch.setattr(bp.time, "sleep", lambda s: sleeps.append(s))
    monkeypatch.setattr(bp, "_EBI_LAST_SUBMIT_TS", 0.0)
    monkeypatch.delenv("SANGER_CLI_EMAIL", raising=False)
    save_email("")

    block_xml = (
        "<error><description>You have been temporarily blocked from submitting new "
        "sequence analysis jobs</description></error>"
    )
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text=block_xml, status_code=400),
    )

    with pytest.raises(EbiRateLimitError) as exc_info:
        query_ebi(
            "ACGT" * 25,
            poll_interval=0,
            submit_delay=0,
            max_retries=2,
            retry_delay=1.0,
        )

    msg = str(exc_info.value)
    assert "SANGER_CLI_EMAIL" in msg
    assert DEFAULT_BLAST_EMAIL in msg
    assert "fair-use" in msg.lower()
    assert sleeps == [1.0, 2.0]


def test_run_blast_batch_ebi_short_circuits_on_rate_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from sanger_cli.blast_excel import BlastHit, run_blast_batch
    from sanger_cli.blast_providers import EbiRateLimitError

    monkeypatch.setenv("SANGER_CLI_NO_CACHE", "1")
    calls: List[str] = []
    sample_hit = BlastHit(
        rank=1,
        accession="LC123456",
        species="Bacillus subtilis",
        strain="168",
        identity_pct=99.0,
        query_cover_pct=100.0,
        evalue="1e-50",
        bit_score=200.0,
        align_len=40,
        mismatches=0,
        gaps=0,
        hit_def="Bacillus subtilis strain 168",
    )

    def _fake_query_provider(sequence: str, **kwargs: Any):
        calls.append(sequence)
        if len(calls) == 1:
            return [sample_hit]
        raise EbiRateLimitError("EMBL-EBI BLAST HTTP 400 (fair-use / rate-limit block): blocked")

    monkeypatch.setattr("sanger_cli.blast_providers.query_provider", _fake_query_provider)

    samples = [
        ("S1", "A" * 40),
        ("S2", "C" * 40),
        ("S3", "G" * 40),
        ("S4", "T" * 40),
    ]
    out_xlsx = tmp_path / "ebi_short_circuit.xlsx"
    results, _ = run_blast_batch(samples, out_xlsx, provider="ebi")

    assert len(calls) == 2
    assert len(results) == 4
    assert results[0].error is None
    assert len(results[0].hits) == 1
    for res in results[1:]:
        assert res.error is not None
        assert "fair-use / rate-limit block" in res.error
        assert res.hits == []


def test_menu_blast_ebi_subdb_descriptions(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from sanger_cli import cli as cli_mod
    from sanger_cli.blast_providers import get_all_providers
    from sanger_cli.i18n import set_lang

    ebi_idx = next(i for i, spec in enumerate(get_all_providers(), 1) if spec.key == "ebi")
    captured_batch_calls: List[Dict[str, Any]] = []

    monkeypatch.setattr(
        cli_mod,
        "_collect_sequences_for_blast",
        lambda _work_dir, th=None: ([("S1", "ACGT" * 20)], {}),
    )
    monkeypatch.setattr(
        cli_mod,
        "run_blast_batch",
        lambda samples, **kwargs: (
            captured_batch_calls.append(kwargs) or ([], tmp_path / "out.xlsx")
        ),
    )
    monkeypatch.setattr(cli_mod, "_format_blast_summary", lambda *_a, **_kw: "OK")
    monkeypatch.setattr(cli_mod, "prompt_save_txt", lambda *_a, **_kw: None)

    # Select ebi provider, sub-db #2 (em_std_pro), hits=5, default xlsx
    inputs = iter([str(ebi_idx), "2", "5", ""])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs))

    set_lang("tr")
    try:
        cli_mod._menu_blast(tmp_path)
    finally:
        set_lang("tr")

    out_tr = capsys.readouterr().out
    assert (
        "  1. em_ncr_std_pro (Nükleotid / rRNA | Prokaryot 16S/23S rRNA (Protein değil) — Yüksek detay, Çok Hızlı)"
        in out_tr
    )
    assert (
        "  2. em_std_pro (Nükleotid / Genom | Prokaryot Standart Dizileri: Bakteri & Arke (Protein değil) — Geniş kapsam, Hızlı)"
        in out_tr
    )
    assert (
        "  3. em_ncr_std_fun (Nükleotid / rRNA | Mantar rRNA / Kodlamayan RNA (Protein değil) — Yüksek detay, Çok Hızlı)"
        in out_tr
    )
    assert (
        "  4. em_std_fun (Nükleotid / Genom | Mantar Standart Dizileri: Fungi (Protein değil) — Geniş kapsam, Hızlı)"
        in out_tr
    )
    assert (
        "  5. em_std_pln (Nükleotid / Genom | Bitki Standart Dizileri: Plants (Protein değil) — Geniş kapsam, Hızlı)"
        in out_tr
    )
    assert (
        "  6. em_all (Nükleotid / Tüm Genomlar | Tüm ENA Nükleotid Arşivi (Protein değil) — En geniş kapsam, Yavaş)"
        in out_tr
    )
    assert captured_batch_calls[-1]["provider"] == "ebi"
    assert captured_batch_calls[-1]["database"] == "em_std_pro"

    # Also verify English descriptions and default (em_ncr_std_pro) selection
    inputs_en = iter([str(ebi_idx), "1", "5", ""])
    monkeypatch.setattr("builtins.input", lambda _prompt="": next(inputs_en))
    set_lang("en")
    try:
        cli_mod._menu_blast(tmp_path)
    finally:
        set_lang("tr")

    out_en = capsys.readouterr().out
    assert (
        "  1. em_ncr_std_pro (Nucleotide / rRNA | Prokaryote 16S/23S rRNA (Not protein) — High detail, Fastest)"
        in out_en
    )
    assert (
        "  2. em_std_pro (Nucleotide / Genome | Prokaryote Standard Sequences: Bacteria & Archaea (Not protein) — Broad coverage, Fast)"
        in out_en
    )
    assert (
        "  3. em_ncr_std_fun (Nucleotide / rRNA | Fungal rRNA / Non-coding RNA (Not protein) — High detail, Fastest)"
        in out_en
    )
    assert (
        "  4. em_std_fun (Nucleotide / Genome | Fungal Standard Sequences: Fungi (Not protein) — Broad coverage, Fast)"
        in out_en
    )
    assert (
        "  5. em_std_pln (Nucleotide / Genome | Plant Standard Sequences: Plants (Not protein) — Broad coverage, Fast)"
        in out_en
    )
    assert (
        "  6. em_all (Nucleotide / All Genomes | Full ENA Nucleotide Archive (Not protein) — Widest coverage, Slow)"
        in out_en
    )
    assert captured_batch_calls[-1]["database"] == "em_ncr_std_pro"


def test_format_blast_summary_title_is_provider_neutral(tmp_path: Path) -> None:
    from sanger_cli import cli as cli_mod

    i18n.set_lang("tr")
    summary_tr = cli_mod._format_blast_summary([], tmp_path / "out.xlsx", "EMBL-EBI (em_ncr_std_pro)", None)
    assert "SANGER-CLI BLAST TOP-10 OZETI" in summary_tr
    assert "NCBI BLAST" not in summary_tr

    i18n.set_lang("en")
    summary_en = cli_mod._format_blast_summary([], tmp_path / "out.xlsx", "EMBL-EBI (em_ncr_std_pro)", None)
    assert "SANGER-CLI BLAST TOP-10 SUMMARY" in summary_en
    assert "NCBI BLAST" not in summary_en


def test_blast_subdb_descriptions_complete_and_enriched() -> None:
    from sanger_cli.blast_providers import get_all_providers
    from sanger_cli.i18n import EN, TR

    assert set(TR.keys()) == set(EN.keys())

    expected_keys = {
        *(
            f"blast.subdb.ebi.{db}"
            for db in (
                "em_ncr_std_pro",
                "em_std_pro",
                "em_ncr_std_fun",
                "em_std_fun",
                "em_std_pln",
                "em_all",
                "em_pro",
                "em_fun",
                "em_pln",
                "em_ncr_std",
            )
        ),
        *(
            f"blast.subdb.bold.{db}"
            for db in ("COX1", "COX1_SPECIES", "COX1_SPECIES_PUBLIC", "ITS", "RBCL", "MATK")
        ),
        *(f"blast.subdb.rnacentral.{db}" for db in ("whitelist-rrna-0", "all")),
    }
    for spec in get_all_providers():
        if spec.key in ("bold", "ebi", "rnacentral"):
            for db in spec.sub_dbs:
                expected_keys.add(f"blast.subdb.{spec.key}.{db}")

    for key in sorted(expected_keys):
        assert key in TR, f"Missing TR key: {key}"
        assert key in EN, f"Missing EN key: {key}"
        if key.startswith("blast.subdb.rnacentral."):
            assert TR[key].strip()
            assert EN[key].strip()
        else:
            assert "Nükleotid" in TR[key]
            assert "Protein değil" in TR[key]
            assert "Nucleotide" in EN[key]
            assert "Not protein" in EN[key]


def test_rnacentral_provider_slot_and_subdbs() -> None:
    keys = [spec.key for spec in PROVIDERS]
    assert "ddbj" not in keys
    assert keys[3] == "rnacentral"
    spec = PROVIDER_MAP["rnacentral"]
    assert spec.default_db == "whitelist-rrna-0"
    assert spec.sub_dbs == ("whitelist-rrna-0", "all")
    assert spec.is_local is False


def test_query_rnacentral_submit_poll_and_parse(monkeypatch: pytest.MonkeyPatch) -> None:
    post_calls: List[Dict[str, Any]] = []
    get_urls: List[str] = []
    poll_statuses = iter(["pending", "success"])

    def _fake_post(url: str, **kwargs: Any) -> _FakeResponse:
        post_calls.append({"url": url, "json": kwargs.get("json")})
        return _FakeResponse(text="{}", json_data={"job_id": "rna-job-42"})

    def _fake_get(url: str, **_kwargs: Any) -> _FakeResponse:
        get_urls.append(url)
        if "/job-status/" in url:
            return _FakeResponse(text="{}", json_data={"status": next(poll_statuses)})
        if "/job-results/" in url:
            return _FakeResponse(
                text="{}",
                json_data={
                    "entries": [
                        {
                            "rnacentral_id": "URS0000123456_562",
                            "description": "Escherichia coli 16S ribosomal RNA",
                            "identity": 0.985,
                            "e_value": 1e-45,
                            "score": 320.5,
                            "alignment_length": 200,
                            "match_count": 197,
                            "gap_count": 1,
                            "query_coverage": 0.99,
                        },
                        {
                            "rnacentral_id": "URS0000654321_9606",
                            "description": "Homo sapiens 18S ribosomal RNA",
                            "identity": 94.2,
                            "e_value": 2e-30,
                            "score": 210.0,
                            "alignment_length": 180,
                            "match_count": 170,
                            "gap_count": 2,
                            "query_coverage": 95.5,
                        },
                    ]
                },
            )
        raise AssertionError(f"Unexpected GET URL: {url}")

    monkeypatch.setattr("sanger_cli.blast_providers._http_post", _fake_post)
    monkeypatch.setattr("sanger_cli.blast_providers._http_get", _fake_get)

    hits = query_rnacentral(
        "ACGT" * 25,
        database="whitelist-rrna-0",
        hitlist_size=5,
        poll_interval=0,
    )
    assert len(post_calls) == 1
    assert post_calls[0]["url"].endswith("/submit-job")
    assert post_calls[0]["json"] == {
        "sequence": "ACGT" * 25,
        "databases": ["whitelist-rrna-0"],
        "rna_type_routing": True,
    }
    assert any("/job-status/rna-job-42" in u for u in get_urls)
    assert any("/job-results/rna-job-42?size=5" in u for u in get_urls)

    assert len(hits) == 2
    assert hits[0].accession == "URS0000123456_562"
    assert hits[0].species == "Escherichia coli"
    assert hits[0].identity_pct == 98.5
    assert hits[0].query_cover_pct == 99.0
    assert hits[0].bit_score == 320.5
    assert hits[0].align_len == 200
    assert hits[0].gaps == 1
    assert hits[0].mismatches == 2

    assert hits[1].accession == "URS0000654321_9606"
    assert hits[1].species == "Homo sapiens"
    assert hits[1].identity_pct == 94.2
    assert hits[1].query_cover_pct == 95.5


def test_query_rnacentral_all_db_and_provider_routing(monkeypatch: pytest.MonkeyPatch) -> None:
    seen_payloads: List[Dict[str, Any]] = []

    def _fake_post(url: str, **kwargs: Any) -> _FakeResponse:
        seen_payloads.append(kwargs.get("json", {}))
        return _FakeResponse(text="{}", json_data={"job_id": "rna-all-1"})

    def _fake_get(url: str, **_kwargs: Any) -> _FakeResponse:
        if "/job-status/" in url:
            return _FakeResponse(text="{}", json_data={"status": "partial_success"})
        return _FakeResponse(
            text="{}",
            json_data={
                "entries": [
                    {
                        "rnacentral_id": "URS0000999999",
                        "description": "Bacillus subtilis 16S rRNA",
                        "identity": 99.0,
                        "e_value": 0.0,
                        "score": 400.0,
                        "alignment_length": 100,
                        "match_count": 99,
                        "gap_count": 0,
                        "query_coverage": 100.0,
                    }
                ]
            },
        )

    monkeypatch.setattr("sanger_cli.blast_providers._http_post", _fake_post)
    monkeypatch.setattr("sanger_cli.blast_providers._http_get", _fake_get)
    monkeypatch.setenv("SANGER_CLI_NO_CACHE", "1")

    hits = query_provider("ACGT" * 25, provider="rnacentral", database="all", hitlist_size=3)
    assert len(hits) == 1
    assert seen_payloads[0]["databases"] == []
    assert seen_payloads[0]["rna_type_routing"] is True


def test_query_rnacentral_errors_and_timeout(monkeypatch: pytest.MonkeyPatch) -> None:
    # HTTP 429 rate limit
    monkeypatch.setattr(
        "sanger_cli.blast_providers._http_post",
        lambda *_a, **_kw: _FakeResponse(status_code=429, text="Too Many Requests"),
    )
    with pytest.raises(RuntimeError, match="429"):
        query_rnacentral("ACGT" * 25, poll_interval=0)

    # Job failed status
    monkeypatch.setattr(
        "sanger_cli.blast_providers._http_post",
        lambda *_a, **_kw: _FakeResponse(text="{}", json_data={"job_id": "rna-err-1"}),
    )
    monkeypatch.setattr(
        "sanger_cli.blast_providers._http_get",
        lambda *_a, **_kw: _FakeResponse(text="{}", json_data={"status": "failed"}),
    )
    with pytest.raises(RuntimeError, match="failed"):
        query_rnacentral("ACGT" * 25, poll_interval=0)

    # Timeout
    monkeypatch.setattr(
        "sanger_cli.blast_providers._http_get",
        lambda *_a, **_kw: _FakeResponse(text="{}", json_data={"status": "running"}),
    )
    with pytest.raises(RuntimeError, match="timed out"):
        query_rnacentral("ACGT" * 25, poll_interval=0, max_wait_seconds=2)


_SAMPLE_EBI_APPLICATION_XML = """<?xml version="1.0" encoding="ISO-8859-1"?>
<EBIApplicationResult xmlns="http://www.ebi.ac.uk/schema">
  <SequenceSimilaritySearchResult>
    <hits total="2">
      <hit number="1" database="EM_PRO" id="PP542497" ac="PP542497.1" length="1288" description="Klebsiella oxytoca strain CDBLC2B3 16S ribosomal RNA gene, partial sequence.">
        <alignments total="1">
          <alignment number="1">
            <score>2089</score>
            <bits>1884.9</bits>
            <expectation>0.0</expectation>
            <identity>96.0</identity>
            <positives>96.0</positives>
            <gaps>0</gaps>
            <strand>plus/plus</strand>
            <querySeq start="18" end="1176">{qseq}</querySeq>
            <matchSeq start="1" end="1159">{qseq}</matchSeq>
          </alignment>
        </alignments>
      </hit>
      <hit number="2" database="EM_PRO" id="NR_024670" ac="NR_024670.1" length="1400" description="Escherichia coli strain NBRC 102203 16S ribosomal RNA">
        <alignments total="1">
          <alignment number="1">
            <score>1800</score>
            <bits>1500.2</bits>
            <expectation>1e-120</expectation>
            <identity>92.5</identity>
            <positives>92.5</positives>
            <gaps>2</gaps>
            <strand>plus/plus</strand>
            <querySeq start="1" end="1000">{qseq2}</querySeq>
            <matchSeq start="1" end="1000">{qseq2}</matchSeq>
          </alignment>
        </alignments>
      </hit>
    </hits>
  </SequenceSimilaritySearchResult>
</EBIApplicationResult>
""".format(qseq="A" * 1159, qseq2="C" * 1000)


def test_parse_ebi_xml_application_result_and_query_ebi_dispatch(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_providers import _parse_ebi_xml

    hits = _parse_ebi_xml(_SAMPLE_EBI_APPLICATION_XML, query_len=1200, max_hits=10)
    assert len(hits) == 2

    top = hits[0]
    assert top.rank == 1
    assert top.accession == "PP542497.1"
    assert top.species == "Klebsiella oxytoca"
    assert top.strain == "CDBLC2B3"
    assert top.identity_pct == 96.0
    assert top.bit_score == 1884.9
    assert top.evalue == "0.0"
    assert top.gaps == 0
    assert top.align_len == 1159
    assert top.query_cover_pct == pytest.approx(round((1159 / 1200) * 100.0, 2))
    assert top.mismatches == int(round(1159 * 0.04))

    # Respects max_hits limit
    limited = _parse_ebi_xml(_SAMPLE_EBI_APPLICATION_XML, query_len=1200, max_hits=1)
    assert len(limited) == 1
    assert limited[0].accession == "PP542497.1"

    # query_ebi dispatches <EBIApplicationResult> to _parse_ebi_xml
    monkeypatch.setattr("sanger_cli.blast_providers.time.sleep", lambda _s: None)
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text="ncbiblast-R20261216-XML"),
    )
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.get",
        lambda url, **_kw: _FakeResponse(
            text="FINISHED" if "/status/" in url else _SAMPLE_EBI_APPLICATION_XML
        ),
    )
    q_hits = query_ebi("ACGT" * 300, poll_interval=0, submit_delay=0, hitlist_size=5)
    assert len(q_hits) == 2
    assert q_hits[0].accession == "PP542497.1"
    assert q_hits[0].species == "Klebsiella oxytoca"
    assert q_hits[0].strain == "CDBLC2B3"
    assert q_hits[0].identity_pct == 96.0
    assert q_hits[0].bit_score == 1884.9
    assert q_hits[0].evalue == "0.0"
    assert q_hits[0].query_cover_pct == pytest.approx(round((1159 / 1200) * 100.0, 2))


def test_extract_ebi_error_clean_html_message() -> None:
    from sanger_cli.blast_providers import _extract_ebi_error

    html_500 = (
        "<!DOCTYPE html><html><head><title>500 Internal Server Error</title>"
        "<script>window.__DATA__ = {secret: 1};</script></head>"
        "<body><h1>Service Error</h1></body></html>"
    )
    msg_from_str = _extract_ebi_error(html_500)
    assert "temporary server error" in msg_from_str.lower()
    assert "<!doctype" not in msg_from_str.lower()
    assert "<script" not in msg_from_str.lower()

    msg_from_resp = _extract_ebi_error(_FakeResponse(text="<html><body>502 Bad Gateway</body></html>", status_code=502))
    assert "temporary server error" in msg_from_resp.lower()
    assert "<html" not in msg_from_resp.lower()


def test_query_ebi_recovers_from_transient_500_on_run_status_and_result(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import sanger_cli.blast_providers as bp

    html_500 = "<!DOCTYPE html><html><head><script>alert(1)</script></head><body>500</body></html>"
    sleeps: List[float] = []
    monkeypatch.setattr(bp.time, "sleep", lambda s: sleeps.append(s))
    monkeypatch.setattr(bp, "_EBI_LAST_SUBMIT_TS", 0.0)

    # 2 transient 500s on /run, then 200
    post_responses = iter(
        [
            _FakeResponse(text=html_500, status_code=500),
            _FakeResponse(text=html_500, status_code=503),
            _FakeResponse(text="ncbiblast-R20261216-500OK", status_code=200),
        ]
    )
    # 1 transient 502 on /status, then FINISHED; 2 transient 500/504 on /result/xml, then XML
    status_responses = iter(
        [
            _FakeResponse(text=html_500, status_code=502),
            _FakeResponse(text="FINISHED", status_code=200),
        ]
    )
    result_responses = iter(
        [
            _FakeResponse(text=html_500, status_code=500),
            _FakeResponse(text=html_500, status_code=504),
            _FakeResponse(text=_SAMPLE_EBI_APPLICATION_XML, status_code=200),
        ]
    )

    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: next(post_responses),
    )

    def _fake_get(url: str, **_kw: Any) -> _FakeResponse:
        if "/status/" in url:
            return next(status_responses)
        if "/result/" in url:
            return next(result_responses)
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr("sanger_cli.blast_providers.requests.get", _fake_get)

    hits = query_ebi("ACGT" * 300, poll_interval=0, submit_delay=0)
    assert len(hits) == 2
    assert hits[0].accession == "PP542497.1"
    # Backoffs: /run (3.0, 6.0) + /status (3.0) + /result (3.0, 6.0)
    assert sleeps == [3.0, 6.0, 3.0, 3.0, 6.0]

    # Exhausting all 3 transient retries raises clean RuntimeError without raw HTML
    sleeps.clear()
    monkeypatch.setattr(
        "sanger_cli.blast_providers.requests.post",
        lambda *_a, **_kw: _FakeResponse(text=html_500, status_code=500),
    )
    with pytest.raises(RuntimeError) as exc_info:
        query_ebi("ACGT" * 25, poll_interval=0, submit_delay=0)
    err_msg = str(exc_info.value)
    assert "EMBL-EBI BLAST HTTP 500" in err_msg
    assert "temporary server error" in err_msg.lower()
    assert "<script" not in err_msg.lower()
    assert sleeps == [3.0, 6.0, 12.0]


def test_ncbi_submit_sends_megablast_and_tool(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import _submit_qblast

    monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)
    captured: Dict[str, Any] = {}

    def _fake_post(_url: str, data: Dict[str, Any], **_kw: Any) -> _FakeResponse:
        captured.update(data)
        return _FakeResponse(text="RID = MEGA12345\nRTOE = 6\n")

    monkeypatch.setattr("sanger_cli.blast_excel.requests.post", _fake_post)
    rid, rtoe = _submit_qblast("ACGT" * 25, database="core_nt", hitlist_size=15)
    assert rid == "MEGA12345"
    assert rtoe == 6
    assert captured["MEGABLAST"] == "on"
    assert captured["TOOL"] == "sanger-cli"
    assert captured["CMD"] == "Put"
    assert captured["PROGRAM"] == "blastn"
    assert captured["DATABASE"] == "core_nt"


def test_ncbi_submit_surfaces_error_detail_when_rid_missing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import _submit_qblast

    monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)
    error_body = (
        "<html><body>\n"
        "<p class=\"error\">Message ID#24 CPU usage limit was exceeded</p>\n"
        "</body></html>"
    )
    monkeypatch.setattr(
        "sanger_cli.blast_excel.requests.post",
        lambda *_a, **_kw: _FakeResponse(text=error_body),
    )

    with pytest.raises(RuntimeError) as exc_info:
        _submit_qblast("ACGT" * 25)
    msg = str(exc_info.value)
    assert "NCBI QBLAST RID alınamadı" in msg
    assert "Message ID#24 CPU usage limit was exceeded" in msg


def test_ncbi_poll_two_step_searchinfo_then_xml_and_status_cb(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import _poll_qblast

    monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)

    expected_xml = '<?xml version="1.0"?><BlastOutput/>'
    responses = iter(
        [
            _FakeResponse(text="QBlastInfoBegin\n\tStatus=WAITING\nQBlastInfoEnd\n"),
            _FakeResponse(
                text="QBlastInfoBegin\n\tStatus=READY\n\tThereAreHits=yes\nQBlastInfoEnd\n"
            ),
            _FakeResponse(text=expected_xml),
        ]
    )
    calls: List[Dict[str, str]] = []

    def _fake_get(_url: str, params: Dict[str, str], **_kw: Any) -> _FakeResponse:
        calls.append(dict(params))
        return next(responses)

    monkeypatch.setattr("sanger_cli.blast_excel.requests.get", _fake_get)
    statuses: List[str] = []

    result = _poll_qblast(
        "RID2STEP",
        initial_wait=5,
        poll_interval=5,
        max_wait_seconds=60,
        status_cb=statuses.append,
    )

    assert result == expected_xml
    assert len(calls) == 3
    assert calls[0]["CMD"] == "Get"
    assert calls[0]["FORMAT_OBJECT"] == "SearchInfo"
    assert calls[0]["RID"] == "RID2STEP"
    assert calls[1]["CMD"] == "Get"
    assert calls[1]["FORMAT_OBJECT"] == "SearchInfo"
    assert calls[1]["RID"] == "RID2STEP"
    assert calls[2]["CMD"] == "Get"
    assert calls[2]["FORMAT_TYPE"] == "XML"
    assert calls[2]["RID"] == "RID2STEP"
    assert "FORMAT_OBJECT" not in calls[2]

    assert any("WAITING" in s and "RID2STEP" in s for s in statuses)
    assert any("READY" in s and "RID2STEP" in s for s in statuses)


def test_ncbi_poll_no_hits_shortcut(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import _poll_qblast

    monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)
    calls: List[Dict[str, str]] = []

    def _fake_get(_url: str, params: Dict[str, str], **_kw: Any) -> _FakeResponse:
        calls.append(dict(params))
        return _FakeResponse(
            text="QBlastInfoBegin\n\tStatus=READY\n\tThereAreHits=no\nQBlastInfoEnd\n"
        )

    monkeypatch.setattr("sanger_cli.blast_excel.requests.get", _fake_get)
    result = _poll_qblast("RIDNOHITS", initial_wait=5, poll_interval=5, max_wait_seconds=60)

    assert result == '<?xml version="1.0"?><BlastOutput/>'
    assert len(calls) == 1
    assert calls[0]["FORMAT_OBJECT"] == "SearchInfo"
    assert "FORMAT_TYPE" not in calls[0]


def test_ncbi_poll_timeout_and_failed_unknown(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import _poll_qblast

    monkeypatch.setattr("sanger_cli.blast_excel.time.sleep", lambda _s: None)

    # Status=FAILED -> RuntimeError
    monkeypatch.setattr(
        "sanger_cli.blast_excel.requests.get",
        lambda *_a, **_kw: _FakeResponse(text="Status=FAILED\n"),
    )
    with pytest.raises(RuntimeError, match="RIDFAIL"):
        _poll_qblast("RIDFAIL", initial_wait=5, poll_interval=5, max_wait_seconds=30)

    # Status=UNKNOWN -> RuntimeError
    monkeypatch.setattr(
        "sanger_cli.blast_excel.requests.get",
        lambda *_a, **_kw: _FakeResponse(text="Status=UNKNOWN\n"),
    )
    with pytest.raises(RuntimeError, match="RIDUNK"):
        _poll_qblast("RIDUNK", initial_wait=5, poll_interval=5, max_wait_seconds=30)

    # Persistent Status=WAITING -> TimeoutError within max_wait_seconds
    monkeypatch.setattr(
        "sanger_cli.blast_excel.requests.get",
        lambda *_a, **_kw: _FakeResponse(text="Status=WAITING\n"),
    )
    with pytest.raises(TimeoutError, match="RIDTO"):
        _poll_qblast("RIDTO", initial_wait=5, poll_interval=5, max_wait_seconds=15)


def test_compute_workers_ncbi_capped_at_4_on_high_core_cpu(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr("sanger_cli.blast_providers.os.cpu_count", lambda: 16)
    assert compute_workers("ncbi", 10) == 4
    assert compute_workers("ncbi", 10, workers=6) == 6


def test_ncbi_congested_16s_falls_back_to_core_nt_with_merged_entrez(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import blast_sequence

    submit_calls: List[Dict[str, Any]] = []
    poll_calls: List[str] = []
    statuses: List[str] = []

    def _fake_submit(
        sequence: str,
        *,
        database: str = "nt",
        entrez_query: Any = None,
        **kwargs: Any,
    ) -> tuple[str, int]:
        submit_calls.append(
            {
                "sequence": sequence,
                "database": database,
                "entrez_query": entrez_query,
                **kwargs,
            }
        )
        if database == "16S_ribosomal_rna":
            return ("RID_SLOW", 18616)
        if database == "core_nt":
            return ("RID_FAST", 30)
        raise AssertionError(f"Unexpected database: {database}")

    def _fake_poll(rid: str, **_kwargs: Any) -> str:
        poll_calls.append(rid)
        return '<?xml version="1.0"?><BlastOutput/>'

    monkeypatch.setattr("sanger_cli.blast_excel._submit_qblast", _fake_submit)
    monkeypatch.setattr("sanger_cli.blast_excel._poll_qblast", _fake_poll)

    hits = blast_sequence(
        "ACGT" * 25,
        database="16S_ribosomal_rna",
        entrez_query="Escherichia[Organism]",
        status_cb=statuses.append,
    )

    assert hits == []
    assert len(submit_calls) == 2
    assert submit_calls[0]["database"] == "16S_ribosomal_rna"
    assert submit_calls[0]["entrez_query"] == "Escherichia[Organism]"
    assert submit_calls[1]["database"] == "core_nt"
    assert (
        submit_calls[1]["entrez_query"]
        == "(Escherichia[Organism]) AND ((Bacteria[Organism] OR Archaea[Organism]) AND 16S ribosomal RNA[Title])"
    )
    assert poll_calls == ["RID_FAST"]
    assert any("core_nt" in s for s in statuses)
    assert any("RID_FAST" in s for s in statuses)


def test_ncbi_normal_rtoe_does_not_fallback(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from sanger_cli.blast_excel import blast_sequence

    submit_calls: List[Dict[str, Any]] = []
    poll_calls: List[str] = []

    def _fake_submit(
        sequence: str,
        *,
        database: str = "nt",
        entrez_query: Any = None,
        **kwargs: Any,
    ) -> tuple[str, int]:
        submit_calls.append(
            {
                "sequence": sequence,
                "database": database,
                "entrez_query": entrez_query,
                **kwargs,
            }
        )
        assert database == "16S_ribosomal_rna"
        return ("RID_OK", 30)

    def _fake_poll(rid: str, **_kwargs: Any) -> str:
        poll_calls.append(rid)
        return '<?xml version="1.0"?><BlastOutput/>'

    monkeypatch.setattr("sanger_cli.blast_excel._submit_qblast", _fake_submit)
    monkeypatch.setattr("sanger_cli.blast_excel._poll_qblast", _fake_poll)

    hits = blast_sequence("ACGT" * 25, database="16S_ribosomal_rna")

    assert hits == []
    assert len(submit_calls) == 1
    assert submit_calls[0]["database"] == "16S_ribosomal_rna"
    assert poll_calls == ["RID_OK"]









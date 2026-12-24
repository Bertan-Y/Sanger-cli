"""Phase 2 tests: describe, inspect, extended doctor, and Rust/Python parity."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from sanger_cli import _backend, cli, doctor
from sanger_cli.ab1_io import AbifRecord
from sanger_cli.describe import describe_cli, describe_presets, describe_providers
from sanger_cli.export_pkg import _write_identity_matrix
from sanger_cli.inspect_cmd import inspect_path
from sanger_cli.provenance import collect_artifacts, sha256_file
from sanger_cli.screen import (
    DEFAULT_VECTOR_SEEDS,
    detect_dye_blobs,
    detect_mixed_template,
    screen_vectors,
)


def test_describe_cli_and_schema():
    all_desc = describe_cli()
    names = {c["name"] for c in all_desc["commands"]}
    assert {"qc", "blast", "describe", "inspect", "doctor"}.issubset(names)

    one = describe_cli("blast")
    assert len(one["commands"]) == 1
    cmd = one["commands"][0]
    assert cmd["name"] == "blast"
    assert cmd["input_schema"]["type"] == "object"
    assert isinstance(cmd["input_schema"]["properties"], dict)
    assert isinstance(cmd["arguments"], list)
    assert "files" not in cmd["input_schema"]["required"]

    presets = describe_presets()
    assert any(p["key"] == "16s" for p in presets)
    providers = describe_providers()
    assert any(p["key"] == "ncbi" for p in providers)


def test_describe_cli_command_json_envelope(capsys):
    rc = cli.main(["describe", "blast", "--presets", "--providers", "--json"])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["schema_version"] == "1.0"
    assert payload["ok"] is True
    assert payload["command"] == "describe"
    assert payload["data"]["commands"][0]["name"] == "blast"
    assert len(payload["data"]["presets"]) >= 1
    assert len(payload["data"]["providers"]) >= 1


def test_describe_unknown_command_returns_usage(capsys):
    rc = cli.main(["describe", "no_such_cmd", "--json"])
    assert rc == 2
    payload = json.loads(capsys.readouterr().out)
    assert payload["ok"] is False
    assert payload["errors"][0]["code"] == "UNKNOWN_COMMAND"


def test_inspect_path_directory_and_flags(tmp_path: Path):
    seq = "ACGT" * 150  # 600 bp
    qual = "I" * 600  # Q40
    (tmp_path / "S1_F.fastq").write_text(f"@S1_F\n{seq}\n+\n{qual}\n", encoding="utf-8")
    (tmp_path / "S1_R.fastq").write_text(f"@S1_R\n{seq}\n+\n{qual}\n", encoding="utf-8")
    (tmp_path / "ref.fasta").write_text(f">ref\n{seq}\n", encoding="utf-8")
    (tmp_path / "plate.csv").write_text("Well,Sample\nA1,S1\n", encoding="utf-8")

    info = inspect_path(tmp_path)
    assert info["counts"]["fastq"] == 2
    assert info["counts"]["fasta"] == 1
    assert info["counts"]["samplesheet_candidates"] == 1
    assert info["counts"]["fr_pairs"] == 1
    assert info["qc_summary"]["pass"] == 2
    assert info["qc_summary"]["fail"] == 0
    assert any("assemble" in cmd for cmd in info["suggested_next_commands"])


def test_inspect_empty_dir_flag(tmp_path: Path, capsys):
    rc = cli.main(["inspect", str(tmp_path), "--json"])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["ok"] is True
    assert "NO_SUPPORTED_FILES" in payload["uncertainty_flags"]


def test_inspect_missing_path_returns_not_found(tmp_path: Path, capsys):
    rc = cli.main(["inspect", str(tmp_path / "missing_dir"), "--json"])
    assert rc == 3
    payload = json.loads(capsys.readouterr().out)
    assert payload["ok"] is False
    assert payload["errors"][0]["code"] == "PATH_NOT_FOUND"


def test_doctor_extended_fields():
    info = doctor.collect_diagnostics(check_network=False)
    assert "saved_db_path" in info
    assert "local_db_exists" in info
    assert isinstance(info["mcp_available"], bool)
    assert "describe" in info["subcommands"]
    assert "inspect" in info["subcommands"]


def test_screen_rust_python_parity(monkeypatch: pytest.MonkeyPatch):
    core = _backend.get_core_module()
    if core is None:
        pytest.skip("Rust backend not built")

    m13_seq = DEFAULT_VECTOR_SEEDS[0][1]
    test_seq = f"AAACCC{m13_seq}GGGTTT"
    rec = AbifRecord(
        path=Path("T1.ab1"),
        sample_id="T1",
        version=101,
        fwo="GATC",
        sequence="A" * 20,
        qualities=[10] * 6 + [35] * 14,
        peak_locations=[i * 10 for i in range(20)],
        traces={"A": [], "C": [], "G": [], "T": []},
        raw_traces=([], [], [], []),
        p1am=[100, 100, 500, 500] + [100] * 16,
        p2am=[50, 40, 10, 5] + [0] * 16,
    )

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    v_rust = screen_vectors(test_seq)
    d_rust = detect_dye_blobs(rec)
    m_rust = detect_mixed_template(rec)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    v_py = screen_vectors(test_seq)
    d_py = detect_dye_blobs(rec)
    m_py = detect_mixed_template(rec)

    assert v_rust == v_py
    assert d_rust == d_py
    assert m_rust == m_py


def test_identity_matrix_and_provenance_rust_python_parity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    aligned = [("S1", "ACGT-A"), ("S2", "ACGTTA"), ("S3", "TCGT--")]
    p_rust = tmp_path / "id_rust.tsv"
    p_py = tmp_path / "id_py.tsv"

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    _write_identity_matrix(aligned, p_rust)
    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    _write_identity_matrix(aligned, p_py)
    assert p_rust.read_text(encoding="utf-8") == p_py.read_text(encoding="utf-8")

    # Provenance parallel SHA-256 parity
    f1 = tmp_path / "a.txt"
    f2 = tmp_path / "b.txt"
    f1.write_text("alpha", encoding="utf-8")
    f2.write_text("beta", encoding="utf-8")

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rec_rust = collect_artifacts([f1, f2])
    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    rec_py = collect_artifacts([f1, f2])

    assert rec_rust == rec_py
    assert rec_rust[0]["sha256"] == sha256_file(f1)
    assert rec_rust[1]["sha256"] == sha256_file(f2)

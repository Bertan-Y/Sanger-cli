"""Phase 5 agent contract, Envelope v1.0, non-TTY guard, and Rust/Python parity tests."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, List

import pytest

from sanger_cli import _backend, ab1_io, assemble, cli, export_pkg, provenance, screen, updater
from sanger_cli.ab1_io import AbifRecord
from sanger_cli.agent_io import EXIT_OK, EXIT_USAGE, SCHEMA_VERSION
from sanger_cli.spinner import DnaSpinner

REQUIRED_ENVELOPE_KEYS = {
    "schema_version",
    "sanger_cli_version",
    "engine",
    "command",
    "command_executed",
    "ok",
    "exit_code",
    "summary",
    "data",
    "warnings",
    "uncertainty_flags",
    "artifacts",
    "errors",
    "suggested_next_commands",
}


def _assert_envelope_v1(
    payload: Dict[str, Any],
    *,
    expected_command: str | None = None,
    expected_ok: bool | None = None,
    expected_exit_code: int | None = None,
) -> None:
    missing = REQUIRED_ENVELOPE_KEYS - set(payload.keys())
    assert not missing, f"Missing Envelope v1 keys: {sorted(missing)}"
    assert payload["schema_version"] == SCHEMA_VERSION == "1.0"
    assert payload["sanger_cli_version"] == "4.0.0"
    assert payload["engine"] in {"rust", "python"}
    assert isinstance(payload["command"], str) and payload["command"]
    assert isinstance(payload["command_executed"], str) and payload["command_executed"]
    assert isinstance(payload["ok"], bool)
    assert isinstance(payload["exit_code"], int)
    assert isinstance(payload["summary"], dict)
    assert isinstance(payload["warnings"], list)
    assert isinstance(payload["uncertainty_flags"], list)
    assert isinstance(payload["artifacts"], list)
    assert isinstance(payload["errors"], list)
    assert isinstance(payload["suggested_next_commands"], list)

    if expected_command is not None:
        assert payload["command"] == expected_command
    if expected_ok is not None:
        assert payload["ok"] is expected_ok
    if expected_exit_code is not None:
        assert payload["exit_code"] == expected_exit_code


def _require_rust() -> None:
    if _backend._import_core() is None:
        pytest.skip("sanger_cli._core (Rust extension) is not built")


class _FakeTTY:
    """Minimal TTY-like text buffer to verify spinner suppression."""

    def __init__(self) -> None:
        self.chunks: List[str] = []

    def isatty(self) -> bool:
        return True

    def write(self, text: str) -> int:
        self.chunks.append(text)
        return len(text)

    def flush(self) -> None:
        pass

    def getvalue(self) -> str:
        return "".join(self.chunks)


# ---------------------------------------------------------------------------
# 1. Non-TTY guard & DnaSpinner stream/silence tests
# ---------------------------------------------------------------------------


def test_non_tty_no_input_json_guard(capsys: pytest.CaptureFixture[str]) -> None:
    rc = cli.main(["--no-input", "--json"])
    captured = capsys.readouterr()

    assert rc == EXIT_USAGE == 2
    assert captured.err == ""
    payload = json.loads(captured.out)
    _assert_envelope_v1(
        payload,
        expected_command="interactive",
        expected_ok=False,
        expected_exit_code=EXIT_USAGE,
    )
    assert len(payload["errors"]) == 1
    assert payload["errors"][0]["code"] == "INTERACTIVE_REQUIRES_TTY"


def test_non_tty_stdin_without_flag_json_guard(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(sys.stdin, "isatty", lambda: False)
    rc = cli.main(["--json"])
    captured = capsys.readouterr()

    assert rc == EXIT_USAGE == 2
    payload = json.loads(captured.out)
    _assert_envelope_v1(
        payload,
        expected_command="interactive",
        expected_ok=False,
        expected_exit_code=EXIT_USAGE,
    )
    assert payload["errors"][0]["code"] == "INTERACTIVE_REQUIRES_TTY"


def test_non_tty_text_guard_writes_stderr(capsys: pytest.CaptureFixture[str]) -> None:
    rc = cli.main(["--no-input"])
    captured = capsys.readouterr()

    assert rc == EXIT_USAGE == 2
    assert captured.out == ""
    assert "INTERACTIVE_REQUIRES_TTY" in captured.err


def test_dna_spinner_defaults_to_stderr() -> None:
    sp = DnaSpinner("working")
    assert sp._stream is sys.stderr


def test_dna_spinner_silent_when_sanger_cli_json_env_set(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("SANGER_CLI_JSON", "1")
    monkeypatch.setenv("SANGER_CLI_SPINNER", "1")
    fake_tty = _FakeTTY()

    with DnaSpinner("loading", interval=0.01, stream=fake_tty) as sp:
        sp.update("still loading")

    assert sp._enabled is False
    assert fake_tty.getvalue() == ""


# ---------------------------------------------------------------------------
# 2. Envelope v1.0 contract validation for all new & updated commands
# ---------------------------------------------------------------------------


def test_envelope_v1_all_commands(
    tmp_path: Path,
    ab1_copies: Dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    ab1_dir = ab1_copies["dir"]
    e12 = ab1_copies["E12"]
    init_out = tmp_path / "agent_bundle"
    ref_fa = tmp_path / "ref.fasta"
    ref_fa.write_text(">ref\n" + ("ACGT" * 100) + "\n", encoding="utf-8")

    # Prevent network call during `update --check --json`
    monkeypatch.setattr(
        updater,
        "check_latest_version",
        lambda *args, **kwargs: ("4.0.0", "https://example.invalid/releases/v4.0.0"),
    )

    cases: List[tuple[List[str], str]] = [
        (["describe", "--json"], "describe"),
        (["inspect", str(ab1_dir), "--json"], "inspect"),
        (["blast", str(e12), "--dry-run", "--json"], "blast"),
        (["recall", str(e12), "--dry-run", "--json"], "recall"),
        (["convert", "ab12fasta", "-d", str(ab1_dir), "--dry-run", "--json"], "convert"),
        (["assemble", "-d", str(ab1_dir), "--dry-run", "--json"], "assemble"),
        (["variant", str(e12), "--ref", str(ref_fa), "--dry-run", "--json"], "variant"),
        (["report", "-d", str(ab1_dir), "--dry-run", "--json"], "report"),
        (["trace", str(e12), "--json"], "trace"),
        (["update", "--check", "--json"], "update"),
        (["mcp", "--list-tools", "--json"], "mcp"),
        (
            ["init-agent", "--target", "generic", "--out-dir", str(init_out), "--json"],
            "init-agent",
        ),
    ]

    for argv, expected_cmd in cases:
        rc = cli.main(argv)
        captured = capsys.readouterr()
        assert rc == EXIT_OK, f"Command {argv!r} failed with rc={rc}, out={captured.out!r}, err={captured.err!r}"
        payload = json.loads(captured.out)
        _assert_envelope_v1(
            payload,
            expected_command=expected_cmd,
            expected_ok=True,
            expected_exit_code=EXIT_OK,
        )


def test_doctor_json_legacy_flat_contract(capsys: pytest.CaptureFixture[str]) -> None:
    """doctor --json currently returns flat diagnostics dict (cli.py:3771-3777)."""
    rc = cli.main(["doctor", "--json"])
    captured = capsys.readouterr()
    assert rc == EXIT_OK
    payload = json.loads(captured.out)
    assert payload["version"] == "4.0.0"
    assert payload["backend"] in {"rust", "python"}
    assert "dependencies" in payload
    assert "ui_mode" in payload


def test_dry_run_commands_do_not_create_outputs(
    tmp_path: Path,
    ab1_copies: Dict[str, Path],
    capsys: pytest.CaptureFixture[str],
) -> None:
    ab1_dir = ab1_copies["dir"]
    ref_fa = tmp_path / "ref.fasta"
    ref_fa.write_text(">ref\n" + ("ACGT" * 100) + "\n", encoding="utf-8")
    before = set(p.name for p in ab1_dir.iterdir())

    e12 = ab1_copies["E12"]
    for argv in (
        ["blast", str(e12), "--dry-run", "--json"],
        ["recall", str(e12), "--dry-run", "--json"],
        ["convert", "ab12fasta", "-d", str(ab1_dir), "--dry-run", "--json"],
        ["assemble", "-d", str(ab1_dir), "--dry-run", "--json"],
        ["variant", str(e12), "--ref", str(ref_fa), "--dry-run", "--json"],
        ["report", "-d", str(ab1_dir), "--dry-run", "--json"],
    ):
        rc = cli.main(argv)
        assert rc == EXIT_OK
        payload = json.loads(capsys.readouterr().out)
        _assert_envelope_v1(payload, expected_ok=True, expected_exit_code=EXIT_OK)
        assert payload["data"].get("dry_run") is True

    after = set(p.name for p in ab1_dir.iterdir())
    assert after == before


# ---------------------------------------------------------------------------
# 3. Rust vs Python dual-engine parity tests
# ---------------------------------------------------------------------------


def test_parity_trim_primers_custom_primers(monkeypatch: pytest.MonkeyPatch) -> None:
    _require_rust()
    fwd_primer = "ACGTTCGAGCTAACCGTT"
    rev_primer = "GGCCAATTGGCCAATTAA"
    # Reverse complement of rev_primer: TTAATTGGCCAATTGGCC
    rc_rev = "TTAATTGGCCAATTGGCC"
    core_seq = "ACTG" * 20
    seq = "NN" + fwd_primer + core_seq + rc_rev + "TT"
    quals = [10] * 2 + [35] * len(fwd_primer) + [40] * len(core_seq) + [30] * len(rc_rev) + [12] * 2
    custom = [("MY_F", fwd_primer), ("MY_R", rev_primer)]

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rust_seq, rust_quals = ab1_io.trim_primers(seq, quals, primers=custom, max_mismatches=2)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    py_seq, py_quals = ab1_io.trim_primers(seq, quals, primers=custom, max_mismatches=2)

    assert rust_seq == py_seq == core_seq
    assert rust_quals == py_quals


def test_parity_screen_vectors(monkeypatch: pytest.MonkeyPatch) -> None:
    _require_rust()
    # Embed M13F forward seed and T7 promoter seed inside a longer sequence
    seq = ("A" * 30) + "CGCCAGGGTTTTCCCAGTCACGAC" + ("T" * 40) + "TAATACGACTCACTATAGGG" + ("C" * 20)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rust_hits = screen.screen_vectors(seq, screen.DEFAULT_VECTOR_SEEDS)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    py_hits = screen.screen_vectors(seq, screen.DEFAULT_VECTOR_SEEDS)

    assert rust_hits == py_hits
    assert any(name == "M13F_pUC" for name, _, _ in rust_hits)
    assert any(name == "T7_promoter" for name, _, _ in rust_hits)


def test_parity_detect_dye_blobs(monkeypatch: pytest.MonkeyPatch) -> None:
    _require_rust()
    quals = [5] * 8 + [40] * 52
    p1am = [100] * 15 + [900, 950, 920] + [100] * 42
    rec = AbifRecord(
        path=Path("blob.ab1"),
        sample_id="BLOB",
        version=101,
        fwo="GATC",
        sequence="A" * 60,
        qualities=quals,
        peak_locations=list(range(0, 600, 10)),
        traces={},
        raw_traces=[],
        p1am=p1am,
        p2am=[10] * 60,
    )

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rust_blobs = screen.detect_dye_blobs(rec, scan_bp=60)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    py_blobs = screen.detect_dye_blobs(rec, scan_bp=60)

    assert rust_blobs == py_blobs
    assert len(rust_blobs) == 2


def test_parity_detect_mixed_template(monkeypatch: pytest.MonkeyPatch) -> None:
    _require_rust()
    p1am = [1000] * 40
    p2am = [500] * 12 + [50] * 28  # 30% mixed
    rec = AbifRecord(
        path=Path("mixed.ab1"),
        sample_id="MIXED",
        version=101,
        fwo="GATC",
        sequence="C" * 40,
        qualities=[35] * 40,
        peak_locations=list(range(0, 400, 10)),
        traces={},
        raw_traces=[],
        p1am=p1am,
        p2am=p2am,
    )

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rust_mixed, rust_frac = screen.detect_mixed_template(rec)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    py_mixed, py_frac = screen.detect_mixed_template(rec)

    assert rust_mixed == py_mixed is True
    assert rust_frac == py_frac


def test_parity_identity_matrix(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _require_rust()
    aligned = [
        ("S1", "ACGTACGT--ACGT"),
        ("S2", "ACGTACTT--ACGT"),
        ("S3", "ACGTACGTAAACGG"),
    ]
    rust_out = tmp_path / "rust_id.tsv"
    py_out = tmp_path / "py_id.tsv"

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    export_pkg._write_identity_matrix(aligned, rust_out)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    export_pkg._write_identity_matrix(aligned, py_out)

    assert rust_out.read_text(encoding="utf-8") == py_out.read_text(encoding="utf-8")


def test_parity_provenance_collect_artifacts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _require_rust()
    f1 = tmp_path / "report.html"
    f2 = tmp_path / "variants.vcf"
    f3 = tmp_path / "summary.tsv"
    f1.write_text("<html>ok</html>\n", encoding="utf-8")
    f2.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
    f3.write_text("sample\tqv\nS1\t40.0\n", encoding="utf-8")
    items = [f1, (f2, "vcf"), f3, tmp_path / "missing.txt"]

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rust_recs = provenance.collect_artifacts(items)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    py_recs = provenance.collect_artifacts(items)

    assert rust_recs == py_recs
    assert len(rust_recs) == 3
    for r, p in zip(rust_recs, py_recs):
        assert r["sha256"] == p["sha256"]
        assert r["bytes"] == p["bytes"]


def test_parity_batch_assemble(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _require_rust()
    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()

    # Deterministic overlapping F/R pair
    prefix = "ACGTTCGAGCTAACCGTTAG"
    overlap = "GCTAGCATGCATGCAAGTCCGATCGTAGCTAGCATG"
    suffix = "TTGGCCAACGTACGTACGTA"
    full_seq = prefix + overlap + suffix

    comp = str.maketrans("ACGT", "TGCA")
    fwd_seq = prefix + overlap
    rev_seq = (overlap + suffix).translate(comp)[::-1]

    (reads_dir / "S1_F.fastq").write_text(
        f"@S1_F\n{fwd_seq}\n+\n{'I' * len(fwd_seq)}\n",
        encoding="utf-8",
    )
    (reads_dir / "S1_R.fastq").write_text(
        f"@S1_R\n{rev_seq}\n+\n{'I' * len(rev_seq)}\n",
        encoding="utf-8",
    )

    rust_out = tmp_path / "out_rust"
    py_out = tmp_path / "out_py"

    monkeypatch.setenv("SANGER_CLI_BACKEND", "rust")
    rust_res = assemble.batch_assemble(reads_dir, out_dir=rust_out, min_overlap=20, min_identity=0.8)

    monkeypatch.setenv("SANGER_CLI_BACKEND", "python")
    py_res = assemble.batch_assemble(reads_dir, out_dir=py_out, min_overlap=20, min_identity=0.8)

    assert len(rust_res) == len(py_res) == 1
    r_name, _r_fa, _r_fq, r_cons = rust_res[0]
    p_name, _p_fa, _p_fq, p_cons = py_res[0]

    assert r_name == p_name == "S1"
    assert r_cons.consensus_seq == p_cons.consensus_seq == full_seq
    assert r_cons.consensus_quals == p_cons.consensus_quals
    assert r_cons.overlap_len == p_cons.overlap_len
    assert r_cons.identity_pct == pytest.approx(p_cons.identity_pct)
    assert r_cons.conflicts == p_cons.conflicts

"""Tests for Phase 4 agent onboarding templates and `sanger-cli init-agent`."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from sanger_cli.init_agent import init_agent_files

REPO_ROOT = Path(__file__).resolve().parent.parent
TEMPLATE_DIR = REPO_ROOT / "sanger_cli" / "agent_templates"

REQUIRED_SNIPPETS = (
    "sanger-cli inspect",
    "sanger-cli doctor",
    "sanger-cli describe",
    "<97%",
    "AMBIGUOUS_TOP_HITS",
    "TAXONOMIC_WARNING",
    "MIXED_TEMPLATE_SUSPECT",
    "--dry-run",
    "--json",
    "--no-input",
    'pip install "sanger-cli[mcp]"',
    "sanger-cli mcp --config-snippet --json",
)


@pytest.mark.parametrize(
    "path",
    [
        REPO_ROOT / "llms.txt",
        TEMPLATE_DIR / "llms.txt",
        TEMPLATE_DIR / "SKILL.md",
        TEMPLATE_DIR / "AGENTS.md",
        TEMPLATE_DIR / "sanger-cli.mdc",
    ],
)
def test_templates_contain_decision_tree_and_anti_hallucination_rules(path: Path) -> None:
    assert path.is_file(), f"Missing template: {path}"
    content = path.read_text(encoding="utf-8")
    for snippet in REQUIRED_SNIPPETS:
        assert snippet in content, f"{path.name} missing required text: {snippet!r}"


@pytest.mark.parametrize(
    ("target", "expected_rel_paths"),
    [
        ("cursor", [".cursor/rules/sanger-cli.mdc"]),
        ("claude", ["CLAUDE.md", ".claude/skills/sanger-cli/SKILL.md"]),
        ("antigravity", [".agent/skills/sanger-cli/SKILL.md", "AGENTS.md"]),
        ("generic", ["AGENTS.md", "SKILL.md", "llms.txt"]),
    ],
)
def test_init_agent_targets(tmp_path: Path, target: str, expected_rel_paths: list[str]) -> None:
    out_dir = tmp_path / target
    result = init_agent_files(target=target, out_dir=out_dir, force=False)

    assert result["target"] == target
    assert result["force"] is False
    assert result["skipped_existing"] == []
    assert len(result["written"]) == len(expected_rel_paths)
    assert len(result["artifacts"]) == len(expected_rel_paths)

    for rel in expected_rel_paths:
        expected_file = out_dir / rel
        assert expected_file.is_file(), f"Expected file not created: {expected_file}"

    for art in result["artifacts"]:
        assert isinstance(art["sha256"], str) and len(art["sha256"]) == 64
        assert art["bytes"] > 0


def test_init_agent_respects_force_flag(tmp_path: Path) -> None:
    target_file = tmp_path / "AGENTS.md"
    sentinel = "# custom user content\n"
    target_file.write_text(sentinel, encoding="utf-8")

    # force=False preserves existing file and records it in skipped_existing
    res_skip = init_agent_files(target="generic", out_dir=tmp_path, force=False)
    assert target_file.read_text(encoding="utf-8") == sentinel
    assert str(target_file.resolve()) in res_skip["skipped_existing"]
    assert (tmp_path / "SKILL.md").is_file()
    assert (tmp_path / "llms.txt").is_file()

    # force=True overwrites existing file
    res_force = init_agent_files(target="generic", out_dir=tmp_path, force=True)
    assert res_force["skipped_existing"] == []
    assert target_file.read_text(encoding="utf-8") != sentinel
    assert "Anti-Hallucination" in target_file.read_text(encoding="utf-8")
    assert len(res_force["artifacts"]) == 3


def test_init_agent_cli_envelope_v1(tmp_path: Path) -> None:
    out_dir = tmp_path / "agent_out"
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "sanger_cli",
            "init-agent",
            "--target",
            "generic",
            "--out-dir",
            str(out_dir),
            "--json",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"stderr: {proc.stderr}\nstdout: {proc.stdout}"
    payload = json.loads(proc.stdout)

    assert payload["schema_version"] == "1.0"
    assert payload["command"] == "init-agent"
    assert payload["ok"] is True
    assert payload["exit_code"] == 0
    assert payload["errors"] == []
    assert payload["summary"]["target"] == "generic"
    assert payload["summary"]["written_count"] == 3
    assert payload["summary"]["skipped_count"] == 0
    assert len(payload["artifacts"]) == 3
    for art in payload["artifacts"]:
        assert Path(art["path"]).is_file()
        assert isinstance(art["sha256"], str) and len(art["sha256"]) == 64

    # Re-run without --force to verify skipped_existing via CLI
    proc2 = subprocess.run(
        [
            sys.executable,
            "-m",
            "sanger_cli",
            "init-agent",
            "--target",
            "generic",
            "--out-dir",
            str(out_dir),
            "--json",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc2.returncode == 0
    payload2 = json.loads(proc2.stdout)
    assert payload2["ok"] is True
    assert payload2["summary"]["written_count"] == 0
    assert payload2["summary"]["skipped_count"] == 3
    assert len(payload2["data"]["skipped_existing"]) == 3

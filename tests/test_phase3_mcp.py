"""Phase 3 tests: Built-in MCP server tool registry, handlers, CLI flags, and optional SDK fallback."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict

import pytest

from sanger_cli import cli, mcp_server
from sanger_cli.agent_io import EXIT_OK, EXIT_USAGE, SCHEMA_VERSION

EXPECTED_TOOLS = {
    "sanger_describe",
    "sanger_doctor",
    "sanger_inspect_dir",
    "sanger_qc",
    "sanger_recall",
    "sanger_assemble",
    "sanger_variant",
    "sanger_screen",
    "sanger_deconvolve",
    "sanger_blast",
    "sanger_pipeline",
    "sanger_trace",
    "sanger_export",
}


def _assert_envelope(payload: dict, expected_command: str | None = None, ok: bool = True) -> None:
    assert payload["schema_version"] == SCHEMA_VERSION
    assert payload["ok"] is ok
    assert isinstance(payload["exit_code"], int)
    assert isinstance(payload["summary"], dict)
    assert isinstance(payload["warnings"], list)
    assert isinstance(payload["uncertainty_flags"], list)
    assert isinstance(payload["artifacts"], list)
    assert isinstance(payload["errors"], list)
    assert isinstance(payload["suggested_next_commands"], list)
    if expected_command is not None:
        assert payload["command"] == expected_command


def test_list_tools_schema_validation():
    tools = mcp_server.list_tools()
    assert len(tools) == 13
    names = {t["name"] for t in tools}
    assert names == EXPECTED_TOOLS

    for tool in tools:
        assert isinstance(tool["name"], str) and tool["name"]
        assert isinstance(tool["description"], str) and tool["description"]
        # Ensure metadata is JSON-serializable (no handler callable leaked)
        json.dumps(tool)
        schema = tool["input_schema"]
        assert isinstance(schema, dict)
        assert schema.get("type") == "object"
        assert isinstance(schema.get("properties"), dict)
        assert isinstance(schema.get("required"), list)
        assert schema.get("additionalProperties") is False
        for req in schema["required"]:
            assert req in schema["properties"]


def test_call_tool_describe():
    env = mcp_server.call_tool("sanger_describe", {"command": "qc"})
    _assert_envelope(env, expected_command="sanger_describe", ok=True)
    assert env["exit_code"] == EXIT_OK
    assert env["data"]["commands"][0]["name"] == "qc"

    env_all = mcp_server.call_tool("sanger_describe")
    _assert_envelope(env_all, expected_command="sanger_describe", ok=True)
    assert len(env_all["data"]["commands"]) >= 10
    assert len(env_all["data"]["presets"]) >= 1
    assert len(env_all["data"]["providers"]) >= 1


def test_call_tool_doctor():
    env = mcp_server.call_tool("sanger_doctor", {"check_network": False})
    _assert_envelope(env, expected_command="sanger_doctor", ok=True)
    assert env["exit_code"] == EXIT_OK
    assert "mcp" in env["data"]["subcommands"]
    assert isinstance(env["data"]["mcp_available"], bool)


def test_call_tool_inspect_dir(ab1_copies: Dict[str, Path]):
    env = mcp_server.call_tool("sanger_inspect_dir", {"path": str(ab1_copies["dir"])})
    _assert_envelope(env, expected_command="sanger_inspect_dir", ok=True)
    assert env["exit_code"] == EXIT_OK
    assert env["data"]["counts"]["ab1"] == 2
    assert env["summary"]["ab1"] == 2


def test_call_tool_qc_with_synthetic_ab1(ab1_copies: Dict[str, Path]):
    env = mcp_server.call_tool(
        "sanger_qc",
        {
            "path": str(ab1_copies["dir"]),
            "min_len": 100,
            "min_qv": 15.0,
            "min_q20": 50.0,
            "min_crl": 50,
        },
    )
    _assert_envelope(env, expected_command="sanger_qc", ok=True)
    assert env["exit_code"] == EXIT_OK
    assert env["summary"]["total"] == 2
    assert len(env["data"]["samples"]) == 2
    filenames = {s["filename"] for s in env["data"]["samples"]}
    assert {ab1_copies["E12"].name, ab1_copies["B12"].name} == filenames


def test_call_tool_trace(ab1_copies: Dict[str, Path]):
    env = mcp_server.call_tool(
        "sanger_trace",
        {"file_path": str(ab1_copies["E12"]), "start_base": 10, "width": 40},
    )
    _assert_envelope(env, expected_command="sanger_trace", ok=True)
    assert env["exit_code"] == EXIT_OK
    assert env["data"]["is_ab1"] is True
    assert len(env["data"]["bases"]) == 40
    assert len(env["data"]["qualities"]) == 40
    assert set(env["data"]["traces"].keys()) == {"A", "C", "G", "T"}


def test_call_tool_blast_dry_run(ab1_copies: Dict[str, Path]):
    env = mcp_server.call_tool(
        "sanger_blast",
        {
            "path": str(ab1_copies["dir"]),
            "provider": "ncbi",
            "db": "16S_ribosomal_rna",
            "hits": 5,
            "dry_run": True,
        },
    )
    _assert_envelope(env, expected_command="sanger_blast", ok=True)
    assert env["exit_code"] == EXIT_OK
    assert env["summary"]["dry_run"] is True
    assert env["summary"]["sample_count"] == 2


def test_call_tool_pipeline_dry_run(ab1_copies: Dict[str, Path]):
    env = mcp_server.call_tool(
        "sanger_pipeline",
        {
            "path": str(ab1_copies["dir"]),
            "preset": "16s",
            "with_blast": False,
            "dry_run": True,
        },
    )
    _assert_envelope(env, expected_command="sanger_pipeline", ok=True)
    assert env["exit_code"] == EXIT_OK
    assert env["summary"]["dry_run"] is True
    assert env["summary"]["preset"] == "16s"
    assert env["summary"]["file_count"] == 2


def test_call_tool_unknown_and_bad_args():
    env_unknown = mcp_server.call_tool("sanger_no_such_tool", {})
    _assert_envelope(env_unknown, expected_command="sanger_no_such_tool", ok=False)
    assert env_unknown["exit_code"] == EXIT_USAGE
    assert env_unknown["errors"][0]["code"] == "UNKNOWN_TOOL"

    env_missing = mcp_server.call_tool("sanger_qc", {})
    _assert_envelope(env_missing, expected_command="sanger_qc", ok=False)
    assert env_missing["exit_code"] == EXIT_USAGE
    assert env_missing["errors"][0]["code"] == "MISSING_ARGUMENT"

    env_extra = mcp_server.call_tool("sanger_doctor", {"bogus_arg": True})
    _assert_envelope(env_extra, expected_command="sanger_doctor", ok=False)
    assert env_extra["exit_code"] == EXIT_USAGE
    assert env_extra["errors"][0]["code"] == "UNKNOWN_ARGUMENT"


def test_cli_mcp_list_tools_and_config_snippet(capsys):
    rc = cli.main(["mcp", "--list-tools", "--json"])
    assert rc == EXIT_OK
    payload = json.loads(capsys.readouterr().out)
    _assert_envelope(payload, expected_command="mcp", ok=True)
    assert payload["summary"]["tool_count"] == 13
    assert {t["name"] for t in payload["data"]["tools"]} == EXPECTED_TOOLS

    rc2 = cli.main(["mcp", "--config-snippet", "--json"])
    assert rc2 == EXIT_OK
    payload2 = json.loads(capsys.readouterr().out)
    _assert_envelope(payload2, expected_command="mcp", ok=True)
    snippet = payload2["data"]["config_snippet"]
    assert "mcpServers" in snippet
    assert snippet["mcpServers"]["sanger-cli"]["command"] == "sanger-cli"
    assert snippet["mcpServers"]["sanger-cli"]["args"] == ["mcp"]


def test_run_stdio_server_without_mcp(monkeypatch: pytest.MonkeyPatch, capsys):
    monkeypatch.setattr(mcp_server, "is_mcp_available", lambda: False)
    rc = mcp_server.run_stdio_server()
    assert rc == EXIT_USAGE
    stderr = capsys.readouterr().err
    assert 'sanger-cli[mcp]' in stderr

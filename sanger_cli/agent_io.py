"""Structured JSON envelope (v1.0) and exit code contract for agent/CLI callers."""

from __future__ import annotations

import json
import shlex
import sys
from typing import Any, Dict, List, Optional, Sequence, TextIO

from . import __version__

SCHEMA_VERSION = "1.0"

EXIT_OK = 0
EXIT_ERROR = 1
EXIT_USAGE = 2
EXIT_NOT_FOUND = 3
EXIT_NETWORK = 4


def _resolve_engine() -> str:
    """Resolve the active execution engine ('rust' or 'python') with safe fallback."""
    try:
        from . import _backend

        fn = getattr(_backend, "active_backend", None) or getattr(_backend, "get_backend_name", None)
        if callable(fn):
            return str(fn())
    except Exception:
        pass
    return "python"


def make_error(
    code: str,
    message: str,
    *,
    suggested_fix: Optional[str] = None,
    details: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Build a structured error object for Envelope v1 responses."""
    err: Dict[str, Any] = {
        "code": code,
        "message": message,
    }
    if suggested_fix is not None:
        err["suggested_fix"] = suggested_fix
    if details is not None:
        err["details"] = details
    return err


def make_envelope(
    command: str,
    *,
    ok: bool = True,
    exit_code: int = EXIT_OK,
    summary: Optional[Dict[str, Any]] = None,
    data: Any = None,
    warnings: Optional[List[str]] = None,
    uncertainty_flags: Optional[List[str]] = None,
    artifacts: Optional[List[Dict[str, Any]]] = None,
    errors: Optional[List[Dict[str, Any]]] = None,
    suggested_next_commands: Optional[List[str]] = None,
    command_executed: Optional[str] = None,
) -> Dict[str, Any]:
    """Build a standardized Envelope v1.0 dictionary for machine-readable output."""
    return {
        "schema_version": SCHEMA_VERSION,
        "sanger_cli_version": __version__,
        "engine": _resolve_engine(),
        "command": command,
        "command_executed": command_executed if command_executed is not None else command_line_str(),
        "ok": bool(ok),
        "exit_code": int(exit_code),
        "summary": summary if summary is not None else {},
        "data": data,
        "warnings": list(warnings) if warnings is not None else [],
        "uncertainty_flags": list(uncertainty_flags) if uncertainty_flags is not None else [],
        "artifacts": list(artifacts) if artifacts is not None else [],
        "errors": list(errors) if errors is not None else [],
        "suggested_next_commands": (
            list(suggested_next_commands) if suggested_next_commands is not None else []
        ),
    }


def emit_json(payload: Dict[str, Any], stream: Optional[TextIO] = None) -> None:
    """Serialize ``payload`` as pretty UTF-8 JSON to ``stream`` (defaults to ``sys.stdout``)."""
    target = stream if stream is not None else sys.stdout
    target.write(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
    target.flush()


def command_line_str(argv: Optional[Sequence[str]] = None) -> str:
    """Return a shell-quoted representation of the executed CLI command."""
    args = list(sys.argv[1:] if argv is None else argv)
    return " ".join(["sanger-cli"] + [shlex.quote(a) for a in args])

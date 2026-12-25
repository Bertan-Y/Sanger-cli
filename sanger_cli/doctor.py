"""Environment diagnostics (doctor) and shell completion generators."""

from __future__ import annotations

import contextlib
import importlib
import importlib.util
import shutil
import socket
import sqlite3
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import __version__
from ._backend import get_backend_name
from .blast_providers import get_saved_api_key, get_saved_db_path, get_saved_email, has_custom_email
from .i18n import get_config_path, get_lang
from .ui.config import get_ui_mode

_FALLBACK_SUBCMDS = (
    "qc",
    "recall",
    "convert",
    "blast",
    "assemble",
    "variant",
    "report",
    "trace",
    "pipeline",
    "screen",
    "deconvolve",
    "plate",
    "export",
    "doctor",
    "completion",
    "update",
    "describe",
    "inspect",
)


def _get_subcommands() -> List[str]:
    try:
        from .cli import _SUBCOMMANDS

        return sorted(_SUBCOMMANDS)
    except Exception:
        return sorted(_FALLBACK_SUBCMDS)


def _check_ncbi_network(timeout: float = 2.0) -> bool:
    try:
        with socket.create_connection(("blast.ncbi.nlm.nih.gov", 443), timeout=timeout):
            return True
    except OSError:
        return False


def collect_diagnostics(*, check_network: bool = False) -> Dict[str, Any]:
    """Gather runtime health diagnostics for sanger-cli."""
    deps: Dict[str, Optional[str]] = {}
    for pkg in ("openpyxl", "requests", "Bio"):
        try:
            mod = importlib.import_module(pkg)
            deps[pkg] = str(getattr(mod, "__version__", "installed"))
        except Exception:
            deps[pkg] = None

    tools: Dict[str, Optional[str]] = {}
    for tool in ("blastn", "makeblastdb", "mafft", "muscle", "cargo"):
        tools[tool] = shutil.which(tool)

    cfg_path = get_config_path()
    cache_path = cfg_path.parent / "blast_cache.sqlite"
    cache_bytes = cache_path.stat().st_size if cache_path.is_file() else 0
    cache_entries = 0
    if cache_path.is_file():
        try:
            with contextlib.closing(sqlite3.connect(str(cache_path), timeout=3.0)) as conn:
                row = conn.execute("SELECT COUNT(*) FROM blast_cache").fetchone()
                cache_entries = int(row[0]) if row else 0
        except Exception:
            cache_entries = 0

    saved_db_path: Optional[str] = None
    try:
        for prov in ("local_blast", "local_fasta", "ncbi"):
            val = get_saved_db_path(prov)
            if val:
                saved_db_path = val
                break
    except Exception:
        saved_db_path = None
    local_db_exists = bool(saved_db_path and Path(saved_db_path).exists())

    mcp_available = importlib.util.find_spec("mcp") is not None
    subcommands = _get_subcommands()

    info: Dict[str, Any] = {
        "version": __version__,
        "python": sys.version.split()[0],
        "platform": sys.platform,
        "backend": get_backend_name(),
        "lang": get_lang(),
        "ui_mode": get_ui_mode(),
        "config_path": str(cfg_path),
        "config_exists": cfg_path.is_file(),
        "dependencies": deps,
        "external_tools": tools,
        "blast_cache": {
            "path": str(cache_path),
            "exists": cache_path.is_file(),
            "size_bytes": cache_bytes,
            "entries": cache_entries,
        },
        "blast_email": get_saved_email(),
        "blast_email_custom": has_custom_email(),
        "ezbiocloud_api_key_set": bool(get_saved_api_key("ezbiocloud")),
        "saved_db_path": saved_db_path,
        "local_db_exists": local_db_exists,
        "mcp_available": mcp_available,
        "subcommands": subcommands,
    }
    if check_network:
        info["network_reachable"] = _check_ncbi_network(timeout=2.0)
    return info


def format_diagnostics(info: Dict[str, Any]) -> str:
    """Format diagnostic dict into a clean human-readable report."""
    lines: List[str] = [
        f"sanger-cli doctor  (v{info['version']})",
        "─" * 52,
        f"  Python         : {info['python']} ({info['platform']})",
        f"  Backend        : {info['backend']}",
        f"  Language / UI  : {info['lang']} / {info['ui_mode']}",
        f"  Config         : {info['config_path']} ({'ok' if info['config_exists'] else 'default'})",
        f"  BLAST Email    : {info['blast_email']} ({'custom' if info['blast_email_custom'] else 'auto'})",
        f"  EzBioCloud Key : {'set' if info['ezbiocloud_api_key_set'] else 'not set'}",
        "",
        "  Dependencies:",
    ]
    for pkg, ver in info["dependencies"].items():
        status = ver if ver else "missing (optional)" if pkg == "Bio" else "MISSING"
        lines.append(f"    {pkg:<12} : {status}")
    lines.append("")
    lines.append("  External Tools:")
    for tool, path in info["external_tools"].items():
        lines.append(f"    {tool:<12} : {path or 'not found'}")
    cache = info["blast_cache"]
    lines.append("")
    lines.append(
        f"  BLAST Cache    : {cache['entries']} entries ({cache['size_bytes']} bytes) — {cache['path']}"
    )
    if "saved_db_path" in info:
        db_state = "exists" if info.get("local_db_exists") else "not found"
        db_val = info["saved_db_path"] or "not configured"
        lines.append(f"  Local DB       : {db_val}" + (f" ({db_state})" if info["saved_db_path"] else ""))
    if "mcp_available" in info:
        lines.append(f"  MCP SDK        : {'installed' if info['mcp_available'] else 'not installed'}")
    if "network_reachable" in info:
        lines.append(
            f"  NCBI Network   : {'reachable' if info['network_reachable'] else 'unreachable'}"
        )
    return "\n".join(lines)


def generate_completion_script(shell: str) -> str:
    """Return a lightweight tab-completion script for bash, zsh, or fish."""
    sh = shell.strip().lower()
    subcmds_list = _get_subcommands()
    subcmds_str = " ".join(subcmds_list)
    if sh == "bash":
        return (
            "_sanger_cli_completions() {\n"
            "  local cur=${COMP_WORDS[COMP_CWORD]}\n"
            f'  local cmds="{subcmds_str}"\n'
            "  if [[ ${COMP_CWORD} -eq 1 ]]; then\n"
            '    COMPREPLY=( $(compgen -W "${cmds} --help --version --lang --ui" -- "${cur}") )\n'
            "  fi\n"
            "}\n"
            "complete -F _sanger_cli_completions sanger-cli sangercli\n"
        )
    if sh == "zsh":
        return (
            "#compdef sanger-cli sangercli\n"
            "_sanger_cli() {\n"
            f"  local -a cmds=({subcmds_str})\n"
            "  _describe 'command' cmds\n"
            "}\n"
            "compdef _sanger_cli sanger-cli sangercli\n"
        )
    if sh == "fish":
        lines = [f"complete -c sanger-cli -f -n '__fish_use_subcommand' -a '{cmd}'" for cmd in subcmds_list]
        lines.extend(f"complete -c sangercli -f -n '__fish_use_subcommand' -a '{cmd}'" for cmd in subcmds_list)
        return "\n".join(lines) + "\n"
    raise ValueError(f"Unsupported shell: {shell!r}. Expected bash, zsh, or fish.")

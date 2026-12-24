"""Environment diagnostics (doctor) and shell completion generators."""

from __future__ import annotations

import contextlib
import importlib
import shutil
import sqlite3
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import __version__
from ._backend import get_backend_name
from .blast_providers import get_saved_api_key, get_saved_email, has_custom_email
from .i18n import get_config_path, get_lang
from .ui.config import get_ui_mode


def collect_diagnostics() -> Dict[str, Any]:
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

    return {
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
    }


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
    return "\n".join(lines)


_SUBCMDS = "qc recall convert blast assemble variant report trace pipeline screen deconvolve plate export doctor completion update"


def generate_completion_script(shell: str) -> str:
    """Return a lightweight tab-completion script for bash, zsh, or fish."""
    sh = shell.strip().lower()
    if sh == "bash":
        return (
            "_sanger_cli_completions() {\n"
            "  local cur=${COMP_WORDS[COMP_CWORD]}\n"
            f'  local cmds="{_SUBCMDS}"\n'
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
            f"  local -a cmds=({_SUBCMDS})\n"
            "  _describe 'command' cmds\n"
            "}\n"
            "compdef _sanger_cli sanger-cli sangercli\n"
        )
    if sh == "fish":
        lines = [f"complete -c sanger-cli -f -n '__fish_use_subcommand' -a '{cmd}'" for cmd in _SUBCMDS.split()]
        lines.extend(f"complete -c sangercli -f -n '__fish_use_subcommand' -a '{cmd}'" for cmd in _SUBCMDS.split())
        return "\n".join(lines) + "\n"
    raise ValueError(f"Unsupported shell: {shell!r}. Expected bash, zsh, or fish.")

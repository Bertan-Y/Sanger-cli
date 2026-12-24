"""Generate AI agent onboarding files (AGENTS.md, SKILL.md, llms.txt, Cursor rules)."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Tuple, Union

from .provenance import collect_artifacts

VALID_TARGETS = ("cursor", "claude", "antigravity", "generic")

_TEMPLATE_DIR = Path(__file__).resolve().parent / "agent_templates"

_CLAUDE_MD_SUMMARY = """# CLAUDE.md — sanger-cli

Quick rules for using `sanger-cli` in this repository. Detailed workflow lives in `.claude/skills/sanger-cli/SKILL.md`.

## Decision Tree
1. Run `sanger-cli inspect <path> --json --no-input` first (read-only).
2. Run `sanger-cli doctor --json --no-input` to check engine and tools.
3. Run `sanger-cli describe <command> --json --no-input` if unsure of any flag.
4. Preview with `--dry-run --json --no-input` and ask for approval before long network calls or file writes.
5. Read metrics strictly from Envelope v1 JSON (`summary`, `data`, `uncertainty_flags`, `artifacts`).

## Anti-Hallucination Rules
1. Never invent flag names — run `sanger-cli describe <command> --json`.
2. Never guess species or organism names without running BLAST.
3. Never state a definitive species name if identity `<97%` or `AMBIGUOUS_TOP_HITS`, `TAXONOMIC_WARNING`, or `MIXED_TEMPLATE_SUSPECT` is present.
4. Only cite numeric values (length, QV, Q20%, CRL20, identity, variant, e-value, bit-score) from `--json` output.
5. Always show `--dry-run` before long network calls or file writes and get user confirmation.
6. Never invoke bare `sanger-cli`; always pass a subcommand with `--json --no-input` (or use MCP `sanger_*` tools).

## MCP Setup
```bash
pip install "sanger-cli[mcp]"
sanger-cli mcp --config-snippet --json
```
"""


def _load_template(name: str) -> str:
    path = _TEMPLATE_DIR / name
    if not path.is_file():
        raise FileNotFoundError(f"Agent template not found: {path}")
    return path.read_text(encoding="utf-8")


def _target_plan(target: str) -> List[Tuple[str, str]]:
    """Return list of (relative_output_path, content) tuples for the requested target."""
    if target == "cursor":
        return [(".cursor/rules/sanger-cli.mdc", _load_template("sanger-cli.mdc"))]
    if target == "claude":
        return [
            ("CLAUDE.md", _CLAUDE_MD_SUMMARY),
            (".claude/skills/sanger-cli/SKILL.md", _load_template("SKILL.md")),
        ]
    if target == "antigravity":
        return [
            (".agent/skills/sanger-cli/SKILL.md", _load_template("SKILL.md")),
            ("AGENTS.md", _load_template("AGENTS.md")),
        ]
    if target == "generic":
        return [
            ("AGENTS.md", _load_template("AGENTS.md")),
            ("SKILL.md", _load_template("SKILL.md")),
            ("llms.txt", _load_template("llms.txt")),
        ]
    raise ValueError(
        f"Unsupported target {target!r}. Expected one of: {', '.join(VALID_TARGETS)}"
    )


def init_agent_files(
    target: str = "generic",
    out_dir: Union[str, Path] = ".",
    force: bool = False,
) -> Dict[str, Any]:
    """Write agent onboarding template files for ``target`` into ``out_dir``.

    Existing files are preserved when ``force`` is ``False`` and listed in
    ``skipped_existing``.
    """
    norm_target = str(target).strip().lower()
    plan = _target_plan(norm_target)
    base_dir = Path(out_dir).expanduser().resolve()
    base_dir.mkdir(parents=True, exist_ok=True)

    written: List[str] = []
    skipped_existing: List[str] = []
    artifact_paths: List[Path] = []

    for rel_path, content in plan:
        dest = base_dir / rel_path
        if dest.exists() and not force:
            skipped_existing.append(str(dest))
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(content, encoding="utf-8")
        written.append(str(dest))
        artifact_paths.append(dest)

    return {
        "target": norm_target,
        "out_dir": str(base_dir),
        "force": bool(force),
        "written": written,
        "skipped_existing": skipped_existing,
        "artifacts": collect_artifacts(artifact_paths),
    }


def format_init_agent_text(result: Dict[str, Any]) -> str:
    """Format init-agent results as concise human-readable text."""
    lines = [
        f"sanger-cli init-agent ({result['target']}) -> {result['out_dir']}",
        "─" * 52,
    ]
    for path in result.get("written", []):
        lines.append(f"  [created] {path}")
    for path in result.get("skipped_existing", []):
        lines.append(f"  [skipped] {path} (already exists; use --force to overwrite)")
    if not result.get("written") and not result.get("skipped_existing"):
        lines.append("  No files planned.")
    return "\n".join(lines)

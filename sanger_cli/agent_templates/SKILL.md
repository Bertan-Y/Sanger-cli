---
name: sanger-cli
description: Analyze Sanger (.ab1) and FASTQ sequencing data safely using sanger-cli with Envelope v1 JSON output or MCP tools. Use when the user asks for QC, chromatogram recall, F+R assembly, screening, variant calling, format conversion, or BLAST identification.
---

# sanger-cli Agent Skill

Use `sanger-cli` non-interactively to inspect, validate, process, and report on Sanger (`.ab1`) and FASTQ sequencing files.

## Decision Tree

When the user provides a file or directory path:

1. **Inspect first (read-only):**
   ```bash
   sanger-cli inspect <path> --json --no-input
   ```
2. **Check environment & dependencies:**
   ```bash
   sanger-cli doctor --json --no-input
   ```
3. **Discover exact flags before running a command:**
   ```bash
   sanger-cli describe <command> --json --no-input
   ```
4. **Dry-run before network calls or file writes:**
   ```bash
   sanger-cli <command> ... --dry-run --json --no-input
   ```
   Show the plan to the user and ask for confirmation before executing.
5. **Execute with JSON output (or call MCP `sanger_*` tools):**
   Always parse `summary`, `data`, `uncertainty_flags`, `artifacts`, and `errors` from the Envelope v1 response.

## Anti-Hallucination Rules (Mandatory)

1. **Never invent flag names.** If unsure, run `sanger-cli describe <command> --json`.
2. **Never guess species or organism names** without running BLAST.
3. **Never state a definitive species name** when identity is `<97%` or any of `AMBIGUOUS_TOP_HITS`, `TAXONOMIC_WARNING`, or `MIXED_TEMPLATE_SUSPECT` is present in `uncertainty_flags` / results. Report the uncertainty clearly.
4. **Only report numbers from `--json` output.** Take all values (length, QV, Q20%, CRL20, identity, variant, e-value, bit-score) strictly from `summary`, `data`, or `artifacts`.
5. **Always `--dry-run` before long network calls or file-writing steps** and request user confirmation.
6. **Never call bare `sanger-cli`.** Always invoke a subcommand with `--json --no-input` (or use MCP `sanger_*` tools).

## MCP Setup

```bash
pip install "sanger-cli[mcp]"
sanger-cli mcp --config-snippet --json
sanger-cli mcp --list-tools --json
```

Prefer the `sanger_*` MCP tools when connected to an MCP server; otherwise run CLI subcommands with `--json --no-input`.

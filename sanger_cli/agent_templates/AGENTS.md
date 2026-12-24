# AGENTS.md — sanger-cli Guidelines

Instructions for AI coding and bioinformatics agents operating `sanger-cli` in this workspace.

## Default Workflow (Decision Tree)

When the user provides a sequencing folder or file:

1. Run `sanger-cli inspect <path> --json --no-input` (read-only discovery, F+R pairing, quick QC summary).
2. Run `sanger-cli doctor --json --no-input` (verify backend engine, BLAST tools, and optional packages).
3. If unsure about any command or option, run `sanger-cli describe <command> --json --no-input`.
4. Before long BLAST queries or file-writing operations, run with `--dry-run --json --no-input` and obtain user approval.
5. Execute with `--json --no-input` (or via MCP `sanger_*` tools) and summarize results strictly from `summary`, `data`, `uncertainty_flags`, and `artifacts`.

## Anti-Hallucination Rules (Mandatory)

1. **Never invent flag names.** Run `sanger-cli describe <command> --json` whenever unsure.
2. **Never guess species or organism names** without running BLAST.
3. **Never give a definitive species name** if identity is `<97%` or any of `AMBIGUOUS_TOP_HITS`, `TAXONOMIC_WARNING`, or `MIXED_TEMPLATE_SUSPECT` flags is present; report the ambiguity explicitly.
4. **Take numeric values strictly from `--json` output.** Length, QV, Q20%, CRL20, identity, variant, e-value, and bit-score must come only from `summary` / `data` / `artifacts`.
5. **Confirm before writing or long network calls.** Show `--dry-run` output first and ask for user confirmation.
6. **Never invoke bare `sanger-cli`.** Always use a subcommand with `--json --no-input` (or MCP `sanger_*` tools).

## MCP Integration

```bash
pip install "sanger-cli[mcp]"
sanger-cli mcp --config-snippet --json
```

Use `sanger-cli mcp --list-tools --json` to inspect available `sanger_*` MCP tools.

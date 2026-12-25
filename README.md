<div align="center">

# sanger-cli

**Dual-mode terminal toolkit (`basic` / `complex`) for Sanger sequencing (`.ab1`) & FASTQ quality control, featuring a live chromatogram + 96-well plate inspector, base re-calling, end-to-end bioinformatics workflows, and multi-database parallel BLAST Excel reporting.**

[![Version: v3.0.0](https://img.shields.io/badge/version-v3.0.0-0ea5e9.svg)](#key-features)
[![UI Modes: Basic | Complex](https://img.shields.io/badge/UI%20Modes-Basic%20%7C%20Complex-8b5cf6.svg)](#quick-start--interactive-mode)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![Languages: EN / TR](https://img.shields.io/badge/languages-EN%20%7C%20TR-blue.svg)](README.tr.md)
[![Tests: 215 passing](https://img.shields.io/badge/tests-215%20passing-brightgreen.svg)](#testing--development)
[![Built with AI / Vibe Coding](https://img.shields.io/badge/Built%20with-AI%20%2F%20Vibe%20Coding-purple.svg)](#development--ai-acknowledgment)

**English** | [Türkçe (README.tr.md)](README.tr.md)

</div>

---

## Key Features

- **Dual-Mode Terminal UI (`--ui basic` / `--ui complex`) & Live QC Inspector**:
  - **Basic Mode**: Fast, clean table view and guided interactive menu.
  - **Complex Mode (`--ui complex`)**: Live interactive TUI dashboard:
    - **Zero-Drift Block Chromatogram**: 4-channel `DATA 9–12` peak traces, base calls, and Phred quality bars aligned in a single column grid (`←`/`→` panning).
    - **Interactive 96-Well Plate Map (`A01–H12`)**: Pass/fail color coding and **`w` key well reassignment / swap** (persisted to `.sanger_plate_map.json`, with `reset`/`sıfırla` support).
    - **Shortcuts**: `↑`/`↓` sample selection, `←`/`→` chromatogram pan, `d`/`v` Basic/Complex toggle, `w` well assignment, `r` quick recall, `s` save report.
- **Sanger (`.ab1`) & FASTQ Quality Control (`qc`)**: Computes read length, Mean QV, Median QV, Q20%, Q30%, CRL20 (Contiguous Read Length at Q≥20), Clean Peak %, and ambiguous (`N`) base counts with customizable pass/fail thresholds and formatted `.txt` reports.
- **Trace-Based Base Re-calling (`recall`)**: Applies phase-tracking and second-derivative curvature scoring directly on `DATA 9–12` chromatogram traces to rescue low-quality reads, outputting updated `.ab1`, `.fasta`, `.fastq`, and summary files into `base_recall/`.
- **Batch Format Conversion (`convert`)**: Converts `.ab1` → `.fasta` (with optional `--min-q` quality trimming), `.ab1` → `.fastq`, and `.fasta`/`.fas`/`.fa`/`.fna` → `.fastq` (with configurable `--default-q` Phred score) for single files or entire directories.
- **Forward / Reverse Pairwise Assembly (`assemble`)**: Pairs forward (`_F`) and reverse (`_R`) Sanger reads, performs reverse-complement overlap alignment with quality-weighted base resolution, and exports consensus `.fasta`/`.fastq` sequences.
- **Variant Calling & Heterozygous Peak Detection (`variant`)**: Calls SNPs, indels, and heterozygous secondary peaks from `.ab1` chromatograms against a reference FASTA, exporting results as `.tsv`, `.vcf`, or styled `.xlsx`.
- **Interactive HTML QC Report (`report`)**: Generates a self-contained interactive HTML5 dashboard with SVG quality distributions and per-sample metrics.
- **Multi-Database Parallel BLAST → Styled Excel (`.xlsx`) Reports (`blast`)**: Queries **8 built-in providers** (NCBI BLAST, BOLD Systems, EMBL-EBI ENA, DDBJ, UNITE, SILVA, GTDB, EzBioCloud) plus **user-defined custom BLAST databases** (local FASTA/BLAST DB or remote REST API). Uses CPU-scaled parallel querying (`--workers`), a built-in **SQLite BLAST cache** to avoid redundant remote lookups, and generates color-coded Excel workbooks with a `Summary` sheet and per-sample Top-N hit sheets.
- **Rust-Accelerated Core (`sanger-core` via PyO3)**: Optional compiled Rust backend (`abi3-py39`) with automatic pure-Python fallback:
  - **96-well QC + FASTQ**: **40.8x** faster throughput
  - **96-file Base Recall**: completes in **<1s**
  - **Local FASTA Search**: 2-bit k-mer pre-filtering + banded Smith-Waterman alignment
- **Interactive Folder Explorer & Settings**: Navigate directories right from the interactive menu (`ls`/`dir`, `..`, `cd <path>`, subfolder entry `d1`/`d2`, `mkdir`, hidden files toggle) and manage language, custom BLAST databases, and BLAST contact email without leaving the CLI.
- **Full Bilingual Experience (`en` / `tr`)**: Both the interactive/CLI interface and all generated outputs (QC `.txt` reports and BLAST `.xlsx` sheets) are localized in English and Turkish.
- **End-to-End Bioinformatics Workflow Commands**:
  - `trace`: In-terminal quality-colored base and chromatogram preview (`--start`, `--width`).
  - `pipeline`: Single-command end-to-end preset workflow (`--preset 16s|its|coi`, QC → recall → trim → assemble → report + `manifest.json`).
  - `screen`: Dye-blob, mixed template (`MIXED_TEMPLATE`), vector, and custom primer screening.
  - `deconvolve`: Heterozygous InDel (double-peak) frameshift deconvolution.
  - `plate`: SampleSheet (`.csv`/`.tsv`/`.xlsx`) file renaming (`rename`, dry-run / `--apply`) and failed-sample re-sequence list generation (`reseq`).
  - `export`: Auto-oriented multi-FASTA + `metadata.tsv`, BankIt/BOLD upload template, and optional `mafft`/`muscle` MSA.
  - `doctor` & `completion`: System/Rust/cache diagnostics (`--json`) and shell tab completion (`bash`/`zsh`/`fish`).

---

## Installation

### Linux / macOS (Editable / Standard `pip`)

```bash
git clone https://github.com/Bertan-Y/Sanger-cli.git
cd Sanger-cli
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e .
```

Verify installation:

```bash
sanger-cli --version
sanger-cli --help
```

> Both `sanger-cli` and `sangercli` commands are installed as entry points.

### macOS One-Command Installer (`install_mac.sh`)

For macOS (Apple Silicon M1/M2/M3/M4 and Intel), `install_mac.sh` creates an isolated virtual environment at `$HOME/.local/share/sanger-cli-venv` (avoiding Homebrew/Python PEP 668 `externally-managed-environment` issues) and symlinks `sanger-cli` and `sangercli` into `$HOME/.local/bin`:

```bash
chmod +x install_mac.sh
./install_mac.sh
source ~/.zshrc
```

### Windows

#### One-Click / PowerShell Installer (`install_windows.bat` / `install_windows.ps1`)

1. Ensure Python 3.9+ is installed from [python.org/downloads/windows](https://www.python.org/downloads/windows/) (check **"Add Python to PATH"** during setup).
2. Double-click **`install_windows.bat`** in the repository root, or run the PowerShell installer directly:

```powershell
git clone https://github.com/Bertan-Y/Sanger-cli.git
cd Sanger-cli
powershell -NoProfile -ExecutionPolicy Bypass -File .\install_windows.ps1
```

The installer creates an isolated virtual environment at `%LOCALAPPDATA%\sanger-cli-venv`, creates `sanger-cli.cmd` and `sangercli.cmd` launchers in `%LOCALAPPDATA%\sanger-cli\bin`, and adds that folder to your User `PATH`. Reopen PowerShell/CMD afterward and run `sanger-cli --help`.

#### Windows (`pip install -e .` in a Virtual Environment)

```powershell
git clone https://github.com/Bertan-Y/Sanger-cli.git
cd Sanger-cli
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e .
```

> **Note:** If PowerShell blocks `Activate.ps1` due to ExecutionPolicy, run `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` first (or use `.venv\Scripts\activate.bat` in Command Prompt / CMD). After installation, verify with `sanger-cli --version`.

### Updating / Upgrading

If you already have `sanger-cli` v2.0+ installed, update in place with:

```bash
sanger-cli update
```

To upgrade cleanly from older releases (e.g. `v1.0.0`) without conflicts:

```bash
pip install --upgrade https://github.com/Bertan-Y/Sanger-cli/archive/refs/heads/main.zip
```

---

## Docker (GitHub Packages)

Runs on Linux and macOS (incl. Apple Silicon) via Docker:

```bash
docker pull ghcr.io/bertan-y/sanger-cli:3.0.0
docker run --rm -v "$PWD":/data ghcr.io/bertan-y/sanger-cli:3.0.0 --help
```

## Quick Start — Interactive Mode

Launch `sanger-cli` without subcommands (or pass a target directory) to open the guided interactive menu, or select the UI mode directly with `--ui`:

```bash
# Default guided menu (Basic mode)
sanger-cli
sanger-cli --ui basic

# Launch directly in Complex TUI mode (live chromatogram + 96-well plate inspector)
sanger-cli --ui complex /path/to/samples
```

```text
  1  Quality Control (QC)  — .ab1 / .fastq (folder, multi, single file)
  H  Quick QC              — Analyze entire folder with one key
  2  Base Recall           — Multi-select + interactive parameters (base_recall/)
  3  Convert Format        — .ab1 -> fasta/ | fastq/, .fasta -> fastq/
  4  BLAST                 — Top 10 species + read quality (.xlsx)
  5  QC & Folder Settings  — QC thresholds and working directory
  6  Settings              — Language and custom BLAST databases
  7  Folder Explorer (List Contents / Change Directory)
  8  F+R Consensus Assemble  — Merge forward/reverse reads (assemble)
  9  Variant Calling         — SNP/InDel calling vs reference FASTA (variant)
 10  HTML/SVG Report         — 96-well plate + chromatogram report (report)
  ?  Help                  — Command-line and usage summary
  0  Exit
  Shortcuts : ls/dir (list) | .. (parent) | cd <path> (change directory)
```

---

## CLI Subcommands & Examples

All subcommands also accept the global `--lang {tr,en}` flag to override the interface and report language per invocation.

### 1. Quality Control (`qc`)

```bash
# Analyze all .ab1 and .fastq/.fq files in a directory with default thresholds
sanger-cli --lang en qc -d ./samples

# Custom thresholds (Min Length, Mean QV, Q20%, CRL20)
sanger-cli qc -d ./samples --min-len 300 --min-qv 25 --min-q20 60 --min-crl 200

# Analyze specific files without writing .txt report files to disk
sanger-cli qc sample1.ab1 sample2.fastq --no-txt
```

### 2. Base Re-calling (`recall`)

```bash
# Rescue low-quality region after the last called base (default mode)
sanger-cli recall sample_E12.ab1

# Full-trace re-calling with tuned curvature weight and custom output folder
sanger-cli recall sample_E12.ab1 sample_B12.ab1 \
  --mode full_trace --curv-weight 2.0 --spacing 11.5 --min-amp 25 -o ./recalled

# Mixed-peak (heterozygous IUPAC) detection with trace smoothing and baseline subtraction
sanger-cli recall sample_E12.ab1 --mixed-peak-ratio 0.35 --smooth --baseline-subtract
```

### 3. Format Conversion (`convert`)

```bash
# .ab1 -> .fasta with Q>=20 quality trimming
sanger-cli convert ab12fasta -d ./samples --min-q 20

# .ab1 -> .fasta with Mott quality trimming and automatic primer/adapter trimming
sanger-cli convert ab12fasta -d ./samples --trim-method mott --trim-primers

# .ab1 -> .fastq for specific files
sanger-cli convert ab12fastq sample1.ab1 sample2.ab1

# .fasta/.fas/.fa/.fna -> .fastq with fixed Phred score (default: 40)
sanger-cli convert fasta2fastq -d ./samples --default-q 35
```

### 4. Multi-Database Parallel BLAST (`blast`)

```bash
# NCBI BLAST (Fungal ITS RefSeq) with 4 parallel workers
sanger-cli --lang en blast -d ./samples \
  --provider ncbi --db its_refseq_fungi --workers 4 --hits 10 -o its_results.xlsx

# BOLD Systems DNA Barcoding (Animal COI)
sanger-cli blast -d ./samples --provider bold --db COX1 -o bold_coi.xlsx

# Local UNITE ITS FASTA or BLAST DB
sanger-cli blast -d ./samples --provider unite --db-path /data/unite_its.fasta -o unite.xlsx

# EzBioCloud 16S rRNA (via API key or local FASTA)
sanger-cli blast -d ./samples --provider ezbiocloud --api-key "$EZBIOCLOUD_API_KEY" -o ezbio.xlsx
```

### 5. F+R Consensus Assembly (`assemble`)

```bash
# Auto-pair and assemble all Forward + Reverse reads in a folder
sanger-cli assemble -d ./samples --min-overlap 20 --min-identity 0.75

# Assemble a specific F+R pair and write consensus outputs to a custom folder
sanger-cli assemble sample_27F.ab1 sample_1492R.ab1 -o ./consensus
```

### 6. Reference Alignment & Variant Calling (`variant`)

```bash
# Align a trace against a reference FASTA and export all report formats (VCF, TSV, JSON)
sanger-cli variant sample.ab1 -r reference.fasta --format all

# Batch variant calling on a folder, exporting VCF files to ./variants
sanger-cli variant -d ./samples -r ref.fasta --format vcf -o ./variants
```

### 7. Interactive Offline HTML/SVG Report (`report`)

```bash
# Generate a self-contained offline 96-well plate + chromatogram HTML/SVG report
sanger-cli report -d ./samples -o sanger_report.html --max-traces 96
```

### 8. Terminal Trace Preview (`trace`)

```bash
# Preview quality-colored bases and DATA 9-12 chromatogram peaks in terminal
sanger-cli trace sample_A01.ab1 --start 120 --width 30
```

### 9. End-to-End Preset Pipeline (`pipeline`)

```bash
# Run full 16S workflow (QC -> recall -> trim -> assemble -> report + manifest.json)
sanger-cli pipeline -d ./samples --preset 16s -o ./results

# Fungal ITS pipeline with local BLAST database and JSON summary
sanger-cli pipeline -d ./samples --preset its --with-blast --db-path /data/unite_its.fasta --json
```

### 10. Dye-Blob, Mixed Template, Vector & Primer Screening (`screen`)

```bash
# Screen folder for dye-blobs, MIXED_TEMPLATE, and vector/primer contamination
sanger-cli screen -d ./samples --primers custom_primers.fasta --vectors vectors.fasta
```

### 11. Heterozygous InDel Deconvolution (`deconvolve`)

```bash
# Separate overlapping alleles caused by heterozygous frameshift InDels
sanger-cli deconvolve sample_het.ab1 -r reference.fasta --ratio 0.30
```

### 12. Plate SampleSheet Rename & Re-sequence List (`plate`)

```bash
# Preview (dry-run) file renaming from a SampleSheet (.csv/.tsv/.xlsx)
sanger-cli plate rename -d ./samples --sheet plate_sheet.csv

# Apply renaming on disk and export failed samples for re-sequencing
sanger-cli plate rename -d ./samples --sheet plate_sheet.csv --apply
sanger-cli plate reseq -d ./samples -o resequence_list.xlsx
```

### 13. Multi-FASTA, BankIt/BOLD & MSA Export (`export`)

```bash
# Auto-orient passing reads, export multi-FASTA + metadata.tsv + BankIt template, and run MSA
sanger-cli export -d ./samples -o ./export_bundle -r reference.fasta --template bankit --msa
```

### 14. System Diagnostics & Shell Completion (`doctor` / `completion`)

```bash
# Check Python, Rust core (sanger-core), external tools (blastn/mafft), and cache health
sanger-cli doctor --json

# Generate shell tab-completion script (bash, zsh, or fish)
sanger-cli completion zsh > ~/.zsh/completions/_sanger-cli
```

### 15. Self-Update (`update`)

```bash
# Check if a newer release is available on GitHub
sanger-cli update --check

# Cleanly update sanger-cli to the latest release without dependency conflicts
sanger-cli update

# Force pure-Python update (skip Rust/maturin native extension build)
sanger-cli update --pure-python
```

---

## Supported BLAST Databases

| Provider ID | Provider Name | Biological Domain | Mode / Notes |
| :--- | :--- | :--- | :--- |
| `ncbi` | **NCBI BLAST** | General Nucleotide, ITS, 16S rRNA | Remote (`nt`, `core_nt`, `its_refseq_fungi`, `16S_ribosomal_rna`; supports `--entrez`) |
| `bold` | **BOLD Systems** | Animal COI, Plant `rbcL`/`matK`, Fungal ITS | Remote (`COX1`, `COX1_SPECIES`, `COX1_SPECIES_PUBLIC`, `ITS`, `RBCL`, `MATK`) |
| `ebi` | **EMBL-EBI (ENA) BLAST** | General Nucleotide – INSDC | Remote (`em_all`, `em_pro`, `em_fun`, `em_pln`, `em_ncr_std`) |
| `ddbj` | **DDBJ BLAST** | General Nucleotide – INSDC Asia Mirror | Remote (`ddbjall`, `16S`) |
| `unite` | **UNITE** | Fungi – ITS | Local (`--db-path` FASTA or `blastn` DB; auto-uses `blastn` if installed, else Python matcher) |
| `silva` | **SILVA** | Bacteria / Archaea / Eukarya – 16S/18S/28S rRNA | Local (`--db-path` FASTA or `blastn` DB) |
| `gtdb` | **GTDB** | Bacteria & Archaea – SSU rRNA | Local (`--db-path` FASTA or `blastn` DB) |
| `ezbiocloud` | **EzBioCloud** | Bacteria & Archaea – 16S rRNA | Remote REST API (`--api-key` / `EZBIOCLOUD_API_KEY`) or Local FASTA (`--db-path`) |
| *Custom* | **User-Defined DBs** | Any custom reference set | Added via `Settings → Add New BLAST Database` (local FASTA/BLAST DB or remote REST URL) |

---

## Configuration & Environment Variables

Persistent user settings (language, custom BLAST databases, saved local DB paths, API keys, and BLAST contact email) are stored in:

```text
# Linux / macOS:
~/.config/sanger-cli/config.json

# Windows:
%APPDATA%\sanger-cli\config.json
```

*(Respects `SANGER_CLI_CONFIG_DIR` or `XDG_CONFIG_HOME` when set; falls back to `%USERPROFILE%\.config\sanger-cli\config.json` if `APPDATA` is unset.)*

| Environment Variable | Purpose |
| :--- | :--- |
| `SANGER_CLI_LANG` | Override UI and output language (`tr` or `en`). |
| `SANGER_CLI_EMAIL` | Contact email sent to remote BLAST services (e.g., EMBL-EBI / NCBI). |
| `EZBIOCLOUD_API_KEY` | API key for EzBioCloud 16S rRNA identification queries. |
| `SANGER_CLI_CONFIG_DIR` | Custom directory for storing `config.json` (useful in CI or isolated runs). |
| `SANGER_CLI_DB_<PROVIDER>` | Local FASTA or BLAST DB path for a specific provider (e.g., `SANGER_CLI_DB_UNITE`, `SANGER_CLI_DB_SILVA`). |

---

## AI / LLM & MCP Integration

`sanger-cli` is designed for safe, non-interactive use by AI agents and MCP clients via structured **Envelope v1 JSON** output, self-discovery, dry-run planning, and ready-made onboarding templates (`llms.txt`, `AGENTS.md`, `SKILL.md`, Cursor rules).

### Core Agent Commands

```bash
# 1. Read-only folder/file discovery (F+R pairing, quick QC summary, next steps)
sanger-cli inspect ./samples --json --no-input

# 2. Introspect subcommands, flags, presets, and providers as JSON schemas
sanger-cli describe --json --no-input
sanger-cli describe blast --json --no-input

# 3. Preview long network calls or file-writing steps before executing
sanger-cli blast -d ./samples --db its_refseq_fungi --dry-run --json --no-input
sanger-cli convert ab12fasta -d ./samples --dry-run --json --no-input

# 4. Run non-interactively with Envelope v1 JSON output
sanger-cli qc -d ./samples --json --no-input
```

### MCP Server

Install the optional MCP dependency and inspect the client configuration snippet:

```bash
pip install "sanger-cli[mcp]"
sanger-cli mcp --list-tools --json
sanger-cli mcp --config-snippet --json
```

### Agent Onboarding (`init-agent`)

Generate ready-to-use instruction files and anti-hallucination rules for your preferred AI environment (existing files are preserved unless `--force` is passed):

```bash
sanger-cli init-agent --target cursor --out-dir . --json
sanger-cli init-agent --target claude --out-dir . --json
sanger-cli init-agent --target antigravity --out-dir . --json
sanger-cli init-agent --target generic --out-dir . --json
```

See [llms.txt](llms.txt) in the repository root for the compact LLM decision tree and anti-hallucination rules.

---

## Testing & Development

Install in editable mode and run the test suite with `pytest`:

```bash
pip install -e .
pip install pytest
python3 -m pytest -v
```

Contributions are welcome! Please read [CONTRIBUTING.md](CONTRIBUTING.md) before opening a pull request.

---

## Development & AI Acknowledgment

The concept, architecture, domain requirements, and full direction of `sanger-cli` were crafted and validated by the author through **AI-assisted development (*vibe coding*)**. Every bioinformatics workflow, terminal UI interaction, and edge case was iteratively designed, tested, and verified in collaboration with AI coding assistants.

---

## License

Released under the [MIT License](LICENSE).

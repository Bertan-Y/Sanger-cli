"""Read-only pre-flight inspection command for folders and sequence files."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

from ._backend import get_core_module
from .assemble import pair_reads
from .qc import QCThresholds, evaluate_sample

_AB1_EXTS = {".ab1"}
_FASTQ_EXTS = {".fastq", ".fq"}
_FASTA_EXTS = {".fasta", ".fa", ".fas", ".fna"}
_SHEET_EXTS = {".csv", ".tsv", ".xlsx"}
_SEQ_EXTS = _AB1_EXTS | _FASTQ_EXTS | _FASTA_EXTS


def _summarize_files_python(seq_files: List[Path]) -> List[Dict[str, Any]]:
    th = QCThresholds()
    out: List[Dict[str, Any]] = []
    for p in seq_files:
        ext = p.suffix.lower()
        if ext in _AB1_EXTS or ext in _FASTQ_EXTS:
            try:
                qc = evaluate_sample(p, thresholds=th)
                out.append(
                    {
                        "path": str(p),
                        "filename": p.name,
                        "kind": "ab1" if ext in _AB1_EXTS else "fastq",
                        "length": qc.length,
                        "mean_qv": round(qc.mean_qv, 2),
                        "q20_pct": round(qc.q20_pct, 2),
                        "crl20": int(qc.crl20),
                        "clean_peak_pct": qc.clean_peak_pct,
                        "mixed_peak_count": 0,
                        "mixed_template_suspect": False,
                        "mixed_fraction": 0.0,
                        "dye_blob_suspect": False,
                        "qc_status": "PASS" if qc.passed else "FAIL",
                        "error": None,
                    }
                )
            except Exception as exc:
                out.append(
                    {
                        "path": str(p),
                        "filename": p.name,
                        "kind": "ab1" if ext in _AB1_EXTS else "fastq",
                        "length": 0,
                        "mean_qv": None,
                        "q20_pct": None,
                        "crl20": None,
                        "clean_peak_pct": None,
                        "mixed_peak_count": 0,
                        "mixed_template_suspect": False,
                        "mixed_fraction": 0.0,
                        "dye_blob_suspect": False,
                        "qc_status": "ERROR",
                        "error": str(exc),
                    }
                )
        elif ext in _FASTA_EXTS:
            try:
                text = p.read_text(encoding="utf-8", errors="replace")
                length = sum(len(line.strip()) for line in text.splitlines() if line.strip() and not line.startswith(">"))
                out.append(
                    {
                        "path": str(p),
                        "filename": p.name,
                        "kind": "fasta",
                        "length": length,
                        "mean_qv": None,
                        "q20_pct": None,
                        "crl20": None,
                        "clean_peak_pct": None,
                        "mixed_peak_count": 0,
                        "mixed_template_suspect": False,
                        "mixed_fraction": 0.0,
                        "dye_blob_suspect": False,
                        "qc_status": "N/A",
                        "error": None,
                    }
                )
            except Exception as exc:
                out.append(
                    {
                        "path": str(p),
                        "filename": p.name,
                        "kind": "fasta",
                        "length": 0,
                        "mean_qv": None,
                        "q20_pct": None,
                        "crl20": None,
                        "clean_peak_pct": None,
                        "mixed_peak_count": 0,
                        "mixed_template_suspect": False,
                        "mixed_fraction": 0.0,
                        "dye_blob_suspect": False,
                        "qc_status": "ERROR",
                        "error": str(exc),
                    }
                )
    return out


def inspect_path(target_path: Union[str, Path], *, max_files: int = 500) -> Dict[str, Any]:
    """Perform read-only pre-flight discovery on a directory or single file."""
    target = Path(target_path).expanduser().resolve()
    if not target.exists():
        raise FileNotFoundError(f"Path not found: {target}")

    if target.is_file():
        all_files = [target]
    else:
        all_files = sorted(p for p in target.iterdir() if p.is_file())

    truncated = len(all_files) > max_files
    scanned_files = all_files[:max_files]

    ab1_files = [p for p in scanned_files if p.suffix.lower() in _AB1_EXTS]
    fastq_files = [p for p in scanned_files if p.suffix.lower() in _FASTQ_EXTS]
    fasta_files = [p for p in scanned_files if p.suffix.lower() in _FASTA_EXTS]
    sheet_files = [p for p in scanned_files if p.suffix.lower() in _SHEET_EXTS]
    seq_files = [p for p in scanned_files if p.suffix.lower() in _SEQ_EXTS]

    # Pair discovery for F+R reads
    fr_pairs: List[Tuple[str, Path, Path]] = []
    if len(seq_files) >= 2:
        try:
            fr_pairs = list(pair_reads(seq_files))
        except Exception:
            fr_pairs = []

    # Fast per-file QC/trace summary (Rust rayon parallel when active)
    file_summaries: List[Dict[str, Any]] = []
    if seq_files:
        core = get_core_module()
        if core is not None and hasattr(core, "inspect_files_py"):
            file_summaries = list(core.inspect_files_py([str(p) for p in seq_files]))
        else:
            file_summaries = _summarize_files_python(seq_files)

    qc_rows = [r for r in file_summaries if r.get("kind") in ("ab1", "fastq") and r.get("qc_status") != "ERROR"]
    pass_count = sum(1 for r in qc_rows if r.get("qc_status") == "PASS")
    fail_count = sum(1 for r in qc_rows if r.get("qc_status") == "FAIL")
    error_count = sum(1 for r in file_summaries if r.get("qc_status") == "ERROR")

    qvs = [float(r["mean_qv"]) for r in qc_rows if r.get("mean_qv") is not None]
    q20s = [float(r["q20_pct"]) for r in qc_rows if r.get("q20_pct") is not None]
    crls = [int(r["crl20"]) for r in qc_rows if r.get("crl20") is not None]

    mean_qv = round(sum(qvs) / len(qvs), 2) if qvs else None
    mean_q20_pct = round(sum(q20s) / len(q20s), 2) if q20s else None
    mean_crl20 = round(sum(crls) / len(crls), 2) if crls else None

    dye_blob_suspects = [r["filename"] for r in file_summaries if r.get("dye_blob_suspect")]
    mixed_template_suspects = [r["filename"] for r in file_summaries if r.get("mixed_template_suspect")]

    uncertainty_flags: List[str] = []
    suggested_next_commands: List[str] = []
    target_arg = str(target)

    if not seq_files:
        uncertainty_flags.append("NO_SUPPORTED_FILES")
    else:
        if truncated:
            uncertainty_flags.append("FILE_LIST_TRUNCATED")
        if mixed_template_suspects:
            uncertainty_flags.append("MIXED_TEMPLATE_SUSPECT")
        if dye_blob_suspects:
            uncertainty_flags.append("DYE_BLOB_SUSPECT")
        if len(seq_files) >= 2 and len(fr_pairs) == 0:
            uncertainty_flags.append("NO_FR_PAIRS_FOUND")
        if qc_rows and (pass_count / len(qc_rows)) < 0.5:
            uncertainty_flags.append("LOW_PASS_RATE")
        if error_count > 0:
            uncertainty_flags.append("CORRUPT_OR_UNREADABLE_FILES")

        if ab1_files or fastq_files:
            suggested_next_commands.append(f"sanger-cli qc -d {target_arg} --json")
        if fr_pairs:
            suggested_next_commands.append(f"sanger-cli assemble -d {target_arg} --json")
        if mixed_template_suspects and ab1_files:
            first_mixed = next(
                (r["path"] for r in file_summaries if r.get("mixed_template_suspect")),
                str(ab1_files[0]),
            )
            suggested_next_commands.append(f"sanger-cli deconvolve {first_mixed} --json")
        if dye_blob_suspects or mixed_template_suspects:
            suggested_next_commands.append(f"sanger-cli screen -d {target_arg} --json")
        if ab1_files:
            suggested_next_commands.append(f"sanger-cli pipeline -d {target_arg} --preset 16s --json")

    counts = {
        "total_scanned": len(scanned_files),
        "ab1": len(ab1_files),
        "fastq": len(fastq_files),
        "fasta": len(fasta_files),
        "samplesheet_candidates": len(sheet_files),
        "fr_pairs": len(fr_pairs),
        "truncated": truncated,
    }
    qc_summary = {
        "evaluated": len(qc_rows),
        "pass": pass_count,
        "fail": fail_count,
        "error": error_count,
        "mean_qv": mean_qv,
        "mean_q20_pct": mean_q20_pct,
        "mean_crl20": mean_crl20,
        "dye_blob_suspects": dye_blob_suspects,
        "mixed_template_suspects": mixed_template_suspects,
    }

    return {
        "target": target_arg,
        "is_dir": target.is_dir(),
        "counts": counts,
        "qc_summary": qc_summary,
        "fr_pairs": [
            {"sample": sample, "forward": fwd.name, "reverse": rev.name}
            for sample, fwd, rev in fr_pairs
        ],
        "samplesheet_candidates": [p.name for p in sheet_files],
        "files": file_summaries[:50],
        "uncertainty_flags": uncertainty_flags,
        "suggested_next_commands": suggested_next_commands,
    }


def format_inspect_text(info: Dict[str, Any]) -> str:
    """Format inspect_path() result into a clean human-readable report."""
    c = info["counts"]
    q = info["qc_summary"]
    lines: List[str] = [
        f"sanger-cli inspect  ({info['target']})",
        "─" * 52,
        f"  AB1 / FASTQ / FASTA : {c['ab1']} / {c['fastq']} / {c['fasta']}",
        f"  SampleSheet cands.  : {c['samplesheet_candidates']}",
        f"  F+R read pairs      : {c['fr_pairs']}",
    ]
    if q["evaluated"] > 0:
        lines.append(
            f"  QC (PASS / FAIL)    : {q['pass']} / {q['fail']}  "
            f"(mean QV={q['mean_qv']}, Q20={q['mean_q20_pct']}%, CRL20={q['mean_crl20']})"
        )
    if q["dye_blob_suspects"]:
        lines.append(f"  Dye-blob suspects   : {len(q['dye_blob_suspects'])}")
    if q["mixed_template_suspects"]:
        lines.append(f"  Mixed-template susp.: {len(q['mixed_template_suspects'])}")
    if info["uncertainty_flags"]:
        lines.append(f"  Flags               : {', '.join(info['uncertainty_flags'])}")
    if info["suggested_next_commands"]:
        lines.append("")
        lines.append("  Suggested next commands:")
        for cmd in info["suggested_next_commands"]:
            lines.append(f"    {cmd}")
    return "\n".join(lines)

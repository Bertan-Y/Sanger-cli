"""Built-in optional MCP (Model Context Protocol) server for sanger-cli."""

from __future__ import annotations

import importlib.util
import inspect
import json
import sys
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

from .ab1_io import read_ab1
from .agent_io import (
    EXIT_ERROR,
    EXIT_NOT_FOUND,
    EXIT_OK,
    EXIT_USAGE,
    make_envelope,
    make_error,
)
from .assemble import assemble_pair, batch_assemble, pair_reads
from .blast_excel import run_blast_batch
from .deconvolve import deconvolve_ab1
from .describe import describe_cli, describe_presets, describe_providers
from .doctor import collect_diagnostics
from .export_pkg import export_multifasta_bundle
from .inspect_cmd import inspect_path
from .pipeline import PIPELINE_PRESETS, run_pipeline
from .provenance import collect_artifacts
from .qc import QCThresholds, analyze_directory, analyze_files
from .recall import RecallParams, batch_recall_ab1, recall_ab1
from .screen import DEFAULT_VECTOR_SEEDS, screen_file
from .variant import (
    annotate_cds_variants,
    call_variants_from_file,
    export_variants_tsv,
    export_variants_vcf,
    parse_cds_spec,
)

_SEQ_EXTS = {".ab1", ".fastq", ".fq", ".fasta", ".fa", ".fas", ".fna"}
_QC_EXTS = {".ab1", ".fastq", ".fq"}


def _resolve_existing_path(raw_path: str) -> Path:
    p = Path(raw_path).expanduser().resolve()
    if not p.exists():
        raise FileNotFoundError(f"Path not found: {p}")
    return p


def _list_seq_files(target: Path, exts: set[str] = _SEQ_EXTS) -> List[Path]:
    if target.is_file():
        return [target] if target.suffix.lower() in exts else []
    return sorted(p for p in target.iterdir() if p.is_file() and p.suffix.lower() in exts)


def _read_sequence_for_blast(p: Path) -> Tuple[str, str]:
    ext = p.suffix.lower()
    if ext == ".ab1":
        rec = read_ab1(p)
        return (rec.sample_id or p.stem, rec.sequence.upper())
    if ext in (".fastq", ".fq"):
        lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
        if len(lines) >= 2:
            return (p.stem, lines[1].strip().upper())
        return (p.stem, "")
    # FASTA
    lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
    seq = "".join(ln.strip() for ln in lines if ln.strip() and not ln.startswith(">"))
    return (p.stem, seq.upper())


# ---------------------------------------------------------------------------
# Tool handlers (each returns an Envelope v1 dict)
# ---------------------------------------------------------------------------


def _handle_describe(command: Optional[str] = None) -> Dict[str, Any]:
    try:
        cli_data = describe_cli(command)
    except KeyError as exc:
        return make_envelope(
            "sanger_describe",
            ok=False,
            exit_code=EXIT_USAGE,
            errors=[make_error("UNKNOWN_COMMAND", str(exc).strip("'\""))],
            command_executed=f"mcp:sanger_describe(command={command!r})",
        )
    data: Dict[str, Any] = {
        "commands": cli_data["commands"],
    }
    if command is None:
        data["presets"] = describe_presets()
        data["providers"] = describe_providers()
    summary = {
        "commands": len(data["commands"]),
        "presets": len(data.get("presets", [])),
        "providers": len(data.get("providers", [])),
    }
    return make_envelope(
        "sanger_describe",
        ok=True,
        exit_code=EXIT_OK,
        summary=summary,
        data=data,
        command_executed=f"mcp:sanger_describe(command={command!r})",
    )


def _handle_doctor(check_network: bool = False) -> Dict[str, Any]:
    info = collect_diagnostics(check_network=bool(check_network))
    return make_envelope(
        "sanger_doctor",
        ok=True,
        exit_code=EXIT_OK,
        summary={
            "version": info["version"],
            "backend": info["backend"],
            "mcp_available": info["mcp_available"],
            "local_db_exists": info["local_db_exists"],
        },
        data=info,
        command_executed=f"mcp:sanger_doctor(check_network={bool(check_network)!r})",
    )


def _handle_inspect_dir(path: str, max_files: int = 500) -> Dict[str, Any]:
    info = inspect_path(path, max_files=max(1, int(max_files)))
    return make_envelope(
        "sanger_inspect_dir",
        ok=True,
        exit_code=EXIT_OK,
        summary={
            "target": info["target"],
            **info["counts"],
            "qc_pass": info["qc_summary"]["pass"],
            "qc_fail": info["qc_summary"]["fail"],
        },
        data=info,
        uncertainty_flags=info["uncertainty_flags"],
        suggested_next_commands=info["suggested_next_commands"],
        command_executed=f"mcp:sanger_inspect_dir(path={path!r}, max_files={int(max_files)})",
    )


def _handle_qc(
    path: str,
    min_len: int = 200,
    min_qv: float = 20.0,
    min_q20: float = 70.0,
    min_crl: int = 150,
) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    th = QCThresholds(
        min_len=int(min_len),
        min_mean_qv=float(min_qv),
        min_q20_pct=float(min_q20),
        min_crl20=int(min_crl),
    )
    if target.is_file():
        results, reports = analyze_files([target], thresholds=th, out_dir=target.parent, write_txt=False)
    else:
        results, reports = analyze_directory(
            target, thresholds=th, write_reports=True, include_fastq=True
        )
    passed = sum(1 for r in results if r.passed)
    failed = len(results) - passed
    rows = [
        {
            "filename": r.filename,
            "path": str(r.path),
            "length": r.length,
            "mean_qv": round(r.mean_qv, 2),
            "q20_pct": round(r.q20_pct, 2),
            "crl20": int(r.crl20),
            "clean_peak_pct": round(r.clean_peak_pct, 2) if r.clean_peak_pct is not None else None,
            "passed": bool(r.passed),
            "fail_reasons": list(r.fail_reasons),
        }
        for r in results
    ]
    artifacts = collect_artifacts(list(reports)) if reports else []
    uncertainty_flags = ["NO_SUPPORTED_FILES"] if not results else (["LOW_PASS_RATE"] if (passed / len(results)) < 0.5 else [])
    return make_envelope(
        "sanger_qc",
        ok=True,
        exit_code=EXIT_OK,
        summary={
            "target": str(target),
            "total": len(results),
            "passed": passed,
            "failed": failed,
        },
        data={"samples": rows},
        uncertainty_flags=uncertainty_flags,
        artifacts=artifacts,
        command_executed=f"mcp:sanger_qc(path={path!r})",
    )


def _handle_recall(
    path: str,
    mode: str = "after_last_called",
    smooth: bool = False,
    baseline_subtract: bool = False,
    mixed_peak_ratio: float = 0.0,
    dry_run: bool = False,
) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    ab1_files = _list_seq_files(target, {".ab1"})
    if not ab1_files:
        return make_envelope(
            "sanger_recall",
            ok=False,
            exit_code=EXIT_NOT_FOUND,
            errors=[make_error("NO_AB1_FILES", f"No .ab1 files found at: {target}")],
            command_executed=f"mcp:sanger_recall(path={path!r})",
        )
    if dry_run:
        return make_envelope(
            "sanger_recall",
            ok=True,
            exit_code=EXIT_OK,
            summary={
                "dry_run": True,
                "target": str(target),
                "file_count": len(ab1_files),
                "mode": mode,
                "smooth": bool(smooth),
                "baseline_subtract": bool(baseline_subtract),
                "mixed_peak_ratio": float(mixed_peak_ratio),
            },
            data={"files": [p.name for p in ab1_files]},
            command_executed=f"mcp:sanger_recall(path={path!r}, dry_run=True)",
        )
    params = RecallParams(
        start_mode=mode,
        smooth=bool(smooth),
        baseline_subtract=bool(baseline_subtract),
        mixed_peak_ratio=float(mixed_peak_ratio),
    )
    out_dir = (target.parent if target.is_file() else target) / "base_recall"
    if target.is_file():
        recalled = [recall_ab1(target, params=params, out_dir=out_dir)]
    else:
        recalled = batch_recall_ab1(ab1_files, params=params, out_dir=out_dir)

    rows = [
        {
            "source": str(r.source_path),
            "recalled_ab1": str(r.recalled_ab1),
            "recalled_fasta": str(r.recalled_fasta),
            "recalled_fastq": str(r.recalled_fastq),
            "original_len": r.original_len,
            "recalled_len": r.recalled_len,
            "rescued_len": r.rescued_len,
            "estimated_spacing": round(r.estimated_spacing, 3),
            "mixed_peak_count": r.mixed_peak_count,
        }
        for r in recalled
    ]
    out_paths = [r.recalled_fasta for r in recalled if r.recalled_fasta.exists()]
    return make_envelope(
        "sanger_recall",
        ok=True,
        exit_code=EXIT_OK,
        summary={"recalled_count": len(recalled), "out_dir": str(out_dir)},
        data={"results": rows},
        artifacts=collect_artifacts(out_paths) if out_paths else [],
        command_executed=f"mcp:sanger_recall(path={path!r})",
    )


def _handle_assemble(
    path: str,
    min_overlap: int = 20,
    min_identity: float = 0.85,
    dry_run: bool = False,
) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    seq_files = _list_seq_files(target)
    pairs = pair_reads(seq_files) if len(seq_files) >= 2 else []
    if dry_run:
        return make_envelope(
            "sanger_assemble",
            ok=True,
            exit_code=EXIT_OK,
            summary={
                "dry_run": True,
                "target": str(target),
                "pair_count": len(pairs),
                "min_overlap": int(min_overlap),
                "min_identity": float(min_identity),
            },
            data={
                "pairs": [
                    {"sample": s, "forward": f.name, "reverse": r.name} for s, f, r in pairs
                ]
            },
            uncertainty_flags=["NO_FR_PAIRS_FOUND"] if not pairs else [],
            command_executed=f"mcp:sanger_assemble(path={path!r}, dry_run=True)",
        )
    if not pairs:
        return make_envelope(
            "sanger_assemble",
            ok=True,
            exit_code=EXIT_OK,
            summary={"assembled_count": 0, "target": str(target)},
            data={"results": []},
            uncertainty_flags=["NO_FR_PAIRS_FOUND"],
            command_executed=f"mcp:sanger_assemble(path={path!r})",
        )
    out_dir = target / "consensus" if target.is_dir() else target.parent / "consensus"
    if target.is_dir():
        asm_results = batch_assemble(
            target,
            out_dir=out_dir,
            min_overlap=int(min_overlap),
            min_identity=float(min_identity),
        )
    else:
        asm_results = [
            assemble_pair(
                s,
                f,
                r,
                out_dir=out_dir,
                min_overlap=int(min_overlap),
                min_identity=float(min_identity),
            )
            for s, f, r in pairs
        ]
    rows = [
        {
            "sample": r.sample,
            "consensus_len": len(r.consensus_seq),
            "overlap_len": r.overlap_len,
            "identity": round(r.identity, 4),
            "mismatches": r.mismatches,
            "conflicts": r.conflicts,
            "fasta_path": str(r.fasta_path) if r.fasta_path else None,
        }
        for r in asm_results
    ]
    return make_envelope(
        "sanger_assemble",
        ok=True,
        exit_code=EXIT_OK,
        summary={"assembled_count": len(rows), "out_dir": str(out_dir)},
        data={"results": rows},
        command_executed=f"mcp:sanger_assemble(path={path!r})",
    )


def _handle_variant(
    path: str,
    ref_fasta: str,
    cds: Optional[str] = None,
    out_format: str = "tsv",
    dry_run: bool = False,
) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    ref_path = _resolve_existing_path(ref_fasta)
    seq_files = _list_seq_files(target)
    if dry_run:
        return make_envelope(
            "sanger_variant",
            ok=True,
            exit_code=EXIT_OK,
            summary={
                "dry_run": True,
                "target": str(target),
                "ref_fasta": str(ref_path),
                "file_count": len(seq_files),
                "cds": cds,
                "out_format": out_format,
            },
            data={"files": [p.name for p in seq_files]},
            command_executed=f"mcp:sanger_variant(path={path!r}, ref_fasta={ref_fasta!r}, dry_run=True)",
        )
    all_variants: List[Dict[str, Any]] = []
    variant_objs = []
    for p in seq_files:
        calls = call_variants_from_file(p, ref_path)
        variant_objs.extend(calls)
        for v in calls:
            all_variants.append(
                {
                    "sample": v.sample,
                    "ref_pos": v.ref_pos,
                    "ref_base": v.ref_base,
                    "alt_base": v.alt_base,
                    "var_type": v.var_type,
                    "zygosity": v.zygosity,
                    "qv": v.qv,
                    "peak_ratio": round(v.peak_ratio, 3) if v.peak_ratio is not None else None,
                    "hgvs": v.hgvs,
                }
            )
    annotations: List[Dict[str, Any]] = []
    if cds:
        from .ab1_io import parse_fasta

        cds_start, cds_end, strand = parse_cds_spec(cds)
        ref_recs = parse_fasta(ref_path.read_text(encoding="utf-8", errors="replace"))
        if ref_recs and variant_objs:
            ann = annotate_cds_variants(variant_objs, ref_recs[0][2], cds_start, cds_end, strand=strand)
            for a in ann:
                annotations.append(
                    {
                        "sample": a.variant.sample,
                        "ref_pos": a.variant.ref_pos,
                        "codon_pos": a.codon_pos,
                        "ref_aa": a.ref_aa,
                        "alt_aa": a.alt_aa,
                        "consequence": a.consequence,
                    }
                )
    out_dir = target if target.is_dir() else target.parent
    artifacts = []
    fmt = (out_format or "tsv").lower()
    if variant_objs and fmt in ("tsv", "vcf"):
        out_file = out_dir / f"variants.{fmt}"
        if fmt == "tsv":
            export_variants_tsv(variant_objs, out_file)
        else:
            export_variants_vcf(variant_objs, out_file)
        artifacts = collect_artifacts([out_file])
    return make_envelope(
        "sanger_variant",
        ok=True,
        exit_code=EXIT_OK,
        summary={
            "target": str(target),
            "ref_fasta": str(ref_path),
            "files_checked": len(seq_files),
            "variant_count": len(all_variants),
            "out_format": fmt,
        },
        data={"variants": all_variants, "cds_annotations": annotations},
        artifacts=artifacts,
        command_executed=f"mcp:sanger_variant(path={path!r}, ref_fasta={ref_fasta!r})",
    )


def _handle_screen(path: str) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    seq_files = _list_seq_files(target)
    results = [screen_file(p, vectors=DEFAULT_VECTOR_SEEDS) for p in seq_files]
    rows = [
        {
            "filename": r.filename,
            "length": r.length,
            "dye_blobs": r.dye_blobs,
            "mixed_template": r.mixed_template,
            "mixed_fraction": r.mixed_fraction,
            "vector_hits": r.vector_hits,
            "primer_hits": r.primer_hits,
            "flags": r.flags,
        }
        for r in results
    ]
    flags: List[str] = []
    if any(r.dye_blobs for r in results):
        flags.append("DYE_BLOB_SUSPECT")
    if any(r.mixed_template for r in results):
        flags.append("MIXED_TEMPLATE_SUSPECT")
    if any(r.vector_hits for r in results):
        flags.append("VECTOR_HIT")
    return make_envelope(
        "sanger_screen",
        ok=True,
        exit_code=EXIT_OK,
        summary={"target": str(target), "files_screened": len(rows)},
        data={"results": rows},
        uncertainty_flags=flags,
        command_executed=f"mcp:sanger_screen(path={path!r})",
    )


def _handle_deconvolve(
    file_path: str,
    ref_fasta: Optional[str] = None,
    ratio: float = 0.25,
) -> Dict[str, Any]:
    target = _resolve_existing_path(file_path)
    ref_path = _resolve_existing_path(ref_fasta) if ref_fasta else None
    res = deconvolve_ab1(target, ref_fasta=ref_path, ratio_threshold=float(ratio))
    data = {
        "filename": res.filename,
        "has_frameshift": res.has_frameshift,
        "shift_pos": res.shift_pos,
        "mixed_peak_count": res.mixed_peak_count,
        "mixed_peak_fraction": res.mixed_peak_fraction,
        "estimated_indel_size": res.estimated_indel_size,
        "primary_seq": res.primary_seq,
        "secondary_seq": res.secondary_seq,
        "allele_1": res.allele_1,
        "allele_2": res.allele_2,
    }
    return make_envelope(
        "sanger_deconvolve",
        ok=True,
        exit_code=EXIT_OK,
        summary={
            "file": str(target),
            "has_frameshift": res.has_frameshift,
            "shift_pos": res.shift_pos,
            "mixed_peak_count": res.mixed_peak_count,
            "estimated_indel_size": res.estimated_indel_size,
        },
        data=data,
        uncertainty_flags=["MIXED_TEMPLATE_SUSPECT"] if res.has_frameshift else [],
        command_executed=f"mcp:sanger_deconvolve(file_path={file_path!r}, ratio={float(ratio)})",
    )


def _handle_blast(
    path: str,
    provider: str = "ncbi",
    db: str = "16S_ribosomal_rna",
    db_path: Optional[str] = None,
    hits: int = 5,
    dry_run: bool = False,
) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    seq_files = _list_seq_files(target)
    samples = []
    for p in seq_files:
        name, seq = _read_sequence_for_blast(p)
        if seq:
            samples.append((name, seq))
    out_dir = target if target.is_dir() else target.parent
    out_xlsx = out_dir / "blast_results.xlsx"

    if dry_run:
        summary = {
            "dry_run": True,
            "target": str(target),
            "sample_count": len(samples),
            "provider": provider,
            "database": db,
            "db_path": db_path,
            "hits": int(hits),
            "out_xlsx": str(out_xlsx),
        }
        return make_envelope(
            "sanger_blast",
            ok=True,
            exit_code=EXIT_OK,
            summary=summary,
            data={"samples": [s[0] for s in samples], **summary},
            command_executed=f"mcp:sanger_blast(path={path!r}, provider={provider!r}, dry_run=True)",
        )
    if not samples:
        return make_envelope(
            "sanger_blast",
            ok=False,
            exit_code=EXIT_NOT_FOUND,
            errors=[make_error("NO_SAMPLES", f"No queryable sequences found at: {target}")],
            command_executed=f"mcp:sanger_blast(path={path!r})",
        )
    res_list, saved_path = run_blast_batch(
        samples,
        out_xlsx=out_xlsx,
        database=db,
        hitlist_size=int(hits),
        provider=provider,
        db_path=db_path,
    )
    rows = []
    for r in res_list:
        top_hit = r.hits[0] if getattr(r, "hits", None) else None
        rows.append(
            {
                "sample": r.sample_name,
                "hit_count": len(getattr(r, "hits", [])),
                "top_title": getattr(top_hit, "title", None) if top_hit else None,
                "top_identity": getattr(top_hit, "identity_pct", None) if top_hit else None,
                "error": getattr(r, "error", None),
            }
        )
    artifacts = collect_artifacts([saved_path]) if saved_path and Path(saved_path).exists() else []
    return make_envelope(
        "sanger_blast",
        ok=True,
        exit_code=EXIT_OK,
        summary={
            "sample_count": len(samples),
            "provider": provider,
            "database": db,
            "out_xlsx": str(saved_path),
        },
        data={"results": rows},
        artifacts=artifacts,
        command_executed=f"mcp:sanger_blast(path={path!r}, provider={provider!r})",
    )


def _handle_pipeline(
    path: str,
    preset: str = "16s",
    with_blast: bool = False,
    db_path: Optional[str] = None,
    dry_run: bool = False,
) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    if preset not in PIPELINE_PRESETS:
        return make_envelope(
            "sanger_pipeline",
            ok=False,
            exit_code=EXIT_USAGE,
            errors=[
                make_error(
                    "INVALID_PRESET",
                    f"Unknown preset {preset!r}. Expected one of: {', '.join(sorted(PIPELINE_PRESETS))}",
                )
            ],
            command_executed=f"mcp:sanger_pipeline(path={path!r}, preset={preset!r})",
        )
    if dry_run:
        seq_files = _list_seq_files(target)
        cfg = PIPELINE_PRESETS[preset]
        summary = {
            "dry_run": True,
            "target": str(target),
            "preset": preset,
            "file_count": len(seq_files),
            "with_blast": bool(with_blast),
            "blast_provider": cfg.blast_provider,
            "blast_db": cfg.blast_db,
            "db_path": db_path,
        }
        return make_envelope(
            "sanger_pipeline",
            ok=True,
            exit_code=EXIT_OK,
            summary=summary,
            data={"files": [p.name for p in seq_files], **summary},
            command_executed=f"mcp:sanger_pipeline(path={path!r}, preset={preset!r}, dry_run=True)",
        )
    ps = run_pipeline(
        target,
        preset=preset,
        do_blast=bool(with_blast),
        blast_db_path=db_path,
    )
    out_paths = [p for p in (ps.blast_xlsx, ps.report_html, ps.manifest_path) if p and p.exists()]
    return make_envelope(
        "sanger_pipeline",
        ok=len(ps.errors) == 0,
        exit_code=EXIT_OK if not ps.errors else EXIT_ERROR,
        summary=ps.to_dict(),
        data=ps.to_dict(),
        warnings=list(ps.errors),
        artifacts=collect_artifacts(out_paths) if out_paths else [],
        command_executed=f"mcp:sanger_pipeline(path={path!r}, preset={preset!r})",
    )


def _handle_trace(file_path: str, start_base: int = 0, width: int = 80) -> Dict[str, Any]:
    target = _resolve_existing_path(file_path)
    start = max(0, int(start_base))
    win = max(1, int(width))
    if target.suffix.lower() != ".ab1":
        return make_envelope(
            "sanger_trace",
            ok=False,
            exit_code=EXIT_USAGE,
            errors=[make_error("UNSUPPORTED_FILE", f"Expected an .ab1 file, got: {target.name}")],
            command_executed=f"mcp:sanger_trace(file_path={file_path!r})",
        )
    rec = read_ab1(target)
    total = len(rec.sequence)
    end = min(total, start + win)
    bases = rec.sequence[start:end]
    quals = list(rec.qualities[start:end]) if rec.qualities else []
    plocs = list(rec.peak_locations[start:end]) if rec.peak_locations else []
    if plocs:
        t_start = max(0, plocs[0] - 5)
        t_end = plocs[-1] + 6
    else:
        t_start = 0
        t_end = 0
    traces_slice = {
        ch: list(rec.traces.get(ch, [])[t_start:t_end])
        for ch in ("A", "C", "G", "T")
    }
    return make_envelope(
        "sanger_trace",
        ok=True,
        exit_code=EXIT_OK,
        summary={
            "file": str(target),
            "sample_id": rec.sample_id or target.stem,
            "total_bases": total,
            "start_base": start,
            "end_base": end,
            "window_len": len(bases),
        },
        data={
            "filename": target.name,
            "is_ab1": True,
            "bases": bases,
            "qualities": quals,
            "peak_locations": plocs,
            "trace_start": t_start,
            "trace_end": t_end,
            "traces": traces_slice,
        },
        command_executed=f"mcp:sanger_trace(file_path={file_path!r}, start_base={start}, width={win})",
    )


def _handle_export(path: str, template: str = "generic", run_msa: bool = False) -> Dict[str, Any]:
    target = _resolve_existing_path(path)
    src_dir = target if target.is_dir() else target.parent
    out_dir = src_dir / "export_bundle"
    res = export_multifasta_bundle(
        src_dir,
        out_dir,
        template=template,
        run_msa=bool(run_msa),
    )
    out_paths = [
        p
        for p in (res.fasta_path, res.metadata_path, res.template_path, res.msa_path, res.identity_matrix_path)
        if p and Path(p).exists()
    ]
    data = {
        "sample_count": res.sample_count,
        "revcomp_count": res.revcomp_count,
        "fasta_path": str(res.fasta_path),
        "metadata_path": str(res.metadata_path),
        "template_path": str(res.template_path) if res.template_path else None,
        "msa_path": str(res.msa_path) if res.msa_path else None,
        "identity_matrix_path": str(res.identity_matrix_path) if res.identity_matrix_path else None,
    }
    return make_envelope(
        "sanger_export",
        ok=True,
        exit_code=EXIT_OK,
        summary={"sample_count": res.sample_count, "out_dir": str(out_dir), "template": template},
        data=data,
        artifacts=collect_artifacts(out_paths) if out_paths else [],
        command_executed=f"mcp:sanger_export(path={path!r}, template={template!r}, run_msa={bool(run_msa)!r})",
    )


# ---------------------------------------------------------------------------
# Tool registry (13 tools)
# ---------------------------------------------------------------------------

TOOL_SPECS: List[Dict[str, Any]] = [
    {
        "name": "sanger_describe",
        "description": "Discover sanger-cli subcommands, JSON schemas, pipeline presets, and BLAST providers.",
        "input_schema": {
            "type": "object",
            "properties": {
                "command": {"type": ["string", "null"], "description": "Optional subcommand name to inspect.", "default": None},
            },
            "required": [],
            "additionalProperties": False,
        },
        "handler": _handle_describe,
    },
    {
        "name": "sanger_doctor",
        "description": "Collect runtime environment diagnostics (backend, dependencies, external tools, cache, MCP SDK).",
        "input_schema": {
            "type": "object",
            "properties": {
                "check_network": {"type": "boolean", "description": "Probe NCBI BLAST network reachability.", "default": False},
            },
            "required": [],
            "additionalProperties": False,
        },
        "handler": _handle_doctor,
    },
    {
        "name": "sanger_inspect_dir",
        "description": "Read-only pre-flight inspection of a folder or file: file counts, F+R pairs, quick QC summary, flags.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory or file path to inspect."},
                "max_files": {"type": "integer", "description": "Maximum number of files to scan.", "default": 500},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_inspect_dir,
    },
    {
        "name": "sanger_qc",
        "description": "Run quality control (QV, Q20%, CRL20, clean peak %) on .ab1 or .fastq files.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory or file path."},
                "min_len": {"type": "integer", "default": 200},
                "min_qv": {"type": "number", "default": 20.0},
                "min_q20": {"type": "number", "default": 70.0},
                "min_crl": {"type": "integer", "default": 150},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_qc,
    },
    {
        "name": "sanger_recall",
        "description": "Perform trace-based base re-calling on .ab1 chromatogram files.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory or .ab1 file path."},
                "mode": {"type": "string", "enum": ["after_last_called", "full_trace"], "default": "after_last_called"},
                "smooth": {"type": "boolean", "default": False},
                "baseline_subtract": {"type": "boolean", "default": False},
                "mixed_peak_ratio": {"type": "number", "default": 0.0},
                "dry_run": {"type": "boolean", "default": False},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_recall,
    },
    {
        "name": "sanger_assemble",
        "description": "Pair Forward+Reverse reads and assemble consensus sequences.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory containing F+R read pairs."},
                "min_overlap": {"type": "integer", "default": 20},
                "min_identity": {"type": "number", "default": 0.85},
                "dry_run": {"type": "boolean", "default": False},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_assemble,
    },
    {
        "name": "sanger_variant",
        "description": "Call SNPs/InDels against a reference FASTA with optional CDS amino acid annotation.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory or sequence file path."},
                "ref_fasta": {"type": "string", "description": "Reference FASTA file path."},
                "cds": {"type": ["string", "null"], "default": None, "description": "Optional CDS range spec (e.g. 1-300:+)."},
                "out_format": {"type": "string", "enum": ["tsv", "vcf"], "default": "tsv"},
                "dry_run": {"type": "boolean", "default": False},
            },
            "required": ["path", "ref_fasta"],
            "additionalProperties": False,
        },
        "handler": _handle_variant,
    },
    {
        "name": "sanger_screen",
        "description": "Screen sequences for dye blobs, mixed templates, and vector contamination.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory or sequence file path."},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_screen,
    },
    {
        "name": "sanger_deconvolve",
        "description": "Deconvolve heterozygous InDel/frameshift double peaks in an .ab1 chromatogram.",
        "input_schema": {
            "type": "object",
            "properties": {
                "file_path": {"type": "string", "description": "Path to .ab1 file."},
                "ref_fasta": {"type": ["string", "null"], "default": None},
                "ratio": {"type": "number", "default": 0.25},
            },
            "required": ["file_path"],
            "additionalProperties": False,
        },
        "handler": _handle_deconvolve,
    },
    {
        "name": "sanger_blast",
        "description": "Run BLAST search against remote or local databases and produce an Excel report.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory or sequence file path."},
                "provider": {"type": "string", "default": "ncbi"},
                "db": {"type": "string", "default": "16S_ribosomal_rna"},
                "db_path": {"type": ["string", "null"], "default": None},
                "hits": {"type": "integer", "default": 5},
                "dry_run": {"type": "boolean", "default": False},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_blast,
    },
    {
        "name": "sanger_pipeline",
        "description": "Run end-to-end Sanger workflow (QC -> recall -> trim -> assemble -> optional BLAST -> report).",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Working directory path."},
                "preset": {"type": "string", "default": "16s"},
                "with_blast": {"type": "boolean", "default": False},
                "db_path": {"type": ["string", "null"], "default": None},
                "dry_run": {"type": "boolean", "default": False},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_pipeline,
    },
    {
        "name": "sanger_trace",
        "description": "Extract a windowed chromatogram slice (bases, qualities, peak locations, 4-channel traces) from an .ab1 file.",
        "input_schema": {
            "type": "object",
            "properties": {
                "file_path": {"type": "string", "description": "Path to .ab1 file."},
                "start_base": {"type": "integer", "default": 0},
                "width": {"type": "integer", "default": 80},
            },
            "required": ["file_path"],
            "additionalProperties": False,
        },
        "handler": _handle_trace,
    },
    {
        "name": "sanger_export",
        "description": "Export oriented multi-FASTA, metadata TSV, submission template, and optional MSA/identity matrix.",
        "input_schema": {
            "type": "object",
            "properties": {
                "path": {"type": "string", "description": "Directory containing sequence files."},
                "template": {"type": "string", "default": "generic"},
                "run_msa": {"type": "boolean", "default": False},
            },
            "required": ["path"],
            "additionalProperties": False,
        },
        "handler": _handle_export,
    },
]

_TOOL_MAP: Dict[str, Dict[str, Any]] = {spec["name"]: spec for spec in TOOL_SPECS}


# ---------------------------------------------------------------------------
# Public API (works with or without the optional `mcp` package)
# ---------------------------------------------------------------------------


def is_mcp_available() -> bool:
    """Return True if the optional ``mcp`` SDK package is importable."""
    return importlib.util.find_spec("mcp") is not None


def list_tools() -> List[Dict[str, Any]]:
    """Return JSON-serializable metadata for all registered MCP tools."""
    return [
        {
            "name": spec["name"],
            "description": spec["description"],
            "input_schema": spec["input_schema"],
        }
        for spec in TOOL_SPECS
    ]


def call_tool(name: str, arguments: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Invoke a registered tool by name and return an Envelope v1 dict."""
    spec = _TOOL_MAP.get(name)
    if spec is None:
        return make_envelope(
            name or "mcp",
            ok=False,
            exit_code=EXIT_USAGE,
            errors=[
                make_error(
                    "UNKNOWN_TOOL",
                    f"Unknown MCP tool {name!r}. Available: {', '.join(sorted(_TOOL_MAP))}",
                )
            ],
            command_executed=f"mcp:{name}",
        )

    args = dict(arguments) if arguments is not None else {}
    handler: Callable[..., Dict[str, Any]] = spec["handler"]
    schema = spec["input_schema"]
    required = schema.get("required", [])
    missing = [r for r in required if r not in args or args[r] is None]
    if missing:
        return make_envelope(
            name,
            ok=False,
            exit_code=EXIT_USAGE,
            errors=[
                make_error(
                    "MISSING_ARGUMENT",
                    f"Missing required argument(s) for {name}: {', '.join(missing)}",
                )
            ],
            command_executed=f"mcp:{name}",
        )

    sig = inspect.signature(handler)
    unknown = [k for k in args if k not in sig.parameters]
    if unknown:
        return make_envelope(
            name,
            ok=False,
            exit_code=EXIT_USAGE,
            errors=[
                make_error(
                    "UNKNOWN_ARGUMENT",
                    f"Unknown argument(s) for {name}: {', '.join(unknown)}",
                )
            ],
            command_executed=f"mcp:{name}",
        )

    try:
        return handler(**args)
    except FileNotFoundError as exc:
        return make_envelope(
            name,
            ok=False,
            exit_code=EXIT_NOT_FOUND,
            errors=[make_error("PATH_NOT_FOUND", str(exc))],
            command_executed=f"mcp:{name}",
        )
    except (TypeError, ValueError) as exc:
        return make_envelope(
            name,
            ok=False,
            exit_code=EXIT_USAGE,
            errors=[make_error("INVALID_ARGUMENT", str(exc))],
            command_executed=f"mcp:{name}",
        )
    except Exception as exc:
        return make_envelope(
            name,
            ok=False,
            exit_code=EXIT_ERROR,
            errors=[make_error("TOOL_ERROR", str(exc))],
            command_executed=f"mcp:{name}",
        )


def build_config_snippet() -> Dict[str, Any]:
    """Return a ready-to-paste mcpServers JSON configuration snippet."""
    return {
        "mcpServers": {
            "sanger-cli": {
                "command": "sanger-cli",
                "args": ["mcp"],
            }
        }
    }


def _register_on_fastmcp(server: Any) -> None:
    """Register all TOOL_SPECS handlers onto a FastMCP instance."""
    for spec in TOOL_SPECS:
        tool_name = spec["name"]
        tool_desc = spec["description"]
        handler = spec["handler"]

        def _make_wrapper(fn_name: str, fn: Callable[..., Dict[str, Any]]) -> Callable[..., str]:
            def _wrapped(**kwargs: Any) -> str:
                return json.dumps(call_tool(fn_name, kwargs), ensure_ascii=False)

            _wrapped.__name__ = fn_name
            _wrapped.__doc__ = tool_desc
            _wrapped.__signature__ = inspect.signature(fn)  # type: ignore[attr-defined]
            return _wrapped

        server.tool(name=tool_name, description=tool_desc)(_make_wrapper(tool_name, handler))


def run_stdio_server() -> int:
    """Start the MCP server over stdio, or print install instructions if mcp is missing."""
    if not is_mcp_available():
        print(
            '[!] Optional dependency "mcp" is not installed.\n'
            '    Install it with: pip install "sanger-cli[mcp]"',
            file=sys.stderr,
        )
        return EXIT_USAGE

    try:
        from mcp.server.fastmcp import FastMCP
    except Exception as exc:
        print(
            f'[!] Failed to import FastMCP from mcp package: {exc}\n'
            '    Install or upgrade with: pip install "sanger-cli[mcp]"',
            file=sys.stderr,
        )
        return EXIT_USAGE

    server = FastMCP("sanger-cli")
    _register_on_fastmcp(server)
    server.run(transport="stdio")
    return EXIT_OK

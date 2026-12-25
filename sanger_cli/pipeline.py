"""End-to-end Sanger workflow pipeline with domain presets and manifest.json."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from . import __version__
from ._backend import get_backend_name
from .ab1_io import ab1_to_fasta, batch_ab1_to_fasta
from .assemble import batch_assemble
from .blast_excel import run_blast_batch
from .provenance import collect_artifacts
from .qc import QCThresholds, analyze_directory
from .recall import RecallParams, batch_recall_ab1, recall_ab1
from .report import generate_html_report


@dataclass(frozen=True)
class PipelinePreset:
    """Preset configuration for common Sanger workflows."""

    key: str
    min_len: int
    min_mean_qv: float
    min_q20_pct: float
    min_crl20: int
    trim_method: str = "mott"
    trim_primers: bool = True
    blast_provider: Optional[str] = "ncbi"
    blast_db: Optional[str] = None


PIPELINE_PRESETS: Dict[str, PipelinePreset] = {
    "16s": PipelinePreset(
        key="16s",
        min_len=500,
        min_mean_qv=20.0,
        min_q20_pct=50.0,
        min_crl20=200,
        trim_method="mott",
        trim_primers=True,
        blast_provider="ncbi",
        blast_db="16S_ribosomal_rna",
    ),
    "its": PipelinePreset(
        key="its",
        min_len=400,
        min_mean_qv=20.0,
        min_q20_pct=50.0,
        min_crl20=200,
        trim_method="mott",
        trim_primers=True,
        blast_provider="ncbi",
        blast_db="its_refseq_fungi",
    ),
    "coi": PipelinePreset(
        key="coi",
        min_len=450,
        min_mean_qv=20.0,
        min_q20_pct=50.0,
        min_crl20=200,
        trim_method="mott",
        trim_primers=True,
        blast_provider="bold",
        blast_db="COX1",
    ),
    "cloning": PipelinePreset(
        key="cloning",
        min_len=300,
        min_mean_qv=25.0,
        min_q20_pct=65.0,
        min_crl20=200,
        trim_method="mott",
        trim_primers=True,
        blast_provider=None,
        blast_db=None,
    ),
}


@dataclass
class PipelineSummary:
    """Summary of an end-to-end pipeline run."""

    preset: str
    work_dir: Path
    out_dir: Path
    total_samples: int
    passed_samples: int
    failed_samples: int
    recalled_count: int = 0
    trimmed_count: int = 0
    assembled_pairs: int = 0
    blast_xlsx: Optional[Path] = None
    report_html: Optional[Path] = None
    manifest_path: Optional[Path] = None
    errors: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "preset": self.preset,
            "work_dir": str(self.work_dir),
            "out_dir": str(self.out_dir),
            "total_samples": self.total_samples,
            "passed_samples": self.passed_samples,
            "failed_samples": self.failed_samples,
            "recalled_count": self.recalled_count,
            "trimmed_count": self.trimmed_count,
            "assembled_pairs": self.assembled_pairs,
            "blast_xlsx": str(self.blast_xlsx) if self.blast_xlsx else None,
            "report_html": str(self.report_html) if self.report_html else None,
            "manifest_path": str(self.manifest_path) if self.manifest_path else None,
            "errors": list(self.errors),
        }


def run_pipeline(
    work_dir: Union[str, Path],
    *,
    preset: str = "16s",
    out_dir: Optional[Union[str, Path]] = None,
    do_recall: bool = True,
    do_assemble: bool = True,
    do_blast: bool = False,
    do_report: bool = True,
    blast_provider: Optional[str] = None,
    blast_db: Optional[str] = None,
    blast_db_path: Optional[str] = None,
    blast_hits: int = 10,
) -> PipelineSummary:
    """Run QC -> optional recall -> trim -> F+R assemble -> optional BLAST -> HTML report."""
    if preset not in PIPELINE_PRESETS:
        raise ValueError(f"Unknown preset: {preset!r}. Expected one of {tuple(PIPELINE_PRESETS.keys())}")
    cfg = PIPELINE_PRESETS[preset]
    src_dir = Path(work_dir).expanduser().resolve()
    if out_dir is None:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
        dest_dir = src_dir / f"run_{stamp}"
    else:
        dest_dir = Path(out_dir).expanduser().resolve()
    dest_dir.mkdir(parents=True, exist_ok=True)

    th = QCThresholds(
        min_len=cfg.min_len,
        min_mean_qv=cfg.min_mean_qv,
        min_q20_pct=cfg.min_q20_pct,
        min_crl20=cfg.min_crl20,
    )

    errors: List[str] = []
    # 1. QC
    results, _reports = analyze_directory(
        src_dir, thresholds=th, write_reports=True, include_fastq=True
    )
    passed_cnt = sum(1 for r in results if r.passed)
    failed = [r for r in results if not r.passed]

    # 2. Recall failed .ab1 files
    recalled_count = 0
    if do_recall:
        recall_dir = dest_dir / "base_recall"
        failed_ab1 = [r for r in failed if r.path.suffix.lower() == ".ab1"]
        if failed_ab1:
            try:
                recalled_results = batch_recall_ab1(
                    [r.path for r in failed_ab1],
                    params=RecallParams(),
                    out_dir=recall_dir,
                )
                recalled_count = len(recalled_results)
            except Exception:
                for r in failed_ab1:
                    try:
                        recall_ab1(r.path, params=RecallParams(), out_dir=recall_dir)
                        recalled_count += 1
                    except Exception as exc:
                        errors.append(f"recall:{r.filename}: {exc}")

    # 3. Trim & convert .ab1 -> fasta/
    fasta_dir = dest_dir / "fasta"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    trimmed_outputs: List[Path] = []
    ab1_results = [r for r in results if r.path.suffix.lower() == ".ab1"]
    if ab1_results:
        try:
            trimmed_outputs = batch_ab1_to_fasta(
                src_dir,
                out_dir=fasta_dir,
                trim_method=cfg.trim_method,
                trim_primers=cfg.trim_primers,
            )
        except Exception:
            for r in ab1_results:
                try:
                    out_fa = fasta_dir / f"{r.path.stem}.fasta"
                    ab1_to_fasta(
                        r.path,
                        out_path=out_fa,
                        trim_method=cfg.trim_method,
                        trim_primers=cfg.trim_primers,
                    )
                    trimmed_outputs.append(out_fa)
                except Exception as exc:
                    errors.append(f"trim:{r.filename}: {exc}")

    # 4. F+R consensus assembly
    assembled_pairs = 0
    if do_assemble:
        consensus_dir = dest_dir / "consensus"
        try:
            asm_results = batch_assemble(src_dir, out_dir=consensus_dir)
            assembled_pairs = len(asm_results)
        except Exception as exc:
            errors.append(f"assemble: {exc}")

    # 5. Optional BLAST
    blast_xlsx: Optional[Path] = None
    if do_blast:
        prov = blast_provider or cfg.blast_provider or "ncbi"
        db = blast_db or cfg.blast_db
        samples = []
        for fa in trimmed_outputs:
            text = fa.read_text(encoding="utf-8", errors="replace").splitlines()
            seq = "".join(ln.strip() for ln in text if ln and not ln.startswith(">"))
            if seq:
                samples.append((fa.stem, seq))
        if samples:
            try:
                _res, blast_xlsx = run_blast_batch(
                    samples,
                    out_xlsx=dest_dir / "blast_results.xlsx",
                    database=db,
                    hitlist_size=blast_hits,
                    provider=prov,
                    db_path=blast_db_path,
                )
            except Exception as exc:
                errors.append(f"blast: {exc}")

    # 6. Offline HTML/SVG report
    report_html: Optional[Path] = None
    if do_report and results:
        try:
            report_html = generate_html_report(
                src_dir,
                dest_dir / "sanger_report.html",
                thresholds=th,
            )
        except Exception as exc:
            errors.append(f"report: {exc}")

    summary = PipelineSummary(
        preset=preset,
        work_dir=src_dir,
        out_dir=dest_dir,
        total_samples=len(results),
        passed_samples=passed_cnt,
        failed_samples=len(failed),
        recalled_count=recalled_count,
        trimmed_count=len(trimmed_outputs),
        assembled_pairs=assembled_pairs,
        blast_xlsx=blast_xlsx,
        report_html=report_html,
        errors=errors,
    )

    manifest_path = dest_dir / "manifest.json"
    artifact_candidates: List[Any] = [
        blast_xlsx,
        report_html,
    ]
    artifact_candidates.extend(trimmed_outputs)
    manifest_artifacts = collect_artifacts(artifact_candidates)
    manifest_payload = {
        "sanger_cli_version": __version__,
        "engine": get_backend_name(),
        "created_at": datetime.now(timezone.utc).isoformat(),
        "preset": asdict(cfg),
        "thresholds": asdict(th),
        "summary": summary.to_dict(),
        "artifacts": manifest_artifacts,
    }
    manifest_path.write_text(
        json.dumps(manifest_payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    summary.manifest_path = manifest_path
    return summary

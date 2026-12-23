"""Plate SampleSheet matching, safe renaming, and re-sequence order export."""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Union

import openpyxl

from .qc import SampleQC
from .report import extract_well_position

_WELL_NORM_RE = re.compile(r"^([A-Ha-h])\s*0?([1-9]|1[0-2])$")


@dataclass
class RenamePlan:
    """Single file rename mapping derived from a SampleSheet."""

    well: str
    src: Path
    dst: Path
    sample_id: str
    primer: str = ""
    conflict: bool = False


def normalize_well(raw: str) -> Optional[str]:
    """Normalize a well string like 'a1', 'A01', 'H12' to 'A01'..'H12'."""
    match = _WELL_NORM_RE.match(raw.strip())
    if not match:
        return None
    return f"{match.group(1).upper()}{int(match.group(2)):02d}"


def _sanitize_name_token(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip())
    return cleaned.strip("_")


def load_samplesheet(path: Union[str, Path]) -> Dict[str, Dict[str, str]]:
    """Load a CSV/TSV/XLSX SampleSheet keyed by normalized well coordinate."""
    p = Path(path)
    ext = p.suffix.lower()
    rows: List[Dict[str, str]] = []

    if ext in (".xlsx", ".xls"):
        wb = openpyxl.load_workbook(str(p), read_only=True, data_only=True)
        ws = wb.active
        it = ws.iter_rows(values_only=True)
        headers = [str(h or "").strip() for h in next(it, ())]
        for values in it:
            if not any(v is not None and str(v).strip() for v in values):
                continue
            rows.append(
                {
                    headers[i]: ("" if values[i] is None else str(values[i]).strip())
                    for i in range(min(len(headers), len(values)))
                }
            )
        wb.close()
    else:
        delimiter = "\t" if ext == ".tsv" else ","
        with p.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            for row in reader:
                rows.append({(k or "").strip(): (v or "").strip() for k, v in row.items()})

    sheet: Dict[str, Dict[str, str]] = {}
    for row in rows:
        lower_map = {k.lower(): v for k, v in row.items()}
        well_raw = (
            lower_map.get("well")
            or lower_map.get("kuyu")
            or lower_map.get("position")
            or lower_map.get("pos")
            or ""
        )
        well = normalize_well(well_raw)
        if not well:
            continue
        sample_id = (
            lower_map.get("sampleid")
            or lower_map.get("sample_id")
            or lower_map.get("sample")
            or lower_map.get("ornek")
            or lower_map.get("örnek")
            or ""
        )
        primer = lower_map.get("primer") or ""
        project = lower_map.get("project") or lower_map.get("proje") or ""
        sheet[well] = {
            "well": well,
            "sample_id": sample_id,
            "primer": primer,
            "project": project,
            **{k: v for k, v in row.items() if k},
        }
    return sheet


def plan_renames(
    work_dir: Union[str, Path],
    samplesheet_path: Union[str, Path],
    *,
    extensions: Sequence[str] = (".ab1", ".fastq", ".fq", ".fasta", ".fa", ".fas"),
) -> List[RenamePlan]:
    """Match files in work_dir against a SampleSheet and build rename plans."""
    folder = Path(work_dir)
    sheet = load_samplesheet(samplesheet_path)
    ext_set = {e.lower() for e in extensions}
    seen_targets: set[Path] = set()
    plans: List[RenamePlan] = []

    for f in sorted(folder.iterdir()):
        if not f.is_file() or f.suffix.lower() not in ext_set:
            continue
        well = extract_well_position(f.name)
        if not well or well not in sheet:
            continue
        meta = sheet[well]
        sample_tok = _sanitize_name_token(meta.get("sample_id", ""))
        if not sample_tok:
            continue
        primer_tok = _sanitize_name_token(meta.get("primer", ""))
        parts = [sample_tok]
        if primer_tok:
            parts.append(primer_tok)
        parts.append(well)
        dst = folder / (("_".join(parts)) + f.suffix)
        conflict = (dst.exists() and dst.resolve() != f.resolve()) or (dst in seen_targets)
        seen_targets.add(dst)
        plans.append(
            RenamePlan(
                well=well,
                src=f,
                dst=dst,
                sample_id=meta.get("sample_id", sample_tok),
                primer=meta.get("primer", ""),
                conflict=conflict,
            )
        )
    return plans


def apply_renames(plans: Sequence[RenamePlan], *, dry_run: bool = True) -> int:
    """Apply non-conflicting rename plans (no-op when dry_run=True)."""
    if dry_run:
        return 0
    applied = 0
    for plan in plans:
        if plan.conflict or plan.src.resolve() == plan.dst.resolve():
            continue
        plan.src.rename(plan.dst)
        applied += 1
    return applied


def export_resequence_list(
    results: Sequence[SampleQC],
    out_path: Union[str, Path],
    *,
    samplesheet: Optional[Dict[str, Dict[str, str]]] = None,
) -> Path:
    """Export failed samples to a vendor-ready re-sequence CSV or XLSX order list."""
    target = Path(out_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    failed = [r for r in results if not r.passed]

    headers = ["Well", "SampleID", "Filename", "Primer", "Length_bp", "Mean_QV", "CRL20", "Fail_Reasons"]
    rows: List[List[object]] = []
    for r in failed:
        well = extract_well_position(r.filename) or "-"
        meta = (samplesheet or {}).get(well, {})
        rows.append(
            [
                well,
                meta.get("sample_id") or r.sample_id,
                r.filename,
                meta.get("primer", ""),
                r.length,
                round(r.mean_qv, 2),
                r.crl20,
                "; ".join(r.fail_reasons),
            ]
        )

    if target.suffix.lower() in (".xlsx", ".xls"):
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Resequence"
        ws.append(headers)
        for row in rows:
            ws.append(row)
        wb.save(str(target))
    else:
        with target.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(headers)
            writer.writerows(rows)
    return target

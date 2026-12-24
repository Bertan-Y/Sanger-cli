"""Auto-oriented multi-FASTA export, submission templates, and optional MSA."""

from __future__ import annotations

import csv
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

from ._backend import get_core_module
from .ab1_io import FASTA_EXTENSIONS, format_fasta, parse_fasta, parse_fastq, read_ab1
from .qc import QCThresholds, evaluate_sample

_COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)


@dataclass
class ExportBundleResult:
    """Output paths and summary counts for an export bundle."""

    out_dir: Path
    count: int
    revcomp_count: int
    fasta_path: Path
    metadata_path: Path
    template_path: Optional[Path] = None
    msa_path: Optional[Path] = None
    identity_matrix_path: Optional[Path] = None
    msa_tool: Optional[str] = None
    warning: Optional[str] = None


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _kmer_set(seq: str, k: int = 7) -> set[str]:
    u = seq.upper()
    if len(u) < k:
        return set()
    return {u[i : i + k] for i in range(len(u) - k + 1) if "N" not in u[i : i + k]}


def orient_sequence(
    seq: str,
    reference_seq: Optional[str] = None,
    *,
    k: int = 7,
) -> Tuple[str, bool]:
    """Orient seq to match reference_seq strand using shared k-mer count."""
    if not reference_seq:
        return seq.upper(), False
    ref_kmers = _kmer_set(reference_seq, k=k)
    if not ref_kmers:
        return seq.upper(), False
    fwd = seq.upper()
    rc = _revcomp(fwd)
    fwd_score = len(_kmer_set(fwd, k=k) & ref_kmers)
    rc_score = len(_kmer_set(rc, k=k) & ref_kmers)
    if rc_score > fwd_score:
        return rc, True
    return fwd, False


def _read_seq_file(path: Path) -> Tuple[str, str]:
    ext = path.suffix.lower()
    if ext == ".ab1":
        rec = read_ab1(path)
        return rec.sample_id or path.stem, rec.sequence.upper()
    if ext in (".fastq", ".fq"):
        records = parse_fastq(path.read_text(encoding="utf-8", errors="replace"))
        return (records[0][0] or path.stem, records[0][1].upper()) if records else (path.stem, "")
    records = parse_fasta(path.read_text(encoding="utf-8", errors="replace"))
    return (records[0][0] or path.stem, records[0][2].upper()) if records else (path.stem, "")


def _write_identity_matrix(aligned_records: Sequence[Tuple[str, str]], out_path: Path) -> Path:
    names = [name for name, _ in aligned_records]
    seqs = [seq.upper() for _, seq in aligned_records]
    core = get_core_module()
    mat: Optional[List[List[float]]] = None
    if core is not None and hasattr(core, "pairwise_identity_matrix_py"):
        mat = core.pairwise_identity_matrix_py(seqs)
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["Sample", *names])
        for i, n_i in enumerate(names):
            row: List[str] = [n_i]
            if mat is not None:
                for val in mat[i]:
                    row.append(f"{val:.2f}")
            else:
                s_i = seqs[i]
                for j in range(len(names)):
                    s_j = seqs[j]
                    comp = 0
                    match = 0
                    for a, b in zip(s_i, s_j):
                        if a == "-" or b == "-":
                            continue
                        comp += 1
                        if a == b:
                            match += 1
                    pct = (match / comp * 100.0) if comp > 0 else 0.0
                    row.append(f"{pct:.2f}")
            writer.writerow(row)
    return out_path


def export_multifasta_bundle(
    work_dir: Union[str, Path],
    out_dir: Union[str, Path],
    *,
    only_passed: bool = True,
    ref_fasta: Optional[Union[str, Path]] = None,
    template: Optional[str] = None,
    run_msa: bool = False,
    thresholds: Optional[QCThresholds] = None,
) -> ExportBundleResult:
    """Export oriented multi-FASTA, metadata TSV, optional BankIt/BOLD template, and MSA."""
    src_dir = Path(work_dir)
    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)
    th = thresholds or QCThresholds()

    ref_seq: Optional[str] = None
    if ref_fasta is not None:
        r_recs = parse_fasta(Path(ref_fasta).read_text(encoding="utf-8", errors="replace"))
        if r_recs:
            ref_seq = r_recs[0][2].upper()

    supported = {".ab1", ".fastq", ".fq"} | set(FASTA_EXTENSIONS)
    candidates = sorted(p for p in src_dir.iterdir() if p.is_file() and p.suffix.lower() in supported)

    fasta_chunks: List[str] = []
    meta_rows: List[Dict[str, object]] = []
    revcomp_count = 0

    for p in candidates:
        ext = p.suffix.lower()
        passed = True
        mean_qv = ""
        if ext in (".ab1", ".fastq", ".fq"):
            qc = evaluate_sample(p, thresholds=th)
            passed = qc.passed
            mean_qv = f"{qc.mean_qv:.2f}"
            if only_passed and not passed:
                continue
        sample_id, raw_seq = _read_seq_file(p)
        if not raw_seq:
            continue
        if ref_seq is None:
            ref_seq = raw_seq
            oriented, was_rc = raw_seq, False
        else:
            oriented, was_rc = orient_sequence(raw_seq, ref_seq)
        if was_rc:
            revcomp_count += 1
        fasta_chunks.append(format_fasta(sample_id, oriented))
        meta_rows.append(
            {
                "sample_id": sample_id,
                "filename": p.name,
                "length_bp": len(oriented),
                "mean_qv": mean_qv,
                "qc_passed": "PASS" if passed else "FAIL",
                "strand": "-" if was_rc else "+",
            }
        )

    fasta_path = dest / "combined_oriented.fasta"
    fasta_path.write_text("".join(fasta_chunks), encoding="utf-8")

    metadata_path = dest / "metadata.tsv"
    with metadata_path.open("w", encoding="utf-8", newline="") as fh:
        fieldnames = ["sample_id", "filename", "length_bp", "mean_qv", "qc_passed", "strand"]
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(meta_rows)

    template_path: Optional[Path] = None
    if template in ("bankit", "bold"):
        template_path = dest / f"{template}_submission_template.tsv"
        with template_path.open("w", encoding="utf-8", newline="") as fh:
            if template == "bankit":
                writer = csv.writer(fh, delimiter="\t")
                writer.writerow(["Sequence_ID", "Organism", "Isolate", "Country", "Collection_Date", "Note"])
                for m in meta_rows:
                    writer.writerow([m["sample_id"], "", m["sample_id"], "", "", f"len={m['length_bp']}bp"])
            else:
                writer = csv.writer(fh, delimiter="\t")
                writer.writerow(["Sample ID", "Process ID", "Marker", "Taxonomy", "Country", "Notes"])
                for m in meta_rows:
                    writer.writerow([m["sample_id"], "", "", "", "", f"strand={m['strand']}"])

    msa_path: Optional[Path] = None
    id_mat_path: Optional[Path] = None
    msa_tool: Optional[str] = None
    warning: Optional[str] = None

    if run_msa and len(meta_rows) >= 2:
        mafft = shutil.which("mafft")
        muscle = shutil.which("muscle")
        if mafft:
            msa_tool = "mafft"
            msa_out = dest / "aligned.fasta"
            proc = subprocess.run(
                [mafft, "--auto", str(fasta_path)],
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                check=False,
            )
            if proc.returncode == 0 and proc.stdout.strip():
                msa_out.write_text(proc.stdout, encoding="utf-8")
                msa_path = msa_out
        elif muscle:
            msa_tool = "muscle"
            msa_out = dest / "aligned.fasta"
            proc = subprocess.run(
                [muscle, "-align", str(fasta_path), "-output", str(msa_out)],
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                check=False,
            )
            if proc.returncode == 0 and msa_out.is_file():
                msa_path = msa_out
        else:
            warning = "Neither mafft nor muscle found in PATH; skipped MSA alignment."

        if msa_path is not None:
            aligned_recs = [
                (rid, seq) for rid, _d, seq in parse_fasta(msa_path.read_text(encoding="utf-8", errors="replace"))
            ]
            if len(aligned_recs) >= 2:
                id_mat_path = _write_identity_matrix(aligned_recs, dest / "identity_matrix.tsv")

    return ExportBundleResult(
        out_dir=dest,
        count=len(meta_rows),
        revcomp_count=revcomp_count,
        fasta_path=fasta_path,
        metadata_path=metadata_path,
        template_path=template_path,
        msa_path=msa_path,
        identity_matrix_path=id_mat_path,
        msa_tool=msa_tool,
        warning=warning,
    )

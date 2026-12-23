"""Heterozygous InDel deconvolution from AB1 secondary peak data."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Tuple, Union

from .ab1_io import parse_fasta, read_ab1


@dataclass
class DeconvolutionResult:
    """Result of heterozygous frameshift/InDel deconvolution for an AB1 read."""

    filename: str
    has_frameshift: bool
    shift_pos: Optional[int]  # 1-based position where sustained double peaks begin
    mixed_peak_count: int
    mixed_peak_fraction: float
    primary_seq: str
    secondary_seq: str
    estimated_indel_size: Optional[int] = None
    allele_1: Optional[str] = None
    allele_2: Optional[str] = None


def _estimate_shift_against_ref(
    primary: str,
    secondary: str,
    ref_seq: str,
    shift_idx: int,
    max_shift: int = 20,
) -> Tuple[Optional[int], Optional[str], Optional[str]]:
    """Estimate indel size by testing offsets of secondary tail against reference."""
    ref = ref_seq.upper()
    tail_sec = secondary[shift_idx : shift_idx + 40]
    if len(tail_sec) < 8:
        return None, None, None

    best_delta: Optional[int] = None
    best_matches = -1
    for delta in range(-max_shift, max_shift + 1):
        if delta == 0:
            continue
        r_start = shift_idx + delta
        if r_start < 0 or r_start + len(tail_sec) > len(ref):
            continue
        ref_slice = ref[r_start : r_start + len(tail_sec)]
        matches = sum(1 for a, b in zip(tail_sec, ref_slice) if a == b and a in "ACGT")
        if matches > best_matches:
            best_matches = matches
            best_delta = delta

    if best_delta is None or best_matches < max(6, int(len(tail_sec) * 0.55)):
        return None, None, None

    allele_1 = primary[:shift_idx] + ref[shift_idx:]
    allele_2 = primary[:shift_idx] + secondary[shift_idx:]
    return best_delta, allele_1, allele_2


def deconvolve_ab1(
    ab1_path: Union[str, Path],
    *,
    ref_fasta: Optional[Union[str, Path]] = None,
    ratio_threshold: float = 0.30,
    min_het_run: int = 8,
) -> DeconvolutionResult:
    """Deconvolve primary and secondary alleles from an AB1 file with double peaks."""
    path = Path(ab1_path)
    rec = read_ab1(path)
    seq = rec.sequence.upper()
    n = len(seq)

    primary_chars: List[str] = list(seq)
    secondary_chars: List[str] = list(seq)
    is_het: List[bool] = [False] * n

    p1am = rec.p1am
    p2am = rec.p2am
    p2ba = rec.p2ba.upper() if rec.p2ba else ""

    for i in range(n):
        if i < len(p1am) and i < len(p2am) and p1am[i] > 0:
            if (p2am[i] / p1am[i]) >= ratio_threshold:
                is_het[i] = True
                if i < len(p2ba) and p2ba[i] in "ACGT":
                    secondary_chars[i] = p2ba[i]

    mixed_count = sum(1 for flag in is_het if flag)
    mixed_frac = round((mixed_count / n), 4) if n else 0.0

    # Find first sustained heterozygous run (frameshift onset)
    shift_idx: Optional[int] = None
    run = 0
    for i, flag in enumerate(is_het):
        if flag:
            run += 1
            if run >= min_het_run:
                shift_idx = i - min_het_run + 1
                break
        else:
            run = 0

    primary_seq = "".join(primary_chars)
    secondary_seq = "".join(secondary_chars)
    est_size: Optional[int] = None
    allele_1: Optional[str] = None
    allele_2: Optional[str] = None

    if shift_idx is not None:
        if ref_fasta is not None:
            ref_records = parse_fasta(Path(ref_fasta).read_text(encoding="utf-8", errors="replace"))
            if ref_records:
                est_size, allele_1, allele_2 = _estimate_shift_against_ref(
                    primary_seq, secondary_seq, ref_records[0][2], shift_idx
                )
        if allele_1 is None:
            allele_1 = primary_seq
            allele_2 = secondary_seq

    return DeconvolutionResult(
        filename=path.name,
        has_frameshift=(shift_idx is not None),
        shift_pos=(shift_idx + 1) if shift_idx is not None else None,
        mixed_peak_count=mixed_count,
        mixed_peak_fraction=mixed_frac,
        primary_seq=primary_seq,
        secondary_seq=secondary_seq,
        estimated_indel_size=est_size,
        allele_1=allele_1,
        allele_2=allele_2,
    )

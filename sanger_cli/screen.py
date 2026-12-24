"""Custom primer trimming, dye-blob, mixed-template, and vector screening."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional, Sequence, Tuple, Union

from ._backend import get_core_module
from .ab1_io import AbifRecord, parse_fasta, parse_fastq, read_ab1

_COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)

_IUPAC_MASKS = {
    "A": 0b0001,
    "C": 0b0010,
    "G": 0b0100,
    "T": 0b1000,
    "U": 0b1000,
    "R": 0b0101,
    "Y": 0b1010,
    "S": 0b0110,
    "W": 0b1001,
    "K": 0b1100,
    "M": 0b0011,
    "B": 0b1110,
    "D": 0b1101,
    "H": 0b1011,
    "V": 0b0111,
    "N": 0b1111,
}

# Built-in common cloning vector / polylinker signature seeds (24-30 bp)
DEFAULT_VECTOR_SEEDS: Tuple[Tuple[str, str], ...] = (
    ("M13F_pUC", "CGCCAGGGTTTTCCCAGTCACGAC"),
    ("M13R_pUC", "TCACACAGGAAACAGCTATGACC"),
    ("T7_promoter", "TAATACGACTCACTATAGGG"),
    ("SP6_promoter", "ATTTAGGTGACACTATAG"),
    ("pUC19_MCS", "GAGCTCGGTACCCGGGGATCCTCTAGAGTCGAC"),
)


@dataclass
class ScreenResult:
    """Screening report for a single Sanger/FASTQ sequence."""

    filename: str
    length: int
    dye_blobs: List[Tuple[int, int, str]] = field(default_factory=list)
    mixed_template: bool = False
    mixed_fraction: float = 0.0
    vector_hits: List[Tuple[str, int, int]] = field(default_factory=list)
    primer_hits: List[str] = field(default_factory=list)
    flags: List[str] = field(default_factory=list)


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _iupac_match_count(a: str, b: str) -> int:
    matches = 0
    for ca, cb in zip(a.upper(), b.upper()):
        if _IUPAC_MASKS.get(ca, 0) & _IUPAC_MASKS.get(cb, 0):
            matches += 1
    return matches


def load_primers_fasta(path: Union[str, Path]) -> List[Tuple[str, str]]:
    """Load primer (name, sequence) pairs from a FASTA file."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    records = parse_fasta(text)
    primers: List[Tuple[str, str]] = []
    for rec_id, _desc, seq in records:
        clean = "".join(ch for ch in seq.upper() if ch.isalpha())
        if clean:
            primers.append((rec_id or f"primer_{len(primers) + 1}", clean))
    return primers


def _find_edge_match(
    seq: str,
    motif: str,
    *,
    from_left: bool,
    max_mismatches: int = 2,
    scan_window: int = 80,
) -> Optional[Tuple[int, int]]:
    mlen = len(motif)
    if mlen == 0 or len(seq) < mlen:
        return None
    if from_left:
        limit = min(len(seq) - mlen, max(0, scan_window))
        for start in range(limit + 1):
            mismatches = mlen - _iupac_match_count(seq[start : start + mlen], motif)
            if mismatches <= max_mismatches:
                return start, start + mlen
    else:
        lo = max(0, len(seq) - mlen - scan_window)
        for start in range(len(seq) - mlen, lo - 1, -1):
            mismatches = mlen - _iupac_match_count(seq[start : start + mlen], motif)
            if mismatches <= max_mismatches:
                return start, start + mlen
    return None


def trim_custom_primers(
    seq: str,
    quals: Sequence[int],
    primers: Sequence[Tuple[str, str]],
    *,
    max_mismatches: int = 2,
    scan_window: int = 80,
) -> Tuple[str, List[int], List[str]]:
    """Trim custom primers (and their reverse complements) from 5' and 3' ends."""
    cur_seq = seq.upper()
    cur_quals = list(quals[: len(cur_seq)])
    matched: List[str] = []

    for name, pseq in primers:
        if not pseq:
            continue
        rc = _revcomp(pseq)
        # 5' trim
        for label, motif in ((name, pseq), (f"{name}_rc", rc)):
            hit = _find_edge_match(
                cur_seq, motif, from_left=True, max_mismatches=max_mismatches, scan_window=scan_window
            )
            if hit is not None:
                _s, end = hit
                cur_seq = cur_seq[end:]
                cur_quals = cur_quals[end:]
                matched.append(f"5':{label}")
                break
        # 3' trim
        for label, motif in ((f"{name}_rc", rc), (name, pseq)):
            hit = _find_edge_match(
                cur_seq, motif, from_left=False, max_mismatches=max_mismatches, scan_window=scan_window
            )
            if hit is not None:
                start, _e = hit
                cur_seq = cur_seq[:start]
                cur_quals = cur_quals[:start]
                matched.append(f"3':{label}")
                break

    return cur_seq, cur_quals, matched


def detect_dye_blobs(rec: AbifRecord, scan_bp: int = 60) -> List[Tuple[int, int, str]]:
    """Detect likely dye-blob artifacts in the first scan_bp bases of an AB1 read."""
    core = get_core_module()
    if core is not None and hasattr(core, "detect_dye_blobs_py"):
        n_lim = min(scan_bp, len(rec.sequence), len(rec.qualities))
        if n_lim < 5:
            return []
        quals = [int(q) for q in rec.qualities]
        p1am = [int(v) for v in rec.p1am]
        if len(p1am) < n_lim:
            p1am = []
        return [
            (int(s), int(e), str(k))
            for s, e, k in core.detect_dye_blobs_py(p1am, qualities=quals, scan_bp=n_lim)
        ]

    n = min(scan_bp, len(rec.sequence), len(rec.qualities))
    if n < 5:
        return []

    blobs: List[Tuple[int, int, str]] = []
    # 1) Consecutive very-low quality bases at start/early window
    run_start: Optional[int] = None
    for i in range(n):
        if rec.qualities[i] < 15:
            if run_start is None:
                run_start = i
        else:
            if run_start is not None and (i - run_start) >= 5:
                blobs.append((run_start + 1, i, "low_q_early"))
            run_start = None
    if run_start is not None and (n - run_start) >= 5:
        blobs.append((run_start + 1, n, "low_q_early"))

    # 2) Saturated amplitude spike > 4x median p1am
    if len(rec.p1am) >= n:
        med_amp = sorted(rec.p1am)[len(rec.p1am) // 2]
        if med_amp > 0:
            spike_threshold = med_amp * 4.0
            sp_start: Optional[int] = None
            for i in range(n):
                if rec.p1am[i] >= spike_threshold:
                    if sp_start is None:
                        sp_start = i
                else:
                    if sp_start is not None and (i - sp_start) >= 2:
                        blobs.append((sp_start + 1, i, "amp_spike"))
                    sp_start = None
            if sp_start is not None and (n - sp_start) >= 2:
                blobs.append((sp_start + 1, n, "amp_spike"))
    return blobs


def detect_mixed_template(
    rec: AbifRecord,
    *,
    ratio_threshold: float = 0.35,
    min_fraction: float = 0.15,
) -> Tuple[bool, float]:
    """Detect mixed-template signal using secondary/primary peak ratio (P2AM/P1AM)."""
    core = get_core_module()
    if core is not None and hasattr(core, "detect_mixed_template_py"):
        is_mixed, frac = core.detect_mixed_template_py(
            [int(v) for v in rec.p1am],
            [int(v) for v in rec.p2am],
            ratio_threshold=ratio_threshold,
            min_fraction=min_fraction,
        )
        return bool(is_mixed), float(frac)

    n = min(len(rec.p1am), len(rec.p2am))
    if n == 0:
        return False, 0.0
    mixed = 0
    valid = 0
    for i in range(n):
        p1 = rec.p1am[i]
        p2 = rec.p2am[i]
        if p1 <= 0:
            continue
        valid += 1
        if (p2 / p1) >= ratio_threshold:
            mixed += 1
    if valid == 0:
        return False, 0.0
    frac = round(mixed / valid, 4)
    return (frac >= min_fraction), frac


def screen_vectors(
    seq: str,
    vectors: Sequence[Tuple[str, str]] = DEFAULT_VECTOR_SEEDS,
    *,
    min_match: int = 18,
    max_mismatches: int = 2,
) -> List[Tuple[str, int, int]]:
    """Scan a sequence for vector/polylinker residue hits (forward and revcomp)."""
    core = get_core_module()
    if core is not None and hasattr(core, "screen_vectors_py"):
        vec_list = [(str(name), str(vseq)) for name, vseq in vectors]
        return [
            (str(label), int(start), int(end))
            for label, start, end in core.screen_vectors_py(
                seq, vec_list, min_match=min_match, max_mismatches=max_mismatches
            )
        ]

    upper = seq.upper()
    hits: List[Tuple[str, int, int]] = []
    for name, vseq in vectors:
        v_clean = vseq.upper()
        if len(v_clean) < min_match:
            continue
        for label, motif in ((name, v_clean), (f"{name}_rc", _revcomp(v_clean))):
            mlen = len(motif)
            if len(upper) < mlen:
                continue
            for start in range(len(upper) - mlen + 1):
                mismatches = mlen - _iupac_match_count(upper[start : start + mlen], motif)
                if mismatches <= max_mismatches:
                    hits.append((label, start + 1, start + mlen))
                    break
    return hits


def screen_file(
    path: Union[str, Path],
    *,
    primers: Optional[Sequence[Tuple[str, str]]] = None,
    vectors: Sequence[Tuple[str, str]] = DEFAULT_VECTOR_SEEDS,
    ratio_threshold: float = 0.35,
    min_mixed_fraction: float = 0.15,
) -> ScreenResult:
    """Run dye-blob, mixed-template, vector, and optional custom primer screening on a file."""
    p = Path(path)
    ext = p.suffix.lower()
    dye_blobs: List[Tuple[int, int, str]] = []
    mixed_template = False
    mixed_fraction = 0.0

    if ext == ".ab1":
        rec = read_ab1(p)
        seq = rec.sequence.upper()
        quals = rec.qualities
        dye_blobs = detect_dye_blobs(rec)
        mixed_template, mixed_fraction = detect_mixed_template(
            rec, ratio_threshold=ratio_threshold, min_fraction=min_mixed_fraction
        )
    elif ext in (".fastq", ".fq"):
        records = parse_fastq(p.read_text(encoding="utf-8", errors="replace"))
        seq, quals = (records[0][1].upper(), list(records[0][2])) if records else ("", [])
    else:
        records = parse_fasta(p.read_text(encoding="utf-8", errors="replace"))
        seq = records[0][2].upper() if records else ""
        quals = [40] * len(seq)

    vector_hits = screen_vectors(seq, vectors)
    primer_hits: List[str] = []
    if primers:
        _, _, primer_hits = trim_custom_primers(seq, quals, primers)

    flags: List[str] = []
    if dye_blobs:
        flags.append("DYE_BLOB")
    if mixed_template:
        flags.append("MIXED_TEMPLATE")
    if vector_hits:
        flags.append("VECTOR_HIT")
    if primer_hits:
        flags.append("PRIMER_HIT")

    return ScreenResult(
        filename=p.name,
        length=len(seq),
        dye_blobs=dye_blobs,
        mixed_template=mixed_template,
        mixed_fraction=mixed_fraction,
        vector_hits=vector_hits,
        primer_hits=primer_hits,
        flags=flags,
    )

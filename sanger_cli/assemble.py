"""Forward + reverse Sanger read pairing and overlap consensus assembly."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

from ._backend import get_core_module
from .ab1_io import format_fasta, format_fastq, parse_fasta, parse_fastq, read_ab1

_MATCH_SCORE = 2
_MISMATCH_PENALTY = -3
_GAP_PENALTY = -4

_COMPLEMENT = str.maketrans(
    "ATUCGRYSWKMBDHVN",
    "TAAGCYRSWMKVHDBN",
)

_IUPAC_PAIR = {
    ("A", "G"): "R",
    ("C", "T"): "Y",
    ("C", "G"): "S",
    ("A", "T"): "W",
    ("G", "T"): "K",
    ("A", "C"): "M",
}

# Ordered from most specific to most general so e.g. _27F matches before _F.
_PAIR_PATTERNS: Tuple[Tuple[re.Pattern[str], re.Pattern[str]], ...] = (
    (re.compile(r"^(.+?)[_-]27[Ff](?:_recalled)?$"), re.compile(r"^(.+?)[_-]1492[Rr](?:_recalled)?$")),
    (re.compile(r"^(.+?)[_-][Ii][Tt][Ss]1(?:_recalled)?$"), re.compile(r"^(.+?)[_-][Ii][Tt][Ss]4(?:_recalled)?$")),
    (re.compile(r"^(.+?)[_-][Ff][Ww][Dd](?:_recalled)?$"), re.compile(r"^(.+?)[_-][Rr][Ee][Vv](?:_recalled)?$")),
    (re.compile(r"^(.+?)[_-][Ff][Oo][Rr][Ww][Aa][Rr][Dd](?:_recalled)?$"), re.compile(r"^(.+?)[_-][Rr][Ee][Vv][Ee][Rr][Ss][Ee](?:_recalled)?$")),
    (re.compile(r"^(.+?)[_-][Ff](?:_recalled)?$"), re.compile(r"^(.+?)[_-][Rr](?:_recalled)?$")),
)

SUPPORTED_READ_EXTS = {".ab1", ".fastq", ".fq", ".fasta", ".fa", ".fna"}


@dataclass
class ConsensusResult:
    """Result of assembling a forward and reverse Sanger read pair."""

    consensus_seq: str
    consensus_quals: List[int]
    overlap_len: int
    identity_pct: float
    forward_len: int
    reverse_len: int
    conflicts: int


def _revcomp_with_quals(seq: str, quals: Sequence[int]) -> Tuple[str, List[int]]:
    rc_seq = seq.upper().translate(_COMPLEMENT)[::-1]
    rc_quals = list(reversed(quals))
    return rc_seq, rc_quals


def _iupac_pair(a: str, b: str) -> str:
    pair = (a, b) if a <= b else (b, a)
    return _IUPAC_PAIR.get(pair, "N")


def _assemble_pair_python(
    fwd_seq: str,
    fwd_quals: Sequence[int],
    rev_seq: str,
    rev_quals: Sequence[int],
    min_overlap: int = 20,
    min_identity: float = 0.75,
) -> ConsensusResult:
    if not fwd_seq or not rev_seq:
        raise ValueError("Forward and reverse sequences must be non-empty")
    if len(fwd_seq) != len(fwd_quals):
        raise ValueError(
            f"Forward sequence length ({len(fwd_seq)}) does not match qualities length ({len(fwd_quals)})"
        )
    if len(rev_seq) != len(rev_quals):
        raise ValueError(
            f"Reverse sequence length ({len(rev_seq)}) does not match qualities length ({len(rev_quals)})"
        )

    min_id_frac = min_identity / 100.0 if min_identity > 1.0 else min_identity
    fwd = fwd_seq.upper()
    rc_rev, rc_quals = _revcomp_with_quals(rev_seq, rev_quals)

    m = len(fwd)
    n = len(rc_rev)
    cols = n + 1

    dp = [0] * ((m + 1) * cols)
    tb = bytearray((m + 1) * cols)

    for i in range(1, m + 1):
        fi = fwd[i - 1]
        row_off = i * cols
        prev_off = (i - 1) * cols
        for j in range(1, n + 1):
            rj = rc_rev[j - 1]
            if fi == rj and fi != "N":
                score = _MATCH_SCORE
            elif fi == "N" or rj == "N":
                score = -1
            else:
                score = _MISMATCH_PENALTY

            diag = dp[prev_off + j - 1] + score
            up = dp[prev_off + j] + _GAP_PENALTY
            left = dp[row_off + j - 1] + _GAP_PENALTY

            idx = row_off + j
            if diag >= up and diag >= left:
                dp[idx] = diag
                tb[idx] = 0
            elif up >= left:
                dp[idx] = up
                tb[idx] = 1
            else:
                dp[idx] = left
                tb[idx] = 2

    best_score = -(10**9)
    end_i = m
    end_j = n
    for j in range(1, n + 1):
        s = dp[m * cols + j]
        if s > best_score:
            best_score = s
            end_i = m
            end_j = j
    for i in range(1, m + 1):
        s = dp[i * cols + n]
        if s > best_score:
            best_score = s
            end_i = i
            end_j = n

    overlap_ops: List[Tuple[Optional[int], Optional[int]]] = []
    i, j = end_i, end_j
    while i > 0 and j > 0:
        d = tb[i * cols + j]
        if d == 0:
            overlap_ops.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif d == 1:
            overlap_ops.append((i - 1, None))
            i -= 1
        else:
            overlap_ops.append((None, j - 1))
            j -= 1
    overlap_ops.reverse()
    start_i, start_j = i, j

    overlap_len = len(overlap_ops)
    if overlap_len < min_overlap:
        raise ValueError(
            f"Overlap length ({overlap_len}) is below minimum required ({min_overlap})"
        )

    matches = sum(
        1
        for fi, rj in overlap_ops
        if fi is not None and rj is not None and fwd[fi] == rc_rev[rj] and fwd[fi] != "N"
    )
    identity_frac = matches / overlap_len
    identity_pct = identity_frac * 100.0
    if identity_frac < min_id_frac:
        raise ValueError(
            f"Overlap identity ({identity_pct:.1f}%) is below minimum required ({min_id_frac * 100.0:.1f}%)"
        )

    cons_seq: List[str] = []
    cons_quals: List[int] = []
    conflicts = 0

    for idx in range(start_i):
        cons_seq.append(fwd[idx])
        cons_quals.append(int(fwd_quals[idx]))
    for idx in range(start_j):
        cons_seq.append(rc_rev[idx])
        cons_quals.append(int(rc_quals[idx]))

    for fi, rj in overlap_ops:
        if fi is not None and rj is not None:
            fb = fwd[fi]
            fq = int(fwd_quals[fi])
            rb = rc_rev[rj]
            rq = int(rc_quals[rj])
            if fb == rb:
                cons_seq.append(fb)
                cons_quals.append(max(fq, rq))
            elif fb == "N":
                cons_seq.append(rb)
                cons_quals.append(rq)
            elif rb == "N":
                cons_seq.append(fb)
                cons_quals.append(fq)
            else:
                conflicts += 1
                if abs(fq - rq) >= 5:
                    if fq >= rq:
                        cons_seq.append(fb)
                        cons_quals.append(fq)
                    else:
                        cons_seq.append(rb)
                        cons_quals.append(rq)
                else:
                    cons_seq.append(_iupac_pair(fb, rb))
                    cons_quals.append((fq + rq) // 2)
        elif fi is not None:
            conflicts += 1
            cons_seq.append(fwd[fi])
            cons_quals.append(int(fwd_quals[fi]))
        elif rj is not None:
            conflicts += 1
            cons_seq.append(rc_rev[rj])
            cons_quals.append(int(rc_quals[rj]))

    for idx in range(end_i, m):
        cons_seq.append(fwd[idx])
        cons_quals.append(int(fwd_quals[idx]))
    for idx in range(end_j, n):
        cons_seq.append(rc_rev[idx])
        cons_quals.append(int(rc_quals[idx]))

    return ConsensusResult(
        consensus_seq="".join(cons_seq),
        consensus_quals=cons_quals,
        overlap_len=overlap_len,
        identity_pct=identity_pct,
        forward_len=m,
        reverse_len=n,
        conflicts=conflicts,
    )


def assemble_sequences(
    fwd_seq: str,
    fwd_quals: Sequence[int],
    rev_seq: str,
    rev_quals: Sequence[int],
    min_overlap: int = 20,
    min_identity: float = 0.75,
) -> ConsensusResult:
    """Assemble forward and reverse sequences/qualities into a consensus."""
    core = get_core_module()
    if core is not None and hasattr(core, "assemble_pair_py"):
        res = core.assemble_pair_py(
            fwd_seq,
            [int(q) for q in fwd_quals],
            rev_seq,
            [int(q) for q in rev_quals],
            int(min_overlap),
            float(min_identity),
        )
        return ConsensusResult(
            consensus_seq=res["consensus_seq"],
            consensus_quals=[int(q) for q in res["consensus_quals"]],
            overlap_len=int(res["overlap_len"]),
            identity_pct=float(res["identity_pct"]),
            forward_len=int(res["forward_len"]),
            reverse_len=int(res["reverse_len"]),
            conflicts=int(res["conflicts"]),
        )
    return _assemble_pair_python(
        fwd_seq, fwd_quals, rev_seq, rev_quals, min_overlap=min_overlap, min_identity=min_identity
    )


def _read_seq_and_quals(path: Path) -> Tuple[str, str, List[int]]:
    ext = path.suffix.lower()
    if ext == ".ab1":
        rec = read_ab1(path)
        quals = list(rec.qualities) if rec.qualities else [30] * len(rec.sequence)
        return rec.sample_id or path.stem, rec.sequence, quals
    text = path.read_text(encoding="utf-8", errors="replace")
    if ext in {".fastq", ".fq"}:
        records = parse_fastq(text)
        if not records:
            raise ValueError(f"No FASTQ records found in {path}")
        seq_id, seq, quals = records[0]
        return seq_id, seq, list(quals)
    if ext in {".fasta", ".fa", ".fna"}:
        records = parse_fasta(text)
        if not records:
            raise ValueError(f"No FASTA records found in {path}")
        seq_id, _desc, seq = records[0]
        return seq_id, seq, [40] * len(seq)
    raise ValueError(f"Unsupported read file extension: {path}")


def pair_reads(paths: Sequence[Union[str, Path]]) -> List[Tuple[str, Path, Path]]:
    """Pair forward and reverse read files by common primer/direction suffixes.

    Recognizes ``_27F``/``_1492R``, ``-27F``/``-1492R``, ``_ITS1``/``_ITS4``,
    ``_F``/``_R``, and ``_fwd``/``_rev`` (case-insensitive) patterns.
    Returns a sorted list of ``(sample_base, fwd_path, rev_path)`` tuples.
    """
    buckets: Dict[Tuple[Path, str], Dict[str, Path]] = {}

    for raw in paths:
        p = Path(raw)
        stem = p.stem
        for fwd_re, rev_re in _PAIR_PATTERNS:
            m_fwd = fwd_re.match(stem)
            if m_fwd:
                base = m_fwd.group(1)
                buckets.setdefault((p.parent, base), {})["fwd"] = p
                break
            m_rev = rev_re.match(stem)
            if m_rev:
                base = m_rev.group(1)
                buckets.setdefault((p.parent, base), {})["rev"] = p
                break

    pairs: List[Tuple[str, Path, Path]] = []
    for (_parent, base), sides in sorted(buckets.items(), key=lambda kv: kv[0][1].lower()):
        if "fwd" in sides and "rev" in sides:
            pairs.append((base, sides["fwd"], sides["rev"]))
    return pairs


def assemble_pair(
    fwd_path: Union[str, Path],
    rev_path: Union[str, Path],
    out_dir: Optional[Union[str, Path]] = None,
    min_overlap: int = 20,
    min_identity: float = 0.75,
    write_outputs: bool = True,
    sample_name: Optional[str] = None,
) -> ConsensusResult:
    """Assemble a forward/reverse read file pair and optionally write FASTA/FASTQ consensus files."""
    fwd_p = Path(fwd_path)
    rev_p = Path(rev_path)

    _, fwd_seq, fwd_quals = _read_seq_and_quals(fwd_p)
    _, rev_seq, rev_quals = _read_seq_and_quals(rev_p)

    res = assemble_sequences(
        fwd_seq,
        fwd_quals,
        rev_seq,
        rev_quals,
        min_overlap=min_overlap,
        min_identity=min_identity,
    )

    if write_outputs:
        target_dir = Path(out_dir) if out_dir is not None else fwd_p.parent
        target_dir.mkdir(parents=True, exist_ok=True)
        name = sample_name
        if not name:
            paired = pair_reads([fwd_p, rev_p])
            name = paired[0][0] if paired else f"{fwd_p.stem}_{rev_p.stem}"

        fasta_path = target_dir / f"{name}_consensus.fasta"
        fastq_path = target_dir / f"{name}_consensus.fastq"
        fasta_path.write_text(format_fasta(name, res.consensus_seq), encoding="utf-8")
        fastq_path.write_text(
            format_fastq(name, res.consensus_seq, res.consensus_quals), encoding="utf-8"
        )

    return res


def batch_assemble(
    input_source: Union[str, Path, Sequence[Union[str, Path]]],
    out_dir: Optional[Union[str, Path]] = None,
    min_overlap: int = 20,
    min_identity: float = 0.75,
) -> List[Tuple[str, Path, Path, ConsensusResult]]:
    """Discover forward/reverse pairs from a directory or file list and assemble each pair."""
    if isinstance(input_source, (str, Path)):
        root = Path(input_source)
        files = sorted(
            p
            for p in root.iterdir()
            if p.is_file()
            and p.suffix.lower() in SUPPORTED_READ_EXTS
            and "_consensus." not in p.name
        )
        default_out = root / "consensus"
    else:
        files = [Path(p) for p in input_source]
        default_out = (files[0].parent / "consensus") if files else Path("consensus")

    target_dir = Path(out_dir) if out_dir is not None else default_out
    pairs = pair_reads(files)
    results: List[Tuple[str, Path, Path, ConsensusResult]] = []

    if not pairs:
        return results

    core = get_core_module()
    if core is not None and hasattr(core, "batch_assemble_py"):
        payload_pairs = []
        for sample_base, fwd_p, rev_p in pairs:
            _, fwd_seq, fwd_quals = _read_seq_and_quals(fwd_p)
            _, rev_seq, rev_quals = _read_seq_and_quals(rev_p)
            payload_pairs.append(
                (
                    sample_base,
                    fwd_seq,
                    [int(q) for q in fwd_quals],
                    rev_seq,
                    [int(q) for q in rev_quals],
                )
            )
        rust_results = core.batch_assemble_py(
            payload_pairs,
            int(min_overlap),
            float(min_identity),
        )
        target_dir.mkdir(parents=True, exist_ok=True)
        for item in rust_results:
            if not item.get("ok"):
                raise ValueError(item.get("error", f"Assembly failed for {item.get('sample_name')}"))
            sample_base = str(item["sample_name"])
            res = ConsensusResult(
                consensus_seq=str(item["consensus_seq"]),
                consensus_quals=[int(q) for q in item["consensus_quals"]],
                overlap_len=int(item["overlap_len"]),
                identity_pct=float(item["identity_pct"]),
                forward_len=int(item["forward_len"]),
                reverse_len=int(item["reverse_len"]),
                conflicts=int(item["conflicts"]),
            )
            fasta_path = target_dir / f"{sample_base}_consensus.fasta"
            fastq_path = target_dir / f"{sample_base}_consensus.fastq"
            fasta_path.write_text(format_fasta(sample_base, res.consensus_seq), encoding="utf-8")
            fastq_path.write_text(
                format_fastq(sample_base, res.consensus_seq, res.consensus_quals),
                encoding="utf-8",
            )
            results.append((sample_base, fasta_path, fastq_path, res))
        return results

    for sample_base, fwd_p, rev_p in pairs:
        res = assemble_pair(
            fwd_p,
            rev_p,
            out_dir=target_dir,
            min_overlap=min_overlap,
            min_identity=min_identity,
            write_outputs=True,
            sample_name=sample_base,
        )
        results.append(
            (
                sample_base,
                target_dir / f"{sample_base}_consensus.fasta",
                target_dir / f"{sample_base}_consensus.fastq",
                res,
            )
        )

    return results

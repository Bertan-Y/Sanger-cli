"""Reference-based Sanger variant calling (SNP, INS, DEL) and export utilities."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill

from ._backend import get_core_module
from .ab1_io import parse_fasta, parse_fastq, read_ab1

_MATCH_SCORE = 2
_MISMATCH_PENALTY = -3
_GAP_PENALTY = -4


@dataclass
class VariantCall:
    """A single variant call relative to a reference sequence."""

    pos: int
    ref_base: str
    alt_base: str
    var_type: str
    qual: int
    clean_peak: bool
    support_ratio: float


def _peak_metrics(
    q_idx: int,
    p1am: Optional[Sequence[int]],
    p2am: Optional[Sequence[int]],
) -> Tuple[bool, float]:
    if p1am is None or p2am is None:
        return True, 1.0
    if q_idx >= len(p1am) or q_idx >= len(p2am):
        return True, 1.0
    a1 = int(p1am[q_idx])
    a2 = max(0, int(p2am[q_idx]))
    if a1 <= 0:
        return True, 1.0
    total = a1 + a2
    ratio = (a1 / total) if total > 0 else 1.0
    clean = a2 == 0 or (a2 / a1) < 0.25
    return clean, ratio


def _call_variants_python(
    ref_seq: str,
    query_seq: str,
    query_quals: Sequence[int],
    p1am: Optional[Sequence[int]] = None,
    p2am: Optional[Sequence[int]] = None,
) -> List[VariantCall]:
    if not ref_seq or not query_seq:
        return []

    ref_b = ref_seq.upper()
    qry_b = query_seq.upper()
    m = len(ref_b)
    n = len(qry_b)
    cols = n + 1

    dp = [0] * ((m + 1) * cols)
    tb = bytearray((m + 1) * cols)

    for i in range(1, m + 1):
        rb = ref_b[i - 1]
        row_off = i * cols
        prev_off = (i - 1) * cols
        for j in range(1, n + 1):
            qb = qry_b[j - 1]
            if rb == qb and rb != "N":
                score = _MATCH_SCORE
            elif rb == "N" or qb == "N":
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

    ops: List[Tuple[Optional[int], Optional[int]]] = []
    i, j = end_i, end_j
    while i > 0 and j > 0:
        d = tb[i * cols + j]
        if d == 0:
            ops.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif d == 1:
            ops.append((i - 1, None))
            i -= 1
        else:
            ops.append((None, j - 1))
            j -= 1
    ops.reverse()

    variants: List[VariantCall] = []
    k = 0
    while k < len(ops):
        ri, qi = ops[k]
        if ri is not None and qi is not None:
            rb = ref_b[ri]
            qb = qry_b[qi]
            if rb != qb and rb != "N" and qb != "N":
                qual = int(query_quals[qi]) if qi < len(query_quals) else 30
                clean, ratio = _peak_metrics(qi, p1am, p2am)
                variants.append(
                    VariantCall(
                        pos=ri + 1,
                        ref_base=rb,
                        alt_base=qb,
                        var_type="SNP",
                        qual=qual,
                        clean_peak=clean,
                        support_ratio=ratio,
                    )
                )
            k += 1
        elif ri is None and qi is not None:
            anchor_ri = next((r for r, _ in reversed(ops[:k]) if r is not None), 0)
            anchor_qi = next((q for _, q in reversed(ops[:k]) if q is not None), None)

            ins_bases: List[str] = []
            qual_sum = 0
            count = 0
            all_clean = True
            min_ratio = 1.0
            while k < len(ops) and ops[k][0] is None and ops[k][1] is not None:
                cqi = ops[k][1]
                assert cqi is not None
                ins_bases.append(qry_b[cqi])
                qual_sum += int(query_quals[cqi]) if cqi < len(query_quals) else 30
                count += 1
                cp, sr = _peak_metrics(cqi, p1am, p2am)
                if not cp:
                    all_clean = False
                if sr < min_ratio:
                    min_ratio = sr
                k += 1

            anchor_base = ref_b[anchor_ri]
            ins_str = "".join(ins_bases)
            if anchor_qi is not None or anchor_ri > 0:
                ref_str, alt_str = anchor_base, f"{anchor_base}{ins_str}"
            else:
                ref_str, alt_str = anchor_base, f"{ins_str}{anchor_base}"

            variants.append(
                VariantCall(
                    pos=anchor_ri + 1,
                    ref_base=ref_str,
                    alt_base=alt_str,
                    var_type="INS",
                    qual=min(255, qual_sum // count) if count > 0 else 30,
                    clean_peak=all_clean,
                    support_ratio=min_ratio,
                )
            )
        elif ri is not None and qi is None:
            anchor_ri = next((r for r, _ in reversed(ops[:k]) if r is not None), None)
            anchor_qi = next((q for _, q in reversed(ops[:k]) if q is not None), None)

            del_bases: List[str] = []
            first_ri: Optional[int] = None
            while k < len(ops) and ops[k][0] is not None and ops[k][1] is None:
                cri = ops[k][0]
                assert cri is not None
                if first_ri is None:
                    first_ri = cri
                del_bases.append(ref_b[cri])
                k += 1

            del_str = "".join(del_bases)
            if anchor_ri is not None:
                anchor_base = ref_b[anchor_ri]
                pos = anchor_ri + 1
                ref_str = f"{anchor_base}{del_str}"
                alt_str = anchor_base
            else:
                pos = (first_ri or 0) + 1
                ref_str = del_str
                alt_str = "-"

            if anchor_qi is not None:
                qual = int(query_quals[anchor_qi]) if anchor_qi < len(query_quals) else 30
                clean, ratio = _peak_metrics(anchor_qi, p1am, p2am)
            else:
                qual, clean, ratio = 30, True, 1.0

            variants.append(
                VariantCall(
                    pos=pos,
                    ref_base=ref_str,
                    alt_base=alt_str,
                    var_type="DEL",
                    qual=qual,
                    clean_peak=clean,
                    support_ratio=ratio,
                )
            )
        else:
            k += 1

    return variants


def call_variants(
    ref_seq: str,
    query_seq: str,
    query_quals: Sequence[int],
    p1am: Optional[Sequence[int]] = None,
    p2am: Optional[Sequence[int]] = None,
) -> List[VariantCall]:
    """Call SNP, INS, and DEL variants of `query_seq` against `ref_seq`."""
    core = get_core_module()
    if core is not None and hasattr(core, "call_variants_py"):
        raw = core.call_variants_py(
            ref_seq,
            query_seq,
            [int(q) for q in query_quals],
            [int(v) for v in p1am] if p1am is not None else None,
            [int(v) for v in p2am] if p2am is not None else None,
        )
        return [
            VariantCall(
                pos=int(item["pos"]),
                ref_base=str(item["ref_base"]),
                alt_base=str(item["alt_base"]),
                var_type=str(item["var_type"]),
                qual=int(item["qual"]),
                clean_peak=bool(item["clean_peak"]),
                support_ratio=float(item["support_ratio"]),
            )
            for item in raw
        ]
    return _call_variants_python(ref_seq, query_seq, query_quals, p1am=p1am, p2am=p2am)


def call_variants_from_file(
    sample_path: Union[str, Path],
    ref_fasta_path: Union[str, Path],
) -> List[VariantCall]:
    """Read a sample (`.ab1`, `.fastq`, `.fasta`) and a reference FASTA, then call variants."""
    s_path = Path(sample_path)
    r_path = Path(ref_fasta_path)

    ref_records = parse_fasta(r_path.read_text(encoding="utf-8", errors="replace"))
    if not ref_records:
        raise ValueError(f"No reference sequences found in {r_path}")
    ref_seq = ref_records[0][2]

    ext = s_path.suffix.lower()
    p1am: Optional[List[int]] = None
    p2am: Optional[List[int]] = None

    if ext == ".ab1":
        rec = read_ab1(s_path)
        query_seq = rec.sequence
        query_quals = list(rec.qualities) if rec.qualities else [30] * len(query_seq)
        p1am = list(rec.p1am) if rec.p1am else None
        p2am = list(rec.p2am) if rec.p2am else None
    elif ext in {".fastq", ".fq"}:
        records = parse_fastq(s_path.read_text(encoding="utf-8", errors="replace"))
        if not records:
            raise ValueError(f"No FASTQ records found in {s_path}")
        _sid, query_seq, query_quals = records[0]
    elif ext in {".fasta", ".fa", ".fna"}:
        records = parse_fasta(s_path.read_text(encoding="utf-8", errors="replace"))
        if not records:
            raise ValueError(f"No FASTA records found in {s_path}")
        query_seq = records[0][2]
        query_quals = [40] * len(query_seq)
    else:
        raise ValueError(f"Unsupported sample file extension: {s_path}")

    return call_variants(ref_seq, query_seq, query_quals, p1am=p1am, p2am=p2am)


def export_variants_tsv(
    variants: Sequence[VariantCall],
    out_path: Union[str, Path],
    sample_name: str = "sample",
) -> Path:
    """Export variant calls to a tab-separated (TSV) file."""
    dst = Path(out_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    lines = ["Sample\tPos\tRef\tAlt\tType\tQual\tCleanPeak\tSupportRatio"]
    for v in variants:
        lines.append(
            f"{sample_name}\t{v.pos}\t{v.ref_base}\t{v.alt_base}\t"
            f"{v.var_type}\t{v.qual}\t{str(v.clean_peak).lower()}\t{v.support_ratio:.4f}"
        )
    dst.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return dst


def export_variants_vcf(
    variants: Sequence[VariantCall],
    out_path: Union[str, Path],
    sample_name: str = "sample",
    chrom: str = "REF",
) -> Path:
    """Export variant calls to a standard VCFv4.2 file."""
    dst = Path(out_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "##fileformat=VCFv4.2",
        "##source=sanger-cli",
        '##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant type (SNP, INS, DEL)">',
        '##INFO=<ID=CLEAN_PEAK,Number=1,Type=String,Description="Chromatogram peak cleanliness">',
        '##INFO=<ID=SR,Number=1,Type=Float,Description="Primary/total peak support ratio">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Phred quality">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}",
    ]
    for v in variants:
        flt = "PASS" if v.clean_peak else "MIXED_PEAK"
        info = f"TYPE={v.var_type};CLEAN_PEAK={str(v.clean_peak).lower()};SR={v.support_ratio:.4f}"
        lines.append(
            f"{chrom}\t{v.pos}\t.\t{v.ref_base}\t{v.alt_base}\t{v.qual}\t{flt}\t{info}\tGQ\t{v.qual}"
        )
    dst.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return dst


def export_variants_excel(
    variants_by_sample: Union[Sequence[VariantCall], Dict[str, Sequence[VariantCall]]],
    out_path: Union[str, Path],
    sample_name: str = "sample",
) -> Path:
    """Export variant calls to a styled Excel (.xlsx) workbook using openpyxl."""
    dst = Path(out_path)
    dst.parent.mkdir(parents=True, exist_ok=True)

    if isinstance(variants_by_sample, dict):
        grouped = variants_by_sample
    else:
        grouped = {sample_name: list(variants_by_sample)}

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Variants"

    headers = ["Sample", "Pos (1-based)", "Ref", "Alt", "Type", "Phred Qual", "Clean Peak", "Support Ratio"]
    header_fill = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
    header_font = Font(color="FFFFFF", bold=True, size=11)

    ws.append(headers)
    for col_idx in range(1, len(headers) + 1):
        cell = ws.cell(row=1, column=col_idx)
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center", vertical="center")

    for s_name, calls in grouped.items():
        for v in calls:
            ws.append(
                [
                    s_name,
                    v.pos,
                    v.ref_base,
                    v.alt_base,
                    v.var_type,
                    v.qual,
                    "Yes" if v.clean_peak else "No",
                    round(v.support_ratio, 4),
                ]
            )

    ws.freeze_panes = "A2"
    for col in ws.columns:
        max_len = max((len(str(c.value or "")) for c in col), default=8)
        ws.column_dimensions[col[0].column_letter].width = min(40, max(12, max_len + 3))

    wb.save(dst)
    return dst


_CODON_TABLE: Dict[str, str] = {
    "TTT": "Phe", "TTC": "Phe", "TTA": "Leu", "TTG": "Leu",
    "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile", "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr", "TAA": "Ter", "TAG": "Ter",
    "CAT": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys", "TGA": "Ter", "TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGT": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}

_REVCOMP_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass
class AnnotatedVariant:
    """VariantCall annotated with CDS codon/amino-acid consequence."""

    variant: VariantCall
    effect: str  # synonymous | missense | nonsense | frameshift | inframe_indel | noncoding
    hgvs_c: str
    hgvs_p: str


def parse_cds_spec(spec: str) -> Tuple[int, int, str]:
    """Parse 'START:END' or 'START:END:+|-' (1-based closed) into (start, end, strand)."""
    parts = spec.strip().split(":")
    if len(parts) not in (2, 3):
        raise ValueError(f"Invalid --cds spec {spec!r}; expected START:END or START:END:+|-")
    start = int(parts[0])
    end = int(parts[1])
    strand = parts[2] if len(parts) == 3 else "+"
    if strand not in ("+", "-"):
        raise ValueError(f"Invalid strand {strand!r}; expected '+' or '-'")
    if start < 1 or end < start:
        raise ValueError(f"Invalid CDS range {start}:{end}")
    return start, end, strand


def annotate_cds_variants(
    variants: Sequence[VariantCall],
    ref_seq: str,
    cds_start: int,
    cds_end: int,
    strand: str = "+",
) -> List[AnnotatedVariant]:
    """Annotate variants with CDS codon/amino-acid effects (synonymous/missense/nonsense/frameshift)."""
    ref = ref_seq.upper()
    cds_region = ref[cds_start - 1 : cds_end]
    if strand == "-":
        cds_region = cds_region.translate(_REVCOMP_MAP)[::-1]

    annotated: List[AnnotatedVariant] = []
    for v in variants:
        if v.pos < cds_start or v.pos > cds_end:
            annotated.append(
                AnnotatedVariant(variant=v, effect="noncoding", hgvs_c="", hgvs_p="")
            )
            continue

        if strand == "+":
            c_pos = v.pos - cds_start + 1
            ref_b = v.ref_base.upper()
            alt_b = v.alt_base.upper()
        else:
            c_pos = cds_end - v.pos + 1
            ref_b = v.ref_base.upper().translate(_REVCOMP_MAP)[::-1]
            alt_b = v.alt_base.upper().translate(_REVCOMP_MAP)[::-1]

        delta = len(alt_b) - len(ref_b)
        if v.var_type in ("INS", "DEL") and delta != 0:
            aa_pos = ((c_pos - 1) // 3) + 1
            if abs(delta) % 3 != 0:
                annotated.append(
                    AnnotatedVariant(
                        variant=v,
                        effect="frameshift",
                        hgvs_c=f"c.{c_pos}{ref_b}>{alt_b}",
                        hgvs_p=f"p.{aa_pos}fs",
                    )
                )
            else:
                annotated.append(
                    AnnotatedVariant(
                        variant=v,
                        effect="inframe_indel",
                        hgvs_c=f"c.{c_pos}{ref_b}>{alt_b}",
                        hgvs_p=f"p.{aa_pos}indel",
                    )
                )
            continue

        # SNP codon lookup
        idx0 = c_pos - 1
        codon_idx = (idx0 // 3) * 3
        frame = idx0 % 3
        if codon_idx + 3 > len(cds_region) or len(alt_b) != 1:
            annotated.append(
                AnnotatedVariant(
                    variant=v,
                    effect="noncoding",
                    hgvs_c=f"c.{c_pos}{ref_b}>{alt_b}",
                    hgvs_p="",
                )
            )
            continue

        ref_codon = cds_region[codon_idx : codon_idx + 3]
        alt_codon = ref_codon[:frame] + alt_b + ref_codon[frame + 1 :]
        ref_aa = _CODON_TABLE.get(ref_codon, "Xaa")
        alt_aa = _CODON_TABLE.get(alt_codon, "Xaa")
        aa_pos = (codon_idx // 3) + 1

        if ref_aa == alt_aa:
            effect = "synonymous"
            hgvs_p = f"p.{ref_aa}{aa_pos}="
        elif alt_aa == "Ter":
            effect = "nonsense"
            hgvs_p = f"p.{ref_aa}{aa_pos}*"
        else:
            effect = "missense"
            hgvs_p = f"p.{ref_aa}{aa_pos}{alt_aa}"

        annotated.append(
            AnnotatedVariant(
                variant=v,
                effect=effect,
                hgvs_c=f"c.{c_pos}{ref_b}>{alt_b}",
                hgvs_p=hgvs_p,
            )
        )

    return annotated


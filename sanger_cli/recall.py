"""Phase-tracking + 2. türev tabanlı Sanger (.ab1) Base Recall motoru."""

from __future__ import annotations

import math
import statistics
from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

from . import _backend
from .ab1_io import (
    ETYPE_CHAR,
    ETYPE_FLOAT,
    ETYPE_SHORT,
    AbifRecord,
    format_fasta,
    format_fastq,
    read_ab1,
    write_updated_ab1,
)
from .i18n import t

_BASELINE_HALF_WIN = 25

_IUPAC_MAP: Dict[Tuple[str, str], str] = {
    ("A", "G"): "R",
    ("G", "A"): "R",
    ("C", "T"): "Y",
    ("T", "C"): "Y",
    ("G", "C"): "S",
    ("C", "G"): "S",
    ("A", "T"): "W",
    ("T", "A"): "W",
    ("G", "T"): "K",
    ("T", "G"): "K",
    ("A", "C"): "M",
    ("C", "A"): "M",
}


@dataclass
class RecallParams:
    """Configurable parameters for Sanger base re-calling."""

    start_mode: str = "after_last_called"  # "after_last_called" | "full_trace"
    start_point: int = 0  # 0 = auto
    end_point: int = 0  # 0 = end of trace
    target_spacing: float = 0.0  # 0.0 = auto-estimate from median PLOC spacing (fallback 11.5)
    min_spacing: float = 10.5
    max_spacing: float = 12.8
    adapt_rate: float = 0.10
    curv_weight: float = 1.5
    min_amp: int = 20
    win_left: float = 0.38
    win_right: float = 0.42
    baseline_subtract: bool = False
    smooth: bool = False
    mixed_peak_ratio: float = 0.0


@dataclass
class RecallResult:
    """Summary and output file paths of a base recall run."""

    source_path: Path
    recalled_ab1: Path
    recalled_fasta: Path
    recalled_fastq: Path
    rescued_fasta: Optional[Path]
    original_len: int
    recalled_len: int
    rescued_len: int
    estimated_spacing: float
    mixed_peak_count: int = 0


def _baseline_subtract_trace(trace: List[int]) -> List[int]:
    """Subtract rolling-window minimum baseline from a single trace channel."""
    n = len(trace)
    if n == 0:
        return []
    out: List[int] = []
    dq: deque[int] = deque()
    init_end = min(n - 1, _BASELINE_HALF_WIN)
    for idx in range(init_end + 1):
        while dq and trace[dq[-1]] >= trace[idx]:
            dq.pop()
        dq.append(idx)

    for i in range(n):
        right = i + _BASELINE_HALF_WIN
        if right < n and right > init_end:
            while dq and trace[dq[-1]] >= trace[right]:
                dq.pop()
            dq.append(right)
        left = i - _BASELINE_HALF_WIN
        while dq and dq[0] < left:
            dq.popleft()
        base = trace[dq[0]] if dq else 0
        val = trace[i] - base
        out.append(val if val > 0 else 0)
    return out


def _savgol_smooth_trace(trace: List[int]) -> List[int]:
    """Apply 5-point Savitzky-Golay smoothing ([-3, 12, 17, 12, -3] / 35)."""
    n = len(trace)
    if n < 5:
        return list(trace)
    out = list(trace)
    for i in range(2, n - 2):
        num = (
            -3 * trace[i - 2]
            + 12 * trace[i - 1]
            + 17 * trace[i]
            + 12 * trace[i + 1]
            - 3 * trace[i + 2]
        )
        out[i] = int(round(num / 35.0))
    return out


def _iupac_code(b1: str, b2: str) -> Optional[str]:
    """Map two distinct DNA bases to their IUPAC ambiguity code."""
    return _IUPAC_MAP.get((b1.upper(), b2.upper()))


def _estimate_spacing(ploc: List[int], params: RecallParams) -> float:
    """Estimate base spacing from median PLOC differences, or use target_spacing."""
    if params.target_spacing > 0.0:
        return max(params.min_spacing, min(params.max_spacing, params.target_spacing))

    if len(ploc) >= 5:
        diffs = [
            ploc[i + 1] - ploc[i]
            for i in range(len(ploc) - 1)
            if 5 <= (ploc[i + 1] - ploc[i]) <= 25
        ]
        if diffs:
            med = float(statistics.median(diffs))
            return max(params.min_spacing, min(params.max_spacing, med))

    return max(params.min_spacing, min(params.max_spacing, 11.5))


def _estimate_phred(amp1: int, amp2: int, min_amp: int) -> int:
    """Estimate a Phred quality score (2..45) from primary and secondary peak amplitudes."""
    if amp1 < min_amp:
        return 2

    ratio = max(0.0, amp2) / max(1.0, float(amp1))
    purity = max(0.0, 1.0 - ratio)
    snr_score = min(1.0, math.log10(max(1.0, float(amp1))) / 3.3)
    qv = int(round(6.0 + 38.0 * (0.65 * purity + 0.35 * snr_score)))
    return max(2, min(45, qv))


def _dict_to_recall_result(d: dict) -> RecallResult:
    return RecallResult(
        source_path=Path(d["source_path"]),
        recalled_ab1=Path(d["recalled_ab1"]),
        recalled_fasta=Path(d["recalled_fasta"]),
        recalled_fastq=Path(d["recalled_fastq"]),
        rescued_fasta=Path(d["rescued_fasta"]) if d.get("rescued_fasta") else None,
        original_len=int(d["original_len"]),
        recalled_len=int(d["recalled_len"]),
        rescued_len=int(d["rescued_len"]),
        estimated_spacing=float(d["estimated_spacing"]),
        mixed_peak_count=int(d.get("mixed_peak_count", 0)),
    )


def recall_ab1(
    ab1_path: Union[str, Path],
    params: Optional[RecallParams] = None,
    out_dir: Optional[Union[str, Path]] = None,
) -> RecallResult:
    """Perform phase-tracking + 2nd-derivative base re-calling on an .ab1 file."""
    cfg = params or RecallParams()
    src = Path(ab1_path)

    core = _backend.get_core_module()
    if core is not None and hasattr(core, "recall_ab1_py"):
        out_str = str(out_dir) if out_dir is not None else None
        d = core.recall_ab1_py(
            str(src),
            out_dir=out_str,
            start_mode=cfg.start_mode,
            start_point=cfg.start_point,
            end_point=cfg.end_point,
            target_spacing=cfg.target_spacing,
            min_spacing=cfg.min_spacing,
            max_spacing=cfg.max_spacing,
            adapt_rate=cfg.adapt_rate,
            curv_weight=cfg.curv_weight,
            min_amp=cfg.min_amp,
            win_left=cfg.win_left,
            win_right=cfg.win_right,
            baseline_subtract=cfg.baseline_subtract,
            smooth=cfg.smooth,
            mixed_peak_ratio=cfg.mixed_peak_ratio,
        )
        return _dict_to_recall_result(d)

    rec: AbifRecord = read_ab1(src)

    if len(rec.raw_traces) < 4 or any(len(tr) < 10 for tr in rec.raw_traces):
        raise ValueError(t("recall.err.no_traces", filename=src.name))

    traces = [list(tr) for tr in rec.raw_traces[:4]]
    if cfg.baseline_subtract:
        traces = [_baseline_subtract_trace(tr) for tr in traces]
    if cfg.smooth:
        traces = [_savgol_smooth_trace(tr) for tr in traces]

    fwo = rec.fwo if len(rec.fwo) == 4 else "GATC"
    trace_len = min(len(tr) for tr in traces)

    spacing = _estimate_spacing(rec.peak_locations, cfg)
    init_spacing = spacing

    orig_len = len(rec.sequence)
    if cfg.start_mode == "after_last_called" and orig_len > 0 and rec.peak_locations:
        seq_chars: List[str] = list(rec.sequence)
        ploc_list: List[int] = list(rec.peak_locations[:orig_len])
        pcon_list: List[int] = list(rec.qualities[:orig_len])
        if len(pcon_list) < orig_len:
            pcon_list.extend([20] * (orig_len - len(pcon_list)))

        p1am_list = list(rec.p1am[:orig_len]) if len(rec.p1am) >= orig_len else [100] * orig_len
        p2am_list = list(rec.p2am[:orig_len]) if len(rec.p2am) >= orig_len else [0] * orig_len
        p2ba_chars = list(rec.p2ba[:orig_len]) if len(rec.p2ba) >= orig_len else ["N"] * orig_len
        p1rl_list = list(rec.p1rl[:orig_len]) if len(rec.p1rl) >= orig_len else list(ploc_list)
        p1wd_list = list(rec.p1wd[:orig_len]) if len(rec.p1wd) >= orig_len else [6] * orig_len
        p2rl_list = list(rec.p2rl[:orig_len]) if len(rec.p2rl) >= orig_len else list(ploc_list)

        pos = float(ploc_list[-1]) + spacing
        prev_peak: Optional[int] = ploc_list[-1]
    else:
        seq_chars = []
        ploc_list = []
        pcon_list = []
        p1am_list = []
        p2am_list = []
        p2ba_chars = []
        p1rl_list = []
        p1wd_list = []
        p2rl_list = []

        if cfg.start_point > 0:
            pos = float(cfg.start_point)
        elif rec.b1pt > 0:
            pos = float(rec.b1pt)
        elif rec.aspt > 0:
            pos = float(rec.aspt)
        else:
            pos = 1500.0
        pos = max(2.0, min(float(trace_len - 3), pos))
        prev_peak = None

    end_pos = float(cfg.end_point) if cfg.end_point > 0 else float(trace_len - 2)
    end_pos = min(float(trace_len - 2), end_pos)

    rescued_chars: List[str] = []
    mixed_peak_count = 0

    while pos < end_pos:
        w_left = max(1, int(round(pos - cfg.win_left * spacing)))
        w_right = min(trace_len - 2, int(round(pos + cfg.win_right * spacing)))
        if w_left > w_right:
            break

        best_per_ch: List[Tuple[float, int, int]] = []
        for ch in range(4):
            tr = traces[ch]
            best_score = -1e18
            best_t = w_left
            best_amp = tr[w_left]
            for idx in range(w_left, w_right + 1):
                amp = tr[idx]
                d2 = tr[idx + 1] - 2 * amp + tr[idx - 1]
                curv = -d2 if d2 < 0 else 0
                score = float(amp) + cfg.curv_weight * float(curv)
                if score > best_score:
                    best_score = score
                    best_t = idx
                    best_amp = amp
            best_per_ch.append((best_score, best_amp, best_t))

        ranked = sorted(
            [(best_per_ch[c][0], best_per_ch[c][1], best_per_ch[c][2], c) for c in range(4)],
            key=lambda x: x[0],
            reverse=True,
        )
        _s1, amp1, t1, ch1 = ranked[0]
        _s2, amp2, t2, ch2 = ranked[1]

        if amp1 < cfg.min_amp:
            base = "N"
            peak_pos = int(round(pos))
            qv = 2
            p2_base = fwo[ch2]
            pos = pos + spacing
            prev_peak = None
        else:
            b1 = fwo[ch1]
            p2_base = fwo[ch2]
            if (
                cfg.mixed_peak_ratio > 0.0
                and amp1 > 0
                and amp2 > 0
                and (float(amp2) / float(amp1)) >= cfg.mixed_peak_ratio
            ):
                iupac = _iupac_code(b1, p2_base)
                if iupac is not None:
                    base = iupac
                    mixed_peak_count += 1
                else:
                    base = b1
            else:
                base = b1
            peak_pos = t1
            qv = _estimate_phred(amp1, amp2, cfg.min_amp)

            if prev_peak is not None:
                step = float(peak_pos - prev_peak)
                if cfg.min_spacing <= step <= cfg.max_spacing:
                    spacing = (1.0 - cfg.adapt_rate) * spacing + cfg.adapt_rate * step
                    spacing = max(cfg.min_spacing, min(cfg.max_spacing, spacing))
            prev_peak = peak_pos
            pos = float(peak_pos) + spacing

        seq_chars.append(base)
        rescued_chars.append(base)
        ploc_list.append(peak_pos)
        pcon_list.append(qv)
        p1am_list.append(int(max(-32768, min(32767, amp1))))
        p2am_list.append(int(max(-32768, min(32767, amp2))))
        p2ba_chars.append(p2_base)
        p1rl_list.append(peak_pos)
        p1wd_list.append(max(2, int(round(spacing * 0.5))))
        p2rl_list.append(t2)

    new_seq = "".join(seq_chars)
    p2ba_str = "".join(p2ba_chars)

    target_dir = Path(out_dir) if out_dir is not None else src.parent / "base_recall"
    fasta_dir = target_dir / "fasta"
    fastq_dir = target_dir / "fastq"
    target_dir.mkdir(parents=True, exist_ok=True)
    fasta_dir.mkdir(parents=True, exist_ok=True)
    fastq_dir.mkdir(parents=True, exist_ok=True)
    stem = src.stem

    recalled_ab1 = target_dir / f"{stem}_recalled.ab1"
    recalled_fasta = fasta_dir / f"{stem}_recalled.fasta"
    recalled_fastq = fastq_dir / f"{stem}_recalled.fastq"

    updates = {
        ("PBAS", 1): (ETYPE_CHAR, new_seq),
        ("PBAS", 2): (ETYPE_CHAR, new_seq),
        ("PLOC", 1): (ETYPE_SHORT, ploc_list),
        ("PLOC", 2): (ETYPE_SHORT, ploc_list),
        ("PCON", 1): (ETYPE_CHAR, bytes(pcon_list)),
        ("PCON", 2): (ETYPE_CHAR, bytes(pcon_list)),
        ("P1AM", 1): (ETYPE_SHORT, p1am_list),
        ("P1RL", 1): (ETYPE_SHORT, p1rl_list),
        ("P1WD", 1): (ETYPE_SHORT, p1wd_list),
        ("P2AM", 1): (ETYPE_SHORT, p2am_list),
        ("P2BA", 1): (ETYPE_CHAR, p2ba_str),
        ("P2RL", 1): (ETYPE_SHORT, p2rl_list),
        ("SPAC", 1): (ETYPE_FLOAT, float(spacing)),
        ("SPAC", 3): (ETYPE_FLOAT, float(spacing)),
    }

    write_updated_ab1(src, recalled_ab1, updates)
    recalled_fasta.write_text(format_fasta(rec.sample_id, new_seq), encoding="utf-8")
    recalled_fastq.write_text(format_fastq(rec.sample_id, new_seq, pcon_list), encoding="utf-8")

    rescued_fasta: Optional[Path] = None
    if cfg.start_mode == "after_last_called":
        rescued_fasta = fasta_dir / f"{stem}_kurtarilan_kisim.fasta"
        rescued_seq = "".join(rescued_chars)
        header = f"{rec.sample_id}_kurtarilan rescued_bases={len(rescued_seq)}"
        rescued_fasta.write_text(format_fasta(header, rescued_seq), encoding="utf-8")

    return RecallResult(
        source_path=src,
        recalled_ab1=recalled_ab1,
        recalled_fasta=recalled_fasta,
        recalled_fastq=recalled_fastq,
        rescued_fasta=rescued_fasta,
        original_len=orig_len,
        recalled_len=len(new_seq),
        rescued_len=len(rescued_chars),
        estimated_spacing=round(init_spacing, 2),
        mixed_peak_count=mixed_peak_count,
    )


def batch_recall_ab1(
    paths: Sequence[Union[str, Path]],
    params: Optional[RecallParams] = None,
    out_dir: Optional[Union[str, Path]] = None,
) -> List[RecallResult]:
    """Run `recall_ab1` in parallel (Rust/Rayon) or sequentially (Python) across multiple files."""
    cfg = params or RecallParams()
    core = _backend.get_core_module()
    if core is not None and hasattr(core, "batch_recall_ab1_py"):
        out_str = str(out_dir) if out_dir is not None else None
        raw_list = core.batch_recall_ab1_py(
            [str(p) for p in paths],
            out_dir=out_str,
            start_mode=cfg.start_mode,
            start_point=cfg.start_point,
            end_point=cfg.end_point,
            target_spacing=cfg.target_spacing,
            min_spacing=cfg.min_spacing,
            max_spacing=cfg.max_spacing,
            adapt_rate=cfg.adapt_rate,
            curv_weight=cfg.curv_weight,
            min_amp=cfg.min_amp,
            win_left=cfg.win_left,
            win_right=cfg.win_right,
            baseline_subtract=cfg.baseline_subtract,
            smooth=cfg.smooth,
            mixed_peak_ratio=cfg.mixed_peak_ratio,
        )
        return [_dict_to_recall_result(d) for d in raw_list]

    return [recall_ab1(p, params=cfg, out_dir=out_dir) for p in paths]

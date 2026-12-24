"""Terminal chromatogram, quality-colored sequence, and Phred bar renderer.

Uses strictly 1-cell monospace Unicode glyphs (no Braille U+2800..U+28FF) so
borders and aligned columns stay pixel-perfect across Linux, macOS, and Windows.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Set, Tuple

from ..ab1_io import parse_fastq, read_ab1
from ..i18n import t
from ..qc import SampleQC
from .quality import base_quality_tier
from .theme import pad_visible, style, truncate_plain

_BLOCKS = "▁▂▃▄▅▆▇█"
_CHANNELS = ("A", "T", "G", "C")
_ROW_LABEL_WIDTH = 5  # e.g. "Baz  ", "Pik  ", "QV   ", "Het  "


@dataclass
class TracePreviewData:
    """Minimal sequence + trace data needed for terminal preview rendering."""

    filename: str
    sequence: str
    qualities: List[int]
    peak_locations: List[int]
    traces: Optional[Dict[str, List[int]]]
    is_ab1: bool


def load_sample_trace_data(sample: SampleQC) -> Optional[TracePreviewData]:
    """Load sequence/quality and optional AB1 trace channels for a SampleQC item."""
    path = sample.path
    if path is None or not path.is_file():
        return None
    ext = path.suffix.lower()
    try:
        if ext == ".ab1":
            rec = read_ab1(path)
            traces = rec.traces if rec.traces and all(ch in rec.traces for ch in _CHANNELS) else None
            return TracePreviewData(
                filename=sample.filename,
                sequence=rec.sequence.upper(),
                qualities=[int(q) for q in rec.qualities],
                peak_locations=[int(p) for p in rec.peak_locations],
                traces={ch: list(traces[ch]) for ch in _CHANNELS} if traces else None,
                is_ab1=True,
            )
        if ext in (".fastq", ".fq"):
            records = parse_fastq(path.read_text(encoding="utf-8", errors="replace"))
            if not records:
                return None
            _rec_id, seq, quals = records[0]
            return TracePreviewData(
                filename=sample.filename,
                sequence=seq.upper(),
                qualities=[int(q) for q in quals],
                peak_locations=[],
                traces=None,
                is_ab1=False,
            )
    except Exception:
        return None
    return None


def pick_interesting_window(
    seq: str,
    quals: Sequence[int],
    window_bases: int = 24,
) -> int:
    """Pick a window start highlighting the first low-quality or ambiguous transition."""
    n = len(seq)
    if n <= window_bases:
        return 0
    for idx in range(min(20, n), n):
        q = quals[idx] if idx < len(quals) else 0
        b = seq[idx].upper()
        if q < 20 or b not in "ACGT":
            return max(0, min(idx - 6, n - window_bases))
    return min(40, max(0, (n - window_bases) // 4))


def _row_prefix(label: str, *, use_color: Optional[bool] = None) -> str:
    """Format a fixed-width row label prefix so every aligned track starts at the same column."""
    padded = truncate_plain(label, _ROW_LABEL_WIDTH - 1).ljust(_ROW_LABEL_WIDTH)
    return style(padded, "muted", use_color=use_color)


def _compute_peak_metrics(
    data: TracePreviewData,
    start_idx: int,
    seq_slice: str,
) -> Tuple[List[int], List[str], Set[int]]:
    """Compute per-base normalized peak amplitudes (0..7), dominant channels, and mixed/het indices."""
    n_bases = len(seq_slice)
    mixed: Set[int] = set()
    dominant_ch: List[str] = []
    raw_amps: List[float] = []

    has_trace = bool(data.traces and data.peak_locations)
    raw_len = min(len(data.traces[ch]) for ch in _CHANNELS) if has_trace and data.traces else 0

    for bi in range(n_bases):
        b = seq_slice[bi].upper()
        gi = start_idx + bi
        if b not in _CHANNELS:
            mixed.add(bi)

        if has_trace and data.traces and raw_len > 0 and gi < len(data.peak_locations):
            idx = max(0, min(raw_len - 1, data.peak_locations[gi]))
            ch_vals = [(data.traces[ch][idx], ch) for ch in _CHANNELS]
            ch_vals.sort(key=lambda item: item[0], reverse=True)
            top_v, top_ch = ch_vals[0]
            sec_v = ch_vals[1][0] if len(ch_vals) > 1 else 0
            raw_amps.append(float(max(0, top_v)))
            dominant_ch.append(top_ch)
            if top_v > 0 and (sec_v / top_v) >= 0.35:
                mixed.add(bi)
        else:
            raw_amps.append(0.0)
            dominant_ch.append(b if b in _CHANNELS else "N")

    max_amp = max(raw_amps) if raw_amps else 0.0
    levels: List[int] = []
    for val in raw_amps:
        if max_amp <= 0.0:
            levels.append(0)
        else:
            lvl = int(round((val / max_amp) * (len(_BLOCKS) - 1)))
            levels.append(max(0, min(len(_BLOCKS) - 1, lvl)))
    return levels, dominant_ch, mixed


def _render_ruler_rows(
    start_idx: int,
    n_bases: int,
    *,
    cell_step: int = 2,
    use_color: Optional[bool] = None,
) -> Tuple[str, str]:
    """Render 1-cell position numbers and tick row aligned to base columns."""
    total_cols = n_bases * cell_step
    num_buf = [" "] * total_cols
    tick_buf = [" "] * total_cols

    for bi in range(n_bases):
        pos = start_idx + bi + 1  # 1-based sequence coordinate
        col = bi * cell_step
        if pos % 5 == 0 or bi == 0:
            tick_buf[col] = "│"
            lbl = str(pos)
            # Only write number if it fits without colliding with existing characters
            if col + len(lbl) <= total_cols and all(num_buf[col + k] == " " for k in range(len(lbl))):
                # Keep a 1-space gap from previous digits when possible
                if col == 0 or num_buf[col - 1] == " ":
                    for k, ch in enumerate(lbl):
                        num_buf[col + k] = ch

    return (
        style("".join(num_buf), "muted", use_color=use_color),
        style("".join(tick_buf), "muted", use_color=use_color),
    )


def _render_base_row(
    seq_slice: str,
    qual_slice: Sequence[int],
    *,
    cell_step: int = 2,
    color_mode: str = "quality",
    use_color: Optional[bool] = None,
) -> str:
    """Render spaced DNA base letters colored by quality or Sanger channel."""
    parts: List[str] = []
    pad = " " * max(0, cell_step - 1)
    for idx, base in enumerate(seq_slice):
        b = base.upper()
        if color_mode == "channel":
            token = f"base_{b}" if b in _CHANNELS else "base_N"
        else:
            q = qual_slice[idx] if idx < len(qual_slice) else 0
            token = base_quality_tier(q, b)
        parts.append(style(b, token, bold=True, use_color=use_color) + pad)
    return "".join(parts)


def _render_signal_row(
    levels: Sequence[int],
    dominant_ch: Sequence[str],
    mixed: Set[int],
    *,
    cell_step: int = 2,
    use_color: Optional[bool] = None,
) -> str:
    """Render 1-cell block amplitude heights for AB1 trace peaks."""
    parts: List[str] = []
    pad = " " * max(0, cell_step - 1)
    for idx, lvl in enumerate(levels):
        block = _BLOCKS[max(0, min(len(_BLOCKS) - 1, lvl))]
        ch = dominant_ch[idx] if idx < len(dominant_ch) else "N"
        if idx in mixed:
            token = "base_N"
        else:
            token = f"base_{ch}" if ch in _CHANNELS else "base_N"
        parts.append(style(block, token, use_color=use_color) + pad)
    return "".join(parts)


def _render_quality_blocks(
    seq_slice: str,
    qual_slice: Sequence[int],
    *,
    cell_step: int = 2,
    use_color: Optional[bool] = None,
) -> str:
    """Render a compact Unicode vertical quality bar row aligned under bases."""
    parts: List[str] = []
    pad = " " * max(0, cell_step - 1)
    for idx, base in enumerate(seq_slice):
        q = qual_slice[idx] if idx < len(qual_slice) else 0
        level = int(round((max(0, min(45, q)) / 45.0) * (len(_BLOCKS) - 1)))
        block = _BLOCKS[level]
        token = base_quality_tier(q, base)
        parts.append(style(block, token, use_color=use_color) + pad)
    return "".join(parts)


def _render_het_row(
    n_bases: int,
    mixed: Set[int],
    *,
    cell_step: int = 2,
    use_color: Optional[bool] = None,
) -> str:
    """Render 1-cell ▲ markers under mixed/heterozygous peaks or N calls."""
    parts: List[str] = []
    pad = " " * max(0, cell_step - 1)
    for idx in range(n_bases):
        if idx in mixed:
            parts.append(style("▲", "base_N", bold=True, use_color=use_color) + pad)
        else:
            parts.append(" " + pad)
    return "".join(parts)


def render_basic_sequence_preview(
    data: Optional[TracePreviewData],
    *,
    start_idx: Optional[int] = None,
    window_bases: int = 32,
    width: int = 78,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render font-independent, quality-colored sequence + ruler + Phred bars for Basic mode."""
    if data is None or not data.sequence:
        return [style(t("ui.basic.no_trace"), "muted", use_color=use_color)]

    cell_step = 2
    usable_cols = max(24, width - _ROW_LABEL_WIDTH)
    max_bases = max(12, min(window_bases, usable_cols // cell_step))
    n = len(data.sequence)
    if start_idx is None:
        s_idx = pick_interesting_window(data.sequence, data.qualities, window_bases=max_bases)
    else:
        s_idx = max(0, min(start_idx, max(0, n - max_bases)))
    e_idx = min(n, s_idx + max_bases)

    seq_slice = data.sequence[s_idx:e_idx]
    qual_slice = data.qualities[s_idx:e_idx]
    if len(qual_slice) < len(seq_slice):
        qual_slice = list(qual_slice) + [0] * (len(seq_slice) - len(qual_slice))

    header_left = t(
        "ui.basic.seq_header",
        filename=truncate_plain(data.filename, 28),
        start=s_idx + 1,
        end=e_idx,
    )
    legend_plain = f"■ {t('ui.quality.high_l')}  ■ {t('ui.quality.medium_l')}  ■ {t('ui.quality.low_l')}"
    legend = (
        f"{style('■', 'high', use_color=use_color)} {t('ui.quality.high_l')}  "
        f"{style('■', 'medium', use_color=use_color)} {t('ui.quality.medium_l')}  "
        f"{style('■', 'low', use_color=use_color)} {t('ui.quality.low_l')}"
    )
    gap = max(2, width - len(header_left) - len(legend_plain))

    num_row, tick_row = _render_ruler_rows(s_idx, len(seq_slice), cell_step=cell_step, use_color=use_color)
    indent = " " * _ROW_LABEL_WIDTH
    lines = [
        style(header_left, "muted", use_color=use_color) + (" " * gap) + legend,
        "",
        indent + num_row,
        indent + tick_row,
        _row_prefix(t("ui.trace.row_base"), use_color=use_color)
        + _render_base_row(seq_slice, qual_slice, cell_step=cell_step, color_mode="quality", use_color=use_color),
        _row_prefix(t("ui.trace.row_qv"), use_color=use_color)
        + _render_quality_blocks(seq_slice, qual_slice, cell_step=cell_step, use_color=use_color),
    ]
    return lines


def render_complex_chromatogram(
    data: Optional[TracePreviewData],
    *,
    start_idx: Optional[int] = None,
    window_bases: int = 38,
    width: int = 96,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render full-width, zero-Braille framed 4-channel Sanger chromatogram for Complex mode."""
    inner = max(40, width - 4)
    cell_step = 2
    usable_cols = max(24, inner - _ROW_LABEL_WIDTH)
    max_bases = max(12, min(window_bases, usable_cols // cell_step))
    border = lambda ch: style(ch, "cx_border", use_color=use_color)

    if data is None or not data.sequence:
        title = truncate_plain(f" {t('ui.complex.chrom_empty')} ", inner + 1)
        top = border("╭─") + style(title, "cx_cyan", use_color=use_color) + border("─" * max(0, inner + 1 - len(title)) + "╮")
        body = border("│ ") + pad_visible(style(t("ui.basic.no_trace"), "muted", use_color=use_color), inner) + border(" │")
        bot = border("╰" + "─" * (inner + 2) + "╯")
        return [top, body, bot]

    n = len(data.sequence)
    if start_idx is None:
        s_idx = pick_interesting_window(data.sequence, data.qualities, window_bases=max_bases)
    else:
        s_idx = max(0, min(start_idx, max(0, n - max_bases)))
    e_idx = min(n, s_idx + max_bases)
    seq_slice = data.sequence[s_idx:e_idx]
    qual_slice = data.qualities[s_idx:e_idx]
    if len(qual_slice) < len(seq_slice):
        qual_slice = list(qual_slice) + [0] * (len(seq_slice) - len(qual_slice))

    fname_max = max(16, min(36, inner - 26))
    title_plain = f" {t('ui.complex.chrom_title', filename=truncate_plain(data.filename, fname_max), start=s_idx + 1, end=e_idx)} "
    title_plain = truncate_plain(title_plain, inner + 1)
    top = (
        border("╭─")
        + style(title_plain, "cx_cyan", use_color=use_color)
        + border("─" * max(0, inner + 1 - len(title_plain)) + "╮")
    )

    num_row, tick_row = _render_ruler_rows(s_idx, len(seq_slice), cell_step=cell_step, use_color=use_color)
    levels, dominant_ch, mixed = _compute_peak_metrics(data, s_idx, seq_slice)
    indent = " " * _ROW_LABEL_WIDTH

    content: List[str] = [
        indent + num_row,
        indent + tick_row,
        _row_prefix(t("ui.trace.row_base"), use_color=use_color)
        + _render_base_row(seq_slice, qual_slice, cell_step=cell_step, color_mode="channel", use_color=use_color),
    ]
    if data.traces and data.peak_locations:
        content.append(
            _row_prefix(t("ui.trace.row_sig"), use_color=use_color)
            + _render_signal_row(levels, dominant_ch, mixed, cell_step=cell_step, use_color=use_color)
        )
    content.append(
        _row_prefix(t("ui.trace.row_qv"), use_color=use_color)
        + _render_quality_blocks(seq_slice, qual_slice, cell_step=cell_step, use_color=use_color)
    )
    content.append(
        _row_prefix(t("ui.trace.row_het"), use_color=use_color)
        + _render_het_row(len(seq_slice), mixed, cell_step=cell_step, use_color=use_color)
    )

    het_note = f"{style('▲', 'base_N', bold=True, use_color=use_color)} {style('het/N', 'base_N', use_color=use_color)}"
    legend = (
        f"{style('A', 'base_A', bold=True, use_color=use_color)} "
        f"{style('T', 'base_T', bold=True, use_color=use_color)} "
        f"{style('G', 'base_G', bold=True, use_color=use_color)} "
        f"{style('C', 'base_C', bold=True, use_color=use_color)}   "
        f"{het_note}   "
        f"{style('▁..█ Q0..45', 'muted', use_color=use_color)}   "
        f"{style(f'{s_idx + 1}..{e_idx} bp', 'muted', use_color=use_color)}"
    )
    content.append(legend)

    lines = [top]
    for row in content:
        lines.append(border("│ ") + pad_visible(row, inner) + border(" │"))
    lines.append(border("╰" + "─" * (inner + 2) + "╯"))
    return lines

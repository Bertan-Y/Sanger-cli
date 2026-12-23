"""Terminal chromatogram, quality-colored sequence, and Phred bar renderer."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

from ..ab1_io import parse_fastq, read_ab1
from ..i18n import t
from ..qc import SampleQC
from .quality import base_quality_tier
from .theme import pad_visible, style, truncate_plain

_BLOCKS = "▁▂▃▄▅▆▇█"
_BRAILLE_BASE = 0x2800
_BRAILLE_DOTS = (
    (0x01, 0x08),
    (0x02, 0x10),
    (0x04, 0x20),
    (0x40, 0x80),
)
_CHANNELS = ("A", "T", "G", "C")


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


def _sample_channel_heights(
    data: TracePreviewData,
    start_idx: int,
    end_idx: int,
    num_px: int,
    px_height: int,
) -> Tuple[List[List[int]], List[int]]:
    """Sample normalized trace heights (0..px_height-1) across num_px x-positions."""
    empty = [[0] * num_px for _ in _CHANNELS]
    if not data.traces or not data.peak_locations or end_idx <= start_idx:
        return empty, [0] * num_px

    ploc = data.peak_locations
    p_start = ploc[max(0, min(start_idx, len(ploc) - 1))]
    p_end = ploc[max(0, min(end_idx - 1, len(ploc) - 1))]
    if p_end <= p_start:
        p_end = p_start + max(1, (end_idx - start_idx) * 10)
    span_pad = max(2, int((p_end - p_start) / max(1, end_idx - start_idx) * 0.5))
    lo = max(0, p_start - span_pad)
    hi = p_end + span_pad

    raw_len = min(len(data.traces[ch]) for ch in _CHANNELS)
    if raw_len == 0:
        return empty, [0] * num_px
    hi = min(hi, raw_len - 1)
    if hi <= lo:
        return empty, [0] * num_px

    sampled: List[List[float]] = [[0.0] * num_px for _ in _CHANNELS]
    max_val = 1.0
    for x in range(num_px):
        pos = lo + (hi - lo) * (x / max(1, num_px - 1))
        idx = max(0, min(raw_len - 1, int(round(pos))))
        for ci, ch in enumerate(_CHANNELS):
            v = float(max(0, data.traces[ch][idx]))
            sampled[ci][x] = v
            if v > max_val:
                max_val = v

    heights: List[List[int]] = [[0] * num_px for _ in _CHANNELS]
    dominant = [0] * num_px
    for x in range(num_px):
        best_c = 0
        best_v = -1.0
        for ci in range(len(_CHANNELS)):
            v = sampled[ci][x]
            if v > best_v:
                best_v = v
                best_c = ci
            heights[ci][x] = max(0, min(px_height - 1, int(round((v / max_val) * (px_height - 1)))))
        dominant[x] = best_c
    return heights, dominant


def _render_braille_trace(
    data: TracePreviewData,
    start_idx: int,
    seq_slice: str,
    qual_slice: Sequence[int],
    *,
    cell_step: int = 2,
    rows: int = 3,
    color_mode: str = "quality",
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render a multi-row Unicode Braille Sanger chromatogram trace."""
    n_bases = len(seq_slice)
    if n_bases == 0 or not data.traces or not data.peak_locations:
        return []

    cols = n_bases * cell_step
    num_px = cols * 2
    px_height = rows * 4
    heights, dominant_ch = _sample_channel_heights(
        data, start_idx, start_idx + n_bases, num_px, px_height
    )

    grid = [[0] * cols for _ in range(rows)]
    for ci in range(len(_CHANNELS)):
        ch_h = heights[ci]
        for x in range(num_px):
            y1 = ch_h[x]
            y0 = ch_h[x - 1] if x > 0 else y1
            y_lo, y_hi = (y0, y1) if y0 <= y1 else (y1, y0)
            col = x // 2
            sub_x = x % 2
            for y_val in range(y_lo, y_hi + 1):
                inv_y = (px_height - 1) - y_val
                row = inv_y // 4
                sub_y = inv_y % 4
                if 0 <= row < rows and 0 <= col < cols:
                    grid[row][col] |= _BRAILLE_DOTS[sub_y][sub_x]

    # Identify heterozygous/mixed columns for complex channel view
    mixed_bases = set()
    if color_mode == "channel" and data.traces and data.peak_locations:
        raw_len = min(len(data.traces[ch]) for ch in _CHANNELS)
        for bi in range(n_bases):
            gi = start_idx + bi
            if gi < len(data.peak_locations) and raw_len > 0:
                idx = max(0, min(raw_len - 1, data.peak_locations[gi]))
                amps = sorted((data.traces[ch][idx] for ch in _CHANNELS), reverse=True)
                if amps[0] > 0 and (amps[1] / amps[0]) >= 0.35:
                    mixed_bases.add(bi)

    lines: List[str] = []
    for r in range(rows):
        parts: List[str] = []
        for col in range(cols):
            bits = grid[r][col]
            char = chr(_BRAILLE_BASE + bits) if bits else " "
            bi = min(n_bases - 1, col // cell_step)
            if color_mode == "channel":
                if bi in mixed_bases and bits:
                    token = "base_N"
                else:
                    ch_idx = dominant_ch[min(num_px - 1, col * 2)]
                    token = f"base_{_CHANNELS[ch_idx]}"
            else:
                q = qual_slice[bi] if bi < len(qual_slice) else 0
                token = base_quality_tier(q, seq_slice[bi])
            parts.append(style(char, token, use_color=use_color) if bits else " ")
        lines.append("".join(parts))
    return lines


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


def render_basic_sequence_preview(
    data: Optional[TracePreviewData],
    *,
    start_idx: Optional[int] = None,
    window_bases: int = 24,
    width: int = 78,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render calm, quality-colored sequence + Braille trace + Phred bars for Basic mode."""
    if data is None or not data.sequence:
        return [style(t("ui.basic.no_trace"), "muted", use_color=use_color)]

    cell_step = 2
    max_bases = max(12, min(window_bases, max(12, (width - 2) // cell_step)))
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
    legend = (
        f"{style('■', 'high', use_color=use_color)} {t('ui.quality.high_l')}  "
        f"{style('■', 'medium', use_color=use_color)} {t('ui.quality.medium_l')}  "
        f"{style('■', 'low', use_color=use_color)} {t('ui.quality.low_l')}"
    )
    gap = max(2, width - len(header_left) - len(f"■ {t('ui.quality.high_l')}  ■ {t('ui.quality.medium_l')}  ■ {t('ui.quality.low_l')}"))
    lines = [
        style(header_left, "muted", use_color=use_color) + (" " * gap) + legend,
        "",
        "  " + _render_base_row(seq_slice, qual_slice, cell_step=cell_step, color_mode="quality", use_color=use_color),
    ]
    if data.traces and data.peak_locations:
        trace_lines = _render_braille_trace(
            data, s_idx, seq_slice, qual_slice, cell_step=cell_step, rows=3, color_mode="quality", use_color=use_color
        )
        lines.extend("  " + ln for ln in trace_lines)
    lines.append("  " + _render_quality_blocks(seq_slice, qual_slice, cell_step=cell_step, use_color=use_color))
    return lines


def render_complex_chromatogram(
    data: Optional[TracePreviewData],
    *,
    start_idx: Optional[int] = None,
    window_bases: int = 24,
    width: int = 58,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render framed 4-channel Sanger chromatogram preview for Complex mode."""
    inner = max(36, width - 4)
    cell_step = 2
    max_bases = max(12, min(window_bases, inner // cell_step))
    border = lambda ch: style(ch, "cx_border", use_color=use_color)

    if data is None or not data.sequence:
        title = f" {t('ui.complex.chrom_empty')} "
        top = border("╭─") + style(title, "cx_cyan", use_color=use_color) + border("─" * max(1, inner + 1 - len(title)) + "╮")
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

    title_plain = f" {t('ui.complex.chrom_title', filename=truncate_plain(data.filename, 20), start=s_idx + 1, end=e_idx)} "
    title_plain = truncate_plain(title_plain, inner + 1)
    top = (
        border("╭─")
        + style(title_plain, "cx_cyan", use_color=use_color)
        + border("─" * max(0, inner + 1 - len(title_plain)) + "╮")
    )

    content: List[str] = [
        _render_base_row(seq_slice, qual_slice, cell_step=cell_step, color_mode="channel", use_color=use_color)
    ]
    if data.traces and data.peak_locations:
        content.extend(
            _render_braille_trace(
                data, s_idx, seq_slice, qual_slice, cell_step=cell_step, rows=4, color_mode="channel", use_color=use_color
            )
        )
    content.append(_render_quality_blocks(seq_slice, qual_slice, cell_step=cell_step, use_color=use_color))
    legend = (
        f"{style('A', 'base_A', bold=True, use_color=use_color)} "
        f"{style('T', 'base_T', bold=True, use_color=use_color)} "
        f"{style('G', 'base_G', bold=True, use_color=use_color)} "
        f"{style('C', 'base_C', bold=True, use_color=use_color)} "
        f"{style('het/N', 'base_N', use_color=use_color)}  "
        f"{style(f'{s_idx + 1}..{e_idx} bp', 'muted', use_color=use_color)}"
    )
    content.append(legend)

    lines = [top]
    for row in content:
        lines.append(border("│ ") + pad_visible(row, inner) + border(" │"))
    lines.append(border("╰" + "─" * (inner + 2) + "╯"))
    return lines

"""Dual-mode (Basic & Complex) main screen, QC screen, and live inspector."""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ..i18n import get_lang, t
from ..qc import QCThresholds, SampleQC
from ..report import _assign_plate_wells
from .config import get_ui_mode, toggle_ui_mode
from .plate_view import render_plate_heatmap
from .quality import classify_quality_tier, plain_fail_hint, qv_sparkbar
from .theme import (
    colors_enabled,
    get_terminal_width,
    pad_visible,
    style,
    truncate_plain,
)
from .trace_view import (
    TracePreviewData,
    load_sample_trace_data,
    pick_interesting_window,
    render_basic_sequence_preview,
    render_complex_chromatogram,
)


def _format_quality_counts(
    results: Sequence[SampleQC],
    thresholds: QCThresholds,
    *,
    use_color: Optional[bool] = None,
) -> Tuple[int, int, int, str]:
    high_cnt = 0
    med_cnt = 0
    low_cnt = 0
    for sample in results:
        tier = classify_quality_tier(sample, thresholds)
        if tier == "high":
            high_cnt += 1
        elif tier == "medium":
            med_cnt += 1
        else:
            low_cnt += 1
    parts = [
        style(t("ui.summary.good", count=high_cnt), "high", use_color=use_color),
        style(t("ui.summary.warn", count=med_cnt), "medium", use_color=use_color),
        style(t("ui.summary.bad", count=low_cnt), "low", use_color=use_color),
    ]
    return high_cnt, med_cnt, low_cnt, "  ·  ".join(parts)


def _render_kpi_cards(
    results: Sequence[SampleQC],
    thresholds: QCThresholds,
    *,
    width: int = 96,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render 4 compact KPI summary cards side-by-side for Complex view."""
    total = len(results)
    passed = sum(1 for r in results if r.passed)
    failed = total - passed
    pass_pct = (passed / total * 100.0) if total else 0.0
    fail_pct = (failed / total * 100.0) if total else 0.0
    mean_qv = (sum(r.mean_qv for r in results) / total) if total else 0.0
    mean_crl = int(round(sum(r.crl20 for r in results) / total)) if total else 0

    gap = 1
    card_w = max(18, (width - gap * 3) // 4)
    inner = card_w - 4
    b = lambda s: style(s, "cx_border", use_color=use_color)

    cards = [
        (
            t("ui.complex.kpi_total"),
            style(str(total), "title", bold=True, use_color=use_color),
            style(t("ui.complex.kpi_files"), "muted", use_color=use_color),
        ),
        (
            t("ui.complex.kpi_pass"),
            style(f"{passed} ({pass_pct:.1f}%)", "high", bold=True, use_color=use_color),
            style("PASS", "high", use_color=use_color),
        ),
        (
            t("ui.complex.kpi_fail"),
            style(f"{failed} ({fail_pct:.1f}%)", "low", bold=True, use_color=use_color),
            style(t("ui.complex.kpi_recall_hint") if failed > 0 else "OK", "medium" if failed > 0 else "muted", use_color=use_color),
        ),
        (
            t("ui.complex.kpi_qv_crl"),
            style(f"{mean_qv:.1f} / {mean_crl} bp", "cx_cyan", bold=True, use_color=use_color),
            style(f"QV≥{thresholds.min_mean_qv:.0f} · CRL≥{thresholds.min_crl20}", "muted", use_color=use_color),
        ),
    ]

    top_row, label_row, val_row, note_row, bot_row = [], [], [], [], []
    for label, val, note in cards:
        top_row.append(b("╭" + "─" * (card_w - 2) + "╮"))
        label_row.append(b("│ ") + pad_visible(style(truncate_plain(label, inner), "muted", use_color=use_color), inner) + b(" │"))
        val_row.append(b("│ ") + pad_visible(val, inner) + b(" │"))
        note_row.append(b("│ ") + pad_visible(note, inner) + b(" │"))
        bot_row.append(b("╰" + "─" * (card_w - 2) + "╯"))

    sep = " " * gap
    return [
        sep.join(top_row),
        sep.join(label_row),
        sep.join(val_row),
        sep.join(note_row),
        sep.join(bot_row),
    ]


def render_main_screen(
    work_dir: Path,
    thresholds: QCThresholds,
    *,
    counts: Optional[Dict[str, int]] = None,
    last_qc: Optional[Sequence[SampleQC]] = None,
    ui_mode: Optional[str] = None,
    backend_name: str = "",
    version: str = "2.0.0",
    use_color: Optional[bool] = None,
) -> str:
    """Render the interactive main menu in either Basic (default) or Complex mode."""
    mode = ui_mode or get_ui_mode()
    lang = get_lang().upper()
    width = min(100, get_terminal_width())
    c = counts or {}
    total_files = c.get("total_files", 0)
    ab1_cnt = c.get("ab1", 0)
    fastq_cnt = c.get("fastq", 0)
    fasta_cnt = c.get("fasta", 0)
    rule = style("─" * min(width, 82), "divider", use_color=use_color)

    if mode == "complex":
        border = lambda s: style(s, "cx_border", use_color=use_color)
        inner = max(72, min(width, 96) - 4)
        badges = []
        if backend_name:
            badges.append(style(f"[{backend_name}]", "cx_badge_rust", use_color=use_color))
        badges.append(style(f"[{lang}]", "cx_badge_lang", use_color=use_color))
        badges.append(style(f"[{t('settings.ui.mode.complex')}]", "cx_cyan", use_color=use_color))
        top_left = style(f"SANGER-CLI v{version}", "cx_brand", use_color=use_color) + "  " + " ".join(badges)
        top_right = style(
            f"{ab1_cnt} AB1  {fastq_cnt} FASTQ  {fasta_cnt} FASTA",
            "muted",
            use_color=use_color,
        )
        folder_line = (
            f"{style(t('cli.header.folder') + ':', 'muted', use_color=use_color)} {work_dir}"
            f"   {style(f'(QV>={thresholds.min_mean_qv:.0f} · Q20>={thresholds.min_q20_pct:.0f}% · CRL>={thresholds.min_crl20})', 'muted', use_color=use_color)}"
        )

        lines: List[str] = [
            "",
            border("╭" + "─" * (inner + 2) + "╮"),
            border("│ ") + pad_visible(top_left, inner - 26) + pad_visible(top_right, 26, "right") + border(" │"),
            border("│ ") + pad_visible(folder_line, inner) + border(" │"),
            border("╰" + "─" * (inner + 2) + "╯"),
        ]
        if last_qc:
            lines.extend(_render_kpi_cards(last_qc, thresholds, width=inner + 4, use_color=use_color))

        grp = lambda label: style(f"── {label} " + "─" * max(4, 66 - len(label)), "cx_cyan", use_color=use_color)
        lines.extend(
            [
                "",
                grp(t("ui.complex.grp1")),
                f"  1  {t('ui.complex.m1')}",
                f"  H  {t('ui.complex.mh')}",
                f"  2  {t('ui.complex.m2')}",
                f"  T  {t('ui.complex.mt')}",
                "",
                grp(t("ui.complex.grp2")),
                f"  3  {t('ui.complex.m3')}",
                f"  8  {t('ui.complex.m8')}",
                f"  9  {t('ui.complex.m9')}",
                "",
                grp(t("ui.complex.grp3")),
                f"  4  {t('ui.complex.m4')}",
                f" 10  {t('ui.complex.m10')}",
                "",
                grp(t("ui.complex.grp4")),
                f"  5  {t('ui.complex.m5')}",
                f"  6  {t('ui.complex.m6')}",
                f"  7  {t('ui.complex.m7')}",
                f"  G  {t('ui.complex.mg')}",
                f"  V  {t('ui.complex.mv')}",
                f"  ?  {t('ui.complex.mhelp')}",
                f"  0  {t('ui.complex.m0')}",
                "",
                style(t("cli.menu.shortcuts"), "muted", use_color=use_color),
                border("─" * (inner + 4)),
            ]
        )
        return "\n".join(lines)

    # --- Basic (default) calm, real-terminal view ---
    left_hdr = style(f"sanger-cli {version}", "title", bold=True, use_color=use_color)
    right_hdr = style(f"[{lang} · {t('settings.ui.mode.basic')}]", "muted", use_color=use_color)
    hdr_gap = max(2, min(width, 82) - len(f"sanger-cli {version}") - len(f"[{lang} · {t('settings.ui.mode.basic')}]"))
    folder_disp = str(work_dir)
    if len(folder_disp) > 64:
        folder_disp = "..." + folder_disp[-61:]

    content_summary = t("ui.basic.content_summary", total=total_files, ab1=ab1_cnt, fastq=fastq_cnt, fasta=fasta_cnt)
    if last_qc:
        _h, _m, _l, qc_inline = _format_quality_counts(last_qc, thresholds, use_color=use_color)
        content_summary = f"{content_summary}  ·  {qc_inline}"

    lines = [
        "",
        left_hdr + (" " * hdr_gap) + right_hdr,
        rule,
        f"{style(t('ui.basic.folder_label'), 'muted', use_color=use_color)}  {folder_disp}",
        f"{style(t('ui.basic.content_label'), 'muted', use_color=use_color)}  {content_summary}",
        "",
        style(t("ui.basic.prompt_heading"), "muted", use_color=use_color),
        f"  {style('1', 'accent', bold=True, use_color=use_color)}  {t('ui.basic.m1')}",
        f"  {style('2', 'accent', bold=True, use_color=use_color)}  {t('ui.basic.m2')}",
        f"  {style('3', 'accent', bold=True, use_color=use_color)}  {t('ui.basic.m3')}",
        f"  {style('4', 'accent', bold=True, use_color=use_color)}  {t('ui.basic.m4')}",
        f" {style('10', 'accent', bold=True, use_color=use_color)}  {t('ui.basic.m10')}",
        "",
        rule,
        f"  {style('6', 'muted', use_color=use_color)}  {t('ui.basic.m6')}",
        f"  {style('7', 'muted', use_color=use_color)}  {t('ui.basic.m7')}",
        f"  {style('g', 'muted', use_color=use_color)}  {t('ui.basic.mg')}",
        f"  {style('v', 'muted', use_color=use_color)}  {t('ui.basic.mv')}   "
        f"{style('?', 'muted', use_color=use_color)}  {t('ui.basic.mhelp')}   "
        f"{style('0', 'muted', use_color=use_color)}  {t('ui.basic.m0')}",
        rule,
    ]
    return "\n".join(lines)


def render_qc_screen(
    results: Sequence[SampleQC],
    thresholds: Optional[QCThresholds] = None,
    *,
    selected_idx: int = 0,
    trace_data: Optional[TracePreviewData] = None,
    trace_start: Optional[int] = None,
    ui_mode: Optional[str] = None,
    interactive_hints: bool = False,
    use_color: Optional[bool] = None,
) -> str:
    """Render QC results table + live sequence/chromatogram preview in Basic or Complex mode."""
    if not results:
        return "\n" + t("ui.qc.empty")

    th = thresholds or QCThresholds()
    mode = ui_mode or get_ui_mode()
    sel = max(0, min(selected_idx, len(results) - 1))
    selected_sample = results[sel]
    preview = trace_data if trace_data is not None else load_sample_trace_data(selected_sample)
    term_w = get_terminal_width()

    if mode == "complex":
        table_w = max(84, min(term_w, 102))
        lines: List[str] = [""]
        lines.extend(_render_kpi_cards(results, th, width=table_w, use_color=use_color))
        lines.append("")

        wells = _assign_plate_wells([r.filename for r in results])
        hdr = (
            f"  {t('ui.complex.col_well'):<4} {t('ui.complex.col_file'):<26} "
            f"{t('ui.complex.col_len'):>6} {t('ui.complex.col_qv'):>7} {'':8} "
            f"{t('ui.complex.col_q20'):>6} {t('ui.complex.col_crl'):>6} "
            f"{t('ui.complex.col_cpk'):>8} {t('ui.complex.col_status'):<8}"
        )
        lines.append(style(hdr, "muted", use_color=use_color))
        lines.append(style("─" * table_w, "cx_border", use_color=use_color))

        for idx, r in enumerate(results):
            tier = classify_quality_tier(r, th)
            well = wells[idx] or "-"
            name = truncate_plain(r.filename, 26)
            bar = style(qv_sparkbar(r.mean_qv, 8), tier, use_color=use_color)
            cpk = f"{r.clean_peak_pct:>7.1f}%" if r.clean_peak_pct is not None else f"{'-':>8}"
            if not r.passed:
                badge = style("[FAIL]", "low", bold=True, use_color=use_color)
            elif tier == "high":
                badge = style("[PASS]", "high", bold=True, use_color=use_color)
            else:
                badge = style("[WARN]", "medium", bold=True, use_color=use_color)
            if r.is_recalled:
                badge += " [R]"
            prefix = style(">", "cx_cyan", bold=True, use_color=use_color) if idx == sel else " "
            row = (
                f"{prefix} {well:<4} {name:<26} {r.length:>6} {r.mean_qv:>7.2f} {bar} "
                f"{r.q20_pct:>5.1f}% {r.crl20:>6} {cpk} {badge}"
            )
            if idx == sel and colors_enabled() if use_color is None else (idx == sel and use_color):
                row_tok = "cx_fail_row" if not r.passed else "cx_selected"
                row = style(row, row_tok, use_color=use_color)
            lines.append(row)

        lines.append("")
        chrom_lines = render_complex_chromatogram(
            preview,
            start_idx=trace_start,
            window_bases=24,
            width=58 if term_w >= 102 else min(term_w, 78),
            use_color=use_color,
        )
        plate_lines = render_plate_heatmap(results, th, selected_idx=sel, use_color=use_color)
        if term_w >= 102:
            total_rows = max(len(chrom_lines), len(plate_lines))
            chrom_w = 58
            for i in range(total_rows):
                left = chrom_lines[i] if i < len(chrom_lines) else ""
                right = plate_lines[i] if i < len(plate_lines) else ""
                lines.append(pad_visible(left, chrom_w) + "  " + right)
        else:
            lines.extend(chrom_lines)
            lines.append("")
            lines.extend(plate_lines)

        if interactive_hints:
            lines.append("")
            lines.append(style(t("ui.complex.qc_keys"), "muted", use_color=use_color))
        return "\n".join(lines)

    # --- Basic (default) clean 4-column table + quality-colored sequence preview ---
    rule_w = min(term_w, 80)
    rule = style("─" * rule_w, "divider", use_color=use_color)
    lines = [
        "",
        style(t("ui.basic.qc_breadcrumb"), "muted", use_color=use_color),
        rule,
        style(
            f"  {t('ui.basic.col_sample'):<28} {t('ui.basic.col_len'):>10}  "
            f"{t('ui.basic.col_quality'):<9} {t('ui.basic.col_status')}",
            "muted",
            use_color=use_color,
        ),
        rule,
    ]

    for idx, r in enumerate(results):
        tier = classify_quality_tier(r, th)
        name = truncate_plain(r.filename, 28)
        q_label = t(f"ui.quality.{tier}")
        status_label = t("qc.status.pass") if r.passed else t("qc.status.fail")
        if r.is_recalled:
            status_label += " [R]"
        hint = plain_fail_hint(r, th)
        hint_str = f"  {style(f'({hint})', 'muted', use_color=use_color)}" if hint else ""
        prefix = style(">", "accent", bold=True, use_color=use_color) if idx == sel else " "
        len_str = f"{r.length} {t('ui.basic.unit_base')}"
        row = (
            f"{prefix} {name:<28} {len_str:>10}  "
            f"{style(f'{q_label:<9}', tier, use_color=use_color)} "
            f"{style(status_label, tier, bold=not r.passed, use_color=use_color)}{hint_str}"
        )
        if idx == sel and (colors_enabled() if use_color is None else use_color):
            row = style(row, "selected", use_color=use_color)
        lines.append(row)

    _h, _m, low_cnt, summary_inline = _format_quality_counts(results, th, use_color=use_color)
    lines.extend(
        [
            "",
            f"{t('ui.basic.summary_label')}: {summary_inline}",
            rule,
        ]
    )
    lines.extend(
        render_basic_sequence_preview(
            preview,
            start_idx=trace_start,
            window_bases=24,
            width=rule_w,
            use_color=use_color,
        )
    )

    if interactive_hints:
        lines.append("")
        if low_cnt > 0:
            bar = style("│", "accent", use_color=use_color)
            lines.append(f"{bar} {t('ui.basic.recall_cta', count=low_cnt)}")
        lines.append(style(t("ui.basic.qc_keys"), "muted", use_color=use_color))
    return "\n".join(lines)


def read_keypress() -> str:
    """Read a single keypress on POSIX or Windows terminals."""
    if os.name == "nt":
        import msvcrt

        ch = msvcrt.getwch()
        if ch in ("\x00", "\xe0"):
            ch2 = msvcrt.getwch()
            return {"H": "UP", "P": "DOWN", "K": "LEFT", "M": "RIGHT"}.get(ch2, "")
        if ch in ("\r", "\n"):
            return "ENTER"
        if ch == "\x1b":
            return "ESC"
        return ch

    import termios
    import tty

    fd = sys.stdin.fileno()
    old = termios.tcgetattr(fd)
    try:
        tty.setraw(fd)
        ch = sys.stdin.read(1)
        if ch == "\x1b":
            seq = sys.stdin.read(2)
            return {"[A": "UP", "[B": "DOWN", "[D": "LEFT", "[C": "RIGHT"}.get(seq, "ESC")
        if ch in ("\r", "\n"):
            return "ENTER"
        if ch == "\x03":
            raise KeyboardInterrupt
        return ch
    finally:
        termios.tcsetattr(fd, termios.TCSADRAIN, old)


def run_qc_inspector(
    results: Sequence[SampleQC],
    thresholds: QCThresholds,
    *,
    initial_mode: Optional[str] = None,
) -> Dict[str, Any]:
    """Run live interactive QC inspector on TTYs, or print cleanly on non-TTYs."""
    if not results:
        print(render_qc_screen(results, thresholds, ui_mode=initial_mode))
        return {"action": "exit", "selected_idx": 0}

    first_fail = next((i for i, r in enumerate(results) if not r.passed), 0)
    selected_idx = first_fail
    mode = initial_mode or get_ui_mode()
    live_disabled = os.environ.get("SANGER_CLI_NO_LIVE_TUI", "").strip().lower() in ("1", "true", "yes")
    is_tty = bool(getattr(sys.stdin, "isatty", lambda: False)() and getattr(sys.stdout, "isatty", lambda: False)())

    if not is_tty or live_disabled:
        print(
            render_qc_screen(
                results,
                thresholds,
                selected_idx=selected_idx,
                ui_mode=mode,
                interactive_hints=False,
            )
        )
        return {"action": "prompt_reports", "selected_idx": selected_idx}

    trace_cache: Dict[int, Optional[TracePreviewData]] = {}
    window_starts: Dict[int, int] = {}

    def _get_trace(idx: int) -> Optional[TracePreviewData]:
        if idx not in trace_cache:
            trace_cache[idx] = load_sample_trace_data(results[idx])
        return trace_cache[idx]

    while True:
        td = _get_trace(selected_idx)
        w_start = window_starts.get(selected_idx)
        sys.stdout.write("\x1b[2J\x1b[H")
        sys.stdout.write(
            render_qc_screen(
                results,
                thresholds,
                selected_idx=selected_idx,
                trace_data=td,
                trace_start=w_start,
                ui_mode=mode,
                interactive_hints=True,
            )
            + "\n"
        )
        sys.stdout.flush()

        key = read_keypress()
        lower = key.lower()
        if key == "UP":
            selected_idx = (selected_idx - 1) % len(results)
        elif key == "DOWN":
            selected_idx = (selected_idx + 1) % len(results)
        elif key in ("LEFT", "RIGHT") and td is not None and td.sequence:
            cur = window_starts.get(selected_idx)
            if cur is None:
                cur = pick_interesting_window(td.sequence, td.qualities, window_bases=24)
            delta = -12 if key == "LEFT" else 12
            max_start = max(0, len(td.sequence) - 24)
            window_starts[selected_idx] = max(0, min(max_start, cur + delta))
        elif lower in ("d", "v"):
            mode = toggle_ui_mode(persist=True)
        elif lower == "r":
            return {"action": "recall", "selected_idx": selected_idx}
        elif lower == "s":
            return {"action": "save", "selected_idx": selected_idx}
        elif key in ("ENTER", "ESC") or lower in ("0", "q"):
            return {"action": "exit", "selected_idx": selected_idx}

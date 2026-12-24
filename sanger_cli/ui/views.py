"""Dual-mode (Basic & Complex) main screen, QC screen, and live inspector."""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ..i18n import get_lang, t
from ..qc import QCThresholds, SampleQC
from .config import get_ui_mode, toggle_ui_mode
from .plate_view import (
    delete_plate_map,
    load_plate_map,
    move_sample_to_well,
    normalize_well_id,
    render_plate_heatmap,
    resolve_sample_wells,
    save_plate_map,
)
from .quality import classify_quality_tier, plain_fail_hint, qv_sparkbar
from .theme import (
    colors_enabled,
    get_terminal_width,
    pad_visible,
    style,
    truncate_plain,
    visible_len,
)
from .trace_view import (
    TracePreviewData,
    load_sample_trace_data,
    pick_interesting_window,
    render_basic_sequence_preview,
    render_complex_chromatogram,
)


def _wrap_hints(text: str, max_width: int) -> List[str]:
    """Wrap key-hint strips cleanly on double-space separators to fit max_width."""
    if max_width <= 0 or len(text) <= max_width:
        return [text]
    parts = [p for p in text.split("   ") if p]
    if len(parts) <= 1:
        return [truncate_plain(text, max_width)]
    wrapped: List[str] = []
    cur = parts[0]
    for part in parts[1:]:
        candidate = f"{cur}   {part}"
        if len(candidate) <= max_width:
            cur = candidate
        else:
            wrapped.append(cur)
            cur = part
    wrapped.append(cur)
    return wrapped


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


def _ratio_bar(ratio: float, width: int = 4) -> str:
    """Render a compact 1-cell block ratio indicator such as ██░░."""
    clamped = max(0.0, min(1.0, ratio))
    filled = int(round(clamped * width))
    filled = max(0, min(width, filled))
    return ("█" * filled) + ("░" * (width - filled))


def _render_kpi_cards(
    results: Sequence[SampleQC],
    thresholds: QCThresholds,
    *,
    width: int = 96,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render 4 evenly aligned rounded KPI cards side-by-side for Complex view."""
    total = len(results)
    passed = sum(1 for r in results if r.passed)
    failed = total - passed
    pass_ratio = (passed / total) if total else 0.0
    fail_ratio = (failed / total) if total else 0.0
    pass_pct = pass_ratio * 100.0
    fail_pct = fail_ratio * 100.0
    mean_qv = (sum(r.mean_qv for r in results) / total) if total else 0.0
    mean_crl = int(round(sum(r.crl20 for r in results) / total)) if total else 0

    gap = 1
    usable = max(72, width - gap * 3)
    base_w = usable // 4
    rem = usable % 4
    card_widths = [base_w + (1 if i < rem else 0) for i in range(4)]
    b = lambda s: style(s, "cx_border", use_color=use_color)

    pass_bar = style(_ratio_bar(pass_ratio, 4), "high", use_color=use_color)
    fail_bar = style(_ratio_bar(fail_ratio, 4), "low", use_color=use_color)
    fail_note = t("ui.complex.kpi_recall_hint") if failed > 0 else "OK"

    cards = [
        (
            t("ui.complex.kpi_total"),
            style(str(total), "title", bold=True, use_color=use_color),
            style(t("ui.complex.kpi_files"), "muted", use_color=use_color),
        ),
        (
            t("ui.complex.kpi_pass"),
            style(f"{passed} ({pass_pct:.1f}%)", "high", bold=True, use_color=use_color),
            f"{pass_bar} {style('PASS', 'high', use_color=use_color)}",
        ),
        (
            t("ui.complex.kpi_fail"),
            style(f"{failed} ({fail_pct:.1f}%)", "low", bold=True, use_color=use_color),
            f"{fail_bar} {style(fail_note, 'medium' if failed > 0 else 'muted', use_color=use_color)}",
        ),
        (
            t("ui.complex.kpi_qv_crl"),
            style(f"{mean_qv:.1f} / {mean_crl} bp", "cx_cyan", bold=True, use_color=use_color),
            style(f"QV≥{thresholds.min_mean_qv:.0f} · CRL≥{thresholds.min_crl20}", "muted", use_color=use_color),
        ),
    ]

    top_row, label_row, val_row, note_row, bot_row = [], [], [], [], []
    for (idx_c, (label, val, note)), card_w in zip(enumerate(cards), card_widths):
        inner = max(12, card_w - 4)
        top_row.append(b("╭" + "─" * (card_w - 2) + "╮"))
        label_row.append(b("│ ") + pad_visible(style(truncate_plain(label, inner), "muted", use_color=use_color), inner) + b(" │"))
        val_row.append(b("│ ") + pad_visible(val, inner) + b(" │"))
        note_str = note
        if visible_len(note_str) > inner:
            if idx_c == 1:
                note_str = f"{pass_bar} {style(truncate_plain('PASS', max(1, inner - 5)), 'high', use_color=use_color)}"
            elif idx_c == 2:
                note_str = f"{fail_bar} {style(truncate_plain(fail_note, max(1, inner - 5)), 'medium' if failed > 0 else 'muted', use_color=use_color)}"
            else:
                note_str = style(truncate_plain(f"QV≥{thresholds.min_mean_qv:.0f}·CRL≥{thresholds.min_crl20}", inner), "muted", use_color=use_color)
        note_row.append(b("│ ") + pad_visible(note_str, inner) + b(" │"))
        bot_row.append(b("╰" + "─" * (card_w - 2) + "╯"))

    sep = " " * gap
    return [
        sep.join(top_row),
        sep.join(label_row),
        sep.join(val_row),
        sep.join(note_row),
        sep.join(bot_row),
    ]


def _render_selected_detail_card(
    sample: SampleQC,
    well: str,
    thresholds: QCThresholds,
    *,
    width: int = 52,
    pad_height: bool = True,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render the right-side selected-sample detail card for Complex view."""
    inner = max(30, width - 4)
    border = lambda ch: style(ch, "cx_border", use_color=use_color)
    tier = classify_quality_tier(sample, thresholds)

    title_plain = truncate_plain(f" {t('ui.complex.detail_title', well=well or '-')} ", inner + 1)
    top = (
        border("╭─")
        + style(title_plain, "cx_cyan", use_color=use_color)
        + border("─" * max(0, inner + 1 - len(title_plain)) + "╮")
    )

    label_w = 10
    val_w = max(12, inner - label_w - 1)

    def _kv(label: str, value: str) -> str:
        lbl = style(f"{truncate_plain(label, label_w):<{label_w}}", "muted", use_color=use_color)
        return f"{lbl} {value}"

    qv_ok = sample.mean_qv >= thresholds.min_mean_qv
    q20_ok = sample.q20_pct >= thresholds.min_q20_pct
    crl_ok = sample.crl20 >= thresholds.min_crl20

    qv_txt = style(f"{sample.mean_qv:.2f}", "high" if qv_ok else "low", bold=True, use_color=use_color)
    qv_th = style(f"(≥{thresholds.min_mean_qv:.0f})", "muted", use_color=use_color)

    q20_txt = style(f"{sample.q20_pct:.1f}%", "high" if q20_ok else "low", use_color=use_color)
    q20_th = style(f"(≥{thresholds.min_q20_pct:.0f}%)", "muted", use_color=use_color)

    crl_txt = style(f"{sample.crl20} bp", "high" if crl_ok else "low", use_color=use_color)
    crl_th = style(f"(≥{thresholds.min_crl20})", "muted", use_color=use_color)

    cpk_txt = f"{sample.clean_peak_pct:.1f}%" if sample.clean_peak_pct is not None else "-"
    cpk_tok = "high" if (sample.clean_peak_pct is not None and sample.clean_peak_pct >= 80.0) else "muted"

    hint = plain_fail_hint(sample, thresholds)
    if not sample.passed:
        note = style(truncate_plain(hint or t("ui.complex.kpi_recall_hint"), val_w), "low", use_color=use_color)
    elif hint:
        note = style(truncate_plain(hint, val_w), "medium", use_color=use_color)
    else:
        note = style(truncate_plain(t("ui.complex.detail_ok"), val_w), "high", use_color=use_color)

    status_badge = style(
        "[PASS]" if tier == "high" else ("[WARN]" if tier == "medium" else "[FAIL]"),
        tier,
        bold=True,
        use_color=use_color,
    )
    if sample.is_recalled:
        status_badge += " [R]"

    body_rows = [
        _kv(t("ui.complex.detail_file"), truncate_plain(sample.filename, val_w)),
        _kv(t("ui.complex.detail_len"), f"{sample.length} bp   {status_badge}"),
        _kv(t("ui.complex.detail_qv"), f"{qv_txt} {qv_th}"),
        _kv(t("ui.complex.detail_q20"), f"{q20_txt} {q20_th}"),
        _kv(t("ui.complex.detail_crl"), f"{crl_txt} {crl_th}"),
        _kv(t("ui.complex.detail_cpk"), style(cpk_txt, cpk_tok, use_color=use_color)),
        _kv(t("ui.complex.detail_hint"), note),
    ]

    lines = [top]
    for row in body_rows:
        lines.append(border("│ ") + pad_visible(row, inner) + border(" │"))
    # Pad height cleanly to match plate heatmap when rendered side-by-side
    if pad_height:
        while len(lines) < 11:
            lines.append(border("│ ") + (" " * inner) + border(" │"))
    lines.append(border("╰" + "─" * (inner + 2) + "╯"))
    return lines


def _render_complex_header_banner(
    *,
    width: int,
    version: str,
    backend_name: str,
    work_dir: Optional[Path],
    thresholds: QCThresholds,
    right_info: str = "",
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render the rounded top header banner for Complex/PRO screens."""
    border = lambda s: style(s, "cx_border", use_color=use_color)
    inner = max(72, width - 4)
    lang = get_lang().upper()
    badges: List[str] = []
    if backend_name:
        badges.append(style(f"[{backend_name.upper()}]", "cx_badge_rust", use_color=use_color))
    badges.append(style(f"[{lang}]", "cx_badge_lang", use_color=use_color))
    badges.append(style("[PRO]", "cx_cyan", bold=True, use_color=use_color))

    top_left = style(f"SANGER-CLI v{version}", "cx_brand", use_color=use_color) + "  " + " ".join(badges)
    if right_info:
        right_styled = style(right_info, "muted", use_color=use_color)
        right_w = max(0, min(32, inner - visible_len(top_left) - 2))
        row1 = pad_visible(top_left, inner - right_w) + pad_visible(right_styled, right_w, "right")
    else:
        row1 = pad_visible(top_left, inner)

    th_note = f"(QV≥{thresholds.min_mean_qv:.0f} · Q20≥{thresholds.min_q20_pct:.0f}% · CRL≥{thresholds.min_crl20})"
    if work_dir is not None:
        folder_disp = str(work_dir)
        max_folder = max(18, inner - len(t("cli.header.folder")) - len(th_note) - 6)
        if len(folder_disp) > max_folder:
            folder_disp = "..." + folder_disp[-(max_folder - 3) :]
        row2 = (
            f"{style(t('cli.header.folder') + ':', 'muted', use_color=use_color)} {folder_disp}"
            f"   {style(th_note, 'muted', use_color=use_color)}"
        )
    else:
        row2 = style(f"QC {th_note}", "muted", use_color=use_color)

    return [
        border("╭" + "─" * (inner + 2) + "╮"),
        border("│ ") + pad_visible(row1, inner) + border(" │"),
        border("│ ") + pad_visible(row2, inner) + border(" │"),
        border("╰" + "─" * (inner + 2) + "╯"),
    ]


def render_main_screen(
    work_dir: Path,
    thresholds: QCThresholds,
    *,
    counts: Optional[Dict[str, int]] = None,
    last_qc: Optional[Sequence[SampleQC]] = None,
    ui_mode: Optional[str] = None,
    backend_name: str = "",
    version: str = "3.0.0",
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
        banner_w = max(76, min(width, 96))
        right_info = f"{ab1_cnt} AB1  {fastq_cnt} FASTQ  {fasta_cnt} FASTA"
        lines: List[str] = [""]
        lines.extend(
            _render_complex_header_banner(
                width=banner_w,
                version=version,
                backend_name=backend_name,
                work_dir=work_dir,
                thresholds=thresholds,
                right_info=right_info,
                use_color=use_color,
            )
        )
        if last_qc:
            lines.extend(_render_kpi_cards(last_qc, thresholds, width=banner_w, use_color=use_color))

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
                border("─" * banner_w),
            ]
        )
        return "\n".join(lines)

    # --- Basic (default) calm, real-terminal view ---
    left_plain = f"sanger-cli v{version}"
    right_plain = f"[{lang} · {t('settings.ui.mode.basic')}]"
    left_hdr = style(left_plain, "title", bold=True, use_color=use_color)
    right_hdr = style(right_plain, "muted", use_color=use_color)
    hdr_gap = max(2, min(width, 82) - len(left_plain) - len(right_plain))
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
    work_dir: Optional[Path] = None,
    backend_name: str = "",
    version: str = "3.0.0",
    wells: Optional[Sequence[str]] = None,
    well_overrides: Optional[Dict[str, str]] = None,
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
        full_w = max(86, min(term_w, 100)) if term_w >= 86 else max(76, min(term_w, 84))
        resolved_wells = resolve_sample_wells(results, wells=wells, well_overrides=well_overrides)

        lines: List[str] = [""]
        lines.extend(
            _render_complex_header_banner(
                width=full_w,
                version=version,
                backend_name=backend_name,
                work_dir=work_dir,
                thresholds=th,
                right_info=f"{len(results)} {t('ui.complex.kpi_files')}",
                use_color=use_color,
            )
        )
        lines.extend(_render_kpi_cards(results, th, width=full_w, use_color=use_color))
        lines.append("")

        file_w = max(18, min(26, full_w - 61))
        hdr = (
            f"  {t('ui.complex.col_well'):<4} {t('ui.complex.col_file'):<{file_w}} "
            f"{t('ui.complex.col_len'):>6} {t('ui.complex.col_qv'):>7} {'':8} "
            f"{t('ui.complex.col_q20'):>6} {t('ui.complex.col_crl'):>6} "
            f"{t('ui.complex.col_cpk'):>8} {t('ui.complex.col_status'):<6}"
        )
        lines.append(style(hdr, "muted", use_color=use_color))
        lines.append(style("─" * full_w, "cx_border", use_color=use_color))

        color_on = colors_enabled() if use_color is None else use_color
        for idx, r in enumerate(results):
            tier = classify_quality_tier(r, th)
            well = resolved_wells[idx] or "-"
            name = truncate_plain(r.filename, file_w)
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
            prefix = style("❯", "cx_cyan", bold=True, use_color=use_color) if idx == sel else " "
            row = (
                f"{prefix} {well:<4} {name:<{file_w}} {r.length:>6} {r.mean_qv:>7.2f} {bar} "
                f"{r.q20_pct:>5.1f}% {r.crl20:>6} {cpk} {badge}"
            )
            if idx == sel and color_on:
                row_tok = "cx_fail_row" if not r.passed else "cx_selected"
                row = style(row, row_tok, use_color=use_color)
            lines.append(row)

        # Full-width zero-Braille chromatogram right below the table (no side-by-side collision)
        lines.append("")
        chrom_bases = max(24, min(42, (full_w - 9) // 2))
        chrom_lines = render_complex_chromatogram(
            preview,
            start_idx=trace_start,
            window_bases=chrom_bases,
            width=full_w,
            use_color=use_color,
        )
        lines.extend(chrom_lines)
        lines.append("")

        # Below the chromatogram: side-by-side 96-well plate + selected sample detail card
        plate_lines = render_plate_heatmap(
            results,
            th,
            selected_idx=sel,
            wells=resolved_wells,
            use_color=use_color,
        )
        plate_w = 42
        if term_w >= 86:
            detail_w = max(42, full_w - plate_w - 2)
            detail_lines = _render_selected_detail_card(
                selected_sample,
                resolved_wells[sel] or "-",
                th,
                width=detail_w,
                use_color=use_color,
            )
            total_rows = max(len(plate_lines), len(detail_lines))
            for i in range(total_rows):
                left = plate_lines[i] if i < len(plate_lines) else ""
                right = detail_lines[i] if i < len(detail_lines) else ""
                lines.append(pad_visible(left, plate_w) + "  " + right)
        else:
            lines.extend(plate_lines)
            lines.append("")
            lines.extend(
                _render_selected_detail_card(
                    selected_sample,
                    resolved_wells[sel] or "-",
                    th,
                    width=full_w,
                    pad_height=False,
                    use_color=use_color,
                )
            )

        if interactive_hints:
            lines.append("")
            for hint_line in _wrap_hints(t("ui.complex.qc_keys"), full_w):
                lines.append(style(hint_line, "muted", use_color=use_color))
        return "\n".join(lines)

    # --- Basic (default) clean 4-column table + Option A zero-Braille sequence preview ---
    rule_w = min(term_w, 80)
    rule = style("─" * rule_w, "divider", use_color=use_color)
    lang = get_lang().upper()
    left_plain = f"sanger-cli v{version}"
    right_plain = f"[{lang} · {t('settings.ui.mode.basic')}]"
    hdr_gap = max(2, rule_w - len(left_plain) - len(right_plain))

    lines = [
        "",
        style(left_plain, "title", bold=True, use_color=use_color)
        + (" " * hdr_gap)
        + style(right_plain, "muted", use_color=use_color),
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

    color_on = colors_enabled() if use_color is None else use_color
    for idx, r in enumerate(results):
        tier = classify_quality_tier(r, th)
        name = truncate_plain(r.filename, 28)
        q_label = t(f"ui.quality.{tier}")
        status_label = t("qc.status.pass") if r.passed else t("qc.status.fail")
        if r.is_recalled:
            status_label += " [R]"
        hint = plain_fail_hint(r, th)
        hint_str = f"  {style(f'({hint})', 'muted', use_color=use_color)}" if hint else ""
        prefix = style("❯", "accent", bold=True, use_color=use_color) if idx == sel else " "
        len_str = f"{r.length} {t('ui.basic.unit_base')}"
        row = (
            f"{prefix} {name:<28} {len_str:>10}  "
            f"{style(f'{q_label:<9}', tier, use_color=use_color)} "
            f"{style(status_label, tier, bold=not r.passed, use_color=use_color)}{hint_str}"
        )
        if idx == sel and color_on:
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
            window_bases=32,
            width=rule_w,
            use_color=use_color,
        )
    )

    if interactive_hints:
        lines.append("")
        if low_cnt > 0:
            bar = style("│", "accent", use_color=use_color)
            lines.append(f"{bar} {t('ui.basic.recall_cta', count=low_cnt)}")
        for hint_line in _wrap_hints(t("ui.basic.qc_keys"), rule_w):
            lines.append(style(hint_line, "muted", use_color=use_color))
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
    work_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """Run live interactive QC inspector on TTYs, or print cleanly on non-TTYs."""
    if not results:
        print(render_qc_screen(results, thresholds, ui_mode=initial_mode, work_dir=work_dir))
        return {"action": "exit", "selected_idx": 0}

    active_dir: Optional[Path] = work_dir
    if active_dir is None:
        first_path = getattr(results[0], "path", None)
        if first_path is not None:
            active_dir = Path(first_path).parent

    well_overrides: Dict[str, str] = load_plate_map(active_dir)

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
                work_dir=active_dir,
                well_overrides=well_overrides,
            )
        )
        return {"action": "prompt_reports", "selected_idx": selected_idx}

    trace_cache: Dict[int, Optional[TracePreviewData]] = {}
    window_starts: Dict[int, int] = {}
    status_msg = ""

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
                work_dir=active_dir,
                well_overrides=well_overrides,
            )
            + "\n"
        )
        if status_msg:
            sys.stdout.write(status_msg + "\n")
        sys.stdout.flush()

        key = read_keypress()
        lower = key.lower()
        status_msg = ""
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
        elif lower == "w" and mode == "complex":
            current_wells = resolve_sample_wells(results, well_overrides=well_overrides)
            selected_name = results[selected_idx].filename
            current_well = current_wells[selected_idx] or "-"
            try:
                raw = input(t("ui.complex.well_prompt", well=current_well, filename=selected_name))
            except (EOFError, KeyboardInterrupt):
                continue
            raw_val = raw.strip()
            if not raw_val or raw_val == "0":
                continue
            if raw_val.lower() in ("reset", "sıfırla", "sifirla"):
                well_overrides = {}
                if active_dir is not None:
                    delete_plate_map(active_dir)
                status_msg = t("ui.complex.well_reset")
            else:
                norm_well = normalize_well_id(raw_val)
                if norm_well is None:
                    status_msg = t("ui.complex.well_invalid")
                else:
                    well_overrides, swapped = move_sample_to_well(
                        results,
                        current_wells,
                        selected_idx,
                        norm_well,
                        overrides=well_overrides,
                    )
                    if active_dir is not None:
                        save_plate_map(active_dir, well_overrides)
                    if swapped:
                        status_msg = t(
                            "ui.complex.well_swapped",
                            filename=selected_name,
                            other=swapped,
                            well=norm_well,
                        )
                    else:
                        status_msg = t(
                            "ui.complex.well_moved",
                            filename=selected_name,
                            well=norm_well,
                        )
        elif lower in ("d", "v"):
            mode = toggle_ui_mode(persist=True)
        elif lower == "r":
            return {"action": "recall", "selected_idx": selected_idx}
        elif lower == "s":
            return {"action": "save", "selected_idx": selected_idx}
        elif key in ("ENTER", "ESC") or lower in ("0", "q"):
            return {"action": "exit", "selected_idx": selected_idx}

"""Compact 96-well plate terminal heatmap for Complex view."""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence

from ..i18n import t
from ..qc import QCThresholds, SampleQC
from ..report import _PLATE_COLS, _PLATE_ROWS, _assign_plate_wells
from .quality import classify_quality_tier
from .theme import pad_visible, style, truncate_plain


def render_plate_heatmap(
    results: Sequence[SampleQC],
    thresholds: QCThresholds,
    *,
    selected_idx: int = 0,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render an A-H x 1-12 terminal 96-well plate status grid."""
    inner = 38
    border = lambda ch: style(ch, "cx_border", use_color=use_color)

    wells = _assign_plate_wells([r.filename for r in results])
    well_to_idx: Dict[str, int] = {}
    for idx, w in enumerate(wells):
        if w:
            well_to_idx[w] = idx

    title_plain = truncate_plain(f" {t('ui.complex.plate_title')} ", inner + 1)
    top = (
        border("╭─")
        + style(title_plain, "cx_cyan", use_color=use_color)
        + border("─" * max(0, inner + 1 - len(title_plain)) + "╮")
    )

    lines = [top]
    header = "   " + " ".join(f"{c:>2}" for c in _PLATE_COLS)
    lines.append(border("│ ") + pad_visible(style(header, "muted", use_color=use_color), inner) + border(" │"))

    selected_well = "-"
    for r_label in _PLATE_ROWS:
        cells: List[str] = []
        for col in _PLATE_COLS:
            well_id = f"{r_label}{col:02d}"
            idx = well_to_idx.get(well_id)
            if idx is None:
                cells.append(style(" ·", "muted", use_color=use_color))
                continue
            tier = classify_quality_tier(results[idx], thresholds)
            if idx == selected_idx:
                selected_well = well_id
                cells.append(style(" ◎", tier, bold=True, use_color=use_color))
            else:
                cells.append(style(" ●", tier, use_color=use_color))
        row_str = f"{style(r_label, 'muted', use_color=use_color)} " + " ".join(cells)
        lines.append(border("│ ") + pad_visible(row_str, inner) + border(" │"))

    sel_label = t("ui.complex.plate_selected", well=selected_well)
    legend = (
        f"{style('●', 'high', use_color=use_color)} "
        f"{style('●', 'medium', use_color=use_color)} "
        f"{style('●', 'low', use_color=use_color)}  "
        f"{style(sel_label, 'muted', use_color=use_color)}"
    )
    lines.append(border("│ ") + pad_visible(legend, inner) + border(" │"))
    lines.append(border("╰" + "─" * (inner + 2) + "╯"))
    return lines

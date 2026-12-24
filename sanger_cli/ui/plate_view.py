"""Compact 96-well plate terminal heatmap for Complex view."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ..i18n import t
from ..qc import QCThresholds, SampleQC
from ..report import _PLATE_COLS, _PLATE_ROWS, _assign_plate_wells
from .quality import classify_quality_tier
from .theme import pad_visible, style, truncate_plain

PLATE_MAP_FILENAME = ".sanger_plate_map.json"
_WELL_RE = re.compile(r"^([A-H])(0?[1-9]|1[0-2])$")
_ALL_PLATE_WELLS: Tuple[str, ...] = tuple(
    f"{row}{col:02d}" for row in _PLATE_ROWS for col in _PLATE_COLS
)


def normalize_well_id(raw: str) -> Optional[str]:
    """Normalize a 96-well identifier (e.g. 'a1', 'A01', 'H12') to 'A01'..'H12'."""
    if not isinstance(raw, str):
        return None
    cleaned = raw.strip().upper()
    match = _WELL_RE.match(cleaned)
    if not match:
        return None
    return f"{match.group(1)}{int(match.group(2)):02d}"


def load_plate_map(work_dir: Optional[Path]) -> Dict[str, str]:
    """Load validated manual well overrides from work_dir/.sanger_plate_map.json."""
    if work_dir is None:
        return {}
    path = work_dir / PLATE_MAP_FILENAME
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    if not isinstance(data, dict):
        return {}

    result: Dict[str, str] = {}
    for key, value in data.items():
        if not isinstance(key, str) or not isinstance(value, str):
            continue
        norm = normalize_well_id(value)
        if norm is not None:
            result[key] = norm
    return result


def save_plate_map(work_dir: Path, overrides: Dict[str, str]) -> Path:
    """Persist normalized, sorted manual well overrides to work_dir/.sanger_plate_map.json."""
    clean: Dict[str, str] = {}
    for key, value in sorted(overrides.items()):
        if not isinstance(key, str) or not isinstance(value, str):
            continue
        norm = normalize_well_id(value)
        if norm is not None:
            clean[key] = norm

    work_dir.mkdir(parents=True, exist_ok=True)
    path = work_dir / PLATE_MAP_FILENAME
    path.write_text(json.dumps(clean, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return path


def delete_plate_map(work_dir: Path) -> bool:
    """Delete work_dir/.sanger_plate_map.json if present. Return True if removed."""
    path = work_dir / PLATE_MAP_FILENAME
    if path.is_file():
        path.unlink()
        return True
    return False


def move_sample_to_well(
    results: Sequence[SampleQC],
    current_wells: Sequence[str],
    selected_idx: int,
    target_well: str,
    overrides: Optional[Dict[str, str]] = None,
) -> Tuple[Dict[str, str], Optional[str]]:
    """Move results[selected_idx] to target_well, swapping with any current occupant.

    Returns (new_overrides, swapped_filename_or_None).
    """
    norm_target = normalize_well_id(target_well)
    if norm_target is None:
        raise ValueError(f"Invalid 96-well identifier: {target_well!r}")
    if not (0 <= selected_idx < len(results)):
        raise IndexError(f"selected_idx out of range: {selected_idx}")

    new_overrides: Dict[str, str] = {}
    if overrides:
        for key, value in overrides.items():
            norm = normalize_well_id(value)
            if norm is not None:
                new_overrides[key] = norm

    resolved_current: List[Optional[str]] = []
    for idx, sample in enumerate(results):
        cur_raw = current_wells[idx] if idx < len(current_wells) else ""
        cur_norm = normalize_well_id(cur_raw)
        resolved_current.append(cur_norm)
        if cur_norm is not None:
            new_overrides[sample.filename] = cur_norm

    selected_name = results[selected_idx].filename
    old_well = resolved_current[selected_idx]

    swapped_name: Optional[str] = None
    for idx, sample in enumerate(results):
        if idx == selected_idx:
            continue
        if resolved_current[idx] == norm_target:
            swapped_name = sample.filename
            if old_well is not None and old_well != norm_target:
                new_overrides[swapped_name] = old_well
            elif old_well is None:
                new_overrides.pop(swapped_name, None)
            break

    new_overrides[selected_name] = norm_target
    return new_overrides, swapped_name


def resolve_sample_wells(
    results: Sequence[SampleQC],
    *,
    wells: Optional[Sequence[str]] = None,
    well_overrides: Optional[Dict[str, str]] = None,
) -> List[str]:
    """Resolve final 96-well identifiers for samples, applying manual overrides cleanly.

    Overridden wells always win. If an overridden well collides with another sample's
    auto-assigned well, the colliding sample is moved to the first free well on the plate.
    """
    base_wells = list(wells) if wells is not None else list(_assign_plate_wells([r.filename for r in results]))
    if len(base_wells) < len(results):
        base_wells.extend([""] * (len(results) - len(base_wells)))
    if not well_overrides:
        return base_wells[: len(results)]

    resolved = list(base_wells[: len(results)])
    used_wells: set[str] = set()
    overridden_indices: set[int] = set()

    for idx, r in enumerate(results):
        override = well_overrides.get(r.filename)
        if override:
            norm = normalize_well_id(str(override)) or str(override).strip().upper()
            resolved[idx] = norm
            overridden_indices.add(idx)
            if norm:
                used_wells.add(norm)

    colliding_indices: List[int] = []
    for idx in range(len(results)):
        if idx in overridden_indices:
            continue
        norm_base = normalize_well_id(resolved[idx]) if resolved[idx] else None
        if norm_base is None:
            continue
        if norm_base in used_wells:
            colliding_indices.append(idx)
        else:
            resolved[idx] = norm_base
            used_wells.add(norm_base)

    if colliding_indices:
        free_iter = (w for w in _ALL_PLATE_WELLS if w not in used_wells)
        for idx in colliding_indices:
            next_free = next(free_iter, "")
            resolved[idx] = next_free
            if next_free:
                used_wells.add(next_free)

    return resolved


def render_plate_heatmap(
    results: Sequence[SampleQC],
    thresholds: QCThresholds,
    *,
    selected_idx: int = 0,
    wells: Optional[Sequence[str]] = None,
    well_overrides: Optional[Dict[str, str]] = None,
    use_color: Optional[bool] = None,
) -> List[str]:
    """Render an A-H x 1-12 terminal 96-well plate status grid using 1-cell glyphs."""
    inner = 38
    border = lambda ch: style(ch, "cx_border", use_color=use_color)

    resolved_wells = resolve_sample_wells(results, wells=wells, well_overrides=well_overrides)
    well_to_idx: Dict[str, int] = {}
    for idx, w in enumerate(resolved_wells):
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

    if selected_well == "-" and 0 <= selected_idx < len(resolved_wells) and resolved_wells[selected_idx]:
        selected_well = resolved_wells[selected_idx]

    sel_label = t("ui.complex.plate_selected", well=selected_well)
    legend = (
        f"{style('●', 'high', use_color=use_color)} "
        f"{style('●', 'medium', use_color=use_color)} "
        f"{style('●', 'low', use_color=use_color)}  "
        f"{style('◎', 'cx_cyan', bold=True, use_color=use_color)} "
        f"{style(sel_label, 'muted', use_color=use_color)}"
    )
    lines.append(border("│ ") + pad_visible(legend, inner) + border(" │"))
    lines.append(border("╰" + "─" * (inner + 2) + "╯"))
    return lines

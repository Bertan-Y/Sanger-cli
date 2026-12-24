"""Dual-mode terminal UI package (Basic default + Complex view)."""

from .config import (
    DEFAULT_UI_MODE,
    SUPPORTED_UI_MODES,
    get_configured_ui_mode,
    get_ui_mode,
    init_ui_mode,
    prompt_ui_mode_selection,
    save_ui_mode,
    set_ui_mode,
    toggle_ui_mode,
)
from .plate_view import (
    PLATE_MAP_FILENAME,
    delete_plate_map,
    load_plate_map,
    move_sample_to_well,
    normalize_well_id,
    render_plate_heatmap,
    save_plate_map,
)
from .quality import base_quality_tier, classify_quality_tier, plain_fail_hint, qv_sparkbar
from .theme import colors_enabled, enable_windows_ansi, strip_ansi, style, visible_len
from .trace_view import (
    TracePreviewData,
    load_sample_trace_data,
    pick_interesting_window,
    render_basic_sequence_preview,
    render_complex_chromatogram,
)
from .views import render_main_screen, render_qc_screen, run_qc_inspector

__all__ = [
    "DEFAULT_UI_MODE",
    "PLATE_MAP_FILENAME",
    "SUPPORTED_UI_MODES",
    "TracePreviewData",
    "base_quality_tier",
    "classify_quality_tier",
    "colors_enabled",
    "delete_plate_map",
    "enable_windows_ansi",
    "get_configured_ui_mode",
    "get_ui_mode",
    "init_ui_mode",
    "load_plate_map",
    "load_sample_trace_data",
    "move_sample_to_well",
    "normalize_well_id",
    "pick_interesting_window",
    "plain_fail_hint",
    "prompt_ui_mode_selection",
    "qv_sparkbar",
    "render_basic_sequence_preview",
    "render_complex_chromatogram",
    "render_main_screen",
    "render_plate_heatmap",
    "render_qc_screen",
    "run_qc_inspector",
    "save_plate_map",
    "save_ui_mode",
    "set_ui_mode",
    "strip_ansi",
    "style",
    "toggle_ui_mode",
    "visible_len",
]

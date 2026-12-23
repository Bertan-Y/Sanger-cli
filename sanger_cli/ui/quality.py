"""Three-tier quality classification and plain-language labels."""

from __future__ import annotations

from typing import Optional

from ..i18n import t
from ..qc import QCThresholds, SampleQC


def classify_quality_tier(
    sample: SampleQC,
    thresholds: Optional[QCThresholds] = None,
) -> str:
    """Classify a SampleQC result as 'high', 'medium', or 'low'."""
    th = thresholds or QCThresholds()
    if not sample.passed:
        return "low"
    if (
        sample.mean_qv >= max(30.0, th.min_mean_qv + 8.0)
        and sample.q20_pct >= max(80.0, th.min_q20_pct + 15.0)
        and (sample.clean_peak_pct is None or sample.clean_peak_pct >= 80.0)
    ):
        return "high"
    return "medium"


def base_quality_tier(q: int, base: str = "") -> str:
    """Classify a single base call's quality score as 'high', 'medium', or 'low'."""
    if base and base.upper() not in ("A", "C", "G", "T") and q < 25:
        return "low"
    if q >= 30:
        return "high"
    if q >= 20:
        return "medium"
    return "low"


def plain_fail_hint(
    sample: SampleQC,
    thresholds: Optional[QCThresholds] = None,
) -> str:
    """Return a concise beginner-friendly hint explaining why a read is poor/warn."""
    th = thresholds or QCThresholds()
    short = sample.length < th.min_len or sample.crl20 < th.min_crl20
    noisy = sample.mean_qv < th.min_mean_qv or sample.q20_pct < th.min_q20_pct
    mixed = sample.clean_peak_pct is not None and sample.clean_peak_pct < 70.0

    if short and noisy:
        return t("ui.hint.short_noisy")
    if short:
        return t("ui.hint.short")
    if noisy:
        return t("ui.hint.noisy")
    if mixed:
        return t("ui.hint.mixed")
    return ""


def qv_sparkbar(mean_qv: float, width: int = 8) -> str:
    """Render a compact Unicode bar representing Mean QV on a 0..45 scale."""
    clamped = max(0.0, min(45.0, float(mean_qv)))
    filled = int(round((clamped / 45.0) * width))
    filled = max(0, min(width, filled))
    return ("█" * filled) + ("░" * (width - filled))

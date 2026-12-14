"""Sanger (.ab1) ve FASTQ (.fastq/.fq) kalite kontrol (QC) analizi ve .txt rapor üretimi."""

from __future__ import annotations

import statistics
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional, Sequence, Tuple, Union

from . import _backend
from .ab1_io import AbifRecord, parse_fastq, read_ab1
from .i18n import t

QC_SUPPORTED_EXTENSIONS = (".ab1", ".fastq", ".fq")


@dataclass
class QCThresholds:
    """Configurable QC pass/fail thresholds."""

    min_len: int = 500
    min_mean_qv: float = 20.0
    min_q20_pct: float = 50.0
    min_crl20: int = 200


@dataclass
class SampleQC:
    """Per-sample Sanger/FASTQ QC metrics."""

    filename: str
    sample_id: str
    path: Path
    is_recalled: bool
    length: int
    mean_qv: float
    median_qv: float
    q20_bp: int
    q20_pct: float
    q30_bp: int
    q30_pct: float
    crl20: int
    gc_pct: float
    n_count: int
    clean_peak_pct: Optional[float]
    spac: Optional[float]
    sn_min: int
    passed: bool
    fail_reasons: List[str] = field(default_factory=list)


def compute_crl20(qualities: Sequence[int], window: int = 20, min_avg_q: float = 20.0) -> int:
    """Compute CRL20: longest contiguous region (bp) where 20-bp sliding window avg Q >= 20."""
    core = _backend.get_core_module()
    if core is not None and hasattr(core, "compute_crl20_py"):
        q_bytes = [max(0, min(255, int(q))) for q in qualities]
        return int(core.compute_crl20_py(q_bytes, int(window), float(min_avg_q)))

    n = len(qualities)
    if n == 0:
        return 0
    if n < window:
        return n if (sum(qualities) / n) >= min_avg_q else 0

    win_sum = sum(qualities[:window])
    threshold_sum = min_avg_q * window

    best_len = 0
    cur_start: Optional[int] = None

    if win_sum >= threshold_sum:
        cur_start = 0
        best_len = window

    for i in range(1, n - window + 1):
        win_sum += qualities[i + window - 1] - qualities[i - 1]
        if win_sum >= threshold_sum:
            if cur_start is None:
                cur_start = i
            span = (i + window) - cur_start
            if span > best_len:
                best_len = span
        else:
            cur_start = None

    return best_len


def _compute_clean_peak_pct(rec: AbifRecord) -> float:
    """Percentage of base calls where secondary/primary peak ratio < 25%."""
    n = len(rec.sequence)
    if n == 0:
        return 0.0

    if len(rec.p1am) >= n and len(rec.p2am) >= n:
        clean = 0
        for i in range(n):
            p1 = rec.p1am[i]
            p2 = rec.p2am[i]
            if p1 > 0 and (p2 / p1) < 0.25:
                clean += 1
        return round((clean / n) * 100.0, 2)

    # Fallback: estimate from DATA9..12 at PLOC positions
    if rec.peak_locations and all(len(t) > 0 for t in rec.raw_traces):
        trace_len = min(len(t) for t in rec.raw_traces)
        clean = 0
        counted = 0
        for loc in rec.peak_locations[:n]:
            idx = max(0, min(trace_len - 1, loc))
            amps = sorted((rec.raw_traces[c][idx] for c in range(4)), reverse=True)
            counted += 1
            if amps[0] > 0 and (amps[1] / amps[0]) < 0.25:
                clean += 1
        return round((clean / counted) * 100.0, 2) if counted else 0.0

    return 0.0


def _compute_seq_metrics(
    seq: str,
    quals: Sequence[int],
    th: QCThresholds,
) -> Tuple[int, float, float, int, float, int, float, int, float, int, List[str]]:
    """Compute sequence & quality metrics and evaluate pass/fail thresholds."""
    length = len(seq)
    q_list = list(quals[:length])
    if len(q_list) < length:
        q_list.extend([0] * (length - len(q_list)))

    if length > 0:
        mean_qv = round(sum(q_list) / length, 2)
        median_qv = round(float(statistics.median(q_list)), 2)
        q20_bp = sum(1 for q in q_list if q >= 20)
        q30_bp = sum(1 for q in q_list if q >= 30)
        q20_pct = round((q20_bp / length) * 100.0, 2)
        q30_pct = round((q30_bp / length) * 100.0, 2)
        gc_count = sum(1 for b in seq if b in ("G", "C"))
        gc_pct = round((gc_count / length) * 100.0, 2)
        n_count = seq.count("N")
    else:
        mean_qv = 0.0
        median_qv = 0.0
        q20_bp = 0
        q30_bp = 0
        q20_pct = 0.0
        q30_pct = 0.0
        gc_pct = 0.0
        n_count = 0

    crl20 = compute_crl20(q_list, window=20, min_avg_q=20.0)

    fail_reasons: List[str] = []
    if length < th.min_len:
        fail_reasons.append(t("qc.fail.len", min_len=th.min_len, length=length))
    if mean_qv < th.min_mean_qv:
        fail_reasons.append(t("qc.fail.mean_qv", min_mean_qv=th.min_mean_qv, mean_qv=mean_qv))
    if q20_pct < th.min_q20_pct:
        fail_reasons.append(t("qc.fail.q20_pct", min_q20_pct=th.min_q20_pct, q20_pct=q20_pct))
    if crl20 < th.min_crl20:
        fail_reasons.append(t("qc.fail.crl20", min_crl20=th.min_crl20, crl20=crl20))

    return (
        length,
        mean_qv,
        median_qv,
        q20_bp,
        q20_pct,
        q30_bp,
        q30_pct,
        crl20,
        gc_pct,
        n_count,
        fail_reasons,
    )


def analyze_fastq(
    fastq_path: Union[str, Path],
    thresholds: Optional[QCThresholds] = None,
) -> SampleQC:
    """Read a .fastq/.fq file and compute all applicable QC metrics."""
    th = thresholds or QCThresholds()
    path = Path(fastq_path)
    records = parse_fastq(path.read_text(encoding="utf-8", errors="replace"))

    if not records:
        seq = ""
        quals: List[int] = []
        sample_id = path.stem
    else:
        rec_id, raw_seq, raw_quals = records[0]
        seq = raw_seq.upper()
        quals = list(raw_quals)
        sample_id = rec_id or path.stem

    (
        length,
        mean_qv,
        median_qv,
        q20_bp,
        q20_pct,
        q30_bp,
        q30_pct,
        crl20,
        gc_pct,
        n_count,
        fail_reasons,
    ) = _compute_seq_metrics(seq, quals, th)

    return SampleQC(
        filename=path.name,
        sample_id=sample_id,
        path=path,
        is_recalled=path.stem.endswith("_recalled"),
        length=length,
        mean_qv=mean_qv,
        median_qv=median_qv,
        q20_bp=q20_bp,
        q20_pct=q20_pct,
        q30_bp=q30_bp,
        q30_pct=q30_pct,
        crl20=crl20,
        gc_pct=gc_pct,
        n_count=n_count,
        clean_peak_pct=None,
        spac=None,
        sn_min=0,
        passed=(len(fail_reasons) == 0),
        fail_reasons=fail_reasons,
    )


def evaluate_abif_record(
    rec: AbifRecord,
    thresholds: Optional[QCThresholds] = None,
) -> SampleQC:
    """Compute all QC metrics and pass/fail status from an already-parsed AbifRecord."""
    th = thresholds or QCThresholds()
    path = rec.path
    seq = rec.sequence.upper()

    (
        length,
        mean_qv,
        median_qv,
        q20_bp,
        q20_pct,
        q30_bp,
        q30_pct,
        crl20,
        gc_pct,
        n_count,
        fail_reasons,
    ) = _compute_seq_metrics(seq, rec.qualities, th)

    clean_peak_pct = _compute_clean_peak_pct(rec)
    spac = round(rec.spac1 if rec.spac1 != 0.0 else rec.spac3, 2)
    sn_min = min(rec.sn_ratio) if rec.sn_ratio else 0

    return SampleQC(
        filename=path.name,
        sample_id=rec.sample_id,
        path=path,
        is_recalled=path.stem.endswith("_recalled"),
        length=length,
        mean_qv=mean_qv,
        median_qv=median_qv,
        q20_bp=q20_bp,
        q20_pct=q20_pct,
        q30_bp=q30_bp,
        q30_pct=q30_pct,
        crl20=crl20,
        gc_pct=gc_pct,
        n_count=n_count,
        clean_peak_pct=clean_peak_pct,
        spac=spac,
        sn_min=sn_min,
        passed=(len(fail_reasons) == 0),
        fail_reasons=fail_reasons,
    )


def evaluate_sample(
    sample_path: Union[str, Path],
    thresholds: Optional[QCThresholds] = None,
) -> SampleQC:
    """Read an .ab1 or .fastq/.fq file and compute all QC metrics and pass/fail status."""
    path = Path(sample_path)
    if path.suffix.lower() in (".fastq", ".fq"):
        return analyze_fastq(path, thresholds=thresholds)

    rec = read_ab1(path)
    return evaluate_abif_record(rec, thresholds=thresholds)


def format_qc_report(
    results: Sequence[SampleQC],
    out_dir: Optional[Union[str, Path]] = None,
    thresholds: Optional[QCThresholds] = None,
) -> str:
    """Format a complete QC summary report string for screen display or .txt export."""
    th = thresholds or QCThresholds()
    total = len(results)
    passed_cnt = sum(1 for r in results if r.passed)
    failed_cnt = total - passed_cnt
    dir_label = str(out_dir) if out_dir is not None else "-"

    lines: List[str] = [
        "=" * 124,
        t("qc.report.title"),
        t("qc.report.folder", dir_label=dir_label),
        t(
            "qc.report.thresholds",
            min_len=th.min_len,
            min_mean_qv=th.min_mean_qv,
            min_q20_pct=th.min_q20_pct,
            min_crl20=th.min_crl20,
        ),
        t("qc.report.summary", total=total, passed_cnt=passed_cnt, failed_cnt=failed_cnt),
        "=" * 124,
        (
            f"{t('qc.report.col.no'):>3}  {t('qc.report.col.filename'):<36} "
            f"{t('qc.report.col.length'):>7} {'MeanQV':>7} {'MedQV':>6} "
            f"{'Q20%':>6} {'Q30%':>6} {'CRL20':>6} {'GC%':>6} {'CleanPk%':>8} "
            f"{'SPAC':>7} {t('qc.report.col.status'):<8}"
        ),
        "-" * 124,
    ]

    for idx, r in enumerate(results, 1):
        name_disp = r.filename if len(r.filename) <= 36 else r.filename[:33] + "..."
        status = t("qc.status.pass") if r.passed else t("qc.status.fail")
        if r.is_recalled:
            status += " [R]"
        cpk_str = f"{r.clean_peak_pct:>8.1f}" if r.clean_peak_pct is not None else f"{'-':>8}"
        spac_str = f"{r.spac:>7.2f}" if r.spac is not None else f"{'-':>7}"
        lines.append(
            f"{idx:>3}  {name_disp:<36} {r.length:>7} {r.mean_qv:>7.2f} {r.median_qv:>6.1f} "
            f"{r.q20_pct:>6.1f} {r.q30_pct:>6.1f} {r.crl20:>6} {r.gc_pct:>6.1f} "
            f"{cpk_str} {spac_str} {status:<8}"
        )

    lines.append("-" * 124)
    return "\n".join(lines) + "\n"


def write_qc_reports(
    results: Sequence[SampleQC],
    output_dir: Union[str, Path],
    thresholds: Optional[QCThresholds] = None,
) -> Tuple[Path, Path]:
    """Write `kalite_raporu_tum_ornekler.txt` and `kotu_kaliteli_ornekler.txt`."""
    th = thresholds or QCThresholds()
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    all_report = out / t("qc.file.all")
    bad_report = out / t("qc.file.bad")

    total = len(results)
    failed_list = [r for r in results if not r.passed]

    all_report.write_text(format_qc_report(results, out_dir=out, thresholds=th), encoding="utf-8")

    lines_bad: List[str] = [
        "=" * 100,
        t("qc.bad.title"),
        t("qc.report.folder", dir_label=out),
        t(
            "qc.report.thresholds",
            min_len=th.min_len,
            min_mean_qv=th.min_mean_qv,
            min_q20_pct=th.min_q20_pct,
            min_crl20=th.min_crl20,
        ),
        t("qc.bad.count", failed_cnt=len(failed_list), total=total),
        "=" * 100,
        "",
    ]

    if not failed_list:
        lines_bad.append(t("qc.bad.none"))
    else:
        for idx, r in enumerate(failed_list, 1):
            tag = " [RECALLED]" if r.is_recalled else ""
            cpk_disp = f"{r.clean_peak_pct:.1f}%" if r.clean_peak_pct is not None else "-"
            lines_bad.append(f"{idx}. {r.filename}{tag}")
            lines_bad.append(
                t(
                    "qc.bad.metrics",
                    length=r.length,
                    mean_qv=r.mean_qv,
                    median_qv=r.median_qv,
                    q20_pct=r.q20_pct,
                    q30_pct=r.q30_pct,
                    crl20=r.crl20,
                    cpk_disp=cpk_disp,
                    n_count=r.n_count,
                )
            )
            lines_bad.append(t("qc.bad.reasons", reasons="; ".join(r.fail_reasons)))
            lines_bad.append("")

    bad_report.write_text("\n".join(lines_bad) + "\n", encoding="utf-8")
    return all_report, bad_report


def _format_fail_reasons_from_keys(
    fail_keys: Sequence[str],
    th: QCThresholds,
    length: int,
    mean_qv: float,
    q20_pct: float,
    crl20: int,
) -> List[str]:
    reasons: List[str] = []
    for key in fail_keys:
        if key == "len":
            reasons.append(t("qc.fail.len", min_len=th.min_len, length=length))
        elif key == "mean_qv":
            reasons.append(t("qc.fail.mean_qv", min_mean_qv=th.min_mean_qv, mean_qv=mean_qv))
        elif key == "q20_pct":
            reasons.append(t("qc.fail.q20_pct", min_q20_pct=th.min_q20_pct, q20_pct=q20_pct))
        elif key == "crl20":
            reasons.append(t("qc.fail.crl20", min_crl20=th.min_crl20, crl20=crl20))
    return reasons


def analyze_files(
    file_paths: Sequence[Union[str, Path]],
    thresholds: Optional[QCThresholds] = None,
    out_dir: Optional[Union[str, Path]] = None,
    write_txt: bool = True,
) -> Tuple[List[SampleQC], Optional[Tuple[Path, Path]]]:
    """Evaluate QC for an explicit list of .ab1 / .fastq / .fq files."""
    th = thresholds or QCThresholds()
    paths = [Path(p) for p in file_paths]

    core = _backend.get_core_module()
    if core is not None and hasattr(core, "analyze_files_qc_py") and paths:
        raw_list = core.analyze_files_qc_py(
            [str(p) for p in paths],
            int(th.min_len),
            float(th.min_mean_qv),
            float(th.min_q20_pct),
            int(th.min_crl20),
        )
        results: List[SampleQC] = []
        for item in raw_list:
            fail_reasons = _format_fail_reasons_from_keys(
                item["fail_keys"],
                th,
                int(item["length"]),
                float(item["mean_qv"]),
                float(item["q20_pct"]),
                int(item["crl20"]),
            )
            results.append(
                SampleQC(
                    filename=str(item["filename"]),
                    sample_id=str(item["sample_id"]),
                    path=Path(item["path"]),
                    is_recalled=bool(item["is_recalled"]),
                    length=int(item["length"]),
                    mean_qv=float(item["mean_qv"]),
                    median_qv=float(item["median_qv"]),
                    q20_bp=int(item["q20_bp"]),
                    q20_pct=float(item["q20_pct"]),
                    q30_bp=int(item["q30_bp"]),
                    q30_pct=float(item["q30_pct"]),
                    crl20=int(item["crl20"]),
                    gc_pct=float(item["gc_pct"]),
                    n_count=int(item["n_count"]),
                    clean_peak_pct=(
                        float(item["clean_peak_pct"])
                        if item["clean_peak_pct"] is not None
                        else None
                    ),
                    spac=float(item["spac"]) if item["spac"] is not None else None,
                    sn_min=int(item["sn_min"]),
                    passed=bool(item["passed"]),
                    fail_reasons=fail_reasons,
                )
            )
    else:
        results = [evaluate_sample(p, thresholds=th) for p in paths]

    reports: Optional[Tuple[Path, Path]] = None
    if write_txt:
        target_out = (
            Path(out_dir)
            if out_dir is not None
            else (paths[0].resolve().parent if paths else Path.cwd())
        )
        reports = write_qc_reports(results, target_out, thresholds=th)

    return results, reports


def analyze_directory(
    directory: Union[str, Path],
    thresholds: Optional[QCThresholds] = None,
    exclude_recalled: bool = False,
    write_reports: bool = True,
    include_fastq: bool = False,
) -> Tuple[List[SampleQC], Optional[Tuple[Path, Path]]]:
    """Scan .ab1 (and optionally .fastq/.fq) files in `directory`, evaluate QC, and optionally write reports."""
    root = Path(directory)
    exts = QC_SUPPORTED_EXTENSIONS if include_fastq else (".ab1",)
    files = [
        p
        for p in sorted(root.iterdir())
        if p.is_file() and p.suffix.lower() in exts
    ]
    if exclude_recalled:
        files = [p for p in files if not p.stem.endswith("_recalled")]

    return analyze_files(files, thresholds=thresholds, out_dir=root, write_txt=write_reports)

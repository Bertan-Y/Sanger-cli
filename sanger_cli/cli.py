"""sanger-cli etkileşimli Türkçe CLI ve komut satırı arayüzü."""

from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from . import __version__
from ._backend import get_backend_name, get_core_module
from .agent_io import (
    EXIT_ERROR,
    EXIT_NOT_FOUND,
    EXIT_OK,
    EXIT_USAGE,
    command_line_str,
    emit_json,
    make_envelope,
    make_error,
)
from .provenance import collect_artifacts
from .ab1_io import (
    FASTA_EXTENSIONS,
    ab1_to_fasta,
    ab1_to_fastq,
    batch_ab1_to_fasta,
    batch_ab1_to_fastq,
    batch_fasta_to_fastq,
    fasta_to_fastq,
    parse_fasta,
    parse_fastq,
    read_ab1,
)
from .blast_excel import SUPPORTED_DATABASES, SampleBlastResult, run_blast_batch
from .blast_providers import (
    add_custom_database,
    compute_workers,
    get_all_providers,
    get_provider_description,
    get_provider_label,
    get_saved_api_key,
    get_saved_db_path,
    get_saved_email,
    has_custom_email,
    load_custom_databases,
    remove_custom_database,
    save_api_key,
    save_db_path,
    save_email,
)
from .deconvolve import deconvolve_ab1
from .describe import describe_cli, describe_presets, describe_providers, format_describe_text
from .doctor import collect_diagnostics, format_diagnostics, generate_completion_script
from .export_pkg import export_multifasta_bundle
from .i18n import init_lang, prompt_language_selection, t
from .init_agent import VALID_TARGETS as INIT_AGENT_TARGETS, format_init_agent_text, init_agent_files
from .inspect_cmd import format_inspect_text, inspect_path
from .mcp_server import build_config_snippet, is_mcp_available, list_tools as list_mcp_tools, run_stdio_server
from .pipeline import PIPELINE_PRESETS, run_pipeline
from .plate import apply_renames, export_resequence_list, load_samplesheet, plan_renames
from .qc import (
    QC_SUPPORTED_EXTENSIONS,
    QCThresholds,
    SampleQC,
    analyze_directory,
    analyze_files,
    evaluate_abif_record,
    evaluate_sample,
    format_qc_report,
    write_qc_reports,
)
from .recall import RecallParams, batch_recall_ab1, recall_ab1
from .screen import DEFAULT_VECTOR_SEEDS, load_primers_fasta, screen_file, trim_custom_primers
from .spinner import DnaSpinner
from .assemble import assemble_pair, batch_assemble, pair_reads
from .variant import (
    VariantCall,
    annotate_cds_variants,
    call_variants_from_file,
    export_variants_excel,
    export_variants_tsv,
    export_variants_vcf,
    parse_cds_spec,
)
from .report import generate_html_report
from .ui import (
    enable_windows_ansi,
    get_ui_mode,
    init_ui_mode,
    load_sample_trace_data,
    prompt_ui_mode_selection,
    render_basic_sequence_preview,
    render_complex_chromatogram,
    render_main_screen,
    render_qc_screen,
    run_qc_inspector,
    toggle_ui_mode,
)
from .ui.trace_view import TracePreviewData
from .updater import run_self_update


def _configure_windows_console() -> None:
    """Configure UTF-8 stdout/stderr and ANSI VT support on Windows."""
    if sys.platform != "win32" and os.name != "nt":
        return
    for stream in (sys.stdout, sys.stderr):
        if stream is None or not hasattr(stream, "reconfigure"):
            continue
        if type(stream).__module__.startswith("_pytest"):
            continue
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError, ValueError):
            pass
    enable_windows_ansi()


def _parse_int(raw: str, default: int) -> int:
    """Parse an integer from user input, falling back to default on empty or invalid input."""
    cleaned = raw.strip()
    if not cleaned:
        return default
    try:
        return int(cleaned)
    except ValueError:
        return default


def _parse_float(raw: str, default: float) -> float:
    """Parse a float from user input, falling back to default on empty or invalid input."""
    cleaned = raw.strip()
    if not cleaned:
        return default
    try:
        return float(cleaned)
    except ValueError:
        return default


def _parse_1based_index(raw: str, length: int) -> Optional[int]:
    """Parse a 1-based menu selection into a valid 0-based index, or None if out of bounds."""
    try:
        idx = int(raw.strip()) - 1
    except ValueError:
        return None
    if 0 <= idx < length:
        return idx
    return None


def parse_multi_selection(
    expr: str,
    total_count: int,
    bad_indices: Optional[Sequence[int]] = None,
) -> List[int]:
    """Parse multi-select input like '1,3,5', '1-4', 'hepsi', or 'kotuler' into 0-based indices."""
    raw = expr.strip().lower()
    if not raw:
        return []
    if raw in ("hepsi", "all", "*"):
        return list(range(total_count))
    if raw in ("kotuler", "kötüler", "bad", "fail"):
        return sorted(set(bad_indices or []))

    selected: set[int] = set()
    for part in raw.split(","):
        token = part.strip()
        if not token:
            continue
        if "-" in token:
            bounds = token.split("-", 1)
            try:
                start = int(bounds[0].strip())
                end = int(bounds[1].strip())
            except ValueError:
                raise ValueError(f"Geçersiz aralık: '{token}'")
            if start > end:
                start, end = end, start
            for num in range(start, end + 1):
                if 1 <= num <= total_count:
                    selected.add(num - 1)
        else:
            try:
                num = int(token)
            except ValueError:
                raise ValueError(f"Geçersiz seçim: '{token}'")
            if 1 <= num <= total_count:
                selected.add(num - 1)

    return sorted(selected)


def prompt_save_txt(
    report_text: str,
    default_dir: Path,
    default_filename: str,
) -> Optional[Path]:
    """Offer to save a formatted summary/report string as a .txt file."""
    ans = input("\nBu çıktıyı .txt dosyası olarak kaydetmek ister misiniz? [E/h]: ").strip().lower()
    if ans in ("h", "hayir", "hayır", "n", "no"):
        return None
    if ans not in ("", "e", "evet", "y", "yes"):
        return None

    raw_name = input(f"Dosya adı [{default_filename}]: ").strip() or default_filename
    candidate = Path(raw_name)
    if candidate.suffix == "":
        candidate = candidate.with_suffix(".txt")
    target = candidate if candidate.is_absolute() else (default_dir / candidate)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(report_text, encoding="utf-8")
    print(f"[+] Çıktı kaydedildi: {target}")
    return target


_FILE_TYPE_MAP: Dict[str, str] = {
    ".ab1": "AB1",
    ".fastq": "FASTQ",
    ".fq": "FASTQ",
    ".fasta": "FASTA",
    ".fa": "FASTA",
    ".fna": "FASTA",
    ".fas": "FASTA",
    ".xlsx": "XLSX",
    ".xls": "XLSX",
    ".txt": "TXT",
}


@dataclass(frozen=True)
class FileEntry:
    """Metadata for a file entry in a directory listing."""

    path: Path
    name: str
    size_bytes: int
    size_human: str
    file_type: str


def _format_size(size_bytes: int) -> str:
    """Format a byte count as a human-readable size string."""
    if size_bytes < 1024:
        return f"{size_bytes} B"
    value = float(size_bytes)
    for unit in ("KB", "MB", "GB", "TB"):
        value /= 1024.0
        if value < 1024.0 or unit == "TB":
            return f"{value:.1f} {unit}"
    return f"{value:.1f} TB"


def _classify_file_type(path: Path) -> str:
    """Return a short uppercase type tag for a file based on its extension."""
    return _FILE_TYPE_MAP.get(path.suffix.lower(), "OTHER")


def _summarize_directory_counts(
    subdirs: Sequence[Path],
    files: Sequence[FileEntry],
) -> Dict[str, int]:
    """Count subdirectories and files grouped by bioinformatics type."""
    counts = {
        "subdirs": len(subdirs),
        "total_files": len(files),
        "ab1": 0,
        "fastq": 0,
        "fasta": 0,
        "xlsx": 0,
        "txt": 0,
        "other": 0,
    }
    for entry in files:
        key = entry.file_type.lower()
        if key in counts:
            counts[key] += 1
        else:
            counts["other"] += 1
    return counts


def _list_directory_contents(
    work_dir: Path,
    show_hidden: bool = False,
) -> Tuple[List[Path], List[FileEntry]]:
    """Return sorted (subdirs, files) for work_dir with sizes and type tags."""
    try:
        entries = list(work_dir.iterdir())
    except OSError:
        print(t("nav.list.permission_denied", path=work_dir))
        return [], []

    subdirs: List[Path] = []
    files: List[FileEntry] = []
    for entry in entries:
        if not show_hidden and entry.name.startswith("."):
            continue
        try:
            if entry.is_dir():
                subdirs.append(entry)
            elif entry.is_file():
                try:
                    size_bytes = entry.stat().st_size
                except OSError:
                    size_bytes = 0
                files.append(
                    FileEntry(
                        path=entry,
                        name=entry.name,
                        size_bytes=size_bytes,
                        size_human=_format_size(size_bytes),
                        file_type=_classify_file_type(entry),
                    )
                )
        except OSError:
            continue

    subdirs.sort(key=lambda p: p.name.lower())
    files.sort(key=lambda f: f.name.lower())
    return subdirs, files


def _resolve_target_dir(current_dir: Path, raw_input: str) -> Optional[Path]:
    """Resolve user-supplied directory path (~, relative, or quoted drag-and-drop)."""
    cleaned = raw_input.strip()
    if not cleaned:
        return None
    if len(cleaned) >= 2 and cleaned[0] == cleaned[-1] and cleaned[0] in ("'", '"'):
        cleaned = cleaned[1:-1].strip()
    if not cleaned:
        return None

    expanded = os.path.expanduser(cleaned)
    candidate = Path(expanded)
    if not candidate.is_absolute():
        candidate = current_dir / candidate
    try:
        resolved = candidate.resolve()
        if resolved.is_dir():
            return resolved
    except (OSError, RuntimeError):
        return None
    return None


def _print_directory_listing(
    work_dir: Path,
    show_hidden: bool = False,
) -> Tuple[List[Path], List[FileEntry]]:
    """Print current directory contents and return (subdirs, files)."""
    print(t("nav.list.pwd", path=work_dir))
    subdirs, files = _list_directory_contents(work_dir, show_hidden=show_hidden)

    if subdirs:
        print(t("nav.list.subdirs_title", count=len(subdirs)))
        for idx, subdir in enumerate(subdirs, 1):
            print(f"    [D{idx}] {subdir.name}/")
    else:
        print(t("nav.list.no_subdirs"))

    if files:
        print(t("nav.list.files_title", count=len(files)))
        for idx, entry in enumerate(files, 1):
            name = entry.name if len(entry.name) <= 38 else entry.name[:35] + "..."
            print(f"    [{idx:>2}] {name:<38} {entry.size_human:>9}  [{entry.file_type}]")
    else:
        print(t("nav.list.no_files"))

    counts = _summarize_directory_counts(subdirs, files)
    print(t("nav.list.summary", **counts))
    return subdirs, files


def _print_header(work_dir: Path, th: QCThresholds) -> None:
    print("\n" + "=" * 78)
    print(f"  SANGER-CLI v{__version__}  |  {t('cli.header.folder')}: {work_dir}")
    if work_dir.is_dir():
        try:
            subdirs, files = _list_directory_contents(work_dir, show_hidden=False)
            counts = _summarize_directory_counts(subdirs, files)
            print(t("cli.header.summary", **counts))
        except OSError:
            pass
    print(
        t(
            "cli.header.thresholds",
            min_len=th.min_len,
            min_mean_qv=th.min_mean_qv,
            min_q20_pct=th.min_q20_pct,
            min_crl20=th.min_crl20,
        )
    )
    print("=" * 78)


def _print_interactive_help() -> None:
    print(
        "\n--- sanger-cli Kullanım Özeti ---\n"
        "  Etkileşimli Seçim İpuçları:\n"
        "    Çoklu seçim : 1,3,5  |  1-4  |  hepsi  |  kotuler\n"
        "    Hızlı QC    : Ana menüde 'H' ile tüm klasörü tek tuşla analiz edin\n"
        "\n"
        "  Komut Satırı Alt Komutları:\n"
        "    sanger-cli qc [DOSYA ...] [-d DIR]      Kalite kontrol analizi (.ab1/.fastq)\n"
        "    sanger-cli recall DOSYA ... [SEÇENEK]   İz bazlı base re-calling\n"
        "    sanger-cli convert TUR [DOSYA ...]      ab12fasta | ab12fastq | fasta2fastq\n"
        "    sanger-cli blast [DOSYA ...] [--db DB]  NCBI BLAST -> Excel (.xlsx)\n"
        "\n"
        "  Ayrıntılı yardım için: sanger-cli --help  veya  sanger-cli <komut> --help"
    )


def _print_qc_table(
    results: Sequence[SampleQC],
    thresholds: Optional[QCThresholds] = None,
    ui_mode: Optional[str] = None,
    selected_idx: int = 0,
) -> None:
    if not results:
        print("\n" + t("ui.qc.empty"))
        return
    print(
        render_qc_screen(
            results,
            thresholds=thresholds,
            selected_idx=selected_idx,
            ui_mode=ui_mode,
            interactive_hints=False,
        )
    )


def _list_qc_candidates(work_dir: Path) -> List[Path]:
    return sorted(
        p for p in work_dir.iterdir()
        if p.is_file() and p.suffix.lower() in QC_SUPPORTED_EXTENSIONS
    )


def _run_and_present_qc(
    file_paths: Sequence[Path],
    work_dir: Path,
    th: QCThresholds,
    default_txt_name: str = "kalite_analizi_ozeti.txt",
    recall_params: Optional[RecallParams] = None,
) -> List[SampleQC]:
    if not file_paths:
        print("\n" + t("ui.qc.empty"))
        return []

    with DnaSpinner(f"QC ({len(file_paths)})..."):
        results, _ = analyze_files(file_paths, thresholds=th, out_dir=work_dir, write_txt=False)
    outcome = run_qc_inspector(results, th, work_dir=work_dir)
    action = outcome.get("action", "prompt_reports")

    if action == "recall":
        params = recall_params or RecallParams()
        targets = [r for r in results if not r.passed and r.path.suffix.lower() == ".ab1"]
        if not targets:
            sel = int(outcome.get("selected_idx", 0))
            if 0 <= sel < len(results) and results[sel].path.suffix.lower() == ".ab1":
                targets = [results[sel]]
        if targets:
            with DnaSpinner(f"Base recall (0/{len(targets)})...") as spinner:
                for pos, sample in enumerate(targets, 1):
                    spinner.update(f"[{pos}/{len(targets)}] {sample.filename}")
                    try:
                        res = recall_ab1(sample.path, params=params)
                        spinner.write_line(
                            t(
                                "menu.recall.result_line",
                                filename=sample.filename,
                                orig_len=res.original_len,
                                rec_len=res.recalled_len,
                                rescued_len=res.rescued_len,
                                spacing=res.estimated_spacing,
                            )
                        )
                    except Exception as exc:
                        spinner.write_line(t("menu.recall.err_line", filename=sample.filename, err=exc))
        return results

    if action in ("save", "prompt_reports"):
        report_text = format_qc_report(results, out_dir=work_dir, thresholds=th)
        std_ans = input(
            "\nStandart QC raporları (kalite_raporu_tum_ornekler.txt & kotu_kaliteli_ornekler.txt) "
            "oluşturulsun mu? [E/h]: "
        ).strip().lower()
        if std_ans in ("", "e", "evet", "y", "yes"):
            reports = write_qc_reports(results, work_dir, thresholds=th)
            print("[+] Standart raporlar oluşturuldu:")
            print(f"    - {reports[0]}")
            print(f"    - {reports[1]}")
        prompt_save_txt(report_text, work_dir, default_txt_name)
    return results


def _quick_folder_qc(work_dir: Path, th: QCThresholds) -> List[SampleQC]:
    print("\n[*] Klasördeki tüm .ab1 ve .fastq/.fq dosyaları taranıyor...")
    files = _list_qc_candidates(work_dir)
    return _run_and_present_qc(files, work_dir, th, default_txt_name="kalite_klasor_ozeti.txt")


def _edit_recall_params(params: RecallParams) -> None:
    while True:
        print("\n--- Base Recall Parametreleri ---")
        print(f"  1. start_mode     : {params.start_mode}  ('after_last_called' veya 'full_trace')")
        print(f"  2. start_point    : {params.start_point}  (0 = otomatik)")
        print(f"  3. end_point      : {params.end_point}  (0 = iz sonu)")
        print(f"  4. target_spacing : {params.target_spacing}  (0.0 = PLOC medyanından otomatik, yedek 11.5)")
        print(f"  5. min_spacing    : {params.min_spacing}")
        print(f"  6. max_spacing    : {params.max_spacing}")
        print(f"  7. adapt_rate     : {params.adapt_rate}")
        print(f"  8. curv_weight    : {params.curv_weight}")
        print(f"  9. min_amp        : {params.min_amp}")
        print(f" 10. win_left       : {params.win_left}")
        print(f" 11. win_right      : {params.win_right}")
        print("  0. Parametre düzenlemeyi bitir ve devam et")

        choice = input("Değiştirmek istediğiniz parametre no (devam için 0 veya Enter): ").strip()
        if choice in ("", "0"):
            break

        try:
            if choice == "1":
                val = input("Yeni start_mode (after_last_called / full_trace): ").strip()
                if val in ("after_last_called", "full_trace"):
                    params.start_mode = val
                else:
                    print("[!] Geçersiz mod.")
            elif choice == "2":
                params.start_point = int(input("Yeni start_point (int): ").strip())
            elif choice == "3":
                params.end_point = int(input("Yeni end_point (int): ").strip())
            elif choice == "4":
                params.target_spacing = float(input("Yeni target_spacing (float): ").strip())
            elif choice == "5":
                params.min_spacing = float(input("Yeni min_spacing (float): ").strip())
            elif choice == "6":
                params.max_spacing = float(input("Yeni max_spacing (float): ").strip())
            elif choice == "7":
                params.adapt_rate = float(input("Yeni adapt_rate (float): ").strip())
            elif choice == "8":
                params.curv_weight = float(input("Yeni curv_weight (float): ").strip())
            elif choice == "9":
                params.min_amp = int(input("Yeni min_amp (int): ").strip())
            elif choice == "10":
                params.win_left = float(input("Yeni win_left (float): ").strip())
            elif choice == "11":
                params.win_right = float(input("Yeni win_right (float): ").strip())
            else:
                print("[!] Geçersiz numara.")
        except ValueError:
            print("[!] Geçersiz sayısal değer.")


def _menu_qc(work_dir: Path, th: QCThresholds) -> List[SampleQC]:
    print(t("menu.qc.title"))
    print(t("menu.qc.opt1"))
    print(t("menu.qc.opt2"))
    print(t("menu.qc.opt3"))
    print(t("menu.qc.back"))
    sub = input(t("menu.qc.choice")).strip() or "1"

    if sub == "0":
        return []
    if sub == "1":
        return _quick_folder_qc(work_dir, th)

    candidates = _list_qc_candidates(work_dir)
    if sub == "2":
        if not candidates:
            print(t("menu.qc.no_files"))
            return []
        print(t("menu.qc.files_title"))
        for i, p in enumerate(candidates, 1):
            print(f"  {i:>2}. {p.name}")
        sel = input(t("menu.qc.multi_prompt")).strip()
        try:
            indices = parse_multi_selection(sel, len(candidates))
        except ValueError as exc:
            print(f"[!] {exc}")
            return []
        if not indices:
            print(t("menu.qc.none_selected"))
            return []
        selected = [candidates[i] for i in indices]
        return _run_and_present_qc(selected, work_dir, th, default_txt_name=t("menu.qc.selected_report_file"))

    if sub == "3":
        raw_path = input(t("menu.qc.path_prompt")).strip()
        if raw_path:
            cand = Path(raw_path).expanduser()
            if not cand.is_file():
                cand = work_dir / raw_path
            if not cand.is_file():
                print(t("menu.qc.file_not_found", path=raw_path))
                return []
            if cand.suffix.lower() not in QC_SUPPORTED_EXTENSIONS:
                print(t("menu.qc.unsupported_ext", ext=cand.suffix))
                return []
            return _run_and_present_qc(
                [cand],
                work_dir,
                th,
                default_txt_name=t("menu.qc.single_report_file", stem=cand.stem),
            )

        if not candidates:
            print(t("menu.qc.no_files"))
            return []
        print(t("menu.qc.single_title"))
        for i, p in enumerate(candidates, 1):
            print(f"  {i:>2}. {p.name}")
        sel = input(t("menu.qc.file_num_prompt")).strip()
        idx = _parse_1based_index(sel, len(candidates))
        if idx is None:
            print(t("menu.qc.invalid_file_num"))
            return []
        target = candidates[idx]
        return _run_and_present_qc(
            [target],
            work_dir,
            th,
            default_txt_name=t("menu.qc.single_report_file", stem=target.stem),
        )

    print(t("menu.invalid_choice"))
    return []


def _menu_recall(work_dir: Path, th: QCThresholds, params: RecallParams) -> None:
    with DnaSpinner("QC..."):
        results, _ = analyze_directory(work_dir, thresholds=th, exclude_recalled=True, write_reports=False)
    if not results:
        print(t("menu.recall.no_ab1"))
        return

    _print_qc_table(results)
    bad_indices = [i for i, r in enumerate(results) if not r.passed]

    print(t("menu.recall.examples"))
    sel_raw = input(t("menu.recall.prompt")).strip()
    try:
        indices = parse_multi_selection(sel_raw, len(results), bad_indices=bad_indices)
    except ValueError as exc:
        print(f"[!] {exc}")
        return

    if not indices:
        print(t("menu.recall.none_selected"))
        return

    selected_names = ", ".join(results[i].filename for i in indices)
    print(t("menu.recall.selected", count=len(indices), names=selected_names))
    _edit_recall_params(params)

    summary_lines: List[str] = [
        "=" * 78,
        t("menu.recall.report_title"),
        t("menu.recall.report_folder", work_dir=work_dir),
        t(
            "menu.recall.report_params",
            start_mode=params.start_mode,
            curv_weight=params.curv_weight,
            min_amp=params.min_amp,
        ),
        "=" * 78,
    ]
    print(t("menu.recall.starting", count=len(indices), mode=params.start_mode))
    with DnaSpinner(f"Base recall (0/{len(indices)})...") as spinner:
        for pos, idx in enumerate(indices, 1):
            sample = results[idx]
            spinner.update(f"[{pos}/{len(indices)}] {sample.filename}")
            try:
                res = recall_ab1(sample.path, params=params)
                line1 = t(
                    "menu.recall.result_line",
                    filename=sample.filename,
                    orig_len=res.original_len,
                    rec_len=res.recalled_len,
                    rescued_len=res.rescued_len,
                    spacing=res.estimated_spacing,
                )
                line2 = (
                    f"      -> base_recall/{res.recalled_ab1.name}, "
                    f"base_recall/fasta/{res.recalled_fasta.name}, "
                    f"base_recall/fastq/{res.recalled_fastq.name}"
                )
                spinner.write_line(line1)
                spinner.write_line(line2)
                summary_lines.extend([line1, line2])
                if res.rescued_fasta:
                    line3 = f"      -> base_recall/fasta/{res.rescued_fasta.name}"
                    spinner.write_line(line3)
                    summary_lines.append(line3)
            except Exception as exc:
                err_line = t("menu.recall.err_line", filename=sample.filename, err=exc)
                spinner.write_line(err_line)
                summary_lines.append(err_line)

    summary_lines.append("=" * 78)
    prompt_save_txt("\n".join(summary_lines) + "\n", work_dir, t("menu.recall.report_file"))


def _menu_convert(work_dir: Path) -> None:
    print(t("menu.convert.title"))
    print(t("menu.convert.out_dirs", fasta_dir=work_dir / "fasta", fastq_dir=work_dir / "fastq"))
    print(t("menu.convert.opt1"))
    print(t("menu.convert.opt2"))
    print(t("menu.convert.opt3"))
    print(t("menu.convert.back"))
    choice = input(t("menu.convert.choice")).strip()
    if choice == "0" or not choice:
        return

    summary_lines: List[str] = [
        "=" * 78,
        t("menu.convert.report_title"),
        t("menu.convert.report_folder", work_dir=work_dir),
    ]

    if choice in ("1", "2"):
        ab1_files = sorted(p for p in work_dir.iterdir() if p.is_file() and p.suffix.lower() == ".ab1")
        if not ab1_files:
            print(t("menu.convert.no_ab1"))
            return
        for i, p in enumerate(ab1_files, 1):
            print(f"  {i:>2}. {p.name}")
        sel = input(t("menu.convert.ab1_prompt")).strip()
        try:
            indices = parse_multi_selection(sel, len(ab1_files))
        except ValueError as exc:
            print(f"[!] {exc}")
            return
        if not indices:
            return

        if choice == "1":
            mq_raw = input(t("menu.convert.min_q_prompt")).strip()
            min_q = _parse_int(mq_raw, 0)
            summary_lines.append(t("menu.convert.summary_ab1_fasta", min_q=min_q))
            summary_lines.append("-" * 78)
            with DnaSpinner(f"AB1 -> FASTA (0/{len(indices)})...") as spinner:
                for pos, idx in enumerate(indices, 1):
                    src = ab1_files[idx]
                    spinner.update(f"[{pos}/{len(indices)}] {src.name}")
                    out = ab1_to_fasta(src, min_q=min_q)
                    line = f"  [+] {src.name} -> fasta/{out.name}"
                    spinner.write_line(line)
                    summary_lines.append(line)
        else:
            summary_lines.append(t("menu.convert.summary_ab1_fastq"))
            summary_lines.append("-" * 78)
            with DnaSpinner(f"AB1 -> FASTQ (0/{len(indices)})...") as spinner:
                for pos, idx in enumerate(indices, 1):
                    src = ab1_files[idx]
                    spinner.update(f"[{pos}/{len(indices)}] {src.name}")
                    out = ab1_to_fastq(src)
                    line = f"  [+] {src.name} -> fastq/{out.name}"
                    spinner.write_line(line)
                    summary_lines.append(line)

    elif choice == "3":
        fa_files = sorted(
            p for p in work_dir.iterdir() if p.is_file() and p.suffix.lower() in FASTA_EXTENSIONS
        )
        if not fa_files and (work_dir / "fasta").is_dir():
            fa_files = sorted(
                p
                for p in (work_dir / "fasta").iterdir()
                if p.is_file() and p.suffix.lower() in FASTA_EXTENSIONS
            )
        if not fa_files:
            print(t("menu.convert.no_fasta"))
            return
        for i, p in enumerate(fa_files, 1):
            rel = p.relative_to(work_dir)
            print(f"  {i:>2}. {rel}")
        sel = input(t("menu.convert.fasta_prompt")).strip()
        try:
            indices = parse_multi_selection(sel, len(fa_files))
        except ValueError as exc:
            print(f"[!] {exc}")
            return
        if not indices:
            return
        dq_raw = input(t("menu.convert.default_q_prompt")).strip()
        default_q = _parse_int(dq_raw, 40)
        summary_lines.append(t("menu.convert.summary_fasta_fastq", default_q=default_q))
        summary_lines.append("-" * 78)
        with DnaSpinner(f"FASTA -> FASTQ (0/{len(indices)})...") as spinner:
            for pos, idx in enumerate(indices, 1):
                src = fa_files[idx]
                spinner.update(f"[{pos}/{len(indices)}] {src.name}")
                out = fasta_to_fastq(src, default_q=default_q)
                line = f"  [+] {src.relative_to(work_dir)} -> fastq/{out.name}"
                spinner.write_line(line)
                summary_lines.append(line)
    else:
        print(t("menu.invalid_choice"))
        return

    summary_lines.append("=" * 78)
    prompt_save_txt("\n".join(summary_lines) + "\n", work_dir, t("menu.convert.report_file"))


_BLAST_FASTA_EXTS = FASTA_EXTENSIONS
_BLAST_FASTQ_EXTS = (".fastq", ".fq")
_BLAST_ALL_EXTS = (".ab1",) + _BLAST_FASTQ_EXTS + _BLAST_FASTA_EXTS


def _scan_blast_candidates(work_dir: Path) -> List[Path]:
    """Scan work_dir and standard subfolders for .ab1, .fastq/.fq, and .fasta/.fas/.fa files."""
    search_dirs = [
        work_dir,
        work_dir / "fasta",
        work_dir / "base_recall",
        work_dir / "base_recall" / "fasta",
    ]
    seen: set[Path] = set()
    candidates: List[Path] = []
    for d in search_dirs:
        if not d.is_dir():
            continue
        for p in sorted(d.iterdir()):
            if p.is_file() and p.suffix.lower() in _BLAST_ALL_EXTS:
                rp = p.resolve()
                if rp not in seen:
                    seen.add(rp)
                    candidates.append(p)
    return candidates


def _find_matching_qc_source(fasta_path: Path, work_dir: Path) -> Optional[Path]:
    """Find a matching .ab1 or .fastq/.fq file for a FASTA file to attach real QC metrics."""
    stem = fasta_path.stem
    if stem.endswith("_recalled"):
        stems = [stem, stem[:-9]]
    else:
        stems = [stem, f"{stem}_recalled"]

    search_dirs = [
        fasta_path.parent,
        work_dir,
        work_dir / "fastq",
        work_dir / "base_recall",
        work_dir / "base_recall" / "fastq",
    ]
    for s in stems:
        for d in search_dirs:
            if not d.is_dir():
                continue
            for ext in (".ab1", ".fastq", ".fq"):
                cand = d / f"{s}{ext}"
                if cand.is_file():
                    return cand
    return None


def _extract_samples_and_qc(
    selected_files: Sequence[Path],
    work_dir: Path,
    th: Optional[QCThresholds] = None,
) -> Tuple[List[Tuple[str, str]], Dict[str, SampleQC]]:
    """Extract (sample_name, sequence) pairs and matching SampleQC metrics for selected files."""
    samples: List[Tuple[str, str]] = []
    qc_map: Dict[str, SampleQC] = {}

    for p in selected_files:
        ext = p.suffix.lower()
        if ext == ".ab1":
            rec = read_ab1(p)
            name = p.stem
            samples.append((name, rec.sequence))
            qc_map[name] = evaluate_abif_record(rec, thresholds=th)
        elif ext in _BLAST_FASTQ_EXTS:
            records = parse_fastq(p.read_text(encoding="utf-8", errors="replace"))
            for idx, (rec_id, seq_str, _quals) in enumerate(records):
                name = rec_id or p.stem
                samples.append((name, seq_str))
                if idx == 0:
                    qc_map[name] = evaluate_sample(p, thresholds=th)
        else:
            qc_src = _find_matching_qc_source(p, work_dir)
            matched_qc = evaluate_sample(qc_src, thresholds=th) if qc_src is not None else None
            for rec_id, _desc, seq_str in parse_fasta(p.read_text(encoding="utf-8", errors="replace")):
                name = rec_id or p.stem
                samples.append((name, seq_str))
                if matched_qc is not None:
                    qc_map[name] = matched_qc

    return samples, qc_map


def _collect_sequences_for_blast(
    work_dir: Path,
    th: Optional[QCThresholds] = None,
) -> Tuple[List[Tuple[str, str]], Dict[str, SampleQC]]:
    candidates = _scan_blast_candidates(work_dir)
    if not candidates:
        print("[!] Klasörde veya alt klasörlerde .ab1, .fastq veya .fasta dosyası bulunamadı.")
        return [], {}

    fasta_files = [p for p in candidates if p.suffix.lower() in _BLAST_FASTA_EXTS]
    ab1_files = [p for p in candidates if p.suffix.lower() == ".ab1"]

    print("\n--- NCBI BLAST Dosya Seçimi ---")
    print(f"  1  Tüm FASTA dosyaları  ({len(fasta_files)} dosya)")
    print(f"  2  Tüm AB1 dosyaları    ({len(ab1_files)} dosya)")
    print(f"  3  Listeden seç         ({len(candidates)} dosya)")
    print("  0  Geri")

    mode = input("Seçim [3]: ").strip() or "3"
    if mode == "0":
        return [], {}

    selected_files: List[Path]
    if mode == "1":
        if not fasta_files:
            print("[!] Klasörde FASTA (.fasta/.fas/.fa) dosyası bulunamadı.")
            return [], {}
        selected_files = fasta_files
    elif mode == "2":
        if not ab1_files:
            print("[!] Klasörde .ab1 dosyası bulunamadı.")
            return [], {}
        selected_files = ab1_files
    elif mode == "3":
        print("\n--- BLAST İçin Dosya Listesi ---")
        for i, p in enumerate(candidates, 1):
            try:
                rel = p.relative_to(work_dir)
            except ValueError:
                rel = p
            print(f"  {i:>2}. {rel}")

        sel = input("Seçim ('hepsi' veya '1,3,5' veya '1-4'): ").strip()
        try:
            indices = parse_multi_selection(sel, len(candidates))
        except ValueError as exc:
            print(f"[!] {exc}")
            return [], {}
        selected_files = [candidates[idx] for idx in indices]
    else:
        print("[!] Geçersiz seçim.")
        return [], {}

    if not selected_files:
        return [], {}

    return _extract_samples_and_qc(selected_files, work_dir, th=th)


def _format_blast_summary(
    results: Sequence[SampleBlastResult],
    saved_path: Path,
    db_key: str,
    entrez: Optional[str],
) -> str:
    ok_cnt = sum(1 for r in results if r.hits)
    lines: List[str] = [
        "=" * 96,
        t("blast.summary.title"),
        f"Veritabanı: {db_key} | Entrez: {entrez or '-'} | Başarılı: {ok_cnt}/{len(results)}",
        f"Excel Dosyası: {saved_path}",
        "=" * 96,
    ]
    for r in results:
        if r.mean_qv is not None:
            cpk = f"{r.clean_peak_pct:.1f}%" if r.clean_peak_pct is not None else "-"
            lines.append(
                f"\nÖrnek: {r.sample_name} (Uzunluk: {r.seq_length} bp | Ort. QV: {r.mean_qv:.2f} | "
                f"Q>=20: {r.q20_pct:.1f}% | CRL20: {r.crl20} bp | Temiz Pik: {cpk} | Durum: {r.qc_status})"
            )
        else:
            lines.append(f"\nÖrnek: {r.sample_name} (Uzunluk: {r.seq_length} bp)")
        if r.error:
            lines.append(f"  [!] Hata: {r.error}")
            continue
        if not r.hits:
            lines.append("  [-] Eşleşme bulunamadı.")
            continue
        lines.append(
            f"  {'#':>2}  {'Tür / Tanım':<40} {'Sus/Strain':<16} {'Id%':>6} {'E-val':>10} {'BitScr':>7} {'Acc':<12}"
        )
        lines.append("  " + "-" * 94)
        for h in r.hits[:10]:
            sp = h.species if len(h.species) <= 40 else h.species[:37] + "..."
            st = (h.strain or "-")
            if len(st) > 16:
                st = st[:13] + "..."
            lines.append(
                f"  {h.rank:>2}  {sp:<40} {st:<16} {h.identity_pct:>6.2f} "
                f"{h.evalue:>10} {h.bit_score:>7.1f} {h.accession:<12}"
            )
    lines.append("\n" + "=" * 96)
    return "\n".join(lines) + "\n"


def _prompt_saved_local_db(provider: str) -> str:
    """Prompt for a local FASTA/BLAST DB path, reusing and optionally saving to config.json."""
    saved = get_saved_db_path(provider)
    if saved:
        print(t("blast.menu.saved_path", path=saved))
        entered = input(t("blast.menu.db_path_prompt", default=saved)).strip()
        chosen = entered or saved
    else:
        chosen = input(t("blast.menu.db_path_req")).strip()

    if chosen and chosen != saved:
        ans = input(t("blast.menu.save_cfg")).strip().lower()
        if ans in ("", "e", "evet", "y", "yes"):
            save_db_path(provider, chosen)
    return chosen


def _menu_blast(work_dir: Path, th: Optional[QCThresholds] = None) -> None:
    samples, qc_map = _collect_sequences_for_blast(work_dir, th=th)
    if not samples:
        return

    all_providers = get_all_providers()
    print(t("blast.menu.provider_title"))
    for i, spec in enumerate(all_providers, 1):
        print(f"  {i}. {get_provider_label(spec.key)} ({get_provider_description(spec.key)})")

    prov_choice = input(t("blast.menu.provider_prompt")).strip() or "1"
    prov_idx = _parse_1based_index(prov_choice, len(all_providers))
    spec = all_providers[prov_idx] if prov_idx is not None else all_providers[0]

    provider = spec.key
    prov_label = get_provider_label(provider)
    db_key = spec.default_db
    entrez: Optional[str] = None
    db_path: Optional[str] = None
    api_key: Optional[str] = None

    if provider == "ncbi":
        print(t("blast.menu.subdb_title", provider=prov_label))
        db_keys = list(SUPPORTED_DATABASES.keys())
        for i, k in enumerate(db_keys, 1):
            db_id, desc = SUPPORTED_DATABASES[k]
            print(f"  {i}. {k} ({db_id}) - {desc}")

        db_choice = input(t("blast.menu.subdb_prompt")).strip() or "1"
        db_idx = _parse_1based_index(db_choice, len(db_keys))
        db_key = db_keys[db_idx] if db_idx is not None else "nt"

        print("\n--- Organizma Filtresi (Opsiyonel Entrez) ---")
        print("  1. Yok (Tüm organizmalar)")
        print("  2. Fungi[Organism]")
        print("  3. Bacteria[Organism]")
        print("  4. Özel Entrez sorgusu gir")
        org_choice = input("Seçiminiz [1]: ").strip() or "1"
        if org_choice == "2":
            entrez = "Fungi[Organism]"
        elif org_choice == "3":
            entrez = "Bacteria[Organism]"
        elif org_choice == "4":
            entrez = input("Entrez filtresi: ").strip() or None
    elif provider in ("bold", "ebi", "rnacentral"):
        print(t("blast.menu.subdb_title", provider=prov_label))
        for i, sub_db in enumerate(spec.sub_dbs, 1):
            desc_key = f"blast.subdb.{provider}.{sub_db}"
            desc = t(desc_key)
            if desc != desc_key:
                print(f"  {i}. {sub_db} ({desc})")
            else:
                print(f"  {i}. {sub_db}")
        db_choice = input(t("blast.menu.subdb_prompt")).strip() or "1"
        db_idx = _parse_1based_index(db_choice, len(spec.sub_dbs))
        db_key = spec.sub_dbs[db_idx] if db_idx is not None else spec.default_db
    elif spec.is_custom:
        db_path = spec.db_path or None
        if not db_path and not spec.api_url:
            db_path = _prompt_saved_local_db(provider)
            if not db_path:
                print(t("settings.db.path_or_url_req"))
                return
    elif provider in ("unite", "silva", "gtdb"):
        db_path = _prompt_saved_local_db(provider)
        if not db_path:
            print("[!] Veritabanı yolu boş olamaz.")
            return
    elif provider == "ezbiocloud":
        print(t("blast.menu.ez_mode_title"))
        print(t("blast.menu.ez_mode_api"))
        print(t("blast.menu.ez_mode_local"))
        ez_mode = input(t("cli.menu.prompt")).strip() or "1"
        if ez_mode == "2":
            db_path = _prompt_saved_local_db("ezbiocloud")
            if not db_path:
                print("[!] Veritabanı yolu boş olamaz.")
                return
        else:
            saved_key = get_saved_api_key("ezbiocloud")
            if saved_key:
                masked = saved_key[:4] + "..." if len(saved_key) > 6 else "***"
                entered = input(t("blast.menu.api_key_prompt", default=masked)).strip()
                api_key = entered or saved_key
            else:
                api_key = input(t("blast.menu.api_key_req")).strip()
            if api_key and api_key != saved_key:
                ans = input(t("blast.menu.save_cfg")).strip().lower()
                if ans in ("", "e", "evet", "y", "yes"):
                    save_api_key("ezbiocloud", api_key)

    hits_raw = input(t("blast.menu.hits_prompt")).strip()
    try:
        hitlist_size = max(1, int(hits_raw)) if hits_raw else 10
    except ValueError:
        hitlist_size = 10

    default_xlsx = "blast_sonuclari.xlsx"
    out_name = input(t("blast.menu.out_xlsx")).strip() or default_xlsx
    out_xlsx = work_dir / out_name

    effective_workers = compute_workers(provider, len(samples))
    print(
        t(
            "blast.menu.starting",
            count=len(samples),
            provider=prov_label,
            db=db_key,
            workers=effective_workers,
        )
    )

    with DnaSpinner(f"{prov_label} ({db_key})...") as spinner:
        def _cb(idx: int, total: int, name: str) -> None:
            msg = t("blast.menu.querying", idx=idx, total=total, name=name)
            spinner.write_line(msg)
            spinner.update(msg)

        results, saved_path = run_blast_batch(
            samples,
            out_xlsx=out_xlsx,
            database=db_key,
            entrez_query=entrez,
            hitlist_size=hitlist_size,
            progress_cb=_cb,
            qc_map=qc_map,
            provider=provider,
            db_path=db_path,
            api_key=api_key,
            workers=effective_workers,
            status_cb=spinner.update,
        )
    summary_text = _format_blast_summary(results, saved_path, f"{prov_label} ({db_key})", entrez)
    print("\n" + summary_text)
    prompt_save_txt(summary_text, work_dir, "blast_top10_ozeti.txt")


def _menu_qc_settings(work_dir: Path, th: QCThresholds) -> Path:
    print("\n--- Ayarlar ---")
    print("  1  QC Eşik Değerlerini Düzenle")
    print("  2  Çalışma Klasörünü Değiştir")
    print("  0  Geri")
    choice = input("Seçim: ").strip()

    if choice == "1":
        try:
            v = input(f"Min Uzunluk (bp) [{th.min_len}]: ").strip()
            if v:
                th.min_len = int(v)
            v = input(f"Min Mean QV [{th.min_mean_qv}]: ").strip()
            if v:
                th.min_mean_qv = float(v)
            v = input(f"Min Q20% [{th.min_q20_pct}]: ").strip()
            if v:
                th.min_q20_pct = float(v)
            v = input(f"Min CRL20 (bp) [{th.min_crl20}]: ").strip()
            if v:
                th.min_crl20 = int(v)
            print("[+] QC eşikleri güncellendi.")
        except ValueError:
            print("[!] Geçersiz sayısal değer.")
    elif choice == "2":
        new_dir = input("Yeni klasör yolu: ").strip()
        if new_dir:
            cand = _resolve_target_dir(work_dir, new_dir)
            if cand is not None:
                return cand
            print(t("nav.cd.not_found", raw=new_dir))
    return work_dir


def _parse_subdir_token(token: str, subdirs: Sequence[Path]) -> Optional[Path]:
    """Parse 'd1', 'D1', or '1' into the matching subdirectory Path, or None."""
    cleaned = token.strip().lower()
    if not cleaned:
        return None
    if cleaned.startswith("d"):
        cleaned = cleaned[1:].strip()
    try:
        idx = int(cleaned) - 1
    except ValueError:
        return None
    if 0 <= idx < len(subdirs):
        return subdirs[idx]
    return None


def _handle_cd_shortcut(current_dir: Path, raw_cmd: str) -> Path:
    """Handle 'cd' or 'cd <path>' shortcut, returning the updated directory."""
    arg = raw_cmd[2:].strip()
    if not arg:
        home = Path.home().resolve()
        if home.is_dir():
            print(t("nav.cd.changed", path=home))
            return home
        return current_dir
    target = _resolve_target_dir(current_dir, arg)
    if target is not None:
        print(t("nav.cd.changed", path=target))
        return target
    print(t("nav.cd.not_found", raw=arg))
    return current_dir


def _menu_folder_explorer(work_dir: Path) -> Path:
    """Interactive folder explorer allowing inspection and directory navigation."""
    current_dir = work_dir.resolve()
    show_hidden = False

    while True:
        print(t("nav.explorer.title", path=current_dir))
        subdirs, _ = _print_directory_listing(current_dir, show_hidden=show_hidden)
        state_label = t("nav.state.shown" if show_hidden else "nav.state.hidden")

        print()
        print(t("nav.explorer.menu.1"))
        print(t("nav.explorer.menu.2"))
        print(t("nav.explorer.menu.3"))
        print(t("nav.explorer.menu.4"))
        print(t("nav.explorer.menu.5"))
        print(t("nav.explorer.menu.6", state=state_label))
        print(t("nav.explorer.menu.0"))

        choice = input(t("cli.menu.prompt")).strip()
        lower = choice.lower()

        if choice == "0":
            return current_dir
        elif choice == "1":
            if not subdirs:
                print(t("nav.explorer.no_subdirs_to_enter"))
                continue
            sel = input(t("nav.explorer.subdir_prompt")).strip()
            if not sel:
                continue
            target = _parse_subdir_token(sel, subdirs)
            if target is not None and target.is_dir():
                try:
                    current_dir = target.resolve()
                except OSError:
                    print(t("nav.explorer.perm_error", path=target))
            else:
                print(t("nav.explorer.invalid_subdir"))
        elif lower.startswith("d") and len(lower) > 1 and lower[1:].isdigit():
            target = _parse_subdir_token(lower, subdirs)
            if target is not None and target.is_dir():
                try:
                    current_dir = target.resolve()
                except OSError:
                    print(t("nav.explorer.perm_error", path=target))
            else:
                print(t("nav.explorer.invalid_subdir"))
        elif choice == "2" or choice == "..":
            parent = current_dir.parent
            if parent == current_dir:
                print(t("nav.cd.at_root", path=current_dir))
            else:
                current_dir = parent
                print(t("nav.cd.changed", path=current_dir))
        elif choice == "3":
            raw_path = input(t("nav.explorer.path_prompt")).strip()
            if not raw_path:
                continue
            target = _resolve_target_dir(current_dir, raw_path)
            if target is not None:
                current_dir = target
                print(t("nav.cd.changed", path=current_dir))
            else:
                print(t("nav.cd.not_found", raw=raw_path))
        elif choice == "4" or choice == "~":
            home = Path.home().resolve()
            if home.is_dir():
                current_dir = home
                print(t("nav.cd.changed", path=current_dir))
        elif choice == "5":
            raw_name = input(t("nav.explorer.mkdir_prompt")).strip()
            if not raw_name:
                print(t("nav.explorer.mkdir_empty"))
                continue
            cleaned_name = raw_name
            if len(cleaned_name) >= 2 and cleaned_name[0] == cleaned_name[-1] and cleaned_name[0] in ("'", '"'):
                cleaned_name = cleaned_name[1:-1].strip()
            new_path = Path(os.path.expanduser(cleaned_name))
            if not new_path.is_absolute():
                new_path = current_dir / new_path
            try:
                new_path.mkdir(parents=True, exist_ok=False)
                resolved_new = new_path.resolve()
                print(t("nav.explorer.mkdir_created", path=resolved_new))
                enter_ans = input(t("nav.explorer.mkdir_enter_prompt")).strip().lower()
                if enter_ans in ("", "e", "evet", "y", "yes"):
                    current_dir = resolved_new
            except FileExistsError:
                print(t("nav.explorer.mkdir_exists", path=new_path))
            except OSError as exc:
                print(t("nav.explorer.mkdir_error", err=str(exc), path=new_path))
        elif choice == "6":
            show_hidden = not show_hidden
            new_state = t("nav.state.shown" if show_hidden else "nav.state.hidden")
            print(t("nav.explorer.hidden_toggled", state=new_state))
        elif lower == "cd" or lower.startswith("cd "):
            current_dir = _handle_cd_shortcut(current_dir, choice)
        else:
            print(t("nav.explorer.invalid"))


def _menu_settings() -> None:
    """Interactive Settings menu for language selection and custom BLAST databases."""
    while True:
        print(t("settings.menu.title"))
        print(t("settings.menu.1"))
        print(t("settings.menu.2"))
        print(t("settings.menu.3"))
        print(t("settings.menu.4"))
        print(t("settings.menu.5"))
        print(t("settings.menu.back"))
        choice = input(t("cli.menu.prompt")).strip()

        if choice == "0":
            return
        if choice == "1":
            chosen = prompt_language_selection()
            print(t("cli.lang.changed", lang=chosen))
        elif choice == "2":
            name = input(t("settings.db.name_prompt")).strip()
            if not name:
                print(t("settings.db.name_empty"))
                continue
            desc = input(t("settings.db.desc_prompt")).strip()
            db_path = input(t("settings.db.path_prompt")).strip()
            api_url = ""
            if not db_path:
                api_url = input(t("settings.db.url_prompt")).strip()
            if not db_path and not api_url:
                print(t("settings.db.path_or_url_req"))
                continue
            entry = add_custom_database(
                name=name,
                description=desc,
                db_path=db_path,
                api_url=api_url,
            )
            print(t("settings.db.added", name=entry["name"], db_id=entry["id"]))
        elif choice == "3":
            customs = load_custom_databases()
            if not customs:
                print(t("settings.db.none"))
                continue
            print(t("settings.db.list_title"))
            for idx, entry in enumerate(customs, 1):
                desc_part = f" ({entry['description']})" if entry["description"] else ""
                loc = (
                    f"{t('settings.db.path_label')}: {entry['db_path']}"
                    if entry["db_path"]
                    else f"{t('settings.db.url_label')}: {entry['api_url']}"
                )
                print(f"  {idx}. {entry['name']}{desc_part} [{entry['id']}] — {loc}")
            sel = input(t("settings.db.remove_prompt")).strip()
            if not sel or sel == "0":
                continue
            try:
                idx = int(sel) - 1
                if idx < 0 or idx >= len(customs):
                    raise IndexError
                target = customs[idx]
                remove_custom_database(target["id"])
                print(t("settings.db.removed", name=target["name"], db_id=target["id"]))
            except (ValueError, IndexError):
                print(t("settings.db.invalid_choice"))
        elif choice == "4":
            current = get_saved_email()
            mode = (
                t("settings.email.mode_custom")
                if has_custom_email()
                else t("settings.email.mode_auto")
            )
            print(t("settings.email.current", email=current, mode=mode))
            raw_email = input(t("settings.email.prompt")).strip()
            try:
                saved = save_email(raw_email)
            except ValueError:
                print(t("settings.email.invalid"))
                continue
            if not raw_email or raw_email.lower() in ("auto", "otomatik"):
                print(t("settings.email.reset", email=saved))
            else:
                print(t("settings.email.saved", email=saved))
        elif choice == "5":
            chosen = prompt_ui_mode_selection()
            print(t("settings.ui.changed", mode=t(f"settings.ui.mode.{chosen}")))
        else:
            print(t("settings.menu.invalid"))


def _menu_assemble(work_dir: Path) -> None:
    """Interactive F+R consensus assembly menu."""
    print(t("menu.assemble.title"))
    print(t("menu.assemble.mode_auto"))
    print(t("menu.assemble.mode_pair"))
    print(t("menu.assemble.mode_back"))
    mode = input(t("menu.assemble.prompt")).strip() or "1"
    if mode == "0":
        return

    raw_ov = input(t("menu.assemble.overlap_prompt")).strip()
    min_overlap = _parse_int(raw_ov, 20)
    raw_id = input(t("menu.assemble.identity_prompt")).strip()
    min_identity = _parse_float(raw_id, 0.75)
    raw_out = input(t("menu.assemble.out_dir_prompt")).strip()
    out_dir = (Path(raw_out).expanduser() if raw_out else (work_dir / "consensus"))
    if not out_dir.is_absolute():
        out_dir = work_dir / out_dir

    try:
        if mode == "2":
            fwd_raw = input(t("menu.assemble.fwd_prompt")).strip()
            rev_raw = input(t("menu.assemble.rev_prompt")).strip()
            resolved = _resolve_input_files([fwd_raw, rev_raw], work_dir)
            if resolved is None:
                return
            with DnaSpinner(f"{resolved[0].name} + {resolved[1].name}..."):
                res = assemble_pair(
                    resolved[0],
                    resolved[1],
                    out_dir=out_dir,
                    min_overlap=min_overlap,
                    min_identity=min_identity,
                )
            print(
                t(
                    "menu.assemble.done_pair",
                    length=len(res.consensus_seq),
                    overlap=res.overlap_len,
                    identity=res.identity_pct / 100.0,
                    out_dir=out_dir,
                )
            )
        else:
            with DnaSpinner("F+R assembly..."):
                results = batch_assemble(
                    work_dir,
                    out_dir=out_dir,
                    min_overlap=min_overlap,
                    min_identity=min_identity,
                )
            if not results:
                print(t("menu.assemble.no_pairs"))
                return
            print(t("menu.assemble.done_batch", count=len(results), out_dir=out_dir))
    except Exception as exc:
        print(t("menu.assemble.err", err=exc), file=sys.stderr)


def _menu_variant(work_dir: Path) -> None:
    """Interactive variant calling menu."""
    print(t("menu.variant.title"))
    raw_ref = input(t("menu.variant.ref_prompt")).strip()
    if not raw_ref:
        return
    ref_cand = Path(raw_ref).expanduser()
    if not ref_cand.is_file():
        ref_cand = work_dir / raw_ref
    if not ref_cand.is_file():
        print(t("menu.variant.ref_not_found", path=raw_ref), file=sys.stderr)
        return

    raw_samples = input(t("menu.variant.sample_prompt")).strip()
    if raw_samples:
        parts = [s for s in raw_samples.replace(",", " ").split() if s]
        sample_files = _resolve_input_files(parts, work_dir)
        if sample_files is None:
            return
    else:
        variant_exts = {".ab1", ".fastq", ".fq"} | set(FASTA_EXTENSIONS)
        sample_files = sorted(
            p
            for p in work_dir.iterdir()
            if p.is_file()
            and p.suffix.lower() in variant_exts
            and p.resolve() != ref_cand.resolve()
        )
    if not sample_files:
        print(t("menu.variant.sample_not_found"), file=sys.stderr)
        return

    fmt = (input(t("menu.variant.format_prompt")).strip().lower() or "all")
    if fmt not in {"tsv", "vcf", "xlsx", "all"}:
        fmt = "all"
    raw_out = input(t("menu.variant.out_dir_prompt")).strip()
    out_dir = Path(raw_out).expanduser() if raw_out else (work_dir / "variants")
    if not out_dir.is_absolute():
        out_dir = work_dir / out_dir

    try:
        variants_by_sample: Dict[str, List[VariantCall]] = {}
        with DnaSpinner(f"Variant calling (0/{len(sample_files)})...") as spinner:
            for pos, src in enumerate(sample_files, 1):
                spinner.update(f"[{pos}/{len(sample_files)}] {src.name}")
                calls = call_variants_from_file(src, ref_cand)
                sample_name = src.stem
                variants_by_sample[sample_name] = calls
                if fmt in {"tsv", "all"}:
                    export_variants_tsv(calls, out_dir / f"{sample_name}_variants.tsv", sample_name=sample_name)
                if fmt in {"vcf", "all"}:
                    export_variants_vcf(calls, out_dir / f"{sample_name}_variants.vcf", sample_name=sample_name)
                spinner.write_line(t("menu.variant.done", sample=sample_name, count=len(calls), out_dir=out_dir))
            if fmt in {"xlsx", "all"} and variants_by_sample:
                spinner.update("variants_report.xlsx...")
                export_variants_excel(variants_by_sample, out_dir / "variants_report.xlsx")
    except Exception as exc:
        print(t("menu.variant.err", err=exc), file=sys.stderr)


def _menu_report(work_dir: Path, thresholds: QCThresholds) -> None:
    """Interactive HTML/SVG plate & chromatogram report menu."""
    print(t("menu.report.title"))
    raw_out = input(t("menu.report.out_prompt")).strip() or "sanger_report.html"
    out_cand = Path(raw_out).expanduser()
    out_html = out_cand if out_cand.is_absolute() else (work_dir / out_cand)
    raw_traces = input(t("menu.report.max_traces_prompt")).strip()
    max_traces = _parse_int(raw_traces, 96)

    try:
        with DnaSpinner(f"{out_html.name}..."):
            out_path = generate_html_report(
                work_dir,
                out_html,
                thresholds=thresholds,
                max_traces=max_traces,
            )
        print(t("menu.report.done", path=out_path))
    except Exception as exc:
        print(t("menu.report.err", err=exc), file=sys.stderr)


def _menu_trace(work_dir: Path) -> None:
    """Interactive terminal chromatogram & quality viewer."""
    candidates = _list_qc_candidates(work_dir)
    if not candidates:
        print(t("menu.trace.no_files"))
        return
    print(t("menu.trace.title"))
    for i, p in enumerate(candidates, 1):
        print(f"  {i:>2}. {p.name}")
    raw = input(t("menu.trace.pick_prompt")).strip() or "1"
    idx = _parse_1based_index(raw, len(candidates))
    if idx is None:
        print(t("menu.qc.invalid_file_num"))
        return
    target = candidates[idx]
    sample_qc = evaluate_sample(target)
    td = load_sample_trace_data(sample_qc)
    if get_ui_mode() == "complex":
        print("\n" + "\n".join(render_complex_chromatogram(td, width=72)))
    else:
        print("\n" + "\n".join(render_basic_sequence_preview(td, width=78)))


def _menu_advanced(work_dir: Path, th: QCThresholds, recall_params: RecallParams) -> Path:
    """Interactive submenu grouping advanced bioinformatics tools."""
    while True:
        print(t("ui.advanced.title"))
        print(t("ui.advanced.5"))
        print(t("ui.advanced.8"))
        print(t("ui.advanced.9"))
        print(t("ui.advanced.t"))
        print(t("ui.advanced.p"))
        print(t("ui.advanced.s"))
        print(t("ui.advanced.e"))
        print(t("ui.advanced.d"))
        print(t("ui.advanced.back"))
        raw = input(t("cli.menu.prompt")).strip().lower()
        if raw == "0" or not raw:
            return work_dir
        elif raw == "5":
            work_dir = _menu_qc_settings(work_dir, th)
        elif raw == "8":
            _menu_assemble(work_dir)
        elif raw == "9":
            _menu_variant(work_dir)
        elif raw == "t":
            _menu_trace(work_dir)
        elif raw == "p":
            preset = input("Preset (16s/its/coi/cloning) [16s]: ").strip().lower() or "16s"
            if preset not in PIPELINE_PRESETS:
                print(t("menu.invalid_choice"))
                continue
            with DnaSpinner(f"Pipeline ({preset})..."):
                summary = run_pipeline(work_dir, preset=preset)
            print(
                f"[+] Pipeline ({summary.preset}): {summary.passed_samples}/{summary.total_samples} PASS "
                f"| recalled={summary.recalled_count} | assembled={summary.assembled_pairs} -> {summary.out_dir}"
            )
        elif raw == "s":
            files = _list_qc_candidates(work_dir)
            if not files:
                print(t("ui.qc.empty"))
                continue
            for f in files:
                res = screen_file(f)
                flag_txt = ", ".join(res.flags) if res.flags else "OK"
                print(f"  {res.filename:<34} {flag_txt}")
        elif raw == "e":
            out_dir = work_dir / "export_bundle"
            bundle = export_multifasta_bundle(work_dir, out_dir, thresholds=th)
            print(
                f"[+] Exported {bundle.count} oriented seq(s) (revcomp={bundle.revcomp_count}) -> {bundle.fasta_path}"
            )
        elif raw == "d":
            print("\n" + format_diagnostics(collect_diagnostics()))
        else:
            print(t("menu.invalid_choice"))


def run_interactive(work_dir: Path) -> int:
    """Launch the interactive dual-mode CLI menu (Basic default / Complex)."""
    thresholds = QCThresholds()
    recall_params = RecallParams()
    last_qc: List[SampleQC] = []

    try:
        while True:
            counts: Dict[str, int] = {}
            if work_dir.is_dir():
                try:
                    subdirs, files = _list_directory_contents(work_dir, show_hidden=False)
                    counts = _summarize_directory_counts(subdirs, files)
                except OSError:
                    counts = {}
            print(
                render_main_screen(
                    work_dir,
                    thresholds,
                    counts=counts,
                    last_qc=last_qc or None,
                    backend_name=get_backend_name(),
                    version=__version__,
                )
            )

            choice = input(t("cli.menu.prompt")).strip()
            lower = choice.lower()
            if choice == "0":
                print(t("cli.menu.bye"))
                return 0
            elif choice == "1":
                res = _menu_qc(work_dir, thresholds)
                if res:
                    last_qc = res
            elif lower == "h":
                res = _quick_folder_qc(work_dir, thresholds)
                if res:
                    last_qc = res
            elif choice == "2":
                _menu_recall(work_dir, thresholds, recall_params)
            elif choice == "3":
                _menu_convert(work_dir)
            elif choice == "4":
                _menu_blast(work_dir, thresholds)
            elif choice == "5":
                new_dir = _menu_qc_settings(work_dir, thresholds)
                if new_dir != work_dir:
                    last_qc = []
                work_dir = new_dir
            elif choice == "6":
                _menu_settings()
            elif choice == "7":
                new_dir = _menu_folder_explorer(work_dir)
                if new_dir != work_dir:
                    last_qc = []
                work_dir = new_dir
            elif choice == "8":
                _menu_assemble(work_dir)
            elif choice == "9":
                _menu_variant(work_dir)
            elif choice == "10":
                _menu_report(work_dir, thresholds)
            elif lower == "v":
                new_mode = toggle_ui_mode(persist=True)
                print(t("settings.ui.changed", mode=t(f"settings.ui.mode.{new_mode}")))
            elif lower == "g":
                new_dir = _menu_advanced(work_dir, thresholds, recall_params)
                if new_dir != work_dir:
                    last_qc = []
                work_dir = new_dir
            elif lower == "t":
                _menu_trace(work_dir)
            elif lower in ("ls", "dir"):
                _print_directory_listing(work_dir, show_hidden=False)
            elif choice == "..":
                parent = work_dir.parent
                if parent == work_dir:
                    print(t("nav.cd.at_root", path=work_dir))
                else:
                    work_dir = parent
                    last_qc = []
                    print(t("nav.cd.changed", path=work_dir))
            elif lower == "cd" or lower.startswith("cd "):
                new_dir = _handle_cd_shortcut(work_dir, choice)
                if new_dir != work_dir:
                    last_qc = []
                work_dir = new_dir
            elif lower in ("?", "help", "yardim", "yardım"):
                _print_interactive_help()
            else:
                print(t("cli.menu.invalid"))
    except (KeyboardInterrupt, EOFError):
        print()
        print(t("cli.menu.bye"))
        return 0


_SUBCOMMANDS = frozenset(
    {
        "qc",
        "recall",
        "convert",
        "blast",
        "assemble",
        "variant",
        "report",
        "update",
        "trace",
        "pipeline",
        "screen",
        "deconvolve",
        "plate",
        "export",
        "doctor",
        "completion",
        "describe",
        "inspect",
        "mcp",
        "init-agent",
    }
)

_MAIN_EPILOG = """\
Alt Komutlar:
  qc        Kalite kontrol analizi (.ab1 / .fastq) ve rapor üretimi
  recall    İz bazlı base re-calling (base_recall/ çıktıları)
  convert   Toplu veya tekli format dönüşümü (ab12fasta, ab12fastq, fasta2fastq)
  blast     NCBI BLAST sorgusu ve Top-10 Excel (.xlsx) raporu

Etkileşimli Mod:
  sanger-cli                     Mevcut klasörde etkileşimli menüyü açar
  sanger-cli /veri/klasoru       Belirtilen klasörde etkileşimli menüyü açar

Örnekler:
  sanger-cli qc -d ./ornekler --min-qv 25
  sanger-cli qc ornek1.ab1 ornek2.fastq --no-txt
  sanger-cli recall bozuk.ab1 --mode full_trace --curv-weight 2.0
  sanger-cli convert ab12fasta -d ./ornekler --min-q 20
  sanger-cli blast -d ./ornekler --db its_refseq_fungi --hits 10 -o sonuc.xlsx

Alt komut ayrıntıları için:
  sanger-cli <komut> --help   (ör: sanger-cli qc --help)
"""


def _resolve_input_files(raw_files: Sequence[str], work_dir: Path) -> Optional[List[Path]]:
    """Resolve user-supplied file paths against CWD or work_dir."""
    resolved: List[Path] = []
    for raw_f in raw_files:
        cand = Path(raw_f).expanduser()
        if not cand.is_file():
            cand = work_dir / raw_f
        if not cand.is_file():
            print(f"[!] Dosya bulunamadı: {raw_f}", file=sys.stderr)
            return None
        resolved.append(cand.resolve())
    return resolved


def build_parser() -> argparse.ArgumentParser:
    """Build top-level parser supporting interactive mode, --help overview, and legacy flags."""
    parser = argparse.ArgumentParser(
        prog="sanger-cli",
        usage="sanger-cli [KOMUT | KLASÖR] [SEÇENEKLER]",
        description=t("cli.parser.desc"),
        epilog=t("cli.epilog"),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "target_dir",
        nargs="?",
        default=None,
        metavar="DIR",
        help=t("cli.parser.dir_help"),
    )
    parser.add_argument("--lang", choices=["tr", "en"], default=None, help=t("cli.arg.lang_help"))
    parser.add_argument("--ui", choices=["basic", "complex"], default=None, help=t("cli.arg.ui_help"))
    parser.add_argument(
        "--no-input",
        action="store_true",
        default=False,
        help="Disable interactive menus and prompts (non-interactive mode)",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        default=False,
        help="Emit structured JSON output (Envelope v1) when supported",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__} [{get_backend_name()}]",
    )

    legacy = parser.add_argument_group(
        "Geriye Dönük Uyumlu Bayraklar",
        "Klasik bayrak tabanlı kullanım (alt komutlar önerilir).",
    )
    legacy.add_argument("--dir", dest="dir_flag", default=None, metavar="DIR", help="Çalışma klasörü yolu")
    legacy.add_argument(
        "--qc",
        action="store_true",
        help="Klasördeki tüm .ab1 ve .fastq/.fq dosyaları için QC raporu üret",
    )
    legacy.add_argument(
        "--qc-files",
        nargs="+",
        default=None,
        metavar="FILE",
        help="Belirtilen .ab1 / .fastq / .fq dosyaları için QC analizi yap",
    )
    legacy.add_argument(
        "--convert",
        choices=["ab1_to_fasta", "ab1_to_fastq", "fasta_to_fastq"],
        default=None,
        help="Klasördeki dosyalar için toplu format dönüşümü yap",
    )
    legacy.add_argument("--min-q", type=int, default=0, metavar="N", help="ab1_to_fasta için minimum kalite eşiği")
    legacy.add_argument("--default-q", type=int, default=40, metavar="N", help="fasta_to_fastq için varsayılan Phred")
    legacy.add_argument("--blast", action="store_true", help="Klasördeki dosyaları BLAST ile sorgula")
    legacy.add_argument("--provider", choices=[s.key for s in get_all_providers()], default="ncbi", help=t("cli.parser.provider_help"))
    legacy.add_argument("--db", default=None, help=t("cli.parser.db_help"))
    legacy.add_argument("--db-path", default=None, metavar="PATH", help=t("cli.parser.db_path_help"))
    legacy.add_argument("--api-key", default=None, metavar="KEY", help=t("cli.parser.api_key_help"))
    legacy.add_argument("--workers", type=int, default=None, metavar="N", help=t("cli.parser.workers_help"))
    legacy.add_argument("--entrez", default=None, metavar="QUERY", help="Opsiyonel NCBI Entrez filtresi")
    legacy.add_argument("--hits", type=int, default=10, metavar="N", help="Örnek başına maksimum BLAST eşleşmesi")
    legacy.add_argument(
        "-o",
        "--out",
        "--out-xlsx",
        dest="out_xlsx",
        default="blast_sonuclari.xlsx",
        metavar="OUT_XLSX",
        help="BLAST Excel çıktı dosyası (varsayılan: blast_sonuclari.xlsx)",
    )
    return parser


def build_subcommand_parsers() -> Dict[str, argparse.ArgumentParser]:
    """Build standard subcommand parsers (qc, recall, convert, blast) with rich Turkish --help."""
    parser = argparse.ArgumentParser(
        prog="sanger-cli",
        description="Sanger (.ab1) ve FASTQ biyoinformatik CLI alt komutları.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    subparsers = parser.add_subparsers(dest="command", required=True, metavar="KOMUT")

    # --- qc ---
    p_qc = subparsers.add_parser(
        "qc",
        help="Kalite kontrol analizi (.ab1 / .fastq)",
        description="Sanger (.ab1) ve FASTQ (.fastq/.fq) dosyaları için kalite kontrol (QC) analizi yapar.",
        epilog=(
            "Örnekler:\n"
            "  sanger-cli qc -d ./ornekler\n"
            "  sanger-cli qc ornek1.ab1 ornek2.fastq --min-qv 25 --min-len 300\n"
            "  sanger-cli qc -d ./ornekler --no-txt\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_qc.add_argument(
        "files",
        nargs="*",
        metavar="FILE",
        help="Analiz edilecek .ab1 / .fastq / .fq dosyaları (boş ise klasördeki tümü)",
    )
    default_th = QCThresholds()
    p_qc.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_qc.add_argument(
        "--min-len",
        type=int,
        default=default_th.min_len,
        metavar="N",
        help=f"Minimum dizi uzunluğu bp (varsayılan: {default_th.min_len})",
    )
    p_qc.add_argument(
        "--min-qv",
        type=float,
        default=default_th.min_mean_qv,
        metavar="F",
        help=f"Minimum ortalama QV (varsayılan: {default_th.min_mean_qv})",
    )
    p_qc.add_argument(
        "--min-q20",
        type=float,
        default=default_th.min_q20_pct,
        metavar="F",
        help=f"Minimum Q20 yüzdesi (varsayılan: {default_th.min_q20_pct})",
    )
    p_qc.add_argument(
        "--min-crl",
        type=int,
        default=default_th.min_crl20,
        metavar="N",
        help=f"Minimum CRL20 uzunluğu bp (varsayılan: {default_th.min_crl20})",
    )
    p_qc.add_argument("--no-txt", action="store_true", help="Standart .txt QC raporlarını diske yazma")
    p_qc.add_argument("--detail", action="store_true", help="Detaylı (kompleks) QC görünümü kullan")
    p_qc.add_argument("--json", action="store_true", help="Sonuçları JSON olarak yazdır")
    p_qc.add_argument("--strict", action="store_true", help="Başarısız (FAIL) örnek varsa çıkış kodu 2 döndür")

    # --- recall ---
    p_recall = subparsers.add_parser(
        "recall",
        help="İz bazlı base re-calling (base_recall/)",
        description="Kromatogram izlerinden phase-tracking + 2. türev tabanlı base re-calling uygular.",
        epilog=(
            "Örnekler:\n"
            "  sanger-cli recall E12.ab1\n"
            "  sanger-cli recall E12.ab1 B12.ab1 --mode full_trace --curv-weight 2.0\n"
            "  sanger-cli recall E12.ab1 --spacing 11.5 --min-amp 25 -o ./cikti_recall\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_recall.add_argument("files", nargs="+", metavar="FILE", help="Base recall uygulanacak .ab1 dosyaları")
    p_recall.add_argument(
        "--mode",
        choices=["after_last_called", "full_trace"],
        default="after_last_called",
        help="Başlangıç modu (varsayılan: after_last_called)",
    )
    p_recall.add_argument(
        "--spacing",
        type=float,
        default=0.0,
        metavar="F",
        help="Hedef baz aralığı (0.0 = PLOC medyanından otomatik)",
    )
    p_recall.add_argument("--min-spacing", type=float, default=10.5, metavar="F", help="Minimum baz aralığı (varsayılan: 10.5)")
    p_recall.add_argument("--max-spacing", type=float, default=12.8, metavar="F", help="Maksimum baz aralığı (varsayılan: 12.8)")
    p_recall.add_argument("--curv-weight", type=float, default=1.5, metavar="F", help="2. türev eğrilik ağırlığı (varsayılan: 1.5)")
    p_recall.add_argument("--min-amp", type=int, default=20, metavar="N", help="Minimum pik genliği (varsayılan: 20)")
    p_recall.add_argument(
        "--mixed-peak-ratio",
        type=float,
        default=0.0,
        metavar="F",
        help="Karışık pik (IUPAC) için ikincil/birincil genlik oranı eşiği (varsayılan: 0.0 = kapalı)",
    )
    p_recall.add_argument(
        "--smooth",
        action="store_true",
        help="5-noktalı Savitzky-Golay iz yumuşatma uygula",
    )
    p_recall.add_argument(
        "--baseline-subtract",
        action="store_true",
        help="Kanal başına kayan pencere taban çizgisi (baseline) çıkarma uygula",
    )
    p_recall.add_argument("-o", "--out-dir", default=None, metavar="OUT_DIR", help="Özel çıktı klasörü (varsayılan: base_recall/)")
    p_recall.add_argument("--json", action="store_true", help="Sonuçları Envelope v1 JSON olarak yazdır")
    p_recall.add_argument("--dry-run", action="store_true", help="Çıktı üretmeden yapılacak işlemi özetle")

    # --- convert ---
    p_conv = subparsers.add_parser(
        "convert",
        help="Format dönüşümü (ab12fasta, ab12fastq, fasta2fastq)",
        description="AB1, FASTA ve FASTQ formatları arasında tekli veya toplu dönüşüm yapar.",
        epilog=(
            "Örnekler:\n"
            "  sanger-cli convert ab12fasta -d ./ornekler --min-q 20\n"
            "  sanger-cli convert ab12fastq ornek1.ab1 ornek2.ab1\n"
            "  sanger-cli convert fasta2fastq -d ./ornekler --default-q 35\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_conv.add_argument(
        "action",
        choices=["ab12fasta", "ab12fastq", "fasta2fastq"],
        help="Dönüşüm türü",
    )
    p_conv.add_argument(
        "files",
        nargs="*",
        metavar="FILE",
        help="Dönüştürülecek dosyalar (boş ise klasördeki tüm uygun dosyalar)",
    )
    p_conv.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_conv.add_argument("--min-q", type=int, default=0, metavar="N", help="ab12fasta minimum kalite kırpma eşiği (varsayılan: 0)")
    p_conv.add_argument(
        "--trim-method",
        choices=["edge", "mott"],
        default="edge",
        help="Kalite kırpma yöntemi: edge (kenar) veya mott (Modified Mott)",
    )
    p_conv.add_argument(
        "--trim-primers",
        action="store_true",
        help="5' ve 3' uçlardan yaygın Sanger barkod primerlerini otomatik kes",
    )
    p_conv.add_argument(
        "--primers",
        default=None,
        metavar="FASTA",
        help="Özel primer FASTA dosyası (5'/3' uçlardan kırpma için)",
    )
    p_conv.add_argument("--default-q", type=int, default=40, metavar="N", help="fasta2fastq varsayılan Phred skoru (varsayılan: 40)")
    p_conv.add_argument("--json", action="store_true", help="Sonuçları Envelope v1 JSON olarak yazdır")
    p_conv.add_argument("--dry-run", action="store_true", help="Çıktı üretmeden yapılacak işlemi özetle")

    # --- blast ---
    p_blast = subparsers.add_parser(
        "blast",
        help="NCBI BLAST sorgusu ve Excel (.xlsx) raporu",
        description="Seçilen veya klasördeki .ab1/.fastq/.fasta örneklerini NCBI BLAST ile sorgular ve Excel raporu üretir.",
        epilog=(
            "Örnekler:\n"
            "  sanger-cli blast -d ./ornekler --db nt -o blast_sonuclari.xlsx\n"
            "  sanger-cli blast ornek1.ab1 --db its_refseq_fungi --entrez 'Fungi[Organism]'\n"
            "  sanger-cli blast -d ./ornekler --db 16S_ribosomal_rna --hits 5\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_blast.add_argument(
        "files",
        nargs="*",
        metavar="FILE",
        help="Sorgulanacak .ab1 / .fastq / .fasta dosyaları (boş ise klasörden taranır)",
    )
    p_blast.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_blast.add_argument(
        "--provider",
        choices=[s.key for s in get_all_providers()],
        default="ncbi",
        help=t("cli.parser.provider_help"),
    )
    p_blast.add_argument(
        "--db",
        default=None,
        help=t("cli.parser.db_help"),
    )
    p_blast.add_argument(
        "--db-path",
        default=None,
        metavar="PATH",
        help=t("cli.parser.db_path_help"),
    )
    p_blast.add_argument(
        "--api-key",
        default=None,
        metavar="KEY",
        help=t("cli.parser.api_key_help"),
    )
    p_blast.add_argument(
        "--workers",
        type=int,
        default=None,
        metavar="N",
        help=t("cli.parser.workers_help"),
    )
    p_blast.add_argument("--entrez", default=None, metavar="QUERY", help="Opsiyonel NCBI Entrez filtresi (ör: Fungi[Organism])")
    p_blast.add_argument("--hits", type=int, default=10, metavar="N", help="Örnek başına maksimum eşleşme (varsayılan: 10)")
    p_blast.add_argument(
        "-o",
        "--out",
        "--out-xlsx",
        dest="out_xlsx",
        default="blast_sonuclari.xlsx",
        metavar="OUT_XLSX",
        help="Çıktı Excel dosyası (varsayılan: blast_sonuclari.xlsx)",
    )
    p_blast.add_argument("--json", action="store_true", help="Sonuçları Envelope v1 JSON olarak yazdır")
    p_blast.add_argument("--dry-run", action="store_true", help="BLAST/ağ çağrısı yapmadan özeti göster")

    # --- assemble ---
    p_asm = subparsers.add_parser(
        "assemble",
        help="Forward/Reverse (F+R) okuma çiftlerini konsensüs dizide birleştir",
        description="Aynı örneğe ait ileri (F) ve geri (R) Sanger okumalarını eşleştirip kalite ağırlıklı konsensüs üretir.",
        epilog=(
            "Örnekler:\n"
            "  sanger-cli assemble -d ./ornekler\n"
            "  sanger-cli assemble S1_27F.ab1 S1_1492R.ab1 -o ./consensus\n"
            "  sanger-cli assemble -d ./ornekler --min-overlap 25 --min-identity 0.8\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_asm.add_argument(
        "files",
        nargs="*",
        metavar="FILE",
        help="Birleştirilecek .ab1 / .fastq / .fasta dosyaları (boş ise klasörden taranır)",
    )
    p_asm.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_asm.add_argument("-o", "--out-dir", default=None, metavar="OUT_DIR", help="Çıktı klasörü (varsayılan: consensus/)")
    p_asm.add_argument("--min-overlap", type=int, default=20, metavar="N", help="Minimum örtüşme bp (varsayılan: 20)")
    p_asm.add_argument("--min-identity", type=float, default=0.75, metavar="F", help="Minimum benzerlik oranı (varsayılan: 0.75)")
    p_asm.add_argument("--json", action="store_true", help="Sonuçları Envelope v1 JSON olarak yazdır")
    p_asm.add_argument("--dry-run", action="store_true", help="Çıktı üretmeden yapılacak işlemi özetle")

    # --- variant ---
    p_var = subparsers.add_parser(
        "variant",
        help="Referans FASTA ile SNP/InDel varyant çağırma",
        description="Sanger (.ab1/.fastq/.fasta) örneklerini referans FASTA ile hizalayıp SNP/InDel varyantlarını TSV/VCF/Excel olarak raporlar.",
        epilog=(
            "Örnekler:\n"
            "  sanger-cli variant ornek1.ab1 -r ref.fasta\n"
            "  sanger-cli variant ornek1.ab1 ornek2.ab1 -r ref.fasta --format vcf -o ./variants\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_var.add_argument("files", nargs="+", metavar="FILE", help="Varyant çağrılacak .ab1 / .fastq / .fasta dosyaları")
    p_var.add_argument("-r", "--ref", required=True, metavar="REF_FASTA", help="Referans FASTA dosyası")
    p_var.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_var.add_argument("-o", "--out-dir", default=None, metavar="OUT_DIR", help="Çıktı klasörü (varsayılan: variants/)")
    p_var.add_argument(
        "--format",
        choices=["tsv", "vcf", "xlsx", "all"],
        default="all",
        help="Çıktı formatı (varsayılan: all)",
    )
    p_var.add_argument(
        "--cds",
        default=None,
        metavar="START:END[:+|-]",
        help="Opsiyonel CDS aralığı (kodon/amino asit etkisi için, ör. 10:300:+)",
    )
    p_var.add_argument("--json", action="store_true", help="Sonuçları Envelope v1 JSON olarak yazdır")
    p_var.add_argument("--dry-run", action="store_true", help="Çıktı üretmeden yapılacak işlemi özetle")

    # --- report ---
    p_rep = subparsers.add_parser(
        "report",
        help="96-well plaka ısı haritası ve etkileşimli SVG kromatogram HTML raporu",
        description="Klasördeki veya seçilen .ab1/.fastq dosyaları için çevrimdışı etkileşimli HTML/SVG raporu üretir.",
        epilog=(
            "Örnekler:\n"
            "  sanger-cli report -d ./ornekler -o sanger_report.html\n"
            "  sanger-cli report ornek1.ab1 ornek2.ab1 --max-traces 48 -o rapor.html\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_rep.add_argument(
        "files",
        nargs="*",
        metavar="FILE",
        help="Rapora dahil edilecek .ab1 / .fastq dosyaları (boş ise klasörden taranır)",
    )
    p_rep.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_rep.add_argument("-o", "--out", default="sanger_report.html", metavar="OUT_HTML", help="Çıktı HTML dosyası (varsayılan: sanger_report.html)")
    p_rep.add_argument("--max-traces", type=int, default=96, metavar="N", help="Gömülecek maksimum kromatogram izi (varsayılan: 96)")
    p_rep.add_argument("--json", action="store_true", help="Sonuçları Envelope v1 JSON olarak yazdır")
    p_rep.add_argument("--dry-run", action="store_true", help="Çıktı üretmeden yapılacak işlemi özetle")

    # --- trace ---
    p_trace = subparsers.add_parser(
        "trace",
        help="Terminal içi kromatogram ve kalite önizleme",
        description=".ab1 veya .fastq/.fq dosyasını terminalde kalite renkli dizi/kromatogram olarak görüntüler.",
    )
    p_trace.add_argument("file", metavar="FILE", help="Görüntülenecek .ab1 veya .fastq/.fq dosyası")
    p_trace.add_argument("--start", type=int, default=None, metavar="N", help="1-tabanlı başlangıç baz konumu")
    p_trace.add_argument("--width", type=int, default=24, metavar="N", help="Gösterilecek baz pencere genişliği (varsayılan: 24)")
    p_trace.add_argument("--json", action="store_true", help="Pencere iz verisini Envelope v1 JSON olarak yazdır")

    # --- pipeline ---
    p_pipe = subparsers.add_parser(
        "pipeline",
        help="Preset'li uçtan uca Sanger iş akışı (QC -> recall -> trim -> assemble -> report)",
        description="Tek komutla uçtan uca Sanger iş akışı çalıştırır ve manifest.json üretir.",
    )
    p_pipe.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_pipe.add_argument("--preset", choices=list(PIPELINE_PRESETS.keys()), default="16s", help="Hazır iş akışı profili")
    p_pipe.add_argument("-o", "--out-dir", default=None, metavar="OUT_DIR", help="Çıktı klasörü")
    p_pipe.add_argument("--no-recall", action="store_true", help="Otomatik base recall adımını atla")
    p_pipe.add_argument("--no-assemble", action="store_true", help="F+R birleştirme adımını atla")
    p_pipe.add_argument("--with-blast", action="store_true", help="BLAST adımını dahil et")
    p_pipe.add_argument("--no-report", action="store_true", help="HTML rapor adımını atla")
    p_pipe.add_argument("--db-path", default=None, metavar="PATH", help="Lokal BLAST veritabanı yolu")
    p_pipe.add_argument("--json", action="store_true", help="Özeti JSON olarak yazdır")

    # --- screen ---
    p_scr = subparsers.add_parser(
        "screen",
        help="Dye-blob, karışık şablon, vektör ve özel primer taraması",
        description="Örneklerde dye-blob, karışık şablon (MIXED_TEMPLATE) ve vektör kalıntılarını tarar.",
    )
    p_scr.add_argument("files", nargs="*", metavar="FILE", help="Taranacak dosyalar (boş ise klasör)")
    p_scr.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_scr.add_argument("--primers", default=None, metavar="FASTA", help="Özel primer FASTA dosyası")
    p_scr.add_argument("--vectors", default=None, metavar="FASTA", help="Özel vektör FASTA dosyası")
    p_scr.add_argument("--json", action="store_true", help="Sonuçları JSON olarak yazdır")

    # --- deconvolve ---
    p_dec = subparsers.add_parser(
        "deconvolve",
        help="Heterozigot InDel (çift pik) dekonvolüsyonu",
        description=".ab1 ikincil piklerinden heterozigot çerçeve kayması ve iki aleli ayırır.",
    )
    p_dec.add_argument("file", metavar="FILE", help="Analiz edilecek .ab1 dosyası")
    p_dec.add_argument("-r", "--ref", default=None, metavar="REF_FASTA", help="Opsiyonel referans FASTA dosyası")
    p_dec.add_argument("--ratio", type=float, default=0.30, metavar="F", help="İkincil/birincil pik oranı eşiği")
    p_dec.add_argument("--json", action="store_true", help="Sonucu JSON olarak yazdır")

    # --- plate ---
    p_plate = subparsers.add_parser(
        "plate",
        help="Plaka SampleSheet eşleştirme, yeniden adlandırma ve re-sequence listesi",
        description="SampleSheet ile dosyaları yeniden adlandırır veya başarısız örnekler için re-sequence listesi üretir.",
    )
    p_plate.add_argument("action", choices=["rename", "reseq"], help="İşlem: rename veya reseq")
    p_plate.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_plate.add_argument("--sheet", default=None, metavar="FILE", help="SampleSheet (.csv/.tsv/.xlsx)")
    p_plate.add_argument("--apply", action="store_true", help="Yeniden adlandırmayı uygula (varsayılan: dry-run)")
    p_plate.add_argument("-o", "--out", default="resequence_list.xlsx", metavar="FILE", help="Re-sequence çıktı dosyası")
    p_plate.add_argument("--json", action="store_true", help="Sonuçları JSON olarak yazdır")

    # --- export ---
    p_exp = subparsers.add_parser(
        "export",
        help="Otomatik yönlü multi-FASTA, BankIt/BOLD şablonu ve opsiyonel MSA",
        description="Dizileri aynı yöne çevirip tek multi-FASTA + metadata.tsv paketine aktarır.",
    )
    p_exp.add_argument("-d", "--dir", default=".", metavar="DIR", help="Çalışma klasörü (varsayılan: .)")
    p_exp.add_argument("-o", "--out-dir", default="export_bundle", metavar="OUT_DIR", help="Çıktı klasörü")
    p_exp.add_argument("--all", action="store_true", help="FAIL örnekleri de dahil et")
    p_exp.add_argument("-r", "--ref", default=None, metavar="REF_FASTA", help="Yön referans FASTA dosyası")
    p_exp.add_argument("--template", choices=["bankit", "bold"], default=None, help="Yükleme şablonu")
    p_exp.add_argument("--msa", action="store_true", help="Yerel mafft/muscle varsa hizalama yap")
    p_exp.add_argument("--json", action="store_true", help="Sonucu JSON olarak yazdır")

    # --- doctor ---
    p_doc = subparsers.add_parser(
        "doctor",
        help="Sistem tanı ve bağımlılık kontrolü",
        description="Rust çekirdeği, bağımlılıklar, dış araçlar ve önbellek sağlığını raporlar.",
    )
    p_doc.add_argument(
        "--check-network",
        action="store_true",
        help="NCBI QBLAST sunucusuna hızlı ağ erişim kontrolü yap (2 sn timeout)",
    )
    p_doc.add_argument("--json", action="store_true", help="Sonucu JSON olarak yazdır")

    # --- describe ---
    p_desc = subparsers.add_parser(
        "describe",
        help="CLI şema ve öz-keşif çıktısı (ajan / LLM tool-calling uyumlu)",
        description="Alt komut argümanlarını, JSON Schema tanımlarını, preset ve sağlayıcıları döndürür.",
    )
    p_desc.add_argument(
        "target_command",
        nargs="?",
        default=None,
        metavar="COMMAND",
        help="İncelenecek tekil alt komut (boş ise tümü)",
    )
    p_desc.add_argument("--presets", action="store_true", help="Pipeline preset tanımlarını dahil et")
    p_desc.add_argument("--providers", action="store_true", help="BLAST sağlayıcı listesini dahil et")
    p_desc.add_argument("--json", action="store_true", help="Envelope v1 JSON olarak yazdır")

    # --- inspect ---
    p_insp = subparsers.add_parser(
        "inspect",
        help="Klasör veya dosya için salt-okunur ön keşif",
        description="Dizin içeriğini, F+R çiftlerini, hızlı QC özetini ve önerilen sonraki komutları raporlar.",
    )
    p_insp.add_argument("path", metavar="PATH", help="İncelenecek klasör veya dosya yolu")
    p_insp.add_argument("--max-files", type=int, default=500, help="Taranacak azami dosya sayısı (varsayılan: 500)")
    p_insp.add_argument("--json", action="store_true", help="Envelope v1 JSON olarak yazdır")

    # --- mcp ---
    p_mcp = subparsers.add_parser(
        "mcp",
        help="Yerleşik MCP (Model Context Protocol) sunucusunu başlat veya araç listesini göster",
        description="sanger-cli araçlarını MCP stdio sunucusu olarak dışa aktarır.",
    )
    p_mcp.add_argument("--list-tools", action="store_true", help="Kayıtlı MCP araçlarını listele")
    p_mcp.add_argument(
        "--config-snippet",
        action="store_true",
        help="Claude Desktop / Antigravity / Cursor için mcpServers JSON örneğini yazdır",
    )
    p_mcp.add_argument("--json", action="store_true", help="Envelope v1 JSON olarak yazdır")

    # --- init-agent ---
    p_init = subparsers.add_parser(
        "init-agent",
        help="AI/LLM ajan onboarding dosyalarını (AGENTS.md, SKILL.md, llms.txt, Cursor rule) üret",
        description="Belirtilen hedef araç için ajan kılavuz ve güvenlik şablonlarını oluşturur.",
    )
    p_init.add_argument(
        "--target",
        choices=list(INIT_AGENT_TARGETS),
        default="generic",
        help="Hedef ajan formatı (varsayılan: generic)",
    )
    p_init.add_argument(
        "--out-dir",
        default=".",
        metavar="PATH",
        help="Dosyaların yazılacağı hedef klasör (varsayılan: .)",
    )
    p_init.add_argument(
        "--force",
        action="store_true",
        help="Var olan dosyaların üzerine yaz",
    )
    p_init.add_argument("--json", action="store_true", help="Envelope v1 JSON olarak yazdır")

    # --- completion ---
    p_comp = subparsers.add_parser(
        "completion",
        help="Kabuk tab tamamlama betiği üret (bash/zsh/fish)",
        description="bash, zsh veya fish için tab tamamlama betiği yazdırır.",
    )
    p_comp.add_argument("shell", choices=["bash", "zsh", "fish"], help="Hedef kabuk")

    # --- update ---
    p_upd = subparsers.add_parser(
        "update",
        help=t("update.cli.help"),
        description=t("update.cli.desc"),
        epilog=(
            "Örnekler:\n"
            "  sanger-cli update --check\n"
            "  sanger-cli update\n"
            "  sanger-cli update --force --pure-python\n"
            "  sanger-cli update --source /path/to/sanger-cli\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_upd.add_argument("--check", action="store_true", help=t("update.cli.check_help"))
    p_upd.add_argument("--force", action="store_true", help=t("update.cli.force_help"))
    p_upd.add_argument("--pure-python", action="store_true", help=t("update.cli.pure_python_help"))
    p_upd.add_argument("--source", default=None, metavar="SOURCE", help=t("update.cli.source_help"))
    p_upd.add_argument("--json", action="store_true", help="Sonuçları Envelope v1 JSON olarak yazdır")

    return dict(subparsers.choices)


def _cmd_qc(args: argparse.Namespace) -> int:
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1

    th = QCThresholds(
        min_len=args.min_len,
        min_mean_qv=args.min_qv,
        min_q20_pct=args.min_q20,
        min_crl20=args.min_crl,
    )
    write_txt = not args.no_txt

    if args.files:
        resolved = _resolve_input_files(args.files, work_dir)
        if resolved is None:
            return 1
        results, reports = analyze_files(resolved, thresholds=th, out_dir=work_dir, write_txt=write_txt)
    else:
        results, reports = analyze_directory(work_dir, thresholds=th, write_reports=write_txt, include_fastq=True)

    failed_cnt = sum(1 for r in results if not r.passed)
    if getattr(args, "json", False):
        payload = {
            "total": len(results),
            "passed": len(results) - failed_cnt,
            "failed": failed_cnt,
            "samples": [
                {
                    "filename": r.filename,
                    "sample_id": r.sample_id,
                    "length": r.length,
                    "mean_qv": r.mean_qv,
                    "median_qv": r.median_qv,
                    "q20_pct": r.q20_pct,
                    "q30_pct": r.q30_pct,
                    "crl20": r.crl20,
                    "clean_peak_pct": r.clean_peak_pct,
                    "passed": r.passed,
                    "fail_reasons": r.fail_reasons,
                }
                for r in results
            ],
        }
        print(json.dumps(payload, indent=2, ensure_ascii=False))
    else:
        mode = "complex" if getattr(args, "detail", False) else None
        _print_qc_table(results, thresholds=th, ui_mode=mode)
        if reports:
            print(f"\n[+] Raporlar: {reports[0]} | {reports[1]}")

    if getattr(args, "strict", False) and failed_cnt > 0:
        return 2
    return 0


def _cmd_recall(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    dry_run = bool(getattr(args, "dry_run", False))
    work_dir = Path.cwd().resolve()
    resolved = _resolve_input_files(args.files, work_dir)
    if resolved is None:
        if use_json:
            emit_json(
                make_envelope(
                    "recall",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                )
            )
        return 1

    out_dir = Path(args.out_dir).expanduser().resolve() if args.out_dir else None

    if dry_run:
        summary = {
            "dry_run": True,
            "input_count": len(resolved),
            "mode": args.mode,
            "out_dir": str(out_dir) if out_dir else str(work_dir / "base_recall"),
        }
        data = {"files": [str(p) for p in resolved], **summary}
        if use_json:
            emit_json(make_envelope("recall", ok=True, exit_code=EXIT_OK, summary=summary, data=data))
        else:
            print(f"[DRY-RUN] recall: {len(resolved)} dosya, mode={args.mode} -> {summary['out_dir']}")
        return 0

    params = RecallParams(
        start_mode=args.mode,
        target_spacing=args.spacing,
        min_spacing=args.min_spacing,
        max_spacing=args.max_spacing,
        curv_weight=args.curv_weight,
        min_amp=args.min_amp,
        baseline_subtract=bool(getattr(args, "baseline_subtract", False)),
        smooth=bool(getattr(args, "smooth", False)),
        mixed_peak_ratio=float(getattr(args, "mixed_peak_ratio", 0.0)),
    )

    def _print_recall_result(src: Path, res) -> None:
        print(
            f"[+] {src.name}: {res.original_len} bp -> {res.recalled_len} bp "
            f"(+{res.rescued_len} baz, spacing={res.estimated_spacing})"
        )
        print(f"    -> {res.recalled_ab1}")
        print(f"    -> {res.recalled_fasta}")
        print(f"    -> {res.recalled_fastq}")
        if res.rescued_fasta:
            print(f"    -> {res.rescued_fasta}")

    def _serialize_recall(src: Path, res) -> Dict[str, object]:
        return {
            "source_file": str(src),
            "filename": src.name,
            "original_len": int(res.original_len),
            "recalled_len": int(res.recalled_len),
            "rescued_len": int(res.rescued_len),
            "estimated_spacing": float(res.estimated_spacing),
            "mixed_peak_count": int(getattr(res, "mixed_peak_count", 0)),
            "recalled_ab1": str(res.recalled_ab1) if res.recalled_ab1 else None,
            "recalled_fasta": str(res.recalled_fasta) if res.recalled_fasta else None,
            "recalled_fastq": str(res.recalled_fastq) if res.recalled_fastq else None,
            "rescued_fasta": str(res.rescued_fasta) if res.rescued_fasta else None,
        }

    def _emit_recall_json(items: List[Tuple[Path, object]], err_list: List[Dict[str, object]]) -> int:
        artifact_paths: List[object] = []
        for _src, res in items:
            artifact_paths.extend(
                [res.recalled_ab1, res.recalled_fasta, res.recalled_fastq, res.rescued_fasta]
            )
        exit_code = EXIT_ERROR if err_list else EXIT_OK
        emit_json(
            make_envelope(
                "recall",
                ok=(not err_list),
                exit_code=exit_code,
                summary={
                    "total": len(resolved),
                    "succeeded": len(items),
                    "failed": len(err_list),
                    "rescued_bases_total": sum(int(r.rescued_len) for _s, r in items),
                },
                data=[_serialize_recall(s, r) for s, r in items],
                artifacts=collect_artifacts(artifact_paths),
                errors=err_list,
            )
        )
        return exit_code

    collected: List[Tuple[Path, object]] = []
    err_list: List[Dict[str, object]] = []
    if len(resolved) > 1:
        try:
            batch_results = batch_recall_ab1(resolved, params=params, out_dir=out_dir)
            for src, res in zip(resolved, batch_results):
                collected.append((src, res))
                if not use_json:
                    _print_recall_result(src, res)
            if use_json:
                return _emit_recall_json(collected, [])
            return 0
        except Exception:
            collected.clear()

    for src in resolved:
        try:
            res = recall_ab1(src, params=params, out_dir=out_dir)
            collected.append((src, res))
            if not use_json:
                _print_recall_result(src, res)
        except Exception as exc:
            if use_json:
                err_list.append(make_error("RECALL_ERROR", f"{src.name}: {exc}"))
            else:
                print(f"[!] {src.name} hata: {exc}", file=sys.stderr)
                err_list.append(make_error("RECALL_ERROR", f"{src.name}: {exc}"))
    if use_json:
        return _emit_recall_json(collected, err_list)
    return 1 if err_list else 0


def _cmd_convert(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    dry_run = bool(getattr(args, "dry_run", False))
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        if use_json:
            emit_json(
                make_envelope(
                    "convert",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INVALID_DIR", f"Geçerli bir klasör değil: {work_dir}")],
                )
            )
        else:
            print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1

    trim_method = getattr(args, "trim_method", "edge")
    do_trim_primers = bool(getattr(args, "trim_primers", False))
    primers_file = getattr(args, "primers", None)
    custom_primers = load_primers_fasta(primers_file) if primers_file else None

    if dry_run:
        if args.files:
            resolved_preview = _resolve_input_files(args.files, work_dir)
            if resolved_preview is None:
                if use_json:
                    emit_json(
                        make_envelope(
                            "convert",
                            ok=False,
                            exit_code=EXIT_ERROR,
                            errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                        )
                    )
                return 1
            in_count = len(resolved_preview)
        else:
            exts = {".ab1"} if args.action.startswith("ab12") else FASTA_EXTENSIONS
            in_count = sum(1 for p in work_dir.iterdir() if p.is_file() and p.suffix.lower() in exts)
        dest_dir = work_dir / ("fasta" if args.action == "ab12fasta" else "fastq")
        summary = {
            "dry_run": True,
            "action": args.action,
            "input_count": in_count,
            "output_dir": str(dest_dir),
            "trim_method": trim_method,
            "trim_primers": do_trim_primers,
        }
        if use_json:
            emit_json(make_envelope("convert", ok=True, exit_code=EXIT_OK, summary=summary, data=summary))
        else:
            print(f"[DRY-RUN] convert {args.action}: {in_count} dosya -> {dest_dir}")
        return 0

    def _apply_custom_primers(fasta_path: Path) -> None:
        if not custom_primers:
            return
        recs = parse_fasta(fasta_path.read_text(encoding="utf-8", errors="replace"))
        if not recs:
            return
        rid, _desc, seq = recs[0]
        trimmed_seq, _q, _hits = trim_custom_primers(seq, [40] * len(seq), custom_primers)
        fasta_path.write_text(f">{rid}\n{trimmed_seq}\n", encoding="utf-8")

    if args.files:
        resolved = _resolve_input_files(args.files, work_dir)
        if resolved is None:
            if use_json:
                emit_json(
                    make_envelope(
                        "convert",
                        ok=False,
                        exit_code=EXIT_ERROR,
                        errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                    )
                )
            return 1
        outs: List[Path] = []
        for src in resolved:
            if args.action == "ab12fasta":
                out = ab1_to_fasta(
                    src,
                    min_q=args.min_q,
                    trim_method=trim_method,
                    trim_primers=do_trim_primers,
                )
                _apply_custom_primers(out)
            elif args.action == "ab12fastq":
                fq_method = trim_method if trim_method == "mott" else "none"
                out = ab1_to_fastq(
                    src,
                    trim_method=fq_method,
                    trim_primers=do_trim_primers,
                )
            else:
                out = fasta_to_fastq(src, default_q=args.default_q)
            if not use_json:
                print(f"[+] {src.name} -> {out}")
            outs.append(out)
        if use_json:
            emit_json(
                make_envelope(
                    "convert",
                    ok=True,
                    exit_code=EXIT_OK,
                    summary={
                        "action": args.action,
                        "input_count": len(resolved),
                        "output_count": len(outs),
                    },
                    data={"outputs": [str(p) for p in outs]},
                    artifacts=collect_artifacts(outs),
                )
            )
        else:
            print(f"[+] Toplam {len(outs)} dosya dönüştürüldü.")
        return 0

    if args.action == "ab12fasta":
        outs = batch_ab1_to_fasta(
            work_dir,
            min_q=args.min_q,
            trim_method=trim_method,
            trim_primers=do_trim_primers,
        )
        for out in outs:
            _apply_custom_primers(out)
        dest_label = work_dir / "fasta"
    elif args.action == "ab12fastq":
        fq_method = trim_method if trim_method == "mott" else "none"
        outs = batch_ab1_to_fastq(
            work_dir,
            trim_method=fq_method,
            trim_primers=do_trim_primers,
        )
        dest_label = work_dir / "fastq"
    else:
        outs = batch_fasta_to_fastq(work_dir, default_q=args.default_q)
        dest_label = work_dir / "fastq"

    if use_json:
        emit_json(
            make_envelope(
                "convert",
                ok=True,
                exit_code=EXIT_OK,
                summary={
                    "action": args.action,
                    "input_count": len(outs),
                    "output_count": len(outs),
                    "output_dir": str(dest_label),
                },
                data={"outputs": [str(p) for p in outs]},
                artifacts=collect_artifacts(outs),
            )
        )
    else:
        print(f"[+] {len(outs)} dosya dönüştürüldü -> {dest_label}")
    return 0


def _cmd_blast(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    dry_run = bool(getattr(args, "dry_run", False))
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        if use_json:
            emit_json(
                make_envelope(
                    "blast",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INVALID_DIR", f"Geçerli bir klasör değil: {work_dir}")],
                )
            )
        else:
            print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1

    if args.files:
        target_files = _resolve_input_files(args.files, work_dir)
        if target_files is None:
            if use_json:
                emit_json(
                    make_envelope(
                        "blast",
                        ok=False,
                        exit_code=EXIT_ERROR,
                        errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                    )
                )
            return 1
    else:
        ab1_files = sorted(p for p in work_dir.iterdir() if p.is_file() and p.suffix.lower() == ".ab1")
        target_files = ab1_files if ab1_files else _scan_blast_candidates(work_dir)

    samples, qc_map = _extract_samples_and_qc(target_files, work_dir)
    if not samples:
        if use_json:
            emit_json(
                make_envelope(
                    "blast",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("NO_SAMPLES", "Sorgulanacak .ab1, .fastq veya .fasta dosyası bulunamadı.")],
                )
            )
        else:
            print("[!] Sorgulanacak .ab1, .fastq veya .fasta dosyası bulunamadı.", file=sys.stderr)
        return 1

    out_candidate = Path(args.out_xlsx).expanduser()
    out_xlsx = out_candidate if out_candidate.is_absolute() else (work_dir / out_candidate)

    if dry_run:
        summary = {
            "dry_run": True,
            "sample_count": len(samples),
            "provider": args.provider,
            "database": args.db,
            "db_path": args.db_path,
            "hits": args.hits,
            "out_xlsx": str(out_xlsx),
        }
        data = {"samples": [name for name, _seq in samples], **summary}
        if use_json:
            emit_json(make_envelope("blast", ok=True, exit_code=EXIT_OK, summary=summary, data=data))
        else:
            print(
                f"[DRY-RUN] blast: {len(samples)} örnek, provider={args.provider}, "
                f"db={args.db or '-'} -> {out_xlsx}"
            )
        return 0

    progress_stream = sys.stderr if use_json else sys.stdout
    res_list, path = run_blast_batch(
        samples,
        out_xlsx=out_xlsx,
        database=args.db,
        entrez_query=args.entrez,
        hitlist_size=args.hits,
        progress_cb=lambda i, n, name: print(f"  [{i}/{n}] {name}", file=progress_stream),
        qc_map=qc_map,
        provider=args.provider,
        db_path=args.db_path,
        api_key=args.api_key,
        workers=args.workers,
    )

    if use_json:
        global_flags: List[str] = []
        serialized_samples: List[Dict[str, object]] = []
        err_list: List[Dict[str, object]] = []
        for sr in res_list:
            s_flags: List[str] = []
            if sr.error:
                s_flags.append("SAMPLE_ERROR")
                err_list.append(make_error("BLAST_SAMPLE_ERROR", f"{sr.sample_name}: {sr.error}"))
            if not sr.hits:
                s_flags.append("NO_HITS")
            else:
                top_id = float(sr.hits[0].identity_pct)
                if top_id < 97.0:
                    s_flags.append("LOW_IDENTITY_LT97")
                if len(sr.hits) >= 2:
                    h0, h1 = sr.hits[0], sr.hits[1]
                    if h0.species != h1.species and abs(float(h0.identity_pct) - float(h1.identity_pct)) < 0.5:
                        s_flags.append("AMBIGUOUS_TOP_HITS")
            if sr.q20_pct is not None and float(sr.q20_pct) < 50.0:
                s_flags.append("LOW_Q20")
            if sr.taxonomic_warning:
                s_flags.append("TAXONOMIC_WARNING")

            for fl in s_flags:
                if fl not in global_flags:
                    global_flags.append(fl)

            top_hits_payload = [
                {
                    "rank": int(h.rank),
                    "accession": h.accession,
                    "species": h.species,
                    "strain": h.strain,
                    "identity_pct": float(h.identity_pct),
                    "query_cover_pct": float(h.query_cover_pct),
                    "evalue": h.evalue,
                    "bit_score": float(h.bit_score),
                    "align_len": int(h.align_len),
                    "mismatches": int(h.mismatches),
                    "gaps": int(h.gaps),
                    "hit_def": h.hit_def,
                }
                for h in sr.hits
            ]
            serialized_samples.append(
                {
                    "sample_name": sr.sample_name,
                    "seq_length": int(sr.seq_length),
                    "mean_qv": sr.mean_qv,
                    "q20_pct": sr.q20_pct,
                    "crl20": sr.crl20,
                    "clean_peak_pct": sr.clean_peak_pct,
                    "qc_status": sr.qc_status,
                    "taxonomic_warning": sr.taxonomic_warning,
                    "error": sr.error,
                    "uncertainty_flags": s_flags,
                    "top_hits": top_hits_payload,
                }
            )
        emit_json(
            make_envelope(
                "blast",
                ok=(not err_list),
                exit_code=EXIT_ERROR if err_list else EXIT_OK,
                summary={
                    "sample_count": len(res_list),
                    "provider": args.provider,
                    "database": args.db,
                    "with_hits": sum(1 for sr in res_list if sr.hits),
                    "no_hits": sum(1 for sr in res_list if not sr.hits),
                    "errors": len(err_list),
                    "out_xlsx": str(path),
                },
                data={"samples": serialized_samples},
                uncertainty_flags=global_flags,
                artifacts=collect_artifacts([path]),
                errors=err_list,
            )
        )
        return EXIT_ERROR if err_list else EXIT_OK

    print(f"[+] Excel kaydedildi: {path}")
    return 0


def _cmd_assemble(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    dry_run = bool(getattr(args, "dry_run", False))
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        if use_json:
            emit_json(
                make_envelope(
                    "assemble",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INVALID_DIR", f"Geçerli bir klasör değil: {work_dir}")],
                )
            )
        else:
            print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1

    out_dir = Path(args.out_dir).expanduser().resolve() if args.out_dir else None

    if dry_run:
        target_out = out_dir if out_dir is not None else (work_dir / "consensus")
        if args.files:
            resolved_p = _resolve_input_files(args.files, work_dir)
            if resolved_p is None:
                if use_json:
                    emit_json(
                        make_envelope(
                            "assemble",
                            ok=False,
                            exit_code=EXIT_ERROR,
                            errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                        )
                    )
                return 1
            paired_p = pair_reads(resolved_p)
        else:
            from .assemble import SUPPORTED_READ_EXTS
            cand_files = sorted(
                p
                for p in work_dir.iterdir()
                if p.is_file() and p.suffix.lower() in SUPPORTED_READ_EXTS and "_consensus." not in p.name
            )
            paired_p = pair_reads(cand_files)
        flags = ["NO_FR_PAIRS_FOUND"] if not paired_p else []
        summary = {
            "dry_run": True,
            "pair_count": len(paired_p),
            "out_dir": str(target_out),
            "min_overlap": args.min_overlap,
            "min_identity": args.min_identity,
        }
        data = {
            "pairs": [{"sample_name": b, "fwd": str(f), "rev": str(r)} for b, f, r in paired_p],
            **summary,
        }
        if use_json:
            emit_json(
                make_envelope(
                    "assemble",
                    ok=True,
                    exit_code=EXIT_OK,
                    summary=summary,
                    data=data,
                    uncertainty_flags=flags,
                )
            )
        else:
            print(f"[DRY-RUN] assemble: {len(paired_p)} çift -> {target_out}")
        return 0

    try:
        if args.files:
            resolved = _resolve_input_files(args.files, work_dir)
            if resolved is None:
                if use_json:
                    emit_json(
                        make_envelope(
                            "assemble",
                            ok=False,
                            exit_code=EXIT_ERROR,
                            errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                        )
                    )
                return 1
            if len(resolved) == 2:
                paired = pair_reads(resolved)
                sample_base = paired[0][0] if paired else f"{resolved[0].stem}_{resolved[1].stem}"
                fwd_p, rev_p = (paired[0][1], paired[0][2]) if paired else (resolved[0], resolved[1])
                target_out = out_dir if out_dir is not None else (work_dir / "consensus")
                res = assemble_pair(
                    fwd_p,
                    rev_p,
                    out_dir=target_out,
                    min_overlap=args.min_overlap,
                    min_identity=args.min_identity,
                    sample_name=sample_base,
                )
                fasta_p = target_out / f"{sample_base}_consensus.fasta"
                fastq_p = target_out / f"{sample_base}_consensus.fastq"
                if use_json:
                    emit_json(
                        make_envelope(
                            "assemble",
                            ok=True,
                            exit_code=EXIT_OK,
                            summary={"pair_count": 1, "out_dir": str(target_out)},
                            data={
                                "pairs": [
                                    {
                                        "sample_name": sample_base,
                                        "overlap_len": int(res.overlap_len),
                                        "identity_pct": float(res.identity_pct),
                                        "consensus_len": len(res.consensus_seq),
                                        "conflicts": int(res.conflicts),
                                        "fasta": str(fasta_p),
                                        "fastq": str(fastq_p),
                                    }
                                ]
                            },
                            artifacts=collect_artifacts([fasta_p, fastq_p]),
                        )
                    )
                else:
                    print(
                        f"[+] {fwd_p.name} + {rev_p.name} -> {len(res.consensus_seq)} bp "
                        f"(overlap={res.overlap_len}, identity={res.identity_pct:.1f}%) -> {target_out}"
                    )
                return 0

            results = batch_assemble(
                resolved,
                out_dir=out_dir,
                min_overlap=args.min_overlap,
                min_identity=args.min_identity,
            )
        else:
            results = batch_assemble(
                work_dir,
                out_dir=out_dir,
                min_overlap=args.min_overlap,
                min_identity=args.min_identity,
            )
    except Exception as exc:
        if use_json:
            emit_json(
                make_envelope(
                    "assemble",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("ASSEMBLE_ERROR", str(exc))],
                )
            )
        else:
            print(f"[!] Birleştirme hatası: {exc}", file=sys.stderr)
        return 1

    if not results:
        if use_json:
            emit_json(
                make_envelope(
                    "assemble",
                    ok=True,
                    exit_code=EXIT_OK,
                    summary={"pair_count": 0},
                    data={"pairs": []},
                    uncertainty_flags=["NO_FR_PAIRS_FOUND"],
                )
            )
        else:
            print("[i] Eşleşen F+R okuma çifti bulunamadı.")
        return 0

    if use_json:
        artifact_paths: List[Path] = []
        pairs_payload = []
        for sample_base, fasta_p, fastq_p, res in results:
            artifact_paths.extend([fasta_p, fastq_p])
            pairs_payload.append(
                {
                    "sample_name": sample_base,
                    "overlap_len": int(res.overlap_len),
                    "identity_pct": float(res.identity_pct),
                    "consensus_len": len(res.consensus_seq),
                    "conflicts": int(res.conflicts),
                    "fasta": str(fasta_p),
                    "fastq": str(fastq_p),
                }
            )
        emit_json(
            make_envelope(
                "assemble",
                ok=True,
                exit_code=EXIT_OK,
                summary={"pair_count": len(results)},
                data={"pairs": pairs_payload},
                artifacts=collect_artifacts(artifact_paths),
            )
        )
        return 0

    for sample_base, fasta_p, _fastq_p, res in results:
        print(
            f"[+] {sample_base}: {len(res.consensus_seq)} bp "
            f"(overlap={res.overlap_len}, identity={res.identity_pct:.1f}%) -> {fasta_p}"
        )
    return 0


def _cmd_variant(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    dry_run = bool(getattr(args, "dry_run", False))
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        if use_json:
            emit_json(
                make_envelope(
                    "variant",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INVALID_DIR", f"Geçerli bir klasör değil: {work_dir}")],
                )
            )
        else:
            print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1

    ref_cand = Path(args.ref).expanduser()
    if not ref_cand.is_file():
        ref_cand = work_dir / args.ref
    if not ref_cand.is_file():
        if use_json:
            emit_json(
                make_envelope(
                    "variant",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("REF_NOT_FOUND", f"Referans FASTA bulunamadı: {args.ref}")],
                )
            )
        else:
            print(f"[!] Referans FASTA bulunamadı: {args.ref}", file=sys.stderr)
        return 1

    resolved = _resolve_input_files(args.files, work_dir)
    if resolved is None:
        if use_json:
            emit_json(
                make_envelope(
                    "variant",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                )
            )
        return 1

    out_dir = Path(args.out_dir).expanduser().resolve() if args.out_dir else (work_dir / "variants")
    fmt = args.format
    cds_spec = getattr(args, "cds", None)

    if dry_run:
        summary = {
            "dry_run": True,
            "sample_count": len(resolved),
            "ref": str(ref_cand),
            "out_dir": str(out_dir),
            "format": fmt,
            "cds": cds_spec,
        }
        data = {"files": [str(p) for p in resolved], **summary}
        if use_json:
            emit_json(make_envelope("variant", ok=True, exit_code=EXIT_OK, summary=summary, data=data))
        else:
            print(f"[DRY-RUN] variant: {len(resolved)} örnek, ref={ref_cand.name}, fmt={fmt} -> {out_dir}")
        return 0

    out_dir.mkdir(parents=True, exist_ok=True)
    ref_seq_for_cds = ""
    cds_parsed: Optional[Tuple[int, int, str]] = None
    if cds_spec:
        try:
            cds_parsed = parse_cds_spec(cds_spec)
            ref_recs = parse_fasta(ref_cand.read_text(encoding="utf-8", errors="replace"))
            ref_seq_for_cds = ref_recs[0][2] if ref_recs else ""
        except Exception as exc:
            if use_json:
                emit_json(
                    make_envelope(
                        "variant",
                        ok=False,
                        exit_code=EXIT_ERROR,
                        errors=[make_error("INVALID_CDS", f"Geçersiz --cds değeri: {exc}")],
                    )
                )
            else:
                print(f"[!] Geçersiz --cds değeri: {exc}", file=sys.stderr)
            return 1

    variants_by_sample: Dict[str, List[VariantCall]] = {}
    all_variants_payload: List[Dict[str, object]] = []
    artifact_paths: List[Path] = []
    err_list: List[Dict[str, object]] = []
    for src in resolved:
        try:
            calls = call_variants_from_file(src, ref_cand)
            sample_name = src.stem
            variants_by_sample[sample_name] = calls
            outputs: List[Path] = []
            if fmt in {"tsv", "all"}:
                outputs.append(
                    export_variants_tsv(calls, out_dir / f"{sample_name}_variants.tsv", sample_name=sample_name)
                )
            if fmt in {"vcf", "all"}:
                outputs.append(
                    export_variants_vcf(calls, out_dir / f"{sample_name}_variants.vcf", sample_name=sample_name)
                )
            artifact_paths.extend(outputs)
            if not use_json:
                print(f"[+] {sample_name}: {len(calls)} varyant -> {', '.join(str(p) for p in outputs) or out_dir}")

            ann_by_idx: Dict[int, object] = {}
            if cds_parsed and ref_seq_for_cds:
                ann_list = annotate_cds_variants(calls, ref_seq_for_cds, *cds_parsed)
                for idx_v, av in enumerate(ann_list):
                    ann_by_idx[idx_v] = av
                    if not use_json:
                        print(f"    CDS pos={av.variant.pos} {av.effect} {av.hgvs_c} {av.hgvs_p}")

            if use_json:
                for idx_v, v in enumerate(calls):
                    entry: Dict[str, object] = {
                        "sample_name": sample_name,
                        "pos": int(v.pos),
                        "ref_base": v.ref_base,
                        "alt_base": v.alt_base,
                        "var_type": v.var_type,
                        "qual": int(v.qual),
                        "clean_peak": bool(v.clean_peak),
                        "support_ratio": float(v.support_ratio),
                    }
                    if idx_v in ann_by_idx:
                        av = ann_by_idx[idx_v]
                        entry["effect"] = av.effect
                        entry["hgvs_c"] = av.hgvs_c
                        entry["hgvs_p"] = av.hgvs_p
                    all_variants_payload.append(entry)
        except Exception as exc:
            err_list.append(make_error("VARIANT_ERROR", f"{src.name}: {exc}"))
            if not use_json:
                print(f"[!] {src.name} hata: {exc}", file=sys.stderr)

    if fmt in {"xlsx", "all"} and variants_by_sample:
        xlsx_path = export_variants_excel(variants_by_sample, out_dir / "variants_report.xlsx")
        artifact_paths.append(xlsx_path)
        if not use_json:
            print(f"[+] Excel kaydedildi: {xlsx_path}")

    if use_json:
        exit_code = EXIT_ERROR if err_list else EXIT_OK
        emit_json(
            make_envelope(
                "variant",
                ok=(not err_list),
                exit_code=exit_code,
                summary={
                    "sample_count": len(resolved),
                    "total_variants": len(all_variants_payload),
                    "snp_count": sum(1 for x in all_variants_payload if x["var_type"] == "SNP"),
                    "ins_count": sum(1 for x in all_variants_payload if x["var_type"] == "INS"),
                    "del_count": sum(1 for x in all_variants_payload if x["var_type"] == "DEL"),
                    "errors": len(err_list),
                },
                data={"variants": all_variants_payload},
                artifacts=collect_artifacts(artifact_paths),
                errors=err_list,
            )
        )
        return exit_code

    return 1 if err_list else 0


def _cmd_report(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    dry_run = bool(getattr(args, "dry_run", False))
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        if use_json:
            emit_json(
                make_envelope(
                    "report",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INVALID_DIR", f"Geçerli bir klasör değil: {work_dir}")],
                )
            )
        else:
            print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1

    if args.files:
        resolved = _resolve_input_files(args.files, work_dir)
        if resolved is None:
            if use_json:
                emit_json(
                    make_envelope(
                        "report",
                        ok=False,
                        exit_code=EXIT_ERROR,
                        errors=[make_error("INPUT_ERROR", "Geçerli girdi dosyası bulunamadı.")],
                    )
                )
            return 1
        input_source: object = resolved
        sample_count = len(resolved)
    else:
        input_source = work_dir
        sample_count = len(_list_qc_candidates(work_dir))

    out_cand = Path(args.out).expanduser()
    out_html = out_cand if out_cand.is_absolute() else (work_dir / out_cand)

    if dry_run:
        summary = {
            "dry_run": True,
            "sample_count": sample_count,
            "out_html": str(out_html),
            "max_traces": args.max_traces,
        }
        if use_json:
            emit_json(make_envelope("report", ok=True, exit_code=EXIT_OK, summary=summary, data=summary))
        else:
            print(f"[DRY-RUN] report: {sample_count} örnek -> {out_html}")
        return 0

    try:
        out_path = generate_html_report(
            input_source,  # type: ignore[arg-type]
            out_html,
            max_traces=args.max_traces,
        )
    except Exception as exc:
        if use_json:
            emit_json(
                make_envelope(
                    "report",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("REPORT_ERROR", str(exc))],
                )
            )
        else:
            print(f"[!] Rapor oluşturma hatası: {exc}", file=sys.stderr)
        return 1

    if use_json:
        arts = collect_artifacts([out_path])
        file_bytes = arts[0]["bytes"] if arts else 0
        file_sha = arts[0]["sha256"] if arts else None
        emit_json(
            make_envelope(
                "report",
                ok=True,
                exit_code=EXIT_OK,
                summary={
                    "sample_count": sample_count,
                    "out_html": str(out_path),
                    "bytes": file_bytes,
                    "sha256": file_sha,
                },
                data={
                    "out_html": str(out_path),
                    "bytes": file_bytes,
                    "sha256": file_sha,
                    "sample_count": sample_count,
                },
                artifacts=arts,
            )
        )
        return 0

    print(f"[+] HTML/SVG raporu oluşturuldu: {out_path}")
    return 0


def _cmd_update(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    if use_json and bool(args.check):
        from .updater import _is_newer_version, check_latest_version, detect_install_mode

        latest_ver, wheel_url = check_latest_version()
        mode, _repo = detect_install_mode()
        if latest_ver is None:
            emit_json(
                make_envelope(
                    "update",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    summary={"current_version": __version__, "latest_version": None, "install_mode": mode},
                    errors=[make_error("UPDATE_CHECK_FAILED", "En güncel sürüm bilgisi alınamadı.")],
                )
            )
            return EXIT_ERROR
        update_avail = bool(_is_newer_version(__version__, latest_ver))
        summary = {
            "current_version": __version__,
            "latest_version": latest_ver,
            "update_available": update_avail,
            "install_mode": mode,
        }
        emit_json(
            make_envelope(
                "update",
                ok=True,
                exit_code=EXIT_OK,
                summary=summary,
                data={**summary, "wheel_url": wheel_url},
            )
        )
        return EXIT_OK

    return run_self_update(
        check_only=bool(args.check),
        force=bool(args.force),
        pure_python=bool(args.pure_python),
        source=args.source,
    )


def _cmd_trace(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    cand = Path(args.file).expanduser()
    if not cand.is_file():
        if use_json:
            emit_json(
                make_envelope(
                    "trace",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("FILE_NOT_FOUND", f"Dosya bulunamadı: {args.file}")],
                )
            )
        else:
            print(f"[!] Dosya bulunamadı: {args.file}", file=sys.stderr)
        return 1

    start_base = (args.start - 1) if args.start is not None and args.start > 0 else 0
    window_width = max(1, int(args.width))

    if cand.suffix.lower() == ".ab1":
        core = get_core_module()
        if core is not None and hasattr(core, "slice_ab1_trace_py") and use_json:
            sl = core.slice_ab1_trace_py(str(cand), start_base, window_width)
            emit_json(
                make_envelope(
                    "trace",
                    ok=True,
                    exit_code=EXIT_OK,
                    summary={
                        "file": str(cand),
                        "sample_id": sl["sample_id"],
                        "total_bases": int(sl["total_bases"]),
                        "start_base": int(sl["start_base"]),
                        "end_base": int(sl["end_base"]),
                        "window_len": len(sl["bases"]),
                    },
                    data={
                        "filename": cand.name,
                        "is_ab1": True,
                        "bases": sl["bases"],
                        "qualities": [int(q) for q in sl["qualities"]],
                        "peak_locations": [int(p) for p in sl["peak_locations"]],
                        "trace_start": int(sl["trace_start"]),
                        "trace_end": int(sl["trace_end"]),
                        "traces": {k: [int(v) for v in vs] for k, vs in sl["traces"].items()},
                    },
                )
            )
            return EXIT_OK

        rec = read_ab1(cand)
        channels = ("A", "C", "G", "T")
        traces = rec.traces if rec.traces and all(ch in rec.traces for ch in channels) else None
        if use_json:
            seq_u = rec.sequence.upper()
            total_bases = len(seq_u)
            s_idx = min(start_base, total_bases)
            e_idx = min(s_idx + window_width, total_bases)
            quals_slice = [int(q) for q in rec.qualities[s_idx:e_idx]] if rec.qualities else []
            ploc_slice = [int(p) for p in rec.peak_locations[s_idx:e_idx]] if rec.peak_locations else []
            t_start, t_end = 0, 0
            sliced_traces: Dict[str, List[int]] = {ch: [] for ch in channels}
            if traces:
                t_len = min(len(traces[ch]) for ch in channels)
                valid_p = [p for p in ploc_slice if p >= 0]
                if t_len > 0 and valid_p:
                    t_start = max(0, min(valid_p) - 12)
                    t_end = min(t_len, max(valid_p) + 13)
                    sliced_traces = {ch: [int(v) for v in traces[ch][t_start:t_end]] for ch in channels}
            emit_json(
                make_envelope(
                    "trace",
                    ok=True,
                    exit_code=EXIT_OK,
                    summary={
                        "file": str(cand),
                        "sample_id": rec.sample_id,
                        "total_bases": total_bases,
                        "start_base": s_idx,
                        "end_base": e_idx,
                        "window_len": e_idx - s_idx,
                    },
                    data={
                        "filename": cand.name,
                        "is_ab1": True,
                        "bases": seq_u[s_idx:e_idx],
                        "qualities": quals_slice,
                        "peak_locations": ploc_slice,
                        "trace_start": t_start,
                        "trace_end": t_end,
                        "traces": sliced_traces,
                    },
                )
            )
            return EXIT_OK

        td: Optional[TracePreviewData] = TracePreviewData(
            filename=cand.name,
            sequence=rec.sequence.upper(),
            qualities=[int(q) for q in rec.qualities],
            peak_locations=[int(p) for p in rec.peak_locations],
            traces={ch: list(traces[ch]) for ch in ("A", "T", "G", "C")} if traces else None,
            is_ab1=True,
        )
    else:
        sample_qc = evaluate_sample(cand)
        td = load_sample_trace_data(sample_qc)
        if use_json:
            seq_u = td.sequence.upper()
            total_bases = len(seq_u)
            s_idx = min(start_base, total_bases)
            e_idx = min(s_idx + window_width, total_bases)
            emit_json(
                make_envelope(
                    "trace",
                    ok=True,
                    exit_code=EXIT_OK,
                    summary={
                        "file": str(cand),
                        "total_bases": total_bases,
                        "start_base": s_idx,
                        "end_base": e_idx,
                        "window_len": e_idx - s_idx,
                    },
                    data={
                        "filename": cand.name,
                        "is_ab1": False,
                        "bases": seq_u[s_idx:e_idx],
                        "qualities": [int(q) for q in td.qualities[s_idx:e_idx]],
                        "peak_locations": [],
                        "trace_start": 0,
                        "trace_end": 0,
                        "traces": {"A": [], "C": [], "G": [], "T": []},
                    },
                )
            )
            return EXIT_OK

    start_idx = (args.start - 1) if args.start is not None and args.start > 0 else None
    if get_ui_mode() == "complex":
        print("\n".join(render_complex_chromatogram(td, start_idx=start_idx, window_bases=args.width, width=72)))
    else:
        print("\n".join(render_basic_sequence_preview(td, start_idx=start_idx, window_bases=args.width, width=78)))
    return 0


def _cmd_pipeline(args: argparse.Namespace) -> int:
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1
    summary = run_pipeline(
        work_dir,
        preset=args.preset,
        out_dir=args.out_dir,
        do_recall=not args.no_recall,
        do_assemble=not args.no_assemble,
        do_blast=bool(args.with_blast),
        do_report=not args.no_report,
        blast_db_path=args.db_path,
    )
    if args.json:
        print(json.dumps(summary.to_dict(), indent=2, ensure_ascii=False))
    else:
        print(
            f"[+] Pipeline ({summary.preset}): {summary.passed_samples}/{summary.total_samples} PASS "
            f"| recalled={summary.recalled_count} | trimmed={summary.trimmed_count} "
            f"| assembled={summary.assembled_pairs} -> {summary.out_dir}"
        )
        if summary.manifest_path:
            print(f"    manifest: {summary.manifest_path}")
    return EXIT_ERROR if summary.errors else EXIT_OK


def _cmd_screen(args: argparse.Namespace) -> int:
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1
    if args.files:
        targets = _resolve_input_files(args.files, work_dir)
        if targets is None:
            return 1
    else:
        targets = _list_qc_candidates(work_dir)
    primers = load_primers_fasta(args.primers) if args.primers else None
    vectors = load_primers_fasta(args.vectors) if args.vectors else DEFAULT_VECTOR_SEEDS
    results = [screen_file(p, primers=primers, vectors=vectors) for p in targets]
    if args.json:
        payload = [
            {
                "filename": r.filename,
                "length": r.length,
                "dye_blobs": r.dye_blobs,
                "mixed_template": r.mixed_template,
                "mixed_fraction": r.mixed_fraction,
                "vector_hits": r.vector_hits,
                "primer_hits": r.primer_hits,
                "flags": r.flags,
            }
            for r in results
        ]
        print(json.dumps(payload, indent=2, ensure_ascii=False))
    else:
        for r in results:
            flag_str = ", ".join(r.flags) if r.flags else "OK"
            print(f"  {r.filename:<34} {r.length:>6} bp  {flag_str}")
    return 0


def _cmd_deconvolve(args: argparse.Namespace) -> int:
    cand = Path(args.file).expanduser()
    if not cand.is_file():
        print(f"[!] Dosya bulunamadı: {args.file}", file=sys.stderr)
        return 1
    ref_p = Path(args.ref).expanduser() if args.ref else None
    if ref_p is not None and not ref_p.is_file():
        print(f"[!] Referans FASTA bulunamadı: {args.ref}", file=sys.stderr)
        return 1
    res = deconvolve_ab1(cand, ref_fasta=ref_p, ratio_threshold=args.ratio)
    if args.json:
        print(
            json.dumps(
                {
                    "filename": res.filename,
                    "has_frameshift": res.has_frameshift,
                    "shift_pos": res.shift_pos,
                    "mixed_peak_count": res.mixed_peak_count,
                    "mixed_peak_fraction": res.mixed_peak_fraction,
                    "estimated_indel_size": res.estimated_indel_size,
                    "primary_seq": res.primary_seq,
                    "secondary_seq": res.secondary_seq,
                    "allele_1": res.allele_1,
                    "allele_2": res.allele_2,
                },
                indent=2,
                ensure_ascii=False,
            )
        )
    else:
        print(
            f"[+] {res.filename}: frameshift={res.has_frameshift} shift_pos={res.shift_pos} "
            f"mixed={res.mixed_peak_count} ({res.mixed_peak_fraction * 100:.1f}%) "
            f"est_indel={res.estimated_indel_size}"
        )
    return 0


def _cmd_plate(args: argparse.Namespace) -> int:
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1
    if args.action == "rename":
        if not args.sheet:
            print("[!] rename için --sheet <dosya> gerekli.", file=sys.stderr)
            return 1
        sheet_p = Path(args.sheet).expanduser()
        if not sheet_p.is_file():
            print(f"[!] SampleSheet bulunamadı: {args.sheet}", file=sys.stderr)
            return 1
        plans = plan_renames(work_dir, sheet_p)
        applied = apply_renames(plans, dry_run=not args.apply)
        if args.json:
            print(
                json.dumps(
                    {
                        "dry_run": not args.apply,
                        "applied": applied,
                        "plans": [
                            {
                                "well": pl.well,
                                "src": pl.src.name,
                                "dst": pl.dst.name,
                                "conflict": pl.conflict,
                            }
                            for pl in plans
                        ],
                    },
                    indent=2,
                    ensure_ascii=False,
                )
            )
        else:
            mode_lbl = "APPLIED" if args.apply else "DRY-RUN"
            print(f"[{mode_lbl}] {len(plans)} match(es), applied={applied}")
            for pl in plans:
                c_tag = " [CONFLICT]" if pl.conflict else ""
                print(f"  {pl.well}: {pl.src.name} -> {pl.dst.name}{c_tag}")
        return 0

    sheet_map = load_samplesheet(args.sheet) if args.sheet else None
    results, _ = analyze_directory(work_dir, write_reports=False, include_fastq=True)
    out_cand = Path(args.out).expanduser()
    out_path = out_cand if out_cand.is_absolute() else (work_dir / out_cand)
    written = export_resequence_list(results, out_path, samplesheet=sheet_map)
    failed_cnt = sum(1 for r in results if not r.passed)
    if args.json:
        print(json.dumps({"failed_count": failed_cnt, "out_path": str(written)}, indent=2))
    else:
        print(f"[+] Re-sequence list ({failed_cnt} failed) -> {written}")
    return 0


def _cmd_export(args: argparse.Namespace) -> int:
    work_dir = Path(args.dir).expanduser().resolve()
    if not work_dir.is_dir():
        print(f"[!] Geçerli bir klasör değil: {work_dir}", file=sys.stderr)
        return 1
    out_cand = Path(args.out_dir).expanduser()
    out_dir = out_cand if out_cand.is_absolute() else (work_dir / out_cand)
    bundle = export_multifasta_bundle(
        work_dir,
        out_dir,
        only_passed=not args.all,
        ref_fasta=args.ref,
        template=args.template,
        run_msa=bool(args.msa),
    )
    if args.json:
        print(
            json.dumps(
                {
                    "count": bundle.count,
                    "revcomp_count": bundle.revcomp_count,
                    "fasta_path": str(bundle.fasta_path),
                    "metadata_path": str(bundle.metadata_path),
                    "template_path": str(bundle.template_path) if bundle.template_path else None,
                    "msa_path": str(bundle.msa_path) if bundle.msa_path else None,
                    "msa_tool": bundle.msa_tool,
                    "warning": bundle.warning,
                },
                indent=2,
                ensure_ascii=False,
            )
        )
    else:
        print(
            f"[+] Exported {bundle.count} sequence(s) (revcomp={bundle.revcomp_count}) -> {bundle.fasta_path}"
        )
        if bundle.template_path:
            print(f"    template: {bundle.template_path}")
        if bundle.warning:
            print(f"    [i] {bundle.warning}")
    return 0


def _cmd_doctor(args: argparse.Namespace) -> int:
    info = collect_diagnostics(check_network=bool(getattr(args, "check_network", False)))
    if args.json:
        print(json.dumps(info, indent=2, ensure_ascii=False))
    else:
        print(format_diagnostics(info))
    return 0


def _cmd_describe(args: argparse.Namespace) -> int:
    target = args.target_command
    want_presets = bool(args.presets)
    want_providers = bool(args.providers)
    try:
        cli_data = describe_cli(target) if (target is not None or (not want_presets and not want_providers)) else None
        presets = describe_presets() if want_presets else None
        providers = describe_providers() if want_providers else None
    except KeyError as exc:
        msg = str(exc).strip("'\"")
        if args.json:
            emit_json(
                make_envelope(
                    "describe",
                    ok=False,
                    exit_code=EXIT_USAGE,
                    errors=[make_error("UNKNOWN_COMMAND", msg)],
                )
            )
        else:
            print(f"[!] {msg}", file=sys.stderr)
        return EXIT_USAGE

    payload_data: Dict[str, Any] = {}
    if cli_data is not None:
        payload_data["commands"] = cli_data["commands"]
    if presets is not None:
        payload_data["presets"] = presets
    if providers is not None:
        payload_data["providers"] = providers

    summary: Dict[str, Any] = {}
    if cli_data is not None:
        summary["commands"] = len(cli_data["commands"])
    if presets is not None:
        summary["presets"] = len(presets)
    if providers is not None:
        summary["providers"] = len(providers)

    if args.json:
        emit_json(
            make_envelope(
                "describe",
                ok=True,
                exit_code=EXIT_OK,
                summary=summary,
                data=payload_data,
            )
        )
    else:
        print(format_describe_text(cli_data=cli_data, presets=presets, providers=providers))
    return EXIT_OK


def _cmd_inspect(args: argparse.Namespace) -> int:
    try:
        info = inspect_path(args.path, max_files=max(1, int(args.max_files)))
    except FileNotFoundError as exc:
        msg = str(exc)
        if args.json:
            emit_json(
                make_envelope(
                    "inspect",
                    ok=False,
                    exit_code=EXIT_NOT_FOUND,
                    errors=[make_error("PATH_NOT_FOUND", msg)],
                )
            )
        else:
            print(f"[!] {msg}", file=sys.stderr)
        return EXIT_NOT_FOUND

    if args.json:
        emit_json(
            make_envelope(
                "inspect",
                ok=True,
                exit_code=EXIT_OK,
                summary={
                    "target": info["target"],
                    **info["counts"],
                    "qc_pass": info["qc_summary"]["pass"],
                    "qc_fail": info["qc_summary"]["fail"],
                },
                data=info,
                uncertainty_flags=info["uncertainty_flags"],
                suggested_next_commands=info["suggested_next_commands"],
            )
        )
    else:
        print(format_inspect_text(info))
    return EXIT_OK


def _cmd_mcp(args: argparse.Namespace) -> int:
    want_list = bool(getattr(args, "list_tools", False))
    want_config = bool(getattr(args, "config_snippet", False))
    use_json = bool(getattr(args, "json", False))

    if want_list or want_config:
        data: Dict[str, Any] = {}
        summary: Dict[str, Any] = {"mcp_available": is_mcp_available()}
        if want_list:
            tools = list_mcp_tools()
            data["tools"] = tools
            summary["tool_count"] = len(tools)
        if want_config:
            snippet = build_config_snippet()
            data["config_snippet"] = snippet
            if not want_list:
                data.update(snippet)
        if use_json:
            emit_json(
                make_envelope(
                    "mcp",
                    ok=True,
                    exit_code=EXIT_OK,
                    summary=summary,
                    data=data,
                )
            )
        else:
            if want_list:
                tools = data["tools"]
                print(f"sanger-cli MCP tools ({len(tools)}):")
                print("─" * 52)
                for tool in tools:
                    print(f"  {tool['name']:<22} : {tool['description']}")
            if want_config:
                if want_list:
                    print("")
                print(json.dumps(data["config_snippet"], indent=2, ensure_ascii=False))
        return EXIT_OK

    return run_stdio_server()


def _cmd_init_agent(args: argparse.Namespace) -> int:
    use_json = bool(getattr(args, "json", False))
    try:
        res = init_agent_files(
            target=args.target,
            out_dir=args.out_dir,
            force=bool(getattr(args, "force", False)),
        )
    except (ValueError, FileNotFoundError, OSError) as exc:
        msg = str(exc)
        if use_json:
            emit_json(
                make_envelope(
                    "init-agent",
                    ok=False,
                    exit_code=EXIT_ERROR,
                    errors=[make_error("INIT_AGENT_ERROR", msg)],
                )
            )
        else:
            print(f"[!] {msg}", file=sys.stderr)
        return EXIT_ERROR

    if use_json:
        emit_json(
            make_envelope(
                "init-agent",
                ok=True,
                exit_code=EXIT_OK,
                summary={
                    "target": res["target"],
                    "out_dir": res["out_dir"],
                    "force": res["force"],
                    "written_count": len(res["written"]),
                    "skipped_count": len(res["skipped_existing"]),
                },
                data={
                    "target": res["target"],
                    "out_dir": res["out_dir"],
                    "force": res["force"],
                    "written": res["written"],
                    "skipped_existing": res["skipped_existing"],
                },
                artifacts=res["artifacts"],
            )
        )
    else:
        print(format_init_agent_text(res))
    return EXIT_OK


def _cmd_completion(args: argparse.Namespace) -> int:
    print(generate_completion_script(args.shell), end="")
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    _configure_windows_console()
    raw_argv = list(sys.argv[1:] if argv is None else argv)

    pre_parser = argparse.ArgumentParser(add_help=False)
    pre_parser.add_argument("--lang", choices=["tr", "en"], default=None)
    pre_parser.add_argument("--ui", choices=["basic", "complex"], default=None)
    pre_parser.add_argument("--no-input", action="store_true", default=False)
    pre_args, remaining_argv = pre_parser.parse_known_args(raw_argv)
    want_json = "--json" in raw_argv
    init_lang(cli_lang=pre_args.lang)
    init_ui_mode(cli_mode=pre_args.ui)

    if remaining_argv and remaining_argv[0] in _SUBCOMMANDS:
        cmd = remaining_argv[0]
        sub_parsers = build_subcommand_parsers()
        sub_args = sub_parsers[cmd].parse_intermixed_args(remaining_argv[1:])
        if cmd == "qc":
            return _cmd_qc(sub_args)
        if cmd == "recall":
            return _cmd_recall(sub_args)
        if cmd == "convert":
            return _cmd_convert(sub_args)
        if cmd == "blast":
            return _cmd_blast(sub_args)
        if cmd == "assemble":
            return _cmd_assemble(sub_args)
        if cmd == "variant":
            return _cmd_variant(sub_args)
        if cmd == "report":
            return _cmd_report(sub_args)
        if cmd == "update":
            return _cmd_update(sub_args)
        if cmd == "trace":
            return _cmd_trace(sub_args)
        if cmd == "pipeline":
            return _cmd_pipeline(sub_args)
        if cmd == "screen":
            return _cmd_screen(sub_args)
        if cmd == "deconvolve":
            return _cmd_deconvolve(sub_args)
        if cmd == "plate":
            return _cmd_plate(sub_args)
        if cmd == "export":
            return _cmd_export(sub_args)
        if cmd == "doctor":
            return _cmd_doctor(sub_args)
        if cmd == "completion":
            return _cmd_completion(sub_args)
        if cmd == "describe":
            return _cmd_describe(sub_args)
        if cmd == "inspect":
            return _cmd_inspect(sub_args)
        if cmd == "mcp":
            return _cmd_mcp(sub_args)
        if cmd == "init-agent":
            return _cmd_init_agent(sub_args)

    parser = build_parser()
    args = parser.parse_args(raw_argv)

    raw_dir = args.dir_flag or args.target_dir or "."
    work_dir = Path(raw_dir).expanduser().resolve()
    if not work_dir.is_dir():
        print(t("cli.err.invalid_dir", work_dir=work_dir), file=sys.stderr)
        return 1

    if args.qc_files:
        resolved = _resolve_input_files(args.qc_files, work_dir)
        if resolved is None:
            return 1
        results, reports = analyze_files(resolved, out_dir=work_dir, write_txt=True)
        _print_qc_table(results)
        if reports:
            print(t("cli.msg.reports", r0=reports[0], r1=reports[1]))
        return 0

    if args.qc:
        results, reports = analyze_directory(work_dir, write_reports=True, include_fastq=True)
        _print_qc_table(results)
        if reports:
            print(t("cli.msg.reports", r0=reports[0], r1=reports[1]))
        return 0

    if args.convert:
        if args.convert == "ab1_to_fasta":
            outs = batch_ab1_to_fasta(work_dir, min_q=args.min_q)
            dest_label = work_dir / "fasta"
        elif args.convert == "ab1_to_fastq":
            outs = batch_ab1_to_fastq(work_dir)
            dest_label = work_dir / "fastq"
        else:
            outs = batch_fasta_to_fastq(work_dir, default_q=args.default_q)
            dest_label = work_dir / "fastq"
        print(t("cli.msg.converted", count=len(outs), dest=dest_label))
        return 0

    if args.blast:
        ab1_files = sorted(p for p in work_dir.iterdir() if p.is_file() and p.suffix.lower() == ".ab1")
        target_files = ab1_files if ab1_files else _scan_blast_candidates(work_dir)
        samples, qc_map = _extract_samples_and_qc(target_files, work_dir)
        if not samples:
            print(t("cli.err.no_blast_files"))
            return 1
        out_candidate = Path(args.out_xlsx).expanduser()
        out_xlsx = out_candidate if out_candidate.is_absolute() else (work_dir / out_candidate)
        _res, path = run_blast_batch(
            samples,
            out_xlsx=out_xlsx,
            database=args.db,
            entrez_query=args.entrez,
            hitlist_size=args.hits,
            progress_cb=lambda i, n, name: print(f"  [{i}/{n}] {name}"),
            qc_map=qc_map,
            provider=args.provider,
            db_path=args.db_path,
            api_key=args.api_key,
            workers=args.workers,
        )
        print(f"[+] Excel kaydedildi: {path}")
        return 0

    if pre_args.no_input or not sys.stdin.isatty():
        msg = (
            "Interactive mode requires a TTY. "
            "Use an explicit subcommand (e.g. 'qc', 'pipeline', 'recall', 'doctor') or remove --no-input."
        )
        if want_json:
            err = make_error(
                "INTERACTIVE_REQUIRES_TTY",
                msg,
                suggested_fix="Run with an explicit subcommand such as 'sanger-cli qc <dir> --json' or 'sanger-cli doctor --json'.",
            )
            emit_json(
                make_envelope(
                    "interactive",
                    ok=False,
                    exit_code=EXIT_USAGE,
                    errors=[err],
                    suggested_next_commands=["sanger-cli --help", "sanger-cli doctor --json"],
                    command_executed=command_line_str(raw_argv),
                )
            )
        else:
            print(f"[!] INTERACTIVE_REQUIRES_TTY: {msg}", file=sys.stderr)
        return EXIT_USAGE

    return run_interactive(work_dir)

"""NCBI QBLAST (REST API) sorgulama ve Excel (.xlsx) raporlama modülü."""

from __future__ import annotations

import concurrent.futures
import re
import shutil
import threading
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple, Union

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from .i18n import get_lang, t
import requests

from .qc import SampleQC

NCBI_BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
_ORIG_REQUESTS_GET = requests.get
_ORIG_REQUESTS_POST = requests.post
_NCBI_RATE_LOCK = threading.Lock()
_LAST_NCBI_REQUEST_TS = 0.0

SUPPORTED_DATABASES: Dict[str, Tuple[str, str]] = {
    "nt": ("nt", "Nucleotide collection (Tüm organizmalar)"),
    "core_nt": ("core_nt", "Core nucleotide database (Hızlı, güncel)"),
    "its_refseq_fungi": ("ITS_RefSeq_Fungi", "Fungi ITS RefSeq Targeted Loci"),
    "16S_ribosomal_rna": ("16S_ribosomal_rna", "16S ribosomal RNA (Bacteria/Archaea)"),
}

NCBI_CONGESTED_RTOE_THRESHOLD = 300  # seconds (5 min)
_CONGESTED_DB_FALLBACK: Dict[str, Tuple[str, Optional[str]]] = {
    "16S_ribosomal_rna": (
        "core_nt",
        "(Bacteria[Organism] OR Archaea[Organism]) AND 16S ribosomal RNA[Title]",
    ),
    "its_refseq_fungi": (
        "core_nt",
        "Fungi[Organism] AND internal transcribed spacer[Title]",
    ),
    "nt": ("core_nt", None),
}

_STOP_WORDS_RE = re.compile(
    r"\b(?:16S|18S|28S|5\.8S|ITS1|ITS2|ITS|ribosomal|internal|transcribed|spacer|"
    r"small|large|subunit|partial|complete|sequence|gene|genome|chromosome|rRNA)\b",
    re.IGNORECASE,
)

_STRAIN_RE = re.compile(
    r"\b(?:strain|isolate|voucher|clone|cultivar|var\.?)\s+"
    r"([A-Za-z0-9._:/-]+(?:\s+[A-Za-z0-9._:/-]+)?)",
    re.IGNORECASE,
)

_INVALID_SHEET_CHARS = re.compile(r"[\\/?*\[\]:]")


@dataclass
class BlastHit:
    """Single parsed NCBI BLAST hit."""

    rank: int
    accession: str
    species: str
    strain: str
    identity_pct: float
    query_cover_pct: float
    evalue: str
    bit_score: float
    align_len: int
    mismatches: int
    gaps: int
    hit_def: str


@dataclass
class SampleBlastResult:
    """All BLAST hits for a single sample."""

    sample_name: str
    seq_length: int
    hits: List[BlastHit]
    error: Optional[str] = None
    mean_qv: Optional[float] = None
    q20_pct: Optional[float] = None
    crl20: Optional[int] = None
    clean_peak_pct: Optional[float] = None
    qc_status: str = "-"
    taxonomic_warning: str = ""


def parse_species_and_strain(hit_def: str) -> Tuple[str, str]:
    """Extract binomial species name and strain/isolate from a BLAST Hit_def string."""
    if not hit_def:
        return "-", "-"

    cleaned = hit_def.strip()
    # Strip common prefixes like PREDICTED: or UNCULTURED
    cleaned = re.sub(r"^(?:PREDICTED:\s*|TPA_inf:\s*|MAG:\s*)", "", cleaned, flags=re.IGNORECASE)

    # Extract strain / isolate / voucher / clone
    strain = "-"
    m_strain = _STRAIN_RE.search(cleaned)
    if m_strain:
        cand = m_strain.group(1).strip()
        # Cut off if a gene/region keyword leaked into the second token
        parts = cand.split()
        if len(parts) == 2 and _STOP_WORDS_RE.match(parts[1]):
            cand = parts[0]
        if cand and not _STOP_WORDS_RE.match(cand):
            strain = cand

    # Extract species (first two tokens, handling sp. / cf. / aff.)
    tokens = cleaned.replace("[", "").replace("]", "").split()
    if not tokens:
        return "-", strain

    if tokens[0].lower() in ("uncultured", "unidentified") and len(tokens) >= 3:
        species = " ".join(tokens[:3])
    elif len(tokens) >= 2:
        if tokens[1].lower() in ("sp.", "cf.", "aff.", "subsp.", "var.") and len(tokens) >= 3:
            species = " ".join(tokens[:3])
        else:
            species = f"{tokens[0]} {tokens[1]}"
    else:
        species = tokens[0]

    species = species.rstrip(",;:")
    return species or "-", strain


def _ncbi_rate_wait(has_api_key: bool) -> None:
    """Enforce NCBI rate limit: 0.34s with API key, 1.0s without."""
    global _LAST_NCBI_REQUEST_TS
    min_interval = 0.34 if has_api_key else 1.0
    with _NCBI_RATE_LOCK:
        now = time.monotonic()
        elapsed = now - _LAST_NCBI_REQUEST_TS
        if _LAST_NCBI_REQUEST_TS > 0.0 and elapsed < min_interval:
            time.sleep(min_interval - elapsed)
        _LAST_NCBI_REQUEST_TS = time.monotonic()


def _emit_status(status_cb: Optional[Callable[[str], None]], msg: str) -> None:
    """Safely invoke an optional status callback without breaking BLAST execution."""
    if status_cb is not None:
        try:
            status_cb(msg)
        except Exception:
            pass


def _submit_qblast(
    sequence: str,
    database: str = "nt",
    entrez_query: Optional[str] = None,
    hitlist_size: int = 10,
    timeout: int = 30,
    email: Optional[str] = None,
    api_key: Optional[str] = None,
) -> Tuple[str, int]:
    """Submit a sequence to NCBI QBLAST and return (RID, RTOE)."""
    from .blast_providers import _get_http_session, get_ncbi_api_key, get_saved_email

    db_name = SUPPORTED_DATABASES.get(database, (database, ""))[0]
    resolved_email = (email or "").strip() or get_saved_email()
    resolved_api_key = (api_key or "").strip() or (get_ncbi_api_key() or "")

    payload = {
        "CMD": "Put",
        "PROGRAM": "blastn",
        "MEGABLAST": "on",
        "DATABASE": db_name,
        "QUERY": sequence,
        "HITLIST_SIZE": str(hitlist_size),
        "FORMAT_TYPE": "XML",
        "TOOL": "sanger-cli",
        "EMAIL": resolved_email,
    }
    if entrez_query:
        payload["ENTREZ_QUERY"] = entrez_query
    if resolved_api_key:
        payload["api_key"] = resolved_api_key

    _ncbi_rate_wait(bool(resolved_api_key))
    if requests.post is not _ORIG_REQUESTS_POST:
        resp = requests.post(NCBI_BLAST_URL, data=payload, timeout=timeout)
    else:
        resp = _get_http_session().post(NCBI_BLAST_URL, data=payload, timeout=timeout)
    resp.raise_for_status()
    text = resp.text

    rid_match = re.search(r"RID\s*=\s*([A-Z0-9-]+)", text)
    rtoe_match = re.search(r"RTOE\s*=\s*(\d+)", text)
    if not rid_match:
        err_match = re.search(
            r"(?:Message ID#\d+[^\n<]*|Error:\s*[^\n<]+|CPU usage[^\n<]*)",
            text,
            re.IGNORECASE,
        )
        detail = f" ({err_match.group(0).strip()})" if err_match else ""
        raise RuntimeError(f"NCBI QBLAST RID alınamadı{detail}.")

    rid = rid_match.group(1)
    rtoe = int(rtoe_match.group(1)) if rtoe_match else 10
    return rid, rtoe


def _poll_qblast(
    rid: str,
    initial_wait: int = 8,
    poll_interval: int = 10,
    max_wait_seconds: int = 300,
    timeout: int = 30,
    api_key: Optional[str] = None,
    status_cb: Optional[Callable[[str], None]] = None,
) -> str:
    """Poll NCBI QBLAST until XML results are ready."""
    from .blast_providers import _get_http_session, get_ncbi_api_key

    resolved_api_key = (api_key or "").strip() or (get_ncbi_api_key() or "")
    start_ts = time.monotonic()
    time.sleep(max(5, min(initial_wait, 15)))
    sim_elapsed = float(initial_wait)

    def _http_get(params: Dict[str, str]) -> requests.Response:
        _ncbi_rate_wait(bool(resolved_api_key))
        if requests.get is not _ORIG_REQUESTS_GET:
            return requests.get(NCBI_BLAST_URL, params=params, timeout=timeout)
        return _get_http_session().get(NCBI_BLAST_URL, params=params, timeout=timeout)

    while max(time.monotonic() - start_ts, sim_elapsed) <= max_wait_seconds:
        current_elapsed = max(time.monotonic() - start_ts, sim_elapsed)
        try:
            info_params: Dict[str, str] = {
                "CMD": "Get",
                "FORMAT_OBJECT": "SearchInfo",
                "RID": rid,
            }
            if resolved_api_key:
                info_params["api_key"] = resolved_api_key

            resp = _http_get(info_params)
            resp.raise_for_status()
            body = resp.text

            # Backward compatibility: direct XML response (e.g. unit test mocks)
            if body.lstrip().startswith("<?xml") or "<BlastOutput>" in body:
                _emit_status(status_cb, f"NCBI RID={rid} — READY")
                return body

            if "Status=FAILED" in body:
                raise RuntimeError(f"NCBI BLAST sorgusu başarısız oldu (RID={rid}).")
            if "Status=UNKNOWN" in body:
                raise RuntimeError(f"NCBI BLAST RID geçersiz veya süresi doldu (RID={rid}).")
            if "Status=READY" in body:
                _emit_status(status_cb, f"NCBI RID={rid} — READY")
                if "ThereAreHits=no" in body:
                    return '<?xml version="1.0"?><BlastOutput/>'
                xml_params: Dict[str, str] = {
                    "CMD": "Get",
                    "FORMAT_TYPE": "XML",
                    "RID": rid,
                }
                if resolved_api_key:
                    xml_params["api_key"] = resolved_api_key
                xml_resp = _http_get(xml_params)
                xml_resp.raise_for_status()
                xml_body = xml_resp.text
                if xml_body.lstrip().startswith("<?xml") or "<BlastOutput>" in xml_body:
                    return xml_body
            else:
                _emit_status(
                    status_cb,
                    f"NCBI RID={rid} — WAITING ({int(current_elapsed)}s)...",
                )
        except requests.RequestException:
            # Transient network error: retry after polite wait
            _emit_status(
                status_cb,
                f"NCBI RID={rid} — WAITING ({int(current_elapsed)}s)...",
            )

        time.sleep(poll_interval)
        sim_elapsed += poll_interval

    raise TimeoutError(f"NCBI BLAST zaman aşımı ({max_wait_seconds}s, RID={rid}).")


ncbi_submit_qblast = _submit_qblast
ncbi_poll_qblast = _poll_qblast


def _parse_blast_xml(xml_text: str, max_hits: int = 10) -> List[BlastHit]:
    """Parse NCBI BLAST XML output into a list of BlastHit objects."""
    root = ET.fromstring(xml_text)
    qlen_el = root.find(".//BlastOutput_query-len")
    query_len = int(qlen_el.text) if qlen_el is not None and qlen_el.text else 1

    hits: List[BlastHit] = []
    for idx, hit_el in enumerate(root.findall(".//Hit")[:max_hits], 1):
        accession = (hit_el.findtext("Hit_accession") or "").strip()
        hit_def = (hit_el.findtext("Hit_def") or "").strip()
        if not accession:
            hit_id = (hit_el.findtext("Hit_id") or "").strip()
            parts = hit_id.split("|")
            accession = parts[3] if len(parts) >= 4 else hit_id

        hsp = hit_el.find(".//Hsp")
        if hsp is None:
            continue

        identity = int(hsp.findtext("Hsp_identity") or 0)
        align_len = max(1, int(hsp.findtext("Hsp_align-len") or 1))
        gaps = int(hsp.findtext("Hsp_gaps") or 0)
        q_from = int(hsp.findtext("Hsp_query-from") or 1)
        q_to = int(hsp.findtext("Hsp_query-to") or 1)
        evalue = (hsp.findtext("Hsp_evalue") or "0").strip()
        bit_score = round(float(hsp.findtext("Hsp_bit-score") or 0.0), 1)

        mismatches = max(0, align_len - identity - gaps)
        identity_pct = round((identity / align_len) * 100.0, 2)
        query_cover_pct = round(
            min(100.0, ((abs(q_to - q_from) + 1) / max(1, query_len)) * 100.0), 2
        )

        species, strain = parse_species_and_strain(hit_def)
        hits.append(
            BlastHit(
                rank=idx,
                accession=accession,
                species=species,
                strain=strain,
                identity_pct=identity_pct,
                query_cover_pct=query_cover_pct,
                evalue=evalue,
                bit_score=bit_score,
                align_len=align_len,
                mismatches=mismatches,
                gaps=gaps,
                hit_def=hit_def,
            )
        )

    return hits


_IUPAC_TO_ACGTN = str.maketrans("URYSWKMBDHV", "TNNNNNNNNNN")
_NON_ACGTN_RE = re.compile(r"[^ACGTN]")


def clean_dna_sequence(sequence: str) -> str:
    """Normalize a DNA/RNA sequence to uppercase ACGTN, mapping U->T and IUPAC codes to N."""
    return _NON_ACGTN_RE.sub("", sequence.upper().translate(_IUPAC_TO_ACGTN))


def blast_sequence(
    sequence: str,
    database: str = "nt",
    entrez_query: Optional[str] = None,
    hitlist_size: int = 10,
    max_retries: int = 1,
    email: Optional[str] = None,
    api_key: Optional[str] = None,
    status_cb: Optional[Callable[[str], None]] = None,
) -> List[BlastHit]:
    """Query NCBI BLAST for a DNA sequence and return up to `hitlist_size` BlastHits."""
    clean_seq = clean_dna_sequence(sequence)
    if len(clean_seq) < 20:
        raise ValueError("BLAST sorgusu için dizi en az 20 baz uzunluğunda olmalıdır.")

    last_err: Optional[Exception] = None
    for attempt in range(max_retries + 1):
        try:
            rid, rtoe = _submit_qblast(
                clean_seq,
                database=database,
                entrez_query=entrez_query,
                hitlist_size=hitlist_size,
                email=email,
                api_key=api_key,
            )
            if rtoe > NCBI_CONGESTED_RTOE_THRESHOLD:
                fallback = _CONGESTED_DB_FALLBACK.get(database)
                if fallback is None:
                    db_lower = database.lower()
                    fallback = next(
                        (val for key, val in _CONGESTED_DB_FALLBACK.items() if key.lower() == db_lower),
                        None,
                    )
                if fallback is not None:
                    fb_db, fb_entrez = fallback
                    if entrez_query and fb_entrez:
                        merged_entrez: Optional[str] = f"({entrez_query}) AND ({fb_entrez})"
                    else:
                        merged_entrez = entrez_query or fb_entrez
                    _emit_status(
                        status_cb,
                        f"NCBI {database} kuyruğu yoğun (~{max(1, rtoe // 60)} dk) → {fb_db} ile hızlı sorgulanıyor...",
                    )
                    rid, rtoe = _submit_qblast(
                        clean_seq,
                        database=fb_db,
                        entrez_query=merged_entrez,
                        hitlist_size=hitlist_size,
                        email=email,
                        api_key=api_key,
                    )
            _emit_status(status_cb, f"NCBI RID={rid} (~{rtoe}s)...")
            poll_kwargs: Dict[str, object] = {
                "initial_wait": max(5, min(rtoe, 15)),
                "api_key": api_key,
            }
            if status_cb is not None:
                poll_kwargs["status_cb"] = status_cb
            xml_text = _poll_qblast(rid, **poll_kwargs)  # type: ignore[arg-type]
            return _parse_blast_xml(xml_text, max_hits=hitlist_size)
        except Exception as exc:
            last_err = exc
            if attempt < max_retries:
                time.sleep(5)

    raise RuntimeError(f"NCBI BLAST hatası: {last_err}")


def sanitize_sheet_name(name: str, existing: set[str]) -> str:
    """Create a valid, unique Excel sheet name (<= 31 chars, no \\ / ? * [ ] :, no edge quotes)."""
    base = _INVALID_SHEET_CHARS.sub("_", name).strip().strip("'").strip()
    base = base[:31].strip().strip("'").strip() or "Ornek"
    existing_lower = {e.lower() for e in existing}
    candidate = base
    suffix_idx = 2
    while candidate.lower() in existing_lower:
        suffix = f"_{suffix_idx}"
        prefix = base[: 31 - len(suffix)].rstrip("'")
        candidate = f"{prefix or 'Ornek'}{suffix}"[:31]
        suffix_idx += 1
    existing.add(candidate)
    return candidate


def _style_worksheet(
    ws: openpyxl.worksheet.worksheet.Worksheet,
    header_row: int = 1,
) -> None:
    """Apply dark blue header styling, freeze panes, and auto column widths."""
    header_fill = PatternFill(start_color="1F4E79", end_color="1F4E79", fill_type="solid")
    header_font = Font(color="FFFFFF", bold=True, size=11)
    header_align = Alignment(horizontal="center", vertical="center", wrap_text=True)

    ws.freeze_panes = f"A{header_row + 1}"
    ws.row_dimensions[header_row].height = 24

    for cell in ws[header_row]:
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = header_align

    for col in ws.iter_cols(min_row=header_row):
        col_letter = get_column_letter(col[0].column)
        max_len = 0
        for cell in col:
            val = str(cell.value or "")
            if len(val) > max_len:
                max_len = len(val)
        ws.column_dimensions[col_letter].width = min(max(max_len + 4, 12), 55)


def export_blast_excel(
    results: Sequence[SampleBlastResult],
    out_xlsx: Union[str, Path],
    provider: str = "ncbi",
    database: Optional[str] = None,
) -> Path:
    """Export BLAST results to an Excel workbook with an 'Özet' sheet and per-sample sheets."""
    from .blast_providers import get_provider_label, get_provider_spec

    prov_key = (provider or "ncbi").strip().lower()
    prov_label = get_provider_label(prov_key)
    spec = get_provider_spec(prov_key)
    db_label = database or (spec.default_db if spec else "-")

    wb = openpyxl.Workbook()
    ws_summary = wb.active
    summary_sheet_name = t("blast.sheet.summary")
    ws_summary.title = summary_sheet_name

    summary_headers = [
        t("blast.sum.col.sample"),
        t("blast.sum.col.length"),
        t("blast.sum.col.mean_qv"),
        t("blast.sum.col.q20"),
        t("blast.sum.col.crl20"),
        t("blast.sum.col.clean_peak"),
        t("blast.sum.col.qc_status"),
        t("blast.sum.col.top1_acc"),
        t("blast.sum.col.top1_species"),
        t("blast.sum.col.top1_strain"),
        t("blast.sum.col.top1_id"),
        t("blast.sum.col.top1_cov"),
        t("blast.sum.col.top1_eval"),
        t("blast.sum.col.error"),
        "Taksonomik Uyarı" if get_lang() == "tr" else "Taxonomic Warning",
    ]
    ws_summary.append(summary_headers)

    used_names: set[str] = {summary_sheet_name}
    sample_headers = [
        t("blast.samp.col.rank"),
        t("blast.samp.col.acc"),
        t("blast.samp.col.species"),
        t("blast.samp.col.strain"),
        t("blast.samp.col.id"),
        t("blast.samp.col.cov"),
        t("blast.samp.col.eval"),
        t("blast.samp.col.bitscore"),
        t("blast.samp.col.align_len"),
        t("blast.samp.col.title"),
    ]
    banner_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
    banner_font = Font(color="1F4E79", bold=True, size=11)
    banner_align = Alignment(horizontal="left", vertical="center")

    for res in results:
        mean_qv_val: Union[float, str] = round(res.mean_qv, 2) if res.mean_qv is not None else "-"
        q20_val: Union[float, str] = round(res.q20_pct, 1) if res.q20_pct is not None else "-"
        crl20_val: Union[int, str] = res.crl20 if res.crl20 is not None else "-"
        cpk_val: Union[float, str] = (
            round(res.clean_peak_pct, 1) if res.clean_peak_pct is not None else "-"
        )
        qc_status_val = res.qc_status or "-"

        if res.hits:
            top = res.hits[0]
            ws_summary.append(
                [
                    res.sample_name,
                    res.seq_length,
                    mean_qv_val,
                    q20_val,
                    crl20_val,
                    cpk_val,
                    qc_status_val,
                    top.accession,
                    top.species,
                    top.strain,
                    top.identity_pct,
                    top.query_cover_pct,
                    top.evalue,
                    res.error or "-",
                    res.taxonomic_warning or "-",
                ]
            )
        else:
            ws_summary.append(
                [
                    res.sample_name,
                    res.seq_length,
                    mean_qv_val,
                    q20_val,
                    crl20_val,
                    cpk_val,
                    qc_status_val,
                    t("blast.err.label") if res.error else "-",
                    res.error or t("blast.no_match"),
                    "-",
                    0.0,
                    0.0,
                    "-",
                    res.error or "-",
                    res.taxonomic_warning or "-",
                ]
            )

        sheet_title = sanitize_sheet_name(res.sample_name, used_names)
        ws_sample = wb.create_sheet(title=sheet_title)

        qv_str = f"{res.mean_qv:.2f}" if res.mean_qv is not None else "-"
        q20_str = f"{res.q20_pct:.1f}%" if res.q20_pct is not None else "-"
        crl_str = f"{res.crl20} bp" if res.crl20 is not None else "-"
        cpk_str = f"{res.clean_peak_pct:.1f}%" if res.clean_peak_pct is not None else "-"
        banner_text = t(
            "blast.banner",
            sample_name=res.sample_name,
            seq_length=res.seq_length,
            qv_str=qv_str,
            q20_str=q20_str,
            crl_str=crl_str,
            cpk_str=cpk_str,
            qc_status_val=qc_status_val,
        ) + t(
            "blast.banner_provider",
            provider_label=prov_label,
            db_label=db_label,
        )
        ws_sample.append([banner_text])
        ws_sample.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(sample_headers))
        ws_sample.row_dimensions[1].height = 24
        banner_cell = ws_sample.cell(row=1, column=1)
        banner_cell.fill = banner_fill
        banner_cell.font = banner_font
        banner_cell.alignment = banner_align

        ws_sample.append([])  # Row 2: blank separator
        ws_sample.append(sample_headers)  # Row 3: table header

        if res.hits:
            for hit in res.hits:
                ws_sample.append(
                    [
                        hit.rank,
                        hit.accession,
                        hit.species,
                        hit.strain,
                        hit.identity_pct,
                        hit.query_cover_pct,
                        hit.evalue,
                        hit.bit_score,
                        hit.align_len,
                        hit.hit_def,
                    ]
                )
        else:
            ws_sample.append([1, "-", res.error or t("blast.no_match"), "-", 0, 0, "-", 0, 0, "-"])

        _style_worksheet(ws_sample, header_row=3)

    _style_worksheet(ws_summary, header_row=1)

    out_path = Path(out_xlsx)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(str(out_path))
    return out_path


def compute_taxonomic_warning(hits: Sequence[BlastHit]) -> str:
    """Flag potential species complex / taxonomic ambiguity within 1.0% of top hit identity."""
    if not hits:
        return ""
    top_id = hits[0].identity_pct
    close_species: List[str] = []
    seen: set[str] = set()
    for hit in hits:
        if (top_id - hit.identity_pct) <= 1.0:
            sp = (hit.species or "").strip()
            if sp and sp != "-" and sp not in seen:
                seen.add(sp)
                close_species.append(sp)
    if len(close_species) > 1:
        preview = ", ".join(close_species[:4])
        if len(close_species) > 4:
            preview += ", ..."
        return f"Species complex / ambiguous ({preview})"
    return ""


def _build_sample_result(
    name: str,
    seq: str,
    hits: List[BlastHit],
    error: Optional[str],
    qc: Optional[SampleQC],
) -> SampleBlastResult:
    mean_qv = qc.mean_qv if qc is not None else None
    q20_pct = qc.q20_pct if qc is not None else None
    crl20 = qc.crl20 if qc is not None else None
    clean_peak_pct = qc.clean_peak_pct if qc is not None else None
    if qc is not None:
        qc_status = t("qc.status.pass") if qc.passed else t("qc.status.fail")
        if qc.is_recalled:
            qc_status += " [R]"
    else:
        qc_status = "-"
    return SampleBlastResult(
        sample_name=name,
        seq_length=len(seq),
        hits=hits,
        error=error,
        mean_qv=mean_qv,
        q20_pct=q20_pct,
        crl20=crl20,
        clean_peak_pct=clean_peak_pct,
        qc_status=qc_status,
        taxonomic_warning=compute_taxonomic_warning(hits),
    )


def run_blast_batch(
    samples: Sequence[Tuple[str, str]],
    out_xlsx: Union[str, Path],
    database: Optional[str] = None,
    entrez_query: Optional[str] = None,
    hitlist_size: int = 10,
    progress_cb: Optional[Callable[[int, int, str], None]] = None,
    qc_map: Optional[Dict[str, SampleQC]] = None,
    provider: str = "ncbi",
    db_path: Optional[str] = None,
    api_key: Optional[str] = None,
    workers: Optional[int] = None,
    email: Optional[str] = None,
    status_cb: Optional[Callable[[str], None]] = None,
) -> Tuple[List[SampleBlastResult], Path]:
    """Run BLAST/identification for (sample_name, sequence) pairs concurrently and export to Excel."""
    from . import _backend
    from .blast_providers import (
        EbiRateLimitError,
        _is_blast_db,
        compute_workers,
        get_provider_spec,
        match_fasta_batch,
        query_provider,
    )

    prov = (provider or "ncbi").strip().lower()
    spec = get_provider_spec(prov)
    resolved_db = database or (spec.default_db if spec else "nt")
    resolved_db_path = db_path or (spec.db_path if spec and spec.is_custom else None)
    total = len(samples)
    ordered_results: List[Optional[SampleBlastResult]] = [None] * total

    _fasta_exts = {".fasta", ".fas", ".fa", ".fna", ".gz"}
    use_rust_fasta_batch = False
    db_p: Optional[Path] = None
    if (
        total > 0
        and prov != "ncbi"
        and resolved_db_path
        and _backend.is_rust_active()
    ):
        candidate_p = Path(resolved_db_path).expanduser()
        if (
            candidate_p.is_file()
            and candidate_p.suffix.lower() in _fasta_exts
            and not _is_blast_db(str(candidate_p))
            and not shutil.which("blastn")
            and not shutil.which("vsearch")
        ):
            use_rust_fasta_batch = True
            db_p = candidate_p

    if use_rust_fasta_batch and db_p is not None:
        short_err = "BLAST sorgusu için dizi en az 20 baz uzunluğunda olmalıdır."
        valid_items: List[Tuple[int, str, str]] = []
        completed = 0
        for idx, (name, seq) in enumerate(samples):
            if len(clean_dna_sequence(seq)) < 20:
                qc = qc_map.get(name) if qc_map else None
                ordered_results[idx] = _build_sample_result(name, seq, [], short_err, qc)
                completed += 1
                if progress_cb:
                    progress_cb(completed, total, name)
            else:
                valid_items.append((idx, name, seq))

        if valid_items:
            try:
                batch_hits = match_fasta_batch(
                    [seq for _, _, seq in valid_items],
                    db_p,
                    provider=prov,
                    hitlist_size=hitlist_size,
                )
                for (idx, name, seq), hits in zip(valid_items, batch_hits):
                    qc = qc_map.get(name) if qc_map else None
                    ordered_results[idx] = _build_sample_result(name, seq, hits, None, qc)
                    completed += 1
                    if progress_cb:
                        progress_cb(completed, total, name)
            except Exception as exc:
                for idx, name, seq in valid_items:
                    qc = qc_map.get(name) if qc_map else None
                    ordered_results[idx] = _build_sample_result(name, seq, [], str(exc), qc)
                    completed += 1
                    if progress_cb:
                        progress_cb(completed, total, name)
    elif total > 0:
        effective_workers = compute_workers(prov, total, workers=workers)
        progress_lock = threading.Lock()
        completed = 0
        ebi_block_error: Optional[str] = None

        def _run_one(idx: int, name: str, seq: str) -> Tuple[int, SampleBlastResult]:
            nonlocal completed, ebi_block_error
            qc = qc_map.get(name) if qc_map else None
            if prov == "ebi":
                with progress_lock:
                    blocked_msg = ebi_block_error
                if blocked_msg is not None:
                    res = _build_sample_result(name, seq, [], blocked_msg, qc)
                    if progress_cb:
                        with progress_lock:
                            completed += 1
                            progress_cb(completed, total, name)
                    return idx, res
            try:
                query_kwargs: Dict[str, object] = {
                    "provider": prov,
                    "database": resolved_db,
                    "entrez_query": entrez_query,
                    "hitlist_size": hitlist_size,
                    "db_path": resolved_db_path,
                    "api_key": api_key,
                    "email": email,
                }
                if status_cb is not None:
                    query_kwargs["status_cb"] = lambda msg, _name=name: _emit_status(
                        status_cb, f"{_name}: {msg}"
                    )
                hits = query_provider(seq, **query_kwargs)  # type: ignore[arg-type]
                res = _build_sample_result(name, seq, hits, None, qc)
            except EbiRateLimitError as exc:
                msg = str(exc)
                if prov == "ebi":
                    with progress_lock:
                        if ebi_block_error is None:
                            ebi_block_error = msg
                res = _build_sample_result(name, seq, [], msg, qc)
            except Exception as exc:
                res = _build_sample_result(name, seq, [], str(exc), qc)

            if progress_cb:
                with progress_lock:
                    completed += 1
                    progress_cb(completed, total, name)
            return idx, res

        with concurrent.futures.ThreadPoolExecutor(max_workers=effective_workers) as executor:
            futures = [
                executor.submit(_run_one, idx, name, seq)
                for idx, (name, seq) in enumerate(samples)
            ]
            for fut in concurrent.futures.as_completed(futures):
                idx, res = fut.result()
                ordered_results[idx] = res

    results = [r for r in ordered_results if r is not None]
    xlsx_path = export_blast_excel(
        results,
        out_xlsx,
        provider=prov,
        database=resolved_db,
    )
    return results, xlsx_path

"""Offline single-file interactive HTML/SVG 96-well plate + chromatogram report generator."""

from __future__ import annotations

import html
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .ab1_io import AbifRecord, read_ab1
from .qc import QCThresholds, SampleQC, analyze_fastq, evaluate_abif_record

_WELL_RE = re.compile(r"(?:^|[_\-\s.])([A-Ha-h])(0?[1-9]|1[0-2])(?:$|[_\-\s.])")
_PLATE_ROWS = ("A", "B", "C", "D", "E", "F", "G", "H")
_PLATE_COLS = tuple(range(1, 13))
_ALL_WELLS: Tuple[str, ...] = tuple(f"{r}{c:02d}" for r in _PLATE_ROWS for c in _PLATE_COLS)


def extract_well_position(name: str) -> Optional[str]:
    """Extract normalized 96-well plate coordinate (e.g. 'A01', 'E12') from filename/stem."""
    stem = Path(name).stem
    match = _WELL_RE.search(stem)
    if not match:
        return None
    row = match.group(1).upper()
    col = int(match.group(2))
    return f"{row}{col:02d}"


def _resolve_input_files(
    input_paths: Union[str, Path, Sequence[Union[str, Path]]],
) -> List[Path]:
    """Resolve file or directory inputs into a sorted list of .ab1 / .fastq files."""
    if isinstance(input_paths, (str, Path)):
        raw_items: List[Path] = [Path(input_paths)]
    else:
        raw_items = [Path(p) for p in input_paths]

    resolved: List[Path] = []
    seen: set[Path] = set()
    for item in raw_items:
        if item.is_dir():
            ab1s = sorted(
                p for p in item.iterdir()
                if p.is_file() and p.suffix.lower() == ".ab1"
            )
            candidates = ab1s or sorted(
                p for p in item.iterdir()
                if p.is_file() and p.suffix.lower() in (".fastq", ".fq")
            )
            for p in candidates:
                rp = p.resolve()
                if rp not in seen:
                    seen.add(rp)
                    resolved.append(p)
        elif item.is_file():
            rp = item.resolve()
            if rp not in seen:
                seen.add(rp)
                resolved.append(item)
    return resolved


def _assign_plate_wells(filenames: Sequence[str]) -> List[Optional[str]]:
    """Assign each sample to a unique 96-well position (A01-H12)."""
    used: set[str] = set()
    assigned: List[Optional[str]] = [None] * len(filenames)

    # First pass: honor explicit well coordinates in filenames
    for idx, fname in enumerate(filenames):
        well = extract_well_position(fname)
        if well and well not in used:
            used.add(well)
            assigned[idx] = well

    # Second pass: place remaining samples sequentially into free wells
    free_iter = (w for w in _ALL_WELLS if w not in used)
    for idx, current in enumerate(assigned):
        if current is None:
            next_well = next(free_iter, None)
            if next_well is not None:
                used.add(next_well)
                assigned[idx] = next_well

    return assigned


def _sample_qc_to_dict(
    qc: SampleQC,
    well: Optional[str],
    rec: Optional[AbifRecord],
    include_trace: bool,
) -> Dict[str, Any]:
    """Convert SampleQC and optional AbifRecord into compact JSON-serializable dict."""
    payload: Dict[str, Any] = {
        "filename": qc.filename,
        "sample_id": qc.sample_id,
        "well": well or "-",
        "length": qc.length,
        "mean_qv": round(qc.mean_qv, 2),
        "median_qv": round(qc.median_qv, 2),
        "q20_bp": qc.q20_bp,
        "q20_pct": round(qc.q20_pct, 1),
        "q30_bp": qc.q30_bp,
        "q30_pct": round(qc.q30_pct, 1),
        "crl20": qc.crl20,
        "gc_pct": round(qc.gc_pct, 1),
        "n_count": qc.n_count,
        "clean_peak_pct": round(qc.clean_peak_pct, 1) if qc.clean_peak_pct is not None else None,
        "sn_min": qc.sn_min,
        "passed": qc.passed,
        "fail_reasons": list(qc.fail_reasons),
        "has_trace": False,
    }
    if include_trace and rec is not None and rec.traces:
        payload["has_trace"] = True
        payload["seq"] = rec.sequence
        payload["quals"] = list(rec.qualities)
        payload["peaks"] = list(rec.peak_locations)
        payload["traces"] = {
            base: list(rec.traces.get(base, []))
            for base in ("G", "A", "T", "C")
        }
    return payload


def _well_color(sample: Optional[Dict[str, Any]]) -> str:
    """Return CSS fill color for a 96-well plate cell."""
    if sample is None:
        return "#e2e8f0"
    if not sample["passed"]:
        return "#ef4444"
    qv = float(sample["mean_qv"])
    if qv >= 30.0:
        return "#15803d"
    if qv >= 20.0:
        return "#22c55e"
    return "#84cc16"


def _build_plate_grid_html(
    well_to_idx: Dict[str, int],
    samples: Sequence[Dict[str, Any]],
) -> str:
    """Build static HTML table for the 96-well plate heatmap (A01-H12)."""
    header_cells = "".join(f"<th>{c:02d}</th>" for c in _PLATE_COLS)
    rows_html: List[str] = [f"<thead><tr><th></th>{header_cells}</tr></thead><tbody>"]
    for r in _PLATE_ROWS:
        cells: List[str] = [f"<th>{r}</th>"]
        for c in _PLATE_COLS:
            well = f"{r}{c:02d}"
            idx = well_to_idx.get(well)
            sample = samples[idx] if idx is not None else None
            color = _well_color(sample)
            if sample is not None:
                status = "PASS" if sample["passed"] else "FAIL"
                title = html.escape(
                    f"{well} | {sample['filename']} | QV={sample['mean_qv']} | "
                    f"Len={sample['length']} | {status}"
                )
                active_cls = " active" if idx == 0 else ""
                cells.append(
                    f'<td><button type="button" class="well-btn filled{active_cls}" '
                    f'data-idx="{idx}" data-well="{well}" title="{title}" '
                    f'style="background:{color}">{well}</button></td>'
                )
            else:
                cells.append(
                    f'<td><span class="well-btn empty" title="{well} (empty)">{well}</span></td>'
                )
        rows_html.append(f"<tr>{''.join(cells)}</tr>")
    rows_html.append("</tbody>")
    return "\n".join(rows_html)


def generate_html_report(
    input_paths: Union[str, Path, Sequence[Union[str, Path]]],
    out_html: Union[str, Path],
    thresholds: Optional[QCThresholds] = None,
    max_traces: int = 96,
) -> Path:
    """Generate a self-contained offline HTML report with 96-well heatmap and zoomable SVG chromatogram."""
    files = _resolve_input_files(input_paths)
    if not files:
        raise ValueError("Rapor oluşturmak için geçerli .ab1 veya .fastq dosyası bulunamadı.")

    th = thresholds or QCThresholds()
    wells = _assign_plate_wells([p.name for p in files])

    samples: List[Dict[str, Any]] = []
    trace_count = 0
    for idx, path in enumerate(files):
        well = wells[idx]
        if path.suffix.lower() in (".fastq", ".fq"):
            qc = analyze_fastq(path, thresholds=th)
            samples.append(_sample_qc_to_dict(qc, well, None, include_trace=False))
        else:
            rec = read_ab1(path)
            qc = evaluate_abif_record(rec, thresholds=th)
            include_trace = trace_count < max(0, int(max_traces))
            if include_trace and rec.traces:
                trace_count += 1
            samples.append(_sample_qc_to_dict(qc, well, rec, include_trace=include_trace))

    well_to_idx: Dict[str, int] = {}
    for idx, sample in enumerate(samples):
        w = sample["well"]
        if w != "-" and w not in well_to_idx:
            well_to_idx[w] = idx

    total_count = len(samples)
    pass_count = sum(1 for s in samples if s["passed"])
    fail_count = total_count - pass_count
    avg_qv = round(sum(float(s["mean_qv"]) for s in samples) / max(1, total_count), 2)
    generated_at = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    plate_table_html = _build_plate_grid_html(well_to_idx, samples)
    samples_json = json.dumps(samples, separators=(",", ":"), ensure_ascii=False)
    # Escape closing script tag if any filename ever contains </script>
    samples_json = samples_json.replace("</", "<\\/")

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Sanger CLI — 96-Well Plate &amp; Chromatogram Report</title>
<style>
  :root {{
    --bg: #f8fafc;
    --card: #ffffff;
    --border: #cbd5e1;
    --text: #0f172a;
    --muted: #475569;
    --accent: #1d4ed8;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 18px 22px 32px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    background: var(--bg);
    color: var(--text);
  }}
  header {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: center;
    gap: 12px;
    margin-bottom: 16px;
  }}
  h1 {{
    font-size: 1.25rem;
    margin: 0;
  }}
  .meta {{
    font-size: 0.85rem;
    color: var(--muted);
  }}
  .kpi-row {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
    gap: 10px;
    margin-bottom: 16px;
  }}
  .kpi {{
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 14px;
  }}
  .kpi-label {{
    font-size: 0.75rem;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 0.04em;
  }}
  .kpi-val {{
    font-size: 1.35rem;
    font-weight: 700;
    margin-top: 2px;
  }}
  .grid-layout {{
    display: grid;
    grid-template-columns: minmax(420px, 1.05fr) minmax(300px, 0.95fr);
    gap: 16px;
    margin-bottom: 16px;
  }}
  @media (max-width: 980px) {{
    .grid-layout {{ grid-template-columns: 1fr; }}
  }}
  .card {{
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 14px 16px;
  }}
  .card h2 {{
    margin: 0 0 10px;
    font-size: 1rem;
  }}
  .plate-table {{
    border-collapse: collapse;
    width: 100%;
    table-layout: fixed;
  }}
  .plate-table th {{
    font-size: 0.72rem;
    color: var(--muted);
    padding: 3px;
    text-align: center;
  }}
  .plate-table td {{
    padding: 2px;
  }}
  .well-btn {{
    display: block;
    width: 100%;
    height: 28px;
    border-radius: 5px;
    border: 1px solid rgba(15, 23, 42, 0.15);
    font-size: 0.68rem;
    font-weight: 600;
    line-height: 26px;
    text-align: center;
    padding: 0;
  }}
  .well-btn.filled {{
    color: #ffffff;
    cursor: pointer;
  }}
  .well-btn.filled:hover {{
    filter: brightness(1.08);
  }}
  .well-btn.filled.active {{
    outline: 3px solid var(--accent);
    outline-offset: 1px;
  }}
  .well-btn.empty {{
    background: #e2e8f0;
    color: #64748b;
    border-style: dashed;
  }}
  .legend {{
    display: flex;
    flex-wrap: wrap;
    gap: 12px;
    margin-top: 10px;
    font-size: 0.78rem;
    color: var(--muted);
  }}
  .legend-item {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
  }}
  .swatch {{
    width: 12px;
    height: 12px;
    border-radius: 3px;
    display: inline-block;
  }}
  .sample-select-row {{
    display: flex;
    gap: 8px;
    align-items: center;
    margin-bottom: 10px;
  }}
  select, input[type="number"] {{
    padding: 5px 8px;
    border: 1px solid var(--border);
    border-radius: 6px;
    font-size: 0.85rem;
    background: #fff;
  }}
  .metrics-grid {{
    display: grid;
    grid-template-columns: repeat(3, minmax(0, 1fr));
    gap: 8px;
  }}
  .metric-box {{
    background: #f1f5f9;
    border-radius: 6px;
    padding: 7px 9px;
  }}
  .metric-box .m-label {{
    font-size: 0.72rem;
    color: var(--muted);
  }}
  .metric-box .m-val {{
    font-size: 0.95rem;
    font-weight: 600;
  }}
  .badge {{
    display: inline-block;
    padding: 2px 8px;
    border-radius: 999px;
    font-size: 0.75rem;
    font-weight: 700;
    color: #fff;
  }}
  .badge.pass {{ background: #16a34a; }}
  .badge.fail {{ background: #dc2626; }}
  .toolbar {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    align-items: center;
    justify-content: space-between;
    margin-bottom: 8px;
  }}
  .toolbar-group {{
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    align-items: center;
    font-size: 0.82rem;
  }}
  .btn {{
    padding: 5px 10px;
    border: 1px solid var(--border);
    background: #fff;
    border-radius: 6px;
    cursor: pointer;
    font-size: 0.82rem;
    font-weight: 600;
  }}
  .btn:hover {{ background: #f1f5f9; }}
  .svg-wrap {{
    border: 1px solid var(--border);
    border-radius: 8px;
    background: #ffffff;
    overflow: hidden;
    position: relative;
    cursor: grab;
    user-select: none;
  }}
  .svg-wrap:active {{ cursor: grabbing; }}
  #chromSvg {{
    display: block;
    width: 100%;
    height: 340px;
  }}
  .no-trace {{
    padding: 40px 16px;
    text-align: center;
    color: var(--muted);
    font-size: 0.9rem;
  }}
</style>
</head>
<body>
<header>
  <div>
    <h1>Sanger CLI &mdash; 96-Well Plate &amp; Chromatogram Report</h1>
    <div class="meta">Generated: {generated_at} &bull; Offline self-contained report</div>
  </div>
</header>

<section class="kpi-row">
  <div class="kpi"><div class="kpi-label">Total Samples</div><div class="kpi-val">{total_count}</div></div>
  <div class="kpi"><div class="kpi-label">QC Pass</div><div class="kpi-val" style="color:#15803d">{pass_count}</div></div>
  <div class="kpi"><div class="kpi-label">QC Fail</div><div class="kpi-val" style="color:#dc2626">{fail_count}</div></div>
  <div class="kpi"><div class="kpi-label">Plate Mean QV</div><div class="kpi-val">{avg_qv}</div></div>
</section>

<section class="grid-layout">
  <div class="card">
    <h2>96-Well Plate Heatmap (A01&ndash;H12)</h2>
    <table class="plate-table" id="plateTable">
      {plate_table_html}
    </table>
    <div class="legend">
      <span class="legend-item"><span class="swatch" style="background:#15803d"></span>Pass (QV &ge; 30)</span>
      <span class="legend-item"><span class="swatch" style="background:#22c55e"></span>Pass (QV 20&ndash;29)</span>
      <span class="legend-item"><span class="swatch" style="background:#ef4444"></span>Fail</span>
      <span class="legend-item"><span class="swatch" style="background:#e2e8f0"></span>Empty</span>
    </div>
  </div>

  <div class="card">
    <h2>Selected Sample QC</h2>
    <div class="sample-select-row">
      <label for="sampleSelect"><strong>Sample:</strong></label>
      <select id="sampleSelect" style="flex:1"></select>
      <span id="statusBadge" class="badge pass">PASS</span>
    </div>
    <div id="sampleMeta" class="meta" style="margin-bottom:8px"></div>
    <div class="metrics-grid" id="metricsGrid"></div>
    <div id="failBox" class="meta" style="margin-top:10px;color:#b91c1c"></div>
  </div>
</section>

<section class="card">
  <div class="toolbar">
    <div class="toolbar-group">
      <strong>4-Color Chromatogram Viewer</strong>
      <span id="rangeInfo" class="meta"></span>
    </div>
    <div class="toolbar-group">
      <label><input type="checkbox" class="ch-toggle" value="G" checked /> <span style="color:#111111;font-weight:700">G</span></label>
      <label><input type="checkbox" class="ch-toggle" value="A" checked /> <span style="color:#16a34a;font-weight:700">A</span></label>
      <label><input type="checkbox" class="ch-toggle" value="T" checked /> <span style="color:#dc2626;font-weight:700">T</span></label>
      <label><input type="checkbox" class="ch-toggle" value="C" checked /> <span style="color:#2563eb;font-weight:700">C</span></label>
      <label><input type="checkbox" id="toggleQv" checked /> QV Bars</label>
      <input type="number" id="gotoBase" min="1" placeholder="Base #" style="width:80px" />
      <button type="button" class="btn" id="btnGoto">Go</button>
      <button type="button" class="btn" id="btnZoomIn">+</button>
      <button type="button" class="btn" id="btnZoomOut">&minus;</button>
      <button type="button" class="btn" id="btnReset">Reset</button>
    </div>
  </div>
  <div class="svg-wrap" id="svgWrap">
    <svg id="chromSvg" viewBox="0 0 1200 340" preserveAspectRatio="none"></svg>
    <div id="noTraceMsg" class="no-trace" style="display:none">No trace data available for this sample.</div>
  </div>
</section>

<script>
const SAMPLES = {samples_json};
const COLORS = {{ G: "#111111", A: "#16a34a", T: "#dc2626", C: "#2563eb" }};
let activeIdx = 0;
let viewStart = 0;
let viewSpan = 800;
let maxTraceLen = 800;
let dragging = false;
let dragLastX = 0;

const selectEl = document.getElementById("sampleSelect");
const svgEl = document.getElementById("chromSvg");
const svgWrap = document.getElementById("svgWrap");
const noTraceEl = document.getElementById("noTraceMsg");
const rangeInfoEl = document.getElementById("rangeInfo");

function populateSelect() {{
  SAMPLES.forEach((s, idx) => {{
    const opt = document.createElement("option");
    opt.value = String(idx);
    opt.textContent = `${{s.well !== "-" ? s.well + " | " : ""}}${{s.filename}} (QV ${{s.mean_qv}})`;
    selectEl.appendChild(opt);
  }});
}}

function renderMetrics(s) {{
  const badge = document.getElementById("statusBadge");
  badge.textContent = s.passed ? "PASS" : "FAIL";
  badge.className = "badge " + (s.passed ? "pass" : "fail");
  document.getElementById("sampleMeta").textContent =
    `Well: ${{s.well}} | Sample ID: ${{s.sample_id}} | File: ${{s.filename}}`;

  const items = [
    ["Length", `${{s.length}} bp`],
    ["Mean QV", s.mean_qv],
    ["Median QV", s.median_qv],
    ["Q>=20 (%)", `${{s.q20_pct}}%`],
    ["Q>=30 (%)", `${{s.q30_pct}}%`],
    ["CRL20", `${{s.crl20}} bp`],
    ["GC (%)", `${{s.gc_pct}}%`],
    ["Clean Peak", s.clean_peak_pct !== null ? `${{s.clean_peak_pct}}%` : "-"],
    ["S/N Min", s.sn_min],
  ];
  const grid = document.getElementById("metricsGrid");
  grid.innerHTML = items.map(
    ([k, v]) => `<div class="metric-box"><div class="m-label">${{k}}</div><div class="m-val">${{v}}</div></div>`
  ).join("");
  document.getElementById("failBox").textContent =
    s.fail_reasons && s.fail_reasons.length ? "Fail reasons: " + s.fail_reasons.join(", ") : "";
}}

function renderChromatogram() {{
  const s = SAMPLES[activeIdx];
  if (!s || !s.has_trace || !s.traces) {{
    svgEl.style.display = "none";
    noTraceEl.style.display = "block";
    rangeInfoEl.textContent = "";
    return;
  }}
  svgEl.style.display = "block";
  noTraceEl.style.display = "none";

  const channels = Array.from(document.querySelectorAll(".ch-toggle:checked")).map(el => el.value);
  const showQv = document.getElementById("toggleQv").checked;
  const W = 1200, H = 340, topPad = 28, botPad = 24;
  const plotH = H - topPad - botPad;

  const end = Math.min(maxTraceLen, Math.ceil(viewStart + viewSpan));
  const start = Math.max(0, Math.floor(viewStart));
  const span = Math.max(10, end - start);

  let yMax = 100;
  for (const ch of channels) {{
    const arr = s.traces[ch] || [];
    for (let i = start; i < Math.min(end, arr.length); i++) {{
      if (arr[i] > yMax) yMax = arr[i];
    }}
  }}

  const xOf = (pos) => ((pos - start) / span) * W;
  const yOf = (val) => H - botPad - (val / yMax) * plotH;

  let parts = [];
  parts.push(`<line x1="0" y1="${{topPad}}" x2="${{W}}" y2="${{topPad}}" stroke="#e2e8f0" stroke-width="1"/>`);
  parts.push(`<line x1="0" y1="${{H - botPad}}" x2="${{W}}" y2="${{H - botPad}}" stroke="#cbd5e1" stroke-width="1"/>`);

  const peaks = s.peaks || [];
  const seq = s.seq || "";
  const quals = s.quals || [];

  // Quality bars & base calls in visible window
  let baseStart = -1, baseEnd = -1;
  const pxPerPoint = W / span;
  const barW = Math.max(2, Math.min(12, pxPerPoint * 6));
  for (let b = 0; b < peaks.length; b++) {{
    const p = peaks[b];
    if (p < start || p > end) continue;
    if (baseStart === -1) baseStart = b + 1;
    baseEnd = b + 1;
    const x = xOf(p);
    if (showQv && b < quals.length) {{
      const q = Math.min(60, quals[b]);
      const qH = (q / 60) * (plotH * 0.45);
      const qColor = q >= 20 ? "rgba(34,197,94,0.18)" : "rgba(239,68,68,0.22)";
      parts.push(`<rect x="${{(x - barW / 2).toFixed(1)}}" y="${{(H - botPad - qH).toFixed(1)}}" width="${{barW.toFixed(1)}}" height="${{qH.toFixed(1)}}" fill="${{qColor}}"/>`);
    }}
  }}

  // 4-color trace paths (decimate if zoomed far out for smooth rendering)
  const step = Math.max(1, Math.floor(span / 1800));
  for (const ch of channels) {{
    const arr = s.traces[ch] || [];
    if (!arr.length) continue;
    let d = "";
    for (let i = start; i < Math.min(end, arr.length); i += step) {{
      const cmd = d ? "L" : "M";
      d += `${{cmd}}${{xOf(i).toFixed(1)}},${{yOf(arr[i]).toFixed(1)}}`;
    }}
    parts.push(`<path d="${{d}}" fill="none" stroke="${{COLORS[ch]}}" stroke-width="1.35"/>`);
  }}

  // Base call letters & positions when reasonably zoomed in
  const visibleBases = baseEnd >= baseStart && baseStart > 0 ? (baseEnd - baseStart + 1) : 0;
  if (visibleBases > 0 && visibleBases <= 160) {{
    for (let b = baseStart - 1; b < baseEnd; b++) {{
      const p = peaks[b];
      const base = seq[b] || "N";
      const x = xOf(p).toFixed(1);
      const col = COLORS[base] || "#64748b";
      parts.push(`<text x="${{x}}" y="18" text-anchor="middle" font-size="12" font-family="monospace" font-weight="700" fill="${{col}}">${{base}}</text>`);
      if ((b + 1) % 10 === 0) {{
        parts.push(`<text x="${{x}}" y="${{H - 6}}" text-anchor="middle" font-size="10" fill="#64748b">${{b + 1}}</text>`);
      }}
    }}
  }}

  svgEl.innerHTML = parts.join("");
  rangeInfoEl.textContent = baseStart > 0
    ? `Bases ${{baseStart}}\u2013${{baseEnd}} (points ${{start}}\u2013${{end}} / ${{maxTraceLen}})`
    : `Points ${{start}}\u2013${{end}} / ${{maxTraceLen}}`;
}}

function selectSample(idx) {{
  if (idx < 0 || idx >= SAMPLES.length) return;
  activeIdx = idx;
  selectEl.value = String(idx);
  document.querySelectorAll(".well-btn.filled").forEach(btn => {{
    btn.classList.toggle("active", Number(btn.dataset.idx) === idx);
  }});
  const s = SAMPLES[idx];
  renderMetrics(s);
  if (s.has_trace && s.traces) {{
    maxTraceLen = Math.max(
      100,
      ...(Object.values(s.traces).map(a => a.length))
    );
    viewStart = 0;
    viewSpan = Math.min(maxTraceLen, 900);
  }}
  renderChromatogram();
}}

function zoomAt(factor, centerRatio = 0.5) {{
  const newSpan = Math.max(80, Math.min(maxTraceLen, viewSpan * factor));
  const anchor = viewStart + viewSpan * centerRatio;
  viewSpan = newSpan;
  viewStart = Math.max(0, Math.min(maxTraceLen - viewSpan, anchor - viewSpan * centerRatio));
  renderChromatogram();
}}

document.querySelectorAll(".well-btn.filled").forEach(btn => {{
  btn.addEventListener("click", () => selectSample(Number(btn.dataset.idx)));
}});
selectEl.addEventListener("change", () => selectSample(Number(selectEl.value)));
document.querySelectorAll(".ch-toggle, #toggleQv").forEach(el => {{
  el.addEventListener("change", renderChromatogram);
}});

document.getElementById("btnZoomIn").addEventListener("click", () => zoomAt(0.65));
document.getElementById("btnZoomOut").addEventListener("click", () => zoomAt(1.5));
document.getElementById("btnReset").addEventListener("click", () => {{
  viewStart = 0;
  viewSpan = Math.min(maxTraceLen, 900);
  renderChromatogram();
}});
document.getElementById("btnGoto").addEventListener("click", () => {{
  const s = SAMPLES[activeIdx];
  const baseNum = Number(document.getElementById("gotoBase").value);
  if (!s || !s.peaks || !baseNum || baseNum < 1 || baseNum > s.peaks.length) return;
  const target = s.peaks[baseNum - 1];
  viewSpan = Math.min(viewSpan, 600);
  viewStart = Math.max(0, Math.min(maxTraceLen - viewSpan, target - viewSpan / 2));
  renderChromatogram();
}});

svgWrap.addEventListener("wheel", (e) => {{
  e.preventDefault();
  const rect = svgWrap.getBoundingClientRect();
  const ratio = Math.max(0, Math.min(1, (e.clientX - rect.left) / Math.max(1, rect.width)));
  zoomAt(e.deltaY < 0 ? 0.8 : 1.25, ratio);
}}, {{ passive: false }});

svgWrap.addEventListener("mousedown", (e) => {{
  dragging = true;
  dragLastX = e.clientX;
}});
window.addEventListener("mouseup", () => {{ dragging = false; }});
window.addEventListener("mousemove", (e) => {{
  if (!dragging) return;
  const dx = e.clientX - dragLastX;
  dragLastX = e.clientX;
  const rect = svgWrap.getBoundingClientRect();
  const shift = -(dx / Math.max(1, rect.width)) * viewSpan;
  viewStart = Math.max(0, Math.min(maxTraceLen - viewSpan, viewStart + shift));
  renderChromatogram();
}});

populateSelect();
selectSample(0);
</script>
</body>
</html>
"""

    out_path = Path(out_html)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html_doc, encoding="utf-8")
    return out_path

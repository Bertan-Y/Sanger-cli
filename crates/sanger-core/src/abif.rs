//! Zero-copy big-endian ABIF (.ab1) binary reader and updater.

use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

pub const ABIF_MAGIC: &[u8; 4] = b"ABIF";
pub const HEADER_SIZE: usize = 34;
pub const DIR_ENTRY_SIZE: usize = 28;

pub const ETYPE_BYTE: u16 = 1;
pub const ETYPE_CHAR: u16 = 2;
pub const ETYPE_WORD: u16 = 3;
pub const ETYPE_SHORT: u16 = 4;
pub const ETYPE_LONG: u16 = 5;
pub const ETYPE_FLOAT: u16 = 7;
pub const ETYPE_DOUBLE: u16 = 8;
pub const ETYPE_PSTRING: u16 = 18;
pub const ETYPE_CSTRING: u16 = 19;

#[derive(Debug, Clone)]
pub struct DirEntry {
    pub tag_name: [u8; 4],
    pub tag_num: u32,
    pub element_type: u16,
    pub element_size: u16,
    pub num_elements: u32,
    pub data_size: u32,
    pub data_offset: u32,
    pub data_handle: u32,
}

impl DirEntry {
    pub fn key(&self) -> String {
        let name = std::str::from_utf8(&self.tag_name).unwrap_or("????");
        format!("{}{}", name, self.tag_num)
    }

    pub fn matches(&self, name: &[u8; 4], num: u32) -> bool {
        &self.tag_name == name && self.tag_num == num
    }

    pub fn pack(&self) -> [u8; DIR_ENTRY_SIZE] {
        let mut buf = [0u8; DIR_ENTRY_SIZE];
        buf[0..4].copy_from_slice(&self.tag_name);
        buf[4..8].copy_from_slice(&self.tag_num.to_be_bytes());
        buf[8..10].copy_from_slice(&self.element_type.to_be_bytes());
        buf[10..12].copy_from_slice(&self.element_size.to_be_bytes());
        buf[12..16].copy_from_slice(&self.num_elements.to_be_bytes());
        buf[16..20].copy_from_slice(&self.data_size.to_be_bytes());
        buf[20..24].copy_from_slice(&self.data_offset.to_be_bytes());
        buf[24..28].copy_from_slice(&self.data_handle.to_be_bytes());
        buf
    }
}

#[derive(Debug, Clone)]
pub struct AbifRecord {
    pub path: PathBuf,
    pub sample_id: String,
    pub version: u16,
    pub fwo: String,
    pub sequence: String,
    pub qualities: Vec<u8>,
    pub peak_locations: Vec<i32>,
    pub traces: BTreeMap<String, Vec<i32>>,
    pub raw_traces: [Vec<i32>; 4],
    pub p1am: Vec<i32>,
    pub p2am: Vec<i32>,
    pub p2ba: String,
    pub p1rl: Vec<i32>,
    pub p1wd: Vec<i32>,
    pub p2rl: Vec<i32>,
    pub spac1: f64,
    pub spac3: f64,
    pub sn_ratio: Vec<i32>,
    pub noise: Vec<f64>,
    pub b1pt: i32,
    pub aspt: i32,
    pub is_recalled: bool,
}

#[derive(Debug, Clone)]
pub enum AbifValue {
    Chars(Vec<u8>),
    Bytes(Vec<u8>),
    Shorts(Vec<i16>),
    Words(Vec<u16>),
    Longs(Vec<i32>),
    Floats(Vec<f32>),
}

#[inline]
fn read_u16_be(bytes: &[u8], off: usize) -> u16 {
    u16::from_be_bytes([bytes[off], bytes[off + 1]])
}

#[inline]
fn read_i16_be(bytes: &[u8], off: usize) -> i16 {
    i16::from_be_bytes([bytes[off], bytes[off + 1]])
}

#[inline]
fn read_u32_be(bytes: &[u8], off: usize) -> u32 {
    u32::from_be_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]])
}

#[inline]
fn read_i32_be(bytes: &[u8], off: usize) -> i32 {
    i32::from_be_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]])
}

#[inline]
fn read_f32_be(bytes: &[u8], off: usize) -> f32 {
    f32::from_be_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]])
}

#[inline]
fn read_f64_be(bytes: &[u8], off: usize) -> f64 {
    f64::from_be_bytes([
        bytes[off],
        bytes[off + 1],
        bytes[off + 2],
        bytes[off + 3],
        bytes[off + 4],
        bytes[off + 5],
        bytes[off + 6],
        bytes[off + 7],
    ])
}

/// Parse ABIF header and directory entries without copying tag payloads.
pub fn parse_directory(raw: &[u8]) -> Result<(u16, Vec<DirEntry>), String> {
    if raw.len() < HEADER_SIZE || &raw[0..4] != ABIF_MAGIC {
        return Err("Not a valid ABIF (.ab1) file.".to_string());
    }
    let version = read_u16_be(raw, 4);
    let num_entries = read_u32_be(raw, 18) as usize;
    let dir_offset = read_u32_be(raw, 26) as usize;

    let mut entries = Vec::with_capacity(num_entries.min(4096));
    for idx in 0..num_entries {
        let start = dir_offset.saturating_add(idx.saturating_mul(DIR_ENTRY_SIZE));
        let end = start.saturating_add(DIR_ENTRY_SIZE);
        if end > raw.len() {
            break;
        }
        let mut tag_name = [0u8; 4];
        tag_name.copy_from_slice(&raw[start..start + 4]);
        entries.push(DirEntry {
            tag_name,
            tag_num: read_u32_be(raw, start + 4),
            element_type: read_u16_be(raw, start + 8),
            element_size: read_u16_be(raw, start + 10),
            num_elements: read_u32_be(raw, start + 12),
            data_size: read_u32_be(raw, start + 16),
            data_offset: read_u32_be(raw, start + 20),
            data_handle: read_u32_be(raw, start + 24),
        });
    }
    Ok((version, entries))
}

/// Return the raw payload bytes for a `DirEntry` (inline when `data_size <= 4`).
fn entry_payload<'a>(raw: &'a [u8], entry: &DirEntry, inline_buf: &'a mut [u8; 4]) -> &'a [u8] {
    let dsize = entry.data_size as usize;
    if dsize <= 4 {
        *inline_buf = entry.data_offset.to_be_bytes();
        &inline_buf[..dsize]
    } else {
        let off = entry.data_offset as usize;
        let end = off.saturating_add(dsize).min(raw.len());
        if off >= raw.len() {
            &[]
        } else {
            &raw[off..end]
        }
    }
}

fn decode_bytes(raw: &[u8], entry: &DirEntry) -> Vec<u8> {
    let mut inline = [0u8; 4];
    entry_payload(raw, entry, &mut inline).to_vec()
}

fn decode_string(raw: &[u8], entry: &DirEntry) -> String {
    let mut inline = [0u8; 4];
    let payload = entry_payload(raw, entry, &mut inline);
    match entry.element_type {
        ETYPE_PSTRING => {
            if payload.is_empty() {
                return String::new();
            }
            let plen = (payload[0] as usize).min(payload.len().saturating_sub(1));
            payload[1..1 + plen].iter().map(|&b| b as char).collect()
        }
        ETYPE_CSTRING => {
            let end = payload.iter().position(|&b| b == 0).unwrap_or(payload.len());
            payload[..end].iter().map(|&b| b as char).collect()
        }
        _ => String::from_utf8_lossy(payload).into_owned(),
    }
}

fn decode_ints(raw: &[u8], entry: &DirEntry) -> Vec<i32> {
    let mut inline = [0u8; 4];
    let payload = entry_payload(raw, entry, &mut inline);
    let n = entry.num_elements as usize;
    match entry.element_type {
        ETYPE_BYTE => payload.iter().take(n).map(|&b| b as i32).collect(),
        ETYPE_WORD => {
            let count = n.min(payload.len() / 2);
            (0..count)
                .map(|i| read_u16_be(payload, i * 2) as i32)
                .collect()
        }
        ETYPE_SHORT => {
            let count = n.min(payload.len() / 2);
            (0..count)
                .map(|i| read_i16_be(payload, i * 2) as i32)
                .collect()
        }
        ETYPE_LONG => {
            let count = n.min(payload.len() / 4);
            (0..count).map(|i| read_i32_be(payload, i * 4)).collect()
        }
        _ => Vec::new(),
    }
}

fn decode_floats(raw: &[u8], entry: &DirEntry) -> Vec<f64> {
    let mut inline = [0u8; 4];
    let payload = entry_payload(raw, entry, &mut inline);
    let n = entry.num_elements as usize;
    match entry.element_type {
        ETYPE_FLOAT => {
            let count = n.min(payload.len() / 4);
            (0..count)
                .map(|i| read_f32_be(payload, i * 4) as f64)
                .collect()
        }
        ETYPE_DOUBLE => {
            let count = n.min(payload.len() / 8);
            (0..count).map(|i| read_f64_be(payload, i * 8)).collect()
        }
        ETYPE_LONG => {
            let count = n.min(payload.len() / 4);
            (0..count)
                .map(|i| read_i32_be(payload, i * 4) as f64)
                .collect()
        }
        ETYPE_SHORT => {
            let count = n.min(payload.len() / 2);
            (0..count)
                .map(|i| read_i16_be(payload, i * 2) as f64)
                .collect()
        }
        _ => Vec::new(),
    }
}

fn find_entry<'a>(entries: &'a [DirEntry], name: &[u8; 4], num: u32) -> Option<&'a DirEntry> {
    entries.iter().find(|e| e.matches(name, num))
}

/// Selectively parse only summary/QC tags (`FWO_1`, `PBAS2/1`, `PCON2/1`, `PLOC2/1`,
/// `P1AM1`, `P2AM1`, `S/N%1`, `SPAC1`, `SPAC3`, `SMPL1`).
/// Falls back to reading `DATA9..12` only if `P1AM1`/`P2AM1` are absent and `PLOC` exists.
pub fn read_abif_summary_bytes(raw: &[u8], path: &Path) -> Result<AbifRecord, String> {
    parse_abif_bytes(raw, path, false)
}

/// Parse an ABIF file reading summary tags plus full chromatogram traces (`DATA9..12`)
/// and auxiliary peak/spacing tags (`P2BA1`, `P1RL1`, `P1WD1`, `P2RL1`, `NOIS1`, `B1Pt1`, `ASPt1`).
pub fn read_abif_full_bytes(raw: &[u8], path: &Path) -> Result<AbifRecord, String> {
    parse_abif_bytes(raw, path, true)
}

pub fn read_abif_summary(path: &Path) -> Result<AbifRecord, String> {
    let raw = fs::read(path).map_err(|e| format!("Failed to read {}: {}", path.display(), e))?;
    read_abif_summary_bytes(&raw, path)
}

pub fn read_abif_full(path: &Path) -> Result<AbifRecord, String> {
    let raw = fs::read(path).map_err(|e| format!("Failed to read {}: {}", path.display(), e))?;
    read_abif_full_bytes(&raw, path)
}

/// Windowed slice of an ABIF chromatogram for fast CLI/UI trace inspection.
#[derive(Debug, Clone)]
pub struct TraceSlice {
    pub sample_id: String,
    pub total_bases: usize,
    pub start_base: usize,
    pub end_base: usize,
    pub bases: String,
    pub qualities: Vec<u8>,
    pub peak_locations: Vec<i32>,
    pub trace_start: usize,
    pub trace_end: usize,
    pub traces: BTreeMap<String, Vec<i32>>,
}

/// Slice an ABIF byte buffer to `[start_base .. start_base + width]` with matching 4-channel traces.
pub fn slice_abif_trace_bytes(
    raw: &[u8],
    path: &Path,
    start_base: usize,
    width: usize,
) -> Result<TraceSlice, String> {
    let rec = read_abif_full_bytes(raw, path)?;
    let seq_bytes = rec.sequence.as_bytes();
    let total_bases = seq_bytes.len();
    let start = start_base.min(total_bases);
    let end = start.saturating_add(width).min(total_bases);

    let bases = String::from_utf8_lossy(&seq_bytes[start..end]).to_uppercase();
    let qualities = if rec.qualities.len() >= end {
        rec.qualities[start..end].to_vec()
    } else if start < rec.qualities.len() {
        rec.qualities[start..].to_vec()
    } else {
        Vec::new()
    };
    let peak_locations = if rec.peak_locations.len() >= end {
        rec.peak_locations[start..end].to_vec()
    } else if start < rec.peak_locations.len() {
        rec.peak_locations[start..].to_vec()
    } else {
        Vec::new()
    };

    let trace_len = rec
        .traces
        .values()
        .map(|v| v.len())
        .min()
        .unwrap_or(0);

    let (trace_start, trace_end) = if trace_len > 0 && !peak_locations.is_empty() {
        let mut min_p = i32::MAX;
        let mut max_p = i32::MIN;
        for &p in &peak_locations {
            if p >= 0 {
                if p < min_p {
                    min_p = p;
                }
                if p > max_p {
                    max_p = p;
                }
            }
        }
        if min_p <= max_p {
            let pad = 12usize;
            let ts = (min_p as usize).saturating_sub(pad).min(trace_len);
            let te = (max_p as usize).saturating_add(pad + 1).min(trace_len);
            (ts, te)
        } else {
            (0, 0)
        }
    } else {
        (0, 0)
    };

    let mut sliced_traces = BTreeMap::new();
    for ch in ["A", "C", "G", "T"] {
        if let Some(vals) = rec.traces.get(ch) {
            if trace_end > trace_start && trace_end <= vals.len() {
                sliced_traces.insert(ch.to_string(), vals[trace_start..trace_end].to_vec());
            } else {
                sliced_traces.insert(ch.to_string(), Vec::new());
            }
        } else {
            sliced_traces.insert(ch.to_string(), Vec::new());
        }
    }

    Ok(TraceSlice {
        sample_id: rec.sample_id,
        total_bases,
        start_base: start,
        end_base: end,
        bases,
        qualities,
        peak_locations,
        trace_start,
        trace_end,
        traces: sliced_traces,
    })
}

/// Slice an `.ab1` file on disk to `[start_base .. start_base + width]`.
pub fn slice_abif_trace(
    path: &Path,
    start_base: usize,
    width: usize,
) -> Result<TraceSlice, String> {
    let raw = fs::read(path).map_err(|e| format!("Failed to read {}: {}", path.display(), e))?;
    slice_abif_trace_bytes(&raw, path, start_base, width)
}

fn parse_abif_bytes(raw: &[u8], path: &Path, full: bool) -> Result<AbifRecord, String> {
    let (version, entries) = parse_directory(raw)?;

    let fwo = find_entry(&entries, b"FWO_", 1)
        .map(|e| {
            let b = decode_bytes(raw, e);
            let s = String::from_utf8_lossy(&b).trim().to_string();
            if s.len() >= 4 {
                s.chars().take(4).collect()
            } else {
                "GATC".to_string()
            }
        })
        .unwrap_or_else(|| "GATC".to_string());

    let sequence = find_entry(&entries, b"PBAS", 2)
        .or_else(|| find_entry(&entries, b"PBAS", 1))
        .map(|e| String::from_utf8_lossy(&decode_bytes(raw, e)).into_owned())
        .unwrap_or_default();

    let qualities: Vec<u8> = find_entry(&entries, b"PCON", 2)
        .or_else(|| find_entry(&entries, b"PCON", 1))
        .map(|e| decode_bytes(raw, e))
        .unwrap_or_default();

    let peak_locations = find_entry(&entries, b"PLOC", 2)
        .or_else(|| find_entry(&entries, b"PLOC", 1))
        .map(|e| decode_ints(raw, e))
        .unwrap_or_default();

    let p1am = find_entry(&entries, b"P1AM", 1)
        .map(|e| decode_ints(raw, e))
        .unwrap_or_default();
    let p2am = find_entry(&entries, b"P2AM", 1)
        .map(|e| decode_ints(raw, e))
        .unwrap_or_default();

    let sn_ratio = find_entry(&entries, b"S/N%", 1)
        .map(|e| decode_ints(raw, e))
        .unwrap_or_default();

    let spac1 = find_entry(&entries, b"SPAC", 1)
        .and_then(|e| decode_floats(raw, e).into_iter().next())
        .unwrap_or(0.0);
    let spac3 = find_entry(&entries, b"SPAC", 3)
        .and_then(|e| decode_floats(raw, e).into_iter().next())
        .unwrap_or(0.0);

    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample")
        .to_string();
    let sample_id = find_entry(&entries, b"SMPL", 1)
        .map(|e| decode_string(raw, e).trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| stem.clone());

    let need_traces = full
        || ((p1am.len() < sequence.len() || p2am.len() < sequence.len())
            && !peak_locations.is_empty());

    let mut raw_traces: [Vec<i32>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut traces = BTreeMap::new();
    if need_traces {
        for (idx, ch) in [9u32, 10, 11, 12].iter().enumerate() {
            if let Some(e) = find_entry(&entries, b"DATA", *ch) {
                raw_traces[idx] = decode_ints(raw, e);
            }
        }
        for (idx, base) in fwo.chars().take(4).enumerate() {
            traces.insert(base.to_string(), raw_traces[idx].clone());
        }
    }

    let (p2ba, p1rl, p1wd, p2rl, noise, b1pt, aspt) = if full {
        let p2ba = find_entry(&entries, b"P2BA", 1)
            .map(|e| String::from_utf8_lossy(&decode_bytes(raw, e)).into_owned())
            .unwrap_or_default();
        let p1rl = find_entry(&entries, b"P1RL", 1)
            .map(|e| decode_ints(raw, e))
            .unwrap_or_default();
        let p1wd = find_entry(&entries, b"P1WD", 1)
            .map(|e| decode_ints(raw, e))
            .unwrap_or_default();
        let p2rl = find_entry(&entries, b"P2RL", 1)
            .map(|e| decode_ints(raw, e))
            .unwrap_or_default();
        let noise = find_entry(&entries, b"NOIS", 1)
            .map(|e| decode_floats(raw, e))
            .unwrap_or_default();
        let b1pt = find_entry(&entries, b"B1Pt", 1)
            .and_then(|e| decode_ints(raw, e).into_iter().next())
            .unwrap_or(0);
        let aspt = find_entry(&entries, b"ASPt", 1)
            .and_then(|e| decode_ints(raw, e).into_iter().next())
            .unwrap_or(0);
        (p2ba, p1rl, p1wd, p2rl, noise, b1pt, aspt)
    } else {
        (String::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), 0, 0)
    };

    let is_recalled = stem.ends_with("_recalled");

    Ok(AbifRecord {
        path: path.to_path_buf(),
        sample_id,
        version,
        fwo,
        sequence,
        qualities,
        peak_locations,
        traces,
        raw_traces,
        p1am,
        p2am,
        p2ba,
        p1rl,
        p1wd,
        p2rl,
        spac1,
        spac3,
        sn_ratio,
        noise,
        b1pt,
        aspt,
        is_recalled,
    })
}

fn encode_abif_value(val: &AbifValue) -> (u16, u16, u32, Vec<u8>) {
    match val {
        AbifValue::Chars(b) => (ETYPE_CHAR, 1, b.len() as u32, b.clone()),
        AbifValue::Bytes(b) => (ETYPE_BYTE, 1, b.len() as u32, b.clone()),
        AbifValue::Shorts(vals) => {
            let mut out = Vec::with_capacity(vals.len() * 2);
            for &v in vals {
                out.extend_from_slice(&v.to_be_bytes());
            }
            (ETYPE_SHORT, 2, vals.len() as u32, out)
        }
        AbifValue::Words(vals) => {
            let mut out = Vec::with_capacity(vals.len() * 2);
            for &v in vals {
                out.extend_from_slice(&v.to_be_bytes());
            }
            (ETYPE_WORD, 2, vals.len() as u32, out)
        }
        AbifValue::Longs(vals) => {
            let mut out = Vec::with_capacity(vals.len() * 4);
            for &v in vals {
                out.extend_from_slice(&v.to_be_bytes());
            }
            (ETYPE_LONG, 4, vals.len() as u32, out)
        }
        AbifValue::Floats(vals) => {
            let mut out = Vec::with_capacity(vals.len() * 4);
            for &v in vals {
                out.extend_from_slice(&v.to_be_bytes());
            }
            (ETYPE_FLOAT, 4, vals.len() as u32, out)
        }
    }
}

/// Write an updated ABIF `.ab1` file based on in-memory `raw_bytes`, updating or inserting tags.
pub fn write_updated_abif_bytes(
    raw_bytes: &[u8],
    dst_path: &Path,
    updates: &[([u8; 4], u32, AbifValue)],
) -> Result<PathBuf, String> {
    let mut raw = raw_bytes.to_vec();
    let (_version, mut entries) = parse_directory(&raw)?;

    let mut index_map: HashMap<([u8; 4], u32), usize> = HashMap::new();
    for (idx, e) in entries.iter().enumerate() {
        index_map.insert((e.tag_name, e.tag_num), idx);
    }

    for (tag_name, tag_num, val) in updates {
        let (etype, esize, nelem, payload) = encode_abif_value(val);
        let dsize = payload.len() as u32;
        let doff = if dsize <= 4 {
            let mut padded = [0u8; 4];
            padded[..payload.len()].copy_from_slice(&payload);
            u32::from_be_bytes(padded)
        } else {
            let off = raw.len() as u32;
            raw.extend_from_slice(&payload);
            if payload.len() % 2 == 1 {
                raw.push(0);
            }
            off
        };

        if let Some(&idx) = index_map.get(&(*tag_name, *tag_num)) {
            let e = &mut entries[idx];
            e.element_type = etype;
            e.element_size = esize;
            e.num_elements = nelem;
            e.data_size = dsize;
            e.data_offset = doff;
        } else {
            let idx = entries.len();
            entries.push(DirEntry {
                tag_name: *tag_name,
                tag_num: *tag_num,
                element_type: etype,
                element_size: esize,
                num_elements: nelem,
                data_size: dsize,
                data_offset: doff,
                data_handle: 0,
            });
            index_map.insert((*tag_name, *tag_num), idx);
        }
    }

    let dir_offset = raw.len() as u32;
    for e in &entries {
        raw.extend_from_slice(&e.pack());
    }

    let num_entries = entries.len() as u32;
    let dir_size = num_entries * (DIR_ENTRY_SIZE as u32);
    let tdir = DirEntry {
        tag_name: *b"tdir",
        tag_num: 1,
        element_type: 1023,
        element_size: DIR_ENTRY_SIZE as u16,
        num_elements: num_entries,
        data_size: dir_size,
        data_offset: dir_offset,
        data_handle: 0,
    };
    raw[6..34].copy_from_slice(&tdir.pack());

    if let Some(parent) = dst_path.parent() {
        fs::create_dir_all(parent)
            .map_err(|e| format!("Failed to create dir {}: {}", parent.display(), e))?;
    }
    fs::write(dst_path, &raw)
        .map_err(|e| format!("Failed to write {}: {}", dst_path.display(), e))?;
    Ok(dst_path.to_path_buf())
}

/// Write an updated ABIF `.ab1` file based on `src_path`, updating or inserting tags
/// (e.g., `PBAS1/2`, `PCON1/2`, `PLOC1/2`, `P1AM1`, `P2AM1`, `P2BA1`).
pub fn write_updated_abif(
    src_path: &Path,
    dst_path: &Path,
    updates: &[([u8; 4], u32, AbifValue)],
) -> Result<PathBuf, String> {
    let raw = fs::read(src_path)
        .map_err(|e| format!("Failed to read {}: {}", src_path.display(), e))?;
    write_updated_abif_bytes(&raw, dst_path, updates)
}

#[cfg(test)]
pub(crate) fn build_minimal_abif(
    sample_id: &str,
    seq: &str,
    quals: &[u8],
    fwo: &str,
    spac: f32,
) -> Vec<u8> {
    let mut raw = Vec::new();
    raw.extend_from_slice(ABIF_MAGIC);
    raw.extend_from_slice(&101u16.to_be_bytes());
    raw.extend_from_slice(&[0u8; DIR_ENTRY_SIZE]);

    let mut entries = Vec::new();
    let mut push_tag = |name: &[u8; 4], num: u32, etype: u16, esize: u16, nelem: u32, payload: &[u8]| {
        let dsize = payload.len() as u32;
        let doff = if dsize <= 4 {
            let mut pad = [0u8; 4];
            pad[..payload.len()].copy_from_slice(payload);
            u32::from_be_bytes(pad)
        } else {
            let off = raw.len() as u32;
            raw.extend_from_slice(payload);
            if payload.len() % 2 == 1 {
                raw.push(0);
            }
            off
        };
        entries.push(DirEntry {
            tag_name: *name,
            tag_num: num,
            element_type: etype,
            element_size: esize,
            num_elements: nelem,
            data_size: dsize,
            data_offset: doff,
            data_handle: 0,
        });
    };

    push_tag(b"FWO_", 1, ETYPE_CHAR, 1, 4, fwo.as_bytes());
    push_tag(b"PBAS", 2, ETYPE_CHAR, 1, seq.len() as u32, seq.as_bytes());
    push_tag(b"PCON", 2, ETYPE_BYTE, 1, quals.len() as u32, quals);
    let mut pstring = Vec::with_capacity(1 + sample_id.len());
    pstring.push(sample_id.len() as u8);
    pstring.extend_from_slice(sample_id.as_bytes());
    push_tag(b"SMPL", 1, ETYPE_PSTRING, 1, pstring.len() as u32, &pstring);
    push_tag(b"SPAC", 1, ETYPE_FLOAT, 4, 1, &spac.to_be_bytes());

    let plocs: Vec<i16> = (0..seq.len()).map(|i| (100 + i * 12) as i16).collect();
    let mut ploc_bytes = Vec::with_capacity(plocs.len() * 2);
    for p in &plocs {
        ploc_bytes.extend_from_slice(&p.to_be_bytes());
    }
    push_tag(b"PLOC", 2, ETYPE_SHORT, 2, plocs.len() as u32, &ploc_bytes);

    let p1am: Vec<i16> = vec![1000; seq.len()];
    let mut p1_bytes = Vec::with_capacity(p1am.len() * 2);
    for p in &p1am {
        p1_bytes.extend_from_slice(&p.to_be_bytes());
    }
    push_tag(b"P1AM", 1, ETYPE_SHORT, 2, p1am.len() as u32, &p1_bytes);

    let p2am: Vec<i16> = vec![100; seq.len()];
    let mut p2_bytes = Vec::with_capacity(p2am.len() * 2);
    for p in &p2am {
        p2_bytes.extend_from_slice(&p.to_be_bytes());
    }
    push_tag(b"P2AM", 1, ETYPE_SHORT, 2, p2am.len() as u32, &p2_bytes);

    let dir_offset = raw.len() as u32;
    for e in &entries {
        raw.extend_from_slice(&e.pack());
    }
    let tdir = DirEntry {
        tag_name: *b"tdir",
        tag_num: 1,
        element_type: 1023,
        element_size: DIR_ENTRY_SIZE as u16,
        num_elements: entries.len() as u32,
        data_size: (entries.len() * DIR_ENTRY_SIZE) as u32,
        data_offset: dir_offset,
        data_handle: 0,
    };
    raw[6..34].copy_from_slice(&tdir.pack());
    raw
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_abif_summary_and_update() {
        let seq = "GATCGATC";
        let quals = vec![40, 38, 35, 30, 28, 25, 22, 20];
        let raw = build_minimal_abif("SAMPLE_01", seq, &quals, "GATC", 11.5);

        let rec = read_abif_summary_bytes(&raw, Path::new("SAMPLE_01.ab1")).unwrap();
        assert_eq!(rec.version, 101);
        assert_eq!(rec.sample_id, "SAMPLE_01");
        assert_eq!(rec.fwo, "GATC");
        assert_eq!(rec.sequence, seq);
        assert_eq!(rec.qualities, quals);
        assert!((rec.spac1 - 11.5).abs() < 1e-4);
        assert_eq!(rec.peak_locations.len(), 8);
        assert_eq!(rec.p1am.len(), 8);
        assert_eq!(rec.p2am.len(), 8);
        assert!(rec.raw_traces[0].is_empty());

        let tmp = std::env::temp_dir().join("sanger_core_abif_test.ab1");
        let tmp_out = std::env::temp_dir().join("sanger_core_abif_test_updated.ab1");
        fs::write(&tmp, &raw).unwrap();

        let new_seq = b"TTTTGGGG";
        let new_quals = vec![50u8; 8];
        write_updated_abif(
            &tmp,
            &tmp_out,
            &[
                (*b"PBAS", 2, AbifValue::Chars(new_seq.to_vec())),
                (*b"PCON", 2, AbifValue::Bytes(new_quals.clone())),
            ],
        )
        .unwrap();

        let updated = read_abif_full(&tmp_out).unwrap();
        assert_eq!(updated.sequence, "TTTTGGGG");
        assert_eq!(updated.qualities, new_quals);

        let _ = fs::remove_file(&tmp);
        let _ = fs::remove_file(&tmp_out);
    }

    #[test]
    fn test_invalid_abif_rejected() {
        let err = parse_directory(b"NOTABIF").unwrap_err();
        assert!(err.contains("ABIF"));
    }

    #[test]
    fn test_slice_abif_trace_bytes() {
        let seq = "GATCGATCGATC";
        let quals = vec![40, 38, 35, 30, 28, 25, 22, 20, 18, 15, 12, 10];
        let raw = build_minimal_abif("SLICE_01", seq, &quals, "GATC", 11.5);
        let sl = slice_abif_trace_bytes(&raw, Path::new("SLICE_01.ab1"), 2, 4).unwrap();
        assert_eq!(sl.total_bases, 12);
        assert_eq!(sl.start_base, 2);
        assert_eq!(sl.end_base, 6);
        assert_eq!(sl.bases, "TCGA");
        assert_eq!(sl.qualities, vec![35, 30, 28, 25]);
        assert_eq!(sl.peak_locations.len(), 4);
        assert!(sl.traces.contains_key("A"));
        assert!(sl.traces.contains_key("C"));
        assert!(sl.traces.contains_key("G"));
        assert!(sl.traces.contains_key("T"));
    }
}

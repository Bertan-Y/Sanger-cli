//! Phase-tracking + 2nd-derivative Sanger (`.ab1`) Base Re-calling engine
//! with optional baseline subtraction, Savitzky-Golay smoothing, and IUPAC mixed-peak detection.

use std::collections::VecDeque;
use std::fs;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::abif::{self, AbifValue};
use crate::fastx;

const BASELINE_HALF_WIN: usize = 25;

/// Configurable parameters for Sanger base re-calling.
#[derive(Debug, Clone)]
pub struct RecallParams {
    pub start_mode: String,
    pub start_point: usize,
    pub end_point: usize,
    pub target_spacing: f64,
    pub min_spacing: f64,
    pub max_spacing: f64,
    pub adapt_rate: f64,
    pub curv_weight: f64,
    pub min_amp: i32,
    pub win_left: f64,
    pub win_right: f64,
    pub baseline_subtract: bool,
    pub smooth: bool,
    pub mixed_peak_ratio: f64,
}

impl Default for RecallParams {
    fn default() -> Self {
        Self {
            start_mode: "after_last_called".to_string(),
            start_point: 0,
            end_point: 0,
            target_spacing: 0.0,
            min_spacing: 10.5,
            max_spacing: 12.8,
            adapt_rate: 0.10,
            curv_weight: 1.5,
            min_amp: 20,
            win_left: 0.38,
            win_right: 0.42,
            baseline_subtract: false,
            smooth: false,
            mixed_peak_ratio: 0.0,
        }
    }
}

/// Summary and output file paths of a base recall run.
#[derive(Debug, Clone)]
pub struct RecallResult {
    pub source_path: PathBuf,
    pub recalled_ab1: PathBuf,
    pub recalled_fasta: PathBuf,
    pub recalled_fastq: PathBuf,
    pub rescued_fasta: Option<PathBuf>,
    pub original_len: usize,
    pub recalled_len: usize,
    pub rescued_len: usize,
    pub estimated_spacing: f64,
    pub mixed_peak_count: usize,
}

/// Subtract rolling-window minimum baseline from a single trace channel (O(N) monotonic deque).
pub fn baseline_subtract_trace(trace: &[i32]) -> Vec<i32> {
    let n = trace.len();
    if n == 0 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(n);
    let mut dq: VecDeque<usize> = VecDeque::with_capacity(BASELINE_HALF_WIN * 2 + 2);

    // Pre-fill initial right half [0..=min(n-1, BASELINE_HALF_WIN)]
    let init_end = BASELINE_HALF_WIN.min(n - 1);
    for idx in 0..=init_end {
        while let Some(&back) = dq.back() {
            if trace[back] >= trace[idx] {
                dq.pop_back();
            } else {
                break;
            }
        }
        dq.push_back(idx);
    }

    for i in 0..n {
        let right = i + BASELINE_HALF_WIN;
        if right < n && right > init_end {
            while let Some(&back) = dq.back() {
                if trace[back] >= trace[right] {
                    dq.pop_back();
                } else {
                    break;
                }
            }
            dq.push_back(right);
        }
        let left = i.saturating_sub(BASELINE_HALF_WIN);
        while let Some(&front) = dq.front() {
            if front < left {
                dq.pop_front();
            } else {
                break;
            }
        }
        let base = dq.front().map(|&idx| trace[idx]).unwrap_or(0);
        out.push((trace[i] - base).max(0));
    }
    out
}

/// Apply 5-point Savitzky-Golay smoothing (`[-3, 12, 17, 12, -3] / 35`).
pub fn savgol_smooth_trace(trace: &[i32]) -> Vec<i32> {
    let n = trace.len();
    if n < 5 {
        return trace.to_vec();
    }
    let mut out = trace.to_vec();
    for i in 2..(n - 2) {
        let num = -3 * (trace[i - 2] as i64)
            + 12 * (trace[i - 1] as i64)
            + 17 * (trace[i] as i64)
            + 12 * (trace[i + 1] as i64)
            - 3 * (trace[i + 2] as i64);
        out[i] = ((num as f64) / 35.0).round() as i32;
    }
    out
}

/// Map two distinct DNA bases (A/C/G/T) to their IUPAC ambiguity code.
#[inline]
pub fn iupac_code(b1: char, b2: char) -> Option<char> {
    match (b1.to_ascii_uppercase(), b2.to_ascii_uppercase()) {
        ('A', 'G') | ('G', 'A') => Some('R'),
        ('C', 'T') | ('T', 'C') => Some('Y'),
        ('G', 'C') | ('C', 'G') => Some('S'),
        ('A', 'T') | ('T', 'A') => Some('W'),
        ('G', 'T') | ('T', 'G') => Some('K'),
        ('A', 'C') | ('C', 'A') => Some('M'),
        _ => None,
    }
}

fn estimate_spacing(ploc: &[i32], params: &RecallParams) -> f64 {
    if params.target_spacing > 0.0 {
        return params
            .target_spacing
            .clamp(params.min_spacing, params.max_spacing);
    }

    if ploc.len() >= 5 {
        let mut diffs: Vec<i32> = ploc
            .windows(2)
            .map(|w| w[1] - w[0])
            .filter(|&d| (5..=25).contains(&d))
            .collect();
        if !diffs.is_empty() {
            diffs.sort_unstable();
            let mid = diffs.len() / 2;
            let med = if diffs.len() % 2 == 1 {
                diffs[mid] as f64
            } else {
                (diffs[mid - 1] + diffs[mid]) as f64 / 2.0
            };
            return med.clamp(params.min_spacing, params.max_spacing);
        }
    }

    11.5_f64.clamp(params.min_spacing, params.max_spacing)
}

fn estimate_phred(amp1: i32, amp2: i32, min_amp: i32) -> u8 {
    if amp1 < min_amp {
        return 2;
    }
    let ratio = (amp2.max(0) as f64) / (amp1.max(1) as f64);
    let purity = (1.0 - ratio).max(0.0);
    let snr_score = ((amp1.max(1) as f64).log10() / 3.3).min(1.0);
    let qv = (6.0 + 38.0 * (0.65 * purity + 0.35 * snr_score)).round() as i32;
    qv.clamp(2, 45) as u8
}

/// Perform phase-tracking + 2nd-derivative base re-calling on an `.ab1` file in a single pass.
pub fn recall_ab1(
    ab1_path: &Path,
    params: &RecallParams,
    out_dir: Option<&Path>,
) -> Result<RecallResult, String> {
    let raw = fs::read(ab1_path)
        .map_err(|e| format!("Failed to read {}: {}", ab1_path.display(), e))?;
    let rec = abif::read_abif_full_bytes(&raw, ab1_path)?;

    if rec.raw_traces.iter().any(|t| t.len() < 10) {
        return Err(format!(
            "No valid 4-channel trace data in {}",
            ab1_path.display()
        ));
    }

    let mut traces: [Vec<i32>; 4] = [
        rec.raw_traces[0].clone(),
        rec.raw_traces[1].clone(),
        rec.raw_traces[2].clone(),
        rec.raw_traces[3].clone(),
    ];

    if params.baseline_subtract {
        for ch in &mut traces {
            *ch = baseline_subtract_trace(ch);
        }
    }
    if params.smooth {
        for ch in &mut traces {
            *ch = savgol_smooth_trace(ch);
        }
    }

    let fwo_chars: Vec<char> = if rec.fwo.len() == 4 {
        rec.fwo.chars().collect()
    } else {
        vec!['G', 'A', 'T', 'C']
    };
    let trace_len = traces.iter().map(|t| t.len()).min().unwrap_or(0);
    if trace_len < 10 {
        return Err(format!(
            "Trace length too short in {}",
            ab1_path.display()
        ));
    }

    let mut spacing = estimate_spacing(&rec.peak_locations, params);
    let init_spacing = spacing;

    let orig_len = rec.sequence.len();
    let mut seq_chars: Vec<char>;
    let mut ploc_list: Vec<i32>;
    let mut pcon_list: Vec<u8>;
    let mut p1am_list: Vec<i32>;
    let mut p2am_list: Vec<i32>;
    let mut p2ba_chars: Vec<char>;
    let mut p1rl_list: Vec<i32>;
    let mut p1wd_list: Vec<i32>;
    let mut p2rl_list: Vec<i32>;
    let mut pos: f64;
    let mut prev_peak: Option<i32>;

    if params.start_mode == "after_last_called" && orig_len > 0 && !rec.peak_locations.is_empty() {
        seq_chars = rec.sequence.chars().collect();
        let ploc_take = orig_len.min(rec.peak_locations.len());
        ploc_list = rec.peak_locations[..ploc_take].to_vec();

        pcon_list = rec.qualities.iter().take(orig_len).copied().collect();
        if pcon_list.len() < orig_len {
            pcon_list.resize(orig_len, 20);
        }

        p1am_list = if rec.p1am.len() >= orig_len {
            rec.p1am[..orig_len].to_vec()
        } else {
            vec![100; orig_len]
        };
        p2am_list = if rec.p2am.len() >= orig_len {
            rec.p2am[..orig_len].to_vec()
        } else {
            vec![0; orig_len]
        };
        p2ba_chars = if rec.p2ba.len() >= orig_len {
            rec.p2ba.chars().take(orig_len).collect()
        } else {
            vec!['N'; orig_len]
        };
        p1rl_list = if rec.p1rl.len() >= orig_len {
            rec.p1rl[..orig_len].to_vec()
        } else {
            ploc_list.clone()
        };
        p1wd_list = if rec.p1wd.len() >= orig_len {
            rec.p1wd[..orig_len].to_vec()
        } else {
            vec![6; orig_len]
        };
        p2rl_list = if rec.p2rl.len() >= orig_len {
            rec.p2rl[..orig_len].to_vec()
        } else {
            ploc_list.clone()
        };

        let last_ploc = *ploc_list.last().unwrap();
        pos = (last_ploc as f64) + spacing;
        prev_peak = Some(last_ploc);
    } else {
        seq_chars = Vec::new();
        ploc_list = Vec::new();
        pcon_list = Vec::new();
        p1am_list = Vec::new();
        p2am_list = Vec::new();
        p2ba_chars = Vec::new();
        p1rl_list = Vec::new();
        p1wd_list = Vec::new();
        p2rl_list = Vec::new();

        let raw_pos = if params.start_point > 0 {
            params.start_point as f64
        } else if rec.b1pt > 0 {
            rec.b1pt as f64
        } else if rec.aspt > 0 {
            rec.aspt as f64
        } else {
            1500.0
        };
        pos = raw_pos.clamp(2.0, (trace_len - 3) as f64);
        prev_peak = None;
    }

    let end_pos = if params.end_point > 0 {
        (params.end_point as f64).min((trace_len - 2) as f64)
    } else {
        (trace_len - 2) as f64
    };

    let mut rescued_chars: Vec<char> = Vec::new();
    let mut mixed_peak_count: usize = 0;

    while pos < end_pos {
        let w_left_i = ((pos - params.win_left * spacing).round() as isize).max(1);
        let w_right_i =
            ((pos + params.win_right * spacing).round() as isize).min((trace_len - 2) as isize);
        if w_left_i > w_right_i {
            break;
        }
        let w_left = w_left_i as usize;
        let w_right = w_right_i as usize;

        let mut ranked: [(f64, i32, usize, usize); 4] = [(0.0, 0, 0, 0); 4];
        for ch in 0..4 {
            let tr = &traces[ch];
            let mut best_score = -1e18_f64;
            let mut best_t = w_left;
            let mut best_amp = tr[w_left];
            for t in w_left..=w_right {
                let amp = tr[t];
                let d2 = tr[t + 1] - 2 * amp + tr[t - 1];
                let curv = if d2 < 0 { -d2 } else { 0 };
                let score = (amp as f64) + params.curv_weight * (curv as f64);
                if score > best_score {
                    best_score = score;
                    best_t = t;
                    best_amp = amp;
                }
            }
            ranked[ch] = (best_score, best_amp, best_t, ch);
        }

        ranked.sort_by(|a, b| b.0.total_cmp(&a.0));
        let (_s1, amp1, t1, ch1) = ranked[0];
        let (_s2, amp2, t2, ch2) = ranked[1];

        let base: char;
        let peak_pos: i32;
        let qv: u8;
        let p2_base = fwo_chars[ch2];

        if amp1 < params.min_amp {
            base = 'N';
            peak_pos = pos.round() as i32;
            qv = 2;
            pos += spacing;
            prev_peak = None;
        } else {
            let b1 = fwo_chars[ch1];
            if params.mixed_peak_ratio > 0.0
                && amp1 > 0
                && amp2 > 0
                && (amp2 as f64) / (amp1 as f64) >= params.mixed_peak_ratio
            {
                if let Some(iupac) = iupac_code(b1, p2_base) {
                    base = iupac;
                    mixed_peak_count += 1;
                } else {
                    base = b1;
                }
            } else {
                base = b1;
            }
            peak_pos = t1 as i32;
            qv = estimate_phred(amp1, amp2, params.min_amp);

            if let Some(prev) = prev_peak {
                let step = (peak_pos - prev) as f64;
                if step >= params.min_spacing && step <= params.max_spacing {
                    spacing = (1.0 - params.adapt_rate) * spacing + params.adapt_rate * step;
                    spacing = spacing.clamp(params.min_spacing, params.max_spacing);
                }
            }
            prev_peak = Some(peak_pos);
            pos = (peak_pos as f64) + spacing;
        }

        seq_chars.push(base);
        rescued_chars.push(base);
        ploc_list.push(peak_pos);
        pcon_list.push(qv);
        p1am_list.push(amp1.clamp(-32768, 32767));
        p2am_list.push(amp2.clamp(-32768, 32767));
        p2ba_chars.push(p2_base);
        p1rl_list.push(peak_pos);
        p1wd_list.push(((spacing * 0.5).round() as i32).max(2));
        p2rl_list.push(t2 as i32);
    }

    let new_seq: String = seq_chars.into_iter().collect();
    let p2ba_str: String = p2ba_chars.into_iter().collect();

    let target_dir = match out_dir {
        Some(d) => d.to_path_buf(),
        None => ab1_path
            .parent()
            .unwrap_or_else(|| Path::new("."))
            .join("base_recall"),
    };
    let fasta_dir = target_dir.join("fasta");
    let fastq_dir = target_dir.join("fastq");
    fs::create_dir_all(&target_dir)
        .map_err(|e| format!("Failed to create dir {}: {}", target_dir.display(), e))?;
    fs::create_dir_all(&fasta_dir)
        .map_err(|e| format!("Failed to create dir {}: {}", fasta_dir.display(), e))?;
    fs::create_dir_all(&fastq_dir)
        .map_err(|e| format!("Failed to create dir {}: {}", fastq_dir.display(), e))?;

    let stem = ab1_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    let recalled_ab1 = target_dir.join(format!("{}_recalled.ab1", stem));
    let recalled_fasta = fasta_dir.join(format!("{}_recalled.fasta", stem));
    let recalled_fastq = fastq_dir.join(format!("{}_recalled.fastq", stem));

    let ploc_i16: Vec<i16> = ploc_list.iter().map(|&v| v.clamp(-32768, 32767) as i16).collect();
    let p1am_i16: Vec<i16> = p1am_list.iter().map(|&v| v.clamp(-32768, 32767) as i16).collect();
    let p1rl_i16: Vec<i16> = p1rl_list.iter().map(|&v| v.clamp(-32768, 32767) as i16).collect();
    let p1wd_i16: Vec<i16> = p1wd_list.iter().map(|&v| v.clamp(-32768, 32767) as i16).collect();
    let p2am_i16: Vec<i16> = p2am_list.iter().map(|&v| v.clamp(-32768, 32767) as i16).collect();
    let p2rl_i16: Vec<i16> = p2rl_list.iter().map(|&v| v.clamp(-32768, 32767) as i16).collect();
    let spac_f32 = spacing as f32;

    let updates = [
        (*b"PBAS", 1, AbifValue::Chars(new_seq.as_bytes().to_vec())),
        (*b"PBAS", 2, AbifValue::Chars(new_seq.as_bytes().to_vec())),
        (*b"PLOC", 1, AbifValue::Shorts(ploc_i16.clone())),
        (*b"PLOC", 2, AbifValue::Shorts(ploc_i16)),
        (*b"PCON", 1, AbifValue::Chars(pcon_list.clone())),
        (*b"PCON", 2, AbifValue::Chars(pcon_list.clone())),
        (*b"P1AM", 1, AbifValue::Shorts(p1am_i16)),
        (*b"P1RL", 1, AbifValue::Shorts(p1rl_i16)),
        (*b"P1WD", 1, AbifValue::Shorts(p1wd_i16)),
        (*b"P2AM", 1, AbifValue::Shorts(p2am_i16)),
        (*b"P2BA", 1, AbifValue::Chars(p2ba_str.into_bytes())),
        (*b"P2RL", 1, AbifValue::Shorts(p2rl_i16)),
        (*b"SPAC", 1, AbifValue::Floats(vec![spac_f32])),
        (*b"SPAC", 3, AbifValue::Floats(vec![spac_f32])),
    ];

    abif::write_updated_abif_bytes(&raw, &recalled_ab1, &updates)?;

    let fasta_txt = fastx::format_fasta(&rec.sample_id, &new_seq);
    fs::write(&recalled_fasta, fasta_txt)
        .map_err(|e| format!("Failed to write {}: {}", recalled_fasta.display(), e))?;

    let fastq_txt = fastx::format_fastq(&rec.sample_id, &new_seq, &pcon_list);
    fs::write(&recalled_fastq, fastq_txt)
        .map_err(|e| format!("Failed to write {}: {}", recalled_fastq.display(), e))?;

    let rescued_fasta = if params.start_mode == "after_last_called" {
        let out_path = fasta_dir.join(format!("{}_kurtarilan_kisim.fasta", stem));
        let rescued_seq: String = rescued_chars.iter().collect();
        let header = format!("{}_kurtarilan rescued_bases={}", rec.sample_id, rescued_seq.len());
        let rescued_txt = fastx::format_fasta(&header, &rescued_seq);
        fs::write(&out_path, rescued_txt)
            .map_err(|e| format!("Failed to write {}: {}", out_path.display(), e))?;
        Some(out_path)
    } else {
        None
    };

    Ok(RecallResult {
        source_path: ab1_path.to_path_buf(),
        recalled_ab1,
        recalled_fasta,
        recalled_fastq,
        rescued_fasta,
        original_len: orig_len,
        recalled_len: new_seq.len(),
        rescued_len: rescued_chars.len(),
        estimated_spacing: (init_spacing * 100.0).round() / 100.0,
        mixed_peak_count,
    })
}

/// Run `recall_ab1` in parallel across multiple `.ab1` files using `rayon`.
pub fn batch_recall_parallel(
    paths: &[PathBuf],
    params: &RecallParams,
    out_dir: Option<&Path>,
) -> Result<Vec<RecallResult>, String> {
    paths
        .par_iter()
        .map(|p| recall_ab1(p, params, out_dir))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_dir(name: &str) -> PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let d = std::env::temp_dir().join(format!("sanger_recall_test_{}_{}", name, nanos));
        fs::create_dir_all(&d).unwrap();
        d
    }

    fn build_abif_with_traces(
        sample_id: &str,
        seq: &str,
        quals: &[u8],
        ploc: &[i16],
        traces: [&[i16]; 4],
    ) -> Vec<u8> {
        let mut raw = Vec::new();
        raw.extend_from_slice(abif::ABIF_MAGIC);
        raw.extend_from_slice(&101u16.to_be_bytes());
        raw.extend_from_slice(&[0u8; 28]);

        let mut entries: Vec<abif::DirEntry> = Vec::new();

        let mut add_entry =
            |tag: [u8; 4], num: u32, etype: u16, esize: u16, nelem: u32, payload: Vec<u8>| {
                let dsize = payload.len() as u32;
                let doff = if dsize <= 4 {
                    let mut buf = [0u8; 4];
                    buf[..payload.len()].copy_from_slice(&payload);
                    u32::from_be_bytes(buf)
                } else {
                    let off = raw.len() as u32;
                    raw.extend_from_slice(&payload);
                    if payload.len() % 2 == 1 {
                        raw.push(0);
                    }
                    off
                };
                entries.push(abif::DirEntry {
                    tag_name: tag,
                    tag_num: num,
                    element_type: etype,
                    element_size: esize,
                    num_elements: nelem,
                    data_size: dsize,
                    data_offset: doff,
                    data_handle: 0,
                });
            };

        let mut smpl = vec![sample_id.len() as u8];
        smpl.extend_from_slice(sample_id.as_bytes());
        add_entry(*b"SMPL", 1, abif::ETYPE_PSTRING, 1, smpl.len() as u32, smpl);
        add_entry(*b"FWO_", 1, abif::ETYPE_CHAR, 1, 4, b"GATC".to_vec());
        add_entry(
            *b"PBAS",
            1,
            abif::ETYPE_CHAR,
            1,
            seq.len() as u32,
            seq.as_bytes().to_vec(),
        );
        add_entry(
            *b"PCON",
            1,
            abif::ETYPE_CHAR,
            1,
            quals.len() as u32,
            quals.to_vec(),
        );

        let mut ploc_bytes = Vec::with_capacity(ploc.len() * 2);
        for &p in ploc {
            ploc_bytes.extend_from_slice(&p.to_be_bytes());
        }
        add_entry(
            *b"PLOC",
            1,
            abif::ETYPE_SHORT,
            2,
            ploc.len() as u32,
            ploc_bytes,
        );
        add_entry(
            *b"SPAC",
            1,
            abif::ETYPE_FLOAT,
            4,
            1,
            12.0f32.to_be_bytes().to_vec(),
        );

        for (i, tr) in traces.iter().enumerate() {
            let mut tr_bytes = Vec::with_capacity(tr.len() * 2);
            for &v in *tr {
                tr_bytes.extend_from_slice(&v.to_be_bytes());
            }
            add_entry(
                *b"DATA",
                (9 + i) as u32,
                abif::ETYPE_SHORT,
                2,
                tr.len() as u32,
                tr_bytes,
            );
        }

        let dir_offset = raw.len() as u32;
        for e in &entries {
            raw.extend_from_slice(&e.pack());
        }
        let num_entries = entries.len() as u32;
        let tdir = abif::DirEntry {
            tag_name: *b"tdir",
            tag_num: 1,
            element_type: 1023,
            element_size: abif::DIR_ENTRY_SIZE as u16,
            num_elements: num_entries,
            data_size: num_entries * (abif::DIR_ENTRY_SIZE as u32),
            data_offset: dir_offset,
            data_handle: 0,
        };
        raw[6..34].copy_from_slice(&tdir.pack());
        raw
    }

    #[test]
    fn test_baseline_subtract_removes_offset() {
        let mut tr = vec![200i32; 120];
        tr[60] = 700;
        tr[61] = 850;
        tr[62] = 700;
        let sub = baseline_subtract_trace(&tr);
        assert_eq!(sub[10], 0);
        assert_eq!(sub[61], 650);
    }

    #[test]
    fn test_savgol_smooth_reduces_spike() {
        let tr = vec![0, 0, 0, 100, 0, 0, 0];
        let sm = savgol_smooth_trace(&tr);
        assert!(sm[3] < 100);
        assert_eq!(sm[3], ((17 * 100) as f64 / 35.0).round() as i32);
    }

    #[test]
    fn test_iupac_mixed_peak_mapping() {
        assert_eq!(iupac_code('A', 'G'), Some('R'));
        assert_eq!(iupac_code('G', 'A'), Some('R'));
        assert_eq!(iupac_code('C', 'T'), Some('Y'));
        assert_eq!(iupac_code('G', 'C'), Some('S'));
        assert_eq!(iupac_code('A', 'T'), Some('W'));
        assert_eq!(iupac_code('G', 'T'), Some('K'));
        assert_eq!(iupac_code('A', 'C'), Some('M'));
        assert_eq!(iupac_code('A', 'A'), None);
    }

    #[test]
    fn test_recall_full_trace_and_mixed_peaks() {
        let dir = temp_dir("full");
        let n = 400;
        let mut ch0 = vec![5i16; n]; // G
        let mut ch1 = vec![5i16; n]; // A
        let ch2 = vec![5i16; n]; // T
        let ch3 = vec![5i16; n]; // C

        let mut ploc = Vec::new();
        for i in 0..10 {
            let c = 20 + i * 12;
            ploc.push(c as i16);
            if i == 5 {
                // Mixed G+A peak -> R
                ch0[c] = 500;
                ch1[c] = 400;
            } else if i % 2 == 0 {
                ch0[c] = 500;
            } else {
                ch1[c] = 500;
            }
        }
        // Extra peaks beyond ploc
        for i in 10..15 {
            let c = 20 + i * 12;
            ch0[c] = 450;
        }

        let raw = build_abif_with_traces(
            "TEST_RECALL",
            "GAGAGAGAGA",
            &[30u8; 10],
            &ploc,
            [&ch0, &ch1, &ch2, &ch3],
        );
        let src = dir.join("sample.ab1");
        fs::write(&src, raw).unwrap();

        let params = RecallParams {
            start_mode: "full_trace".to_string(),
            start_point: 20,
            mixed_peak_ratio: 0.5,
            ..Default::default()
        };
        let res = recall_ab1(&src, &params, Some(&dir.join("out"))).unwrap();
        assert!(res.recalled_ab1.exists());
        assert!(res.recalled_fasta.exists());
        assert!(res.recalled_fastq.exists());
        assert!(res.rescued_fasta.is_none());
        assert!(res.mixed_peak_count >= 1);

        let rec_back = abif::read_abif_full(&res.recalled_ab1).unwrap();
        assert!(rec_back.sequence.contains('R'));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_batch_recall_parallel() {
        let dir = temp_dir("batch");
        let n = 200;
        let mut ch0 = vec![5i16; n];
        for i in 0..6 {
            ch0[20 + i * 12] = 400;
        }
        let ch_empty = vec![5i16; n];
        let ploc: Vec<i16> = (0..4).map(|i| (20 + i * 12) as i16).collect();

        let mut paths = Vec::new();
        for k in 0..4 {
            let p = dir.join(format!("s{}.ab1", k));
            let raw = build_abif_with_traces(
                &format!("S{}", k),
                "GGGG",
                &[30; 4],
                &ploc,
                [&ch0, &ch_empty, &ch_empty, &ch_empty],
            );
            fs::write(&p, raw).unwrap();
            paths.push(p);
        }

        let params = RecallParams::default();
        let out_dir = dir.join("out");
        let results = batch_recall_parallel(&paths, &params, Some(&out_dir)).unwrap();
        assert_eq!(results.len(), 4);
        for r in &results {
            assert!(r.recalled_ab1.exists());
            assert!(r.rescued_fasta.as_ref().unwrap().exists());
        }

        let _ = fs::remove_dir_all(&dir);
    }
}

//! Sanger (.ab1) and FASTQ quality control metrics and rayon-parallel plate QC.

use std::fs;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::abif::{read_abif_summary, AbifRecord};
use crate::fastx::parse_fastq;

#[derive(Debug, Clone)]
pub struct QcMetrics {
    pub filename: String,
    pub sample_id: String,
    pub path: PathBuf,
    pub is_recalled: bool,
    pub length: usize,
    pub mean_qv: f64,
    pub median_qv: f64,
    pub q20_bp: usize,
    pub q20_pct: f64,
    pub q30_bp: usize,
    pub q30_pct: f64,
    pub crl20: usize,
    pub gc_pct: f64,
    pub n_count: usize,
    pub clean_peak_pct: Option<f64>,
    pub spac: Option<f64>,
    pub sn_min: i32,
    pub passed: bool,
    pub fail_keys: Vec<&'static str>,
}

#[inline]
fn round2(val: f64) -> f64 {
    (val * 100.0).round() / 100.0
}

/// Compute CRL20: longest contiguous region (bp) where `window`-bp sliding window
/// average quality >= `min_avg_q`. Matches Python `compute_crl20` 1:1.
pub fn compute_crl20(qualities: &[u8], window: usize, min_avg_q: f64) -> usize {
    let n = qualities.len();
    if n == 0 || window == 0 {
        return 0;
    }
    if n < window {
        let sum: u64 = qualities.iter().map(|&q| q as u64).sum();
        return if (sum as f64) / (n as f64) >= min_avg_q {
            n
        } else {
            0
        };
    }

    let mut win_sum: f64 = qualities[..window].iter().map(|&q| q as f64).sum();
    let threshold_sum = min_avg_q * (window as f64);

    let mut best_len = 0usize;
    let mut cur_start: Option<usize> = None;

    if win_sum >= threshold_sum {
        cur_start = Some(0);
        best_len = window;
    }

    for i in 1..=(n - window) {
        win_sum += (qualities[i + window - 1] as f64) - (qualities[i - 1] as f64);
        if win_sum >= threshold_sum {
            let start = match cur_start {
                Some(s) => s,
                None => {
                    cur_start = Some(i);
                    i
                }
            };
            let span = (i + window) - start;
            if span > best_len {
                best_len = span;
            }
        } else {
            cur_start = None;
        }
    }

    best_len
}

fn compute_clean_peak_pct(rec: &AbifRecord) -> f64 {
    let n = rec.sequence.len();
    if n == 0 {
        return 0.0;
    }

    if rec.p1am.len() >= n && rec.p2am.len() >= n {
        let mut clean = 0usize;
        for i in 0..n {
            let p1 = rec.p1am[i];
            let p2 = rec.p2am[i];
            if p1 > 0 && ((p2 as f64) / (p1 as f64)) < 0.25 {
                clean += 1;
            }
        }
        return round2((clean as f64 / n as f64) * 100.0);
    }

    if !rec.peak_locations.is_empty() && rec.raw_traces.iter().all(|t| !t.is_empty()) {
        let trace_len = rec.raw_traces.iter().map(|t| t.len()).min().unwrap_or(0);
        if trace_len == 0 {
            return 0.0;
        }
        let mut clean = 0usize;
        let mut counted = 0usize;
        for &loc in rec.peak_locations.iter().take(n) {
            let idx = loc.max(0).min((trace_len - 1) as i32) as usize;
            let mut amps = [
                rec.raw_traces[0][idx],
                rec.raw_traces[1][idx],
                rec.raw_traces[2][idx],
                rec.raw_traces[3][idx],
            ];
            amps.sort_unstable_by(|a, b| b.cmp(a));
            counted += 1;
            if amps[0] > 0 && ((amps[1] as f64) / (amps[0] as f64)) < 0.25 {
                clean += 1;
            }
        }
        return if counted > 0 {
            round2((clean as f64 / counted as f64) * 100.0)
        } else {
            0.0
        };
    }

    0.0
}

type QcSeqMetrics = (
    usize,
    f64,
    f64,
    usize,
    f64,
    usize,
    f64,
    usize,
    f64,
    usize,
    Vec<&'static str>,
);

#[allow(clippy::too_many_arguments)]
fn compute_seq_metrics(
    seq: &str,
    quals: &[u8],
    min_len: usize,
    min_mean_qv: f64,
    min_q20_pct: f64,
    min_crl20: usize,
) -> QcSeqMetrics {
    let seq_upper = seq.to_ascii_uppercase();
    let length = seq_upper.len();
    let mut q_list: Vec<u8> = quals.iter().copied().take(length).collect();
    if q_list.len() < length {
        q_list.resize(length, 0);
    }

    let (mean_qv, median_qv, q20_bp, q20_pct, q30_bp, q30_pct, gc_pct, n_count) = if length > 0 {
        let sum_q: u64 = q_list.iter().map(|&q| q as u64).sum();
        let mean_qv = round2((sum_q as f64) / (length as f64));

        let mut sorted = q_list.clone();
        sorted.sort_unstable();
        let median_raw = if length % 2 == 1 {
            sorted[length / 2] as f64
        } else {
            (sorted[length / 2 - 1] as f64 + sorted[length / 2] as f64) / 2.0
        };
        let median_qv = round2(median_raw);

        let q20_bp = q_list.iter().filter(|&&q| q >= 20).count();
        let q30_bp = q_list.iter().filter(|&&q| q >= 30).count();
        let q20_pct = round2((q20_bp as f64 / length as f64) * 100.0);
        let q30_pct = round2((q30_bp as f64 / length as f64) * 100.0);

        let gc_count = seq_upper
            .bytes()
            .filter(|&b| b == b'G' || b == b'C')
            .count();
        let gc_pct = round2((gc_count as f64 / length as f64) * 100.0);
        let n_count = seq_upper.bytes().filter(|&b| b == b'N').count();
        (
            mean_qv,
            median_qv,
            q20_bp,
            q20_pct,
            q30_bp,
            q30_pct,
            gc_pct,
            n_count,
        )
    } else {
        (0.0, 0.0, 0, 0.0, 0, 0.0, 0.0, 0)
    };

    let crl20 = compute_crl20(&q_list, 20, 20.0);

    let mut fail_keys = Vec::new();
    if length < min_len {
        fail_keys.push("len");
    }
    if mean_qv < min_mean_qv {
        fail_keys.push("mean_qv");
    }
    if q20_pct < min_q20_pct {
        fail_keys.push("q20_pct");
    }
    if crl20 < min_crl20 {
        fail_keys.push("crl20");
    }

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
        fail_keys,
    )
}

pub fn evaluate_abif_qc(
    path: &Path,
    min_len: usize,
    min_mean_qv: f64,
    min_q20_pct: f64,
    min_crl20: usize,
) -> Result<QcMetrics, String> {
    let rec = read_abif_summary(path)?;
    let (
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
        fail_keys,
    ) = compute_seq_metrics(
        &rec.sequence,
        &rec.qualities,
        min_len,
        min_mean_qv,
        min_q20_pct,
        min_crl20,
    );

    let clean_peak_pct = Some(compute_clean_peak_pct(&rec));
    let spac_val = if rec.spac1 != 0.0 {
        rec.spac1
    } else {
        rec.spac3
    };
    let spac = Some(round2(spac_val));
    let sn_min = rec.sn_ratio.iter().copied().min().unwrap_or(0);
    let filename = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_string();

    Ok(QcMetrics {
        filename,
        sample_id: rec.sample_id,
        path: path.to_path_buf(),
        is_recalled: rec.is_recalled,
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
        clean_peak_pct,
        spac,
        sn_min,
        passed: fail_keys.is_empty(),
        fail_keys,
    })
}

pub fn evaluate_fastq_qc(
    path: &Path,
    min_len: usize,
    min_mean_qv: f64,
    min_q20_pct: f64,
    min_crl20: usize,
) -> Result<QcMetrics, String> {
    let content = fs::read_to_string(path)
        .map_err(|e| format!("Failed to read {}: {}", path.display(), e))?;
    let records = parse_fastq(&content);
    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample")
        .to_string();
    let filename = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_string();

    let (seq, quals, sample_id) = match records.into_iter().next() {
        Some(r) => {
            let sid = if r.id.is_empty() { stem.clone() } else { r.id };
            (r.sequence, r.qualities, sid)
        }
        None => (String::new(), Vec::new(), stem.clone()),
    };

    let (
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
        fail_keys,
    ) = compute_seq_metrics(
        &seq,
        &quals,
        min_len,
        min_mean_qv,
        min_q20_pct,
        min_crl20,
    );

    Ok(QcMetrics {
        filename,
        sample_id,
        path: path.to_path_buf(),
        is_recalled: stem.ends_with("_recalled"),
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
        clean_peak_pct: None,
        spac: None,
        sn_min: 0,
        passed: fail_keys.is_empty(),
        fail_keys,
    })
}

/// Evaluate QC for all `.ab1` and `.fastq`/`.fq` files in parallel across all CPU cores using `rayon`.
pub fn analyze_files_parallel(
    paths: &[PathBuf],
    min_len: usize,
    min_mean_qv: f64,
    min_q20_pct: f64,
    min_crl20: usize,
) -> Result<Vec<QcMetrics>, String> {
    paths
        .par_iter()
        .map(|p| {
            let ext = p
                .extension()
                .and_then(|s| s.to_str())
                .unwrap_or("")
                .to_ascii_lowercase();
            if ext == "fastq" || ext == "fq" {
                evaluate_fastq_qc(p, min_len, min_mean_qv, min_q20_pct, min_crl20)
            } else {
                evaluate_abif_qc(p, min_len, min_mean_qv, min_q20_pct, min_crl20)
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::abif::build_minimal_abif;

    #[test]
    fn test_compute_crl20_golden_cases() {
        assert_eq!(compute_crl20(&[], 20, 20.0), 0);
        assert_eq!(compute_crl20(&[25; 10], 20, 20.0), 10);
        assert_eq!(compute_crl20(&[19; 10], 20, 20.0), 0);
        assert_eq!(compute_crl20(&[20; 20], 20, 20.0), 20);

        let mut case5 = vec![30u8; 35];
        case5.extend(vec![5u8; 10]);
        case5.extend(vec![30u8; 50]);
        assert_eq!(compute_crl20(&case5, 20, 20.0), 58);

        let mut case6 = vec![10u8; 15];
        case6.extend(vec![25u8; 25]);
        case6.extend(vec![10u8; 15]);
        assert_eq!(compute_crl20(&case6, 20, 20.0), 37);
    }

    #[test]
    fn test_analyze_files_parallel() {
        let dir = std::env::temp_dir().join("sanger_core_qc_test");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let seq = "GATC".repeat(150); // 600 bp
        let quals = vec![35u8; 600];
        let raw = build_minimal_abif("QC_PASS", &seq, &quals, "GATC", 11.25);
        let ab1_path = dir.join("pass.ab1");
        fs::write(&ab1_path, &raw).unwrap();

        let fq_path = dir.join("fail.fastq");
        fs::write(&fq_path, "@FAIL\nACGT\n+\nIIII\n").unwrap();

        let res = analyze_files_parallel(&[ab1_path, fq_path], 500, 20.0, 50.0, 200).unwrap();
        assert_eq!(res.len(), 2);
        assert!(res[0].passed);
        assert_eq!(res[0].length, 600);
        assert_eq!(res[0].gc_pct, 50.0);
        assert_eq!(res[0].clean_peak_pct, Some(100.0));
        assert!(!res[1].passed);
        assert!(res[1].fail_keys.contains(&"len"));

        let _ = fs::remove_dir_all(&dir);
    }
}

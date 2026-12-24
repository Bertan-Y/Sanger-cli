//! Single-pass parallel file inspection summaries for `.ab1`, `.fastq`, and `.fasta`.

use std::fs;
use std::path::PathBuf;

use rayon::prelude::*;

use crate::abif::read_abif_summary;
use crate::fastx::{parse_fasta, parse_fastq};
use crate::qc::compute_crl20;
use crate::screen::{detect_dye_blobs, detect_mixed_template};

/// Compact single-file inspection summary returned by `inspect_files_parallel`.
#[derive(Debug, Clone)]
pub struct FileInspectSummary {
    pub path: String,
    pub filename: String,
    pub kind: String,
    pub length: usize,
    pub mean_qv: Option<f64>,
    pub q20_pct: Option<f64>,
    pub crl20: Option<usize>,
    pub clean_peak_pct: Option<f64>,
    pub mixed_peak_count: usize,
    pub mixed_template_suspect: bool,
    pub mixed_fraction: f64,
    pub dye_blob_suspect: bool,
    pub qc_status: String,
    pub error: Option<String>,
}

#[inline]
fn round2(val: f64) -> f64 {
    (val * 100.0).round() / 100.0
}

fn summarize_quals(quals: &[u8]) -> (f64, f64, usize) {
    if quals.is_empty() {
        return (0.0, 0.0, 0);
    }
    let n = quals.len() as f64;
    let sum: u64 = quals.iter().map(|&q| q as u64).sum();
    let q20 = quals.iter().filter(|&&q| q >= 20).count();
    let mean_qv = round2(sum as f64 / n);
    let q20_pct = round2((q20 as f64 / n) * 100.0);
    let crl20 = compute_crl20(quals, 20, 20.0);
    (mean_qv, q20_pct, crl20)
}

fn default_qc_status(length: usize, mean_qv: f64, q20_pct: f64, crl20: usize) -> String {
    if length >= 500 && mean_qv >= 20.0 && q20_pct >= 50.0 && crl20 >= 200 {
        "PASS".to_string()
    } else {
        "FAIL".to_string()
    }
}

fn inspect_single_file(path: &PathBuf) -> FileInspectSummary {
    let path_str = path.to_string_lossy().into_owned();
    let filename = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| path_str.clone());
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();

    let err_summary = |kind: &str, msg: String| FileInspectSummary {
        path: path_str.clone(),
        filename: filename.clone(),
        kind: kind.to_string(),
        length: 0,
        mean_qv: None,
        q20_pct: None,
        crl20: None,
        clean_peak_pct: None,
        mixed_peak_count: 0,
        mixed_template_suspect: false,
        mixed_fraction: 0.0,
        dye_blob_suspect: false,
        qc_status: "ERROR".to_string(),
        error: Some(msg),
    };

    if ext == "ab1" {
        let rec = match read_abif_summary(path) {
            Ok(r) => r,
            Err(e) => return err_summary("ab1", e),
        };
        let len = rec.sequence.len();
        let (mean_qv, q20_pct, crl20) = summarize_quals(&rec.qualities);
        let qc_status = default_qc_status(len, mean_qv, q20_pct, crl20);
        let (mixed_suspect, mixed_frac) =
            detect_mixed_template(&rec.p1am, &rec.p2am, 0.35, 0.15);
        let blobs = detect_dye_blobs(&rec.p1am, &rec.qualities, 60);

        let n_peaks = rec.p1am.len().min(rec.p2am.len());
        let mut mixed_peak_count = 0usize;
        let mut clean_peaks = 0usize;
        let mut valid_peaks = 0usize;
        for i in 0..n_peaks {
            let p1 = rec.p1am[i];
            let p2 = rec.p2am[i];
            if p1 > 0 {
                valid_peaks += 1;
                let ratio = p2 as f64 / p1 as f64;
                if ratio < 0.25 {
                    clean_peaks += 1;
                }
                if ratio >= 0.35 {
                    mixed_peak_count += 1;
                }
            }
        }
        let clean_peak_pct = if valid_peaks > 0 {
            Some(round2((clean_peaks as f64 / valid_peaks as f64) * 100.0))
        } else {
            None
        };

        return FileInspectSummary {
            path: path_str,
            filename,
            kind: "ab1".to_string(),
            length: len,
            mean_qv: Some(mean_qv),
            q20_pct: Some(q20_pct),
            crl20: Some(crl20),
            clean_peak_pct,
            mixed_peak_count,
            mixed_template_suspect: mixed_suspect,
            mixed_fraction: mixed_frac,
            dye_blob_suspect: !blobs.is_empty(),
            qc_status,
            error: None,
        };
    }

    if ext == "fastq" || ext == "fq" {
        let text = match fs::read_to_string(path) {
            Ok(t) => t,
            Err(e) => return err_summary("fastq", e.to_string()),
        };
        let recs = parse_fastq(&text);
        if recs.is_empty() {
            return err_summary("fastq", "Empty or invalid FASTQ file".to_string());
        }
        let rec = &recs[0];
        let len = rec.sequence.len();
        let (mean_qv, q20_pct, crl20) = summarize_quals(&rec.qualities);
        let qc_status = default_qc_status(len, mean_qv, q20_pct, crl20);
        let blobs = detect_dye_blobs(&[], &rec.qualities, 60);
        return FileInspectSummary {
            path: path_str,
            filename,
            kind: "fastq".to_string(),
            length: len,
            mean_qv: Some(mean_qv),
            q20_pct: Some(q20_pct),
            crl20: Some(crl20),
            clean_peak_pct: None,
            mixed_peak_count: 0,
            mixed_template_suspect: false,
            mixed_fraction: 0.0,
            dye_blob_suspect: !blobs.is_empty(),
            qc_status,
            error: None,
        };
    }

    if ext == "fasta" || ext == "fa" || ext == "fas" || ext == "fna" {
        let text = match fs::read_to_string(path) {
            Ok(t) => t,
            Err(e) => return err_summary("fasta", e.to_string()),
        };
        let recs = parse_fasta(&text);
        if recs.is_empty() {
            return err_summary("fasta", "Empty or invalid FASTA file".to_string());
        }
        let total_len: usize = recs.iter().map(|r| r.sequence.len()).sum();
        return FileInspectSummary {
            path: path_str,
            filename,
            kind: "fasta".to_string(),
            length: total_len,
            mean_qv: None,
            q20_pct: None,
            crl20: None,
            clean_peak_pct: None,
            mixed_peak_count: 0,
            mixed_template_suspect: false,
            mixed_fraction: 0.0,
            dye_blob_suspect: false,
            qc_status: "N/A".to_string(),
            error: None,
        };
    }

    err_summary("other", format!("Unsupported extension: .{ext}"))
}

/// Inspect multiple sequence/trace files in parallel using `rayon`.
pub fn inspect_files_parallel(paths: &[PathBuf]) -> Vec<FileInspectSummary> {
    paths.par_iter().map(inspect_single_file).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn test_inspect_fastq_and_fasta() {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let fq_path = std::env::temp_dir().join(format!("sanger_inspect_{nanos}.fastq"));
        let fa_path = std::env::temp_dir().join(format!("sanger_inspect_{nanos}.fasta"));
        let seq = "ACGT".repeat(150); // 600 bp
        let quals = "I".repeat(600); // Q40
        fs::write(&fq_path, format!("@s1\n{seq}\n+\n{quals}\n")).unwrap();
        fs::write(&fa_path, format!(">r1\n{seq}\n")).unwrap();

        let out = inspect_files_parallel(&[fq_path.clone(), fa_path.clone()]);
        let _ = fs::remove_file(&fq_path);
        let _ = fs::remove_file(&fa_path);

        assert_eq!(out.len(), 2);
        assert_eq!(out[0].kind, "fastq");
        assert_eq!(out[0].length, 600);
        assert_eq!(out[0].qc_status, "PASS");
        assert_eq!(out[0].mean_qv, Some(40.0));
        assert_eq!(out[1].kind, "fasta");
        assert_eq!(out[1].length, 600);
        assert_eq!(out[1].qc_status, "N/A");
    }
}

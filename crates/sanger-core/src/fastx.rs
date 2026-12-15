//! Built-in FASTA / FASTQ parsers, formatters, and rayon-parallel ABIF conversions.

use std::fs;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::abif::read_abif_summary;
use crate::trim::{mott_trim, trim_by_quality, trim_primers};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastxRecord {
    pub id: String,
    pub description: String,
    pub sequence: String,
    pub qualities: Vec<u8>,
}

/// Parse single or multi-FASTA content into `FastxRecord`s.
pub fn parse_fasta(content: &str) -> Vec<FastxRecord> {
    let mut records = Vec::new();
    let mut cur_id: Option<String> = None;
    let mut cur_desc = String::new();
    let mut cur_seq = String::new();

    for line in content.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                records.push(FastxRecord {
                    id,
                    description: std::mem::take(&mut cur_desc),
                    sequence: std::mem::take(&mut cur_seq),
                    qualities: Vec::new(),
                });
            }
            let header = header.trim();
            let id = header
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_string();
            cur_id = Some(id);
            cur_desc = header.to_string();
        } else if cur_id.is_some() {
            cur_seq.push_str(trimmed);
        }
    }

    if let Some(id) = cur_id {
        records.push(FastxRecord {
            id,
            description: cur_desc,
            sequence: cur_seq,
            qualities: Vec::new(),
        });
    }

    records
}

/// Parse FASTQ content (4-line standard or wrapped) into `FastxRecord`s.
pub fn parse_fastq(content: &str) -> Vec<FastxRecord> {
    let mut records = Vec::new();
    let mut lines = content.lines().peekable();

    while let Some(line) = lines.next() {
        let header_line = line.trim();
        if header_line.is_empty() {
            continue;
        }
        if !header_line.starts_with('@') {
            continue;
        }
        let header = header_line[1..].trim();
        let id = header.split_whitespace().next().unwrap_or("").to_string();

        let mut seq = String::new();
        while let Some(&next_line) = lines.peek() {
            let t = next_line.trim();
            if t.starts_with('+') {
                lines.next();
                break;
            }
            seq.push_str(t);
            lines.next();
        }

        let mut qual_str = String::new();
        while qual_str.len() < seq.len() {
            match lines.next() {
                Some(ql) => qual_str.push_str(ql.trim()),
                None => break,
            }
        }

        let qualities: Vec<u8> = qual_str
            .bytes()
            .take(seq.len())
            .map(|b| b.saturating_sub(33))
            .collect();

        records.push(FastxRecord {
            id,
            description: header.to_string(),
            sequence: seq,
            qualities,
        });
    }

    records
}

/// Format a FASTA record with 60-character line wrapping (Biopython-compatible).
pub fn format_fasta(id: &str, seq: &str) -> String {
    let mut out = String::with_capacity(id.len() + seq.len() + seq.len() / 60 + 8);
    out.push('>');
    out.push_str(id);
    out.push('\n');
    if seq.is_empty() {
        out.push('\n');
        return out;
    }
    let bytes = seq.as_bytes();
    for chunk in bytes.chunks(60) {
        out.push_str(&String::from_utf8_lossy(chunk));
        out.push('\n');
    }
    out
}

/// Format a FASTQ record with Phred+33 encoding (scores clamped to `0..=93`).
pub fn format_fastq(id: &str, seq: &str, quals: &[u8]) -> String {
    let mut out = String::with_capacity(id.len() + seq.len() * 2 + 12);
    out.push('@');
    out.push_str(id);
    out.push('\n');
    out.push_str(seq);
    out.push_str("\n+\n");
    for i in 0..seq.len() {
        let q = quals.get(i).copied().unwrap_or(2).min(93);
        out.push((q + 33) as char);
    }
    out.push('\n');
    out
}

fn apply_trimming(
    seq: String,
    mut quals: Vec<u8>,
    min_q: u8,
    trim_method: &str,
    do_trim_primers: bool,
) -> (String, Vec<u8>) {
    if quals.len() < seq.len() {
        quals.resize(seq.len(), 2);
    } else if quals.len() > seq.len() {
        quals.truncate(seq.len());
    }

    let (mut s, mut q) = if do_trim_primers {
        trim_primers(&seq, &quals, None, 2)
    } else {
        (seq, quals)
    };

    match trim_method.to_ascii_lowercase().as_str() {
        "mott" => {
            let res = mott_trim(&s, &q, 0.05);
            s = res.0;
            q = res.1;
        }
        "edge" => {
            if min_q > 0 && !q.is_empty() {
                let res = trim_by_quality(&s, &q, min_q);
                s = res.0;
                q = res.1;
            }
        }
        _ => {}
    }
    (s, q)
}

fn ensure_parent_dir(dst: &Path) -> Result<(), String> {
    if let Some(parent) = dst.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create dir {}: {}", parent.display(), e))?;
        }
    }
    Ok(())
}

pub fn ab1_to_fasta(
    src: &Path,
    dst: &Path,
    min_q: u8,
    trim_method: &str,
    do_trim_primers: bool,
) -> Result<PathBuf, String> {
    let rec = read_abif_summary(src)?;
    let (seq, _quals) = apply_trimming(
        rec.sequence,
        rec.qualities,
        min_q,
        trim_method,
        do_trim_primers,
    );
    let header = if rec.sample_id.is_empty() {
        src.file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("sample")
            .to_string()
    } else {
        rec.sample_id
    };

    ensure_parent_dir(dst)?;
    fs::write(dst, format_fasta(&header, &seq))
        .map_err(|e| format!("Failed to write {}: {}", dst.display(), e))?;
    Ok(dst.to_path_buf())
}

pub fn ab1_to_fastq(
    src: &Path,
    dst: &Path,
    trim_method: &str,
    do_trim_primers: bool,
) -> Result<PathBuf, String> {
    let rec = read_abif_summary(src)?;
    let (seq, quals) = apply_trimming(
        rec.sequence,
        rec.qualities,
        20,
        trim_method,
        do_trim_primers,
    );
    let header = if rec.sample_id.is_empty() {
        src.file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("sample")
            .to_string()
    } else {
        rec.sample_id
    };

    ensure_parent_dir(dst)?;
    fs::write(dst, format_fastq(&header, &seq, &quals))
        .map_err(|e| format!("Failed to write {}: {}", dst.display(), e))?;
    Ok(dst.to_path_buf())
}

pub fn fasta_to_fastq(src: &Path, dst: &Path, default_q: u8) -> Result<PathBuf, String> {
    let content = fs::read_to_string(src)
        .map_err(|e| format!("Failed to read {}: {}", src.display(), e))?;
    let records = parse_fasta(&content);
    let q_val = default_q.min(93);

    let mut out = String::new();
    for r in records {
        let header = if r.description.is_empty() {
            &r.id
        } else {
            &r.description
        };
        let quals = vec![q_val; r.sequence.len()];
        out.push_str(&format_fastq(header, &r.sequence, &quals));
    }

    ensure_parent_dir(dst)?;
    fs::write(dst, out).map_err(|e| format!("Failed to write {}: {}", dst.display(), e))?;
    Ok(dst.to_path_buf())
}

pub fn batch_ab1_to_fastq(
    srcs: &[PathBuf],
    dsts: &[PathBuf],
    trim_method: &str,
    do_trim_primers: bool,
) -> Result<Vec<PathBuf>, String> {
    if srcs.len() != dsts.len() {
        return Err("srcs and dsts length mismatch".to_string());
    }
    srcs.par_iter()
        .zip(dsts.par_iter())
        .map(|(s, d)| ab1_to_fastq(s, d, trim_method, do_trim_primers))
        .collect()
}

pub fn batch_ab1_to_fasta(
    srcs: &[PathBuf],
    dsts: &[PathBuf],
    min_q: u8,
    trim_method: &str,
    do_trim_primers: bool,
) -> Result<Vec<PathBuf>, String> {
    if srcs.len() != dsts.len() {
        return Err("srcs and dsts length mismatch".to_string());
    }
    srcs.par_iter()
        .zip(dsts.par_iter())
        .map(|(s, d)| ab1_to_fasta(s, d, min_q, trim_method, do_trim_primers))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::abif::build_minimal_abif;

    #[test]
    fn test_parse_and_format_fasta_fastq() {
        let fa = ">seq1 sample description\nACGTACGT\nTGCA\n>seq2\nGGGG\n";
        let recs = parse_fasta(fa);
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].id, "seq1");
        assert_eq!(recs[0].sequence, "ACGTACGTTGCA");
        assert_eq!(recs[1].id, "seq2");
        assert_eq!(recs[1].sequence, "GGGG");

        let fq = format_fastq("seq1", "ACGT", &[40, 30, 20, 10]);
        let fq_recs = parse_fastq(&fq);
        assert_eq!(fq_recs.len(), 1);
        assert_eq!(fq_recs[0].id, "seq1");
        assert_eq!(fq_recs[0].sequence, "ACGT");
        assert_eq!(fq_recs[0].qualities, vec![40, 30, 20, 10]);
    }

    #[test]
    fn test_ab1_conversions_and_batch() {
        let dir = std::env::temp_dir().join("sanger_core_fastx_test");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let seq = "GATCGATCGATC";
        let quals = vec![10, 10, 35, 38, 40, 40, 38, 35, 32, 30, 8, 5];
        let raw = build_minimal_abif("TEST_SAMPLE", seq, &quals, "GATC", 11.0);
        let ab1_path = dir.join("test1.ab1");
        fs::write(&ab1_path, &raw).unwrap();

        let fa_path = dir.join("out.fasta");
        ab1_to_fasta(&ab1_path, &fa_path, 20, "edge", false).unwrap();
        let fa_recs = parse_fasta(&fs::read_to_string(&fa_path).unwrap());
        assert_eq!(fa_recs[0].sequence, "TCGATCGA");

        let fq_path = dir.join("out.fastq");
        batch_ab1_to_fastq(
            std::slice::from_ref(&ab1_path),
            std::slice::from_ref(&fq_path),
            "none",
            false,
        )
        .unwrap();
        let fq_recs = parse_fastq(&fs::read_to_string(&fq_path).unwrap());
        assert_eq!(fq_recs[0].sequence, seq);
        assert_eq!(fq_recs[0].qualities, quals);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_batch_ab1_mott_and_primer_trimming() {
        let dir = std::env::temp_dir().join("sanger_core_fastx_mott_primer_test");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let low_q_5p = "NNNN";
        let primer_27f = "AGAGTTTGATCATGGCTCAG";
        let core_seq = "ACGTACGTACGTACGTACGTACGTACGTACGT";
        let low_q_3p = "NNNN";
        let seq = format!("{low_q_5p}{primer_27f}{core_seq}{low_q_3p}");

        let mut quals = vec![2u8; low_q_5p.len()];
        quals.extend(vec![35u8; primer_27f.len() + core_seq.len()]);
        quals.extend(vec![2u8; low_q_3p.len()]);

        let raw = build_minimal_abif("MOTT_PRIMER", &seq, &quals, "GATC", 11.0);
        let ab1_path = dir.join("mott_primer.ab1");
        fs::write(&ab1_path, &raw).unwrap();

        let fa_path = dir.join("out.fasta");
        batch_ab1_to_fasta(
            std::slice::from_ref(&ab1_path),
            std::slice::from_ref(&fa_path),
            0,
            "mott",
            true,
        )
        .unwrap();
        let fa_recs = parse_fasta(&fs::read_to_string(&fa_path).unwrap());
        assert_eq!(fa_recs.len(), 1);
        assert_eq!(fa_recs[0].sequence, core_seq);

        let fq_path = dir.join("out.fastq");
        batch_ab1_to_fastq(
            std::slice::from_ref(&ab1_path),
            std::slice::from_ref(&fq_path),
            "mott",
            true,
        )
        .unwrap();
        let fq_recs = parse_fastq(&fs::read_to_string(&fq_path).unwrap());
        assert_eq!(fq_recs.len(), 1);
        assert_eq!(fq_recs[0].sequence, core_seq);
        assert_eq!(fq_recs[0].qualities, vec![35u8; core_seq.len()]);

        let _ = fs::remove_dir_all(&dir);
    }
}

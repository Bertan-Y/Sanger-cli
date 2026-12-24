//! Dye-blob, mixed-template, vector screening, and parallel SHA-256 hashing.

use std::fs::File;
use std::io::{BufReader, Read};
use std::path::PathBuf;

use rayon::prelude::*;
use sha2::{Digest, Sha256};

const HASH_CHUNK_SIZE: usize = 65536; // 64 KiB

/// Return the 4-bit IUPAC nucleotide bitmask matching Python `screen._IUPAC_MASKS`.
#[inline]
pub fn iupac_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' | b'U' => 0b1000,
        b'R' => 0b0101,
        b'Y' => 0b1010,
        b'S' => 0b0110,
        b'W' => 0b1001,
        b'K' => 0b1100,
        b'M' => 0b0011,
        b'B' => 0b1110,
        b'D' => 0b1101,
        b'H' => 0b1011,
        b'V' => 0b0111,
        b'N' => 0b1111,
        _ => 0,
    }
}

/// Count IUPAC-compatible matches between two byte slices of equal length.
#[inline]
pub fn iupac_match_count(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b.iter())
        .filter(|(&ca, &cb)| (iupac_mask(ca) & iupac_mask(cb)) != 0)
        .count()
}

/// Reverse-complement an uppercase ASCII DNA sequence using IUPAC rules.
pub fn revcomp_bytes(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'T' | b'U' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'R' => b'Y',
            b'Y' => b'R',
            b'S' => b'S',
            b'W' => b'W',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'V' => b'B',
            b'D' => b'H',
            b'H' => b'D',
            b'N' => b'N',
            other => other,
        })
        .collect()
}

/// Detect likely dye-blob artifacts in the first `scan_bp` bases.
///
/// Mirrors Python `screen.detect_dye_blobs` 1:1 and returns 1-based inclusive
/// `(start, end, kind)` tuples where `kind` is `"low_q_early"` or `"amp_spike"`.
pub fn detect_dye_blobs(
    p1am: &[i32],
    qualities: &[u8],
    scan_bp: usize,
) -> Vec<(usize, usize, String)> {
    let n = if !qualities.is_empty() && !p1am.is_empty() {
        scan_bp.min(qualities.len()).min(p1am.len())
    } else if !qualities.is_empty() {
        scan_bp.min(qualities.len())
    } else {
        scan_bp.min(p1am.len())
    };
    if n < 5 {
        return Vec::new();
    }

    let mut blobs: Vec<(usize, usize, String)> = Vec::new();

    // 1) Consecutive very-low quality bases at start/early window
    if qualities.len() >= n {
        let mut run_start: Option<usize> = None;
        for (i, &q) in qualities.iter().take(n).enumerate() {
            if q < 15 {
                if run_start.is_none() {
                    run_start = Some(i);
                }
            } else if let Some(s) = run_start.take() {
                if i - s >= 5 {
                    blobs.push((s + 1, i, "low_q_early".to_string()));
                }
            }
        }
        if let Some(s) = run_start {
            if n - s >= 5 {
                blobs.push((s + 1, n, "low_q_early".to_string()));
            }
        }
    }

    // 2) Saturated amplitude spike >= 4x median p1am
    if p1am.len() >= n {
        let mut sorted = p1am.to_vec();
        sorted.sort_unstable();
        let med_amp = sorted[sorted.len() / 2];
        if med_amp > 0 {
            let spike_threshold = (med_amp as f64) * 4.0;
            let mut sp_start: Option<usize> = None;
            for (i, &amp) in p1am.iter().take(n).enumerate() {
                if (amp as f64) >= spike_threshold {
                    if sp_start.is_none() {
                        sp_start = Some(i);
                    }
                } else if let Some(s) = sp_start.take() {
                    if i - s >= 2 {
                        blobs.push((s + 1, i, "amp_spike".to_string()));
                    }
                }
            }
            if let Some(s) = sp_start {
                if n - s >= 2 {
                    blobs.push((s + 1, n, "amp_spike".to_string()));
                }
            }
        }
    }

    blobs
}

/// Detect mixed-template signal using secondary/primary peak ratio (P2AM/P1AM).
///
/// Mirrors Python `screen.detect_mixed_template` 1:1.
pub fn detect_mixed_template(
    p1am: &[i32],
    p2am: &[i32],
    ratio_threshold: f64,
    min_fraction: f64,
) -> (bool, f64) {
    let n = p1am.len().min(p2am.len());
    if n == 0 {
        return (false, 0.0);
    }
    let mut mixed = 0usize;
    let mut valid = 0usize;
    for i in 0..n {
        let p1 = p1am[i];
        let p2 = p2am[i];
        if p1 <= 0 {
            continue;
        }
        valid += 1;
        if (p2 as f64 / p1 as f64) >= ratio_threshold {
            mixed += 1;
        }
    }
    if valid == 0 {
        return (false, 0.0);
    }
    let frac = ((mixed as f64 / valid as f64) * 10000.0).round() / 10000.0;
    (frac >= min_fraction, frac)
}

/// Scan a sequence for vector/polylinker residue hits (forward and revcomp).
///
/// Mirrors Python `screen.screen_vectors` 1:1 and returns 1-based inclusive
/// `(label, start, end)` tuples.
pub fn screen_vectors(
    seq: &str,
    vectors: &[(String, String)],
    min_match: usize,
    max_mismatches: usize,
) -> Vec<(String, usize, usize)> {
    let upper: Vec<u8> = seq.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let mut hits: Vec<(String, usize, usize)> = Vec::new();

    for (name, vseq) in vectors {
        let v_clean: Vec<u8> = vseq.bytes().map(|b| b.to_ascii_uppercase()).collect();
        if v_clean.len() < min_match {
            continue;
        }
        let rc = revcomp_bytes(&v_clean);
        let candidates = [(name.clone(), &v_clean), (format!("{name}_rc"), &rc)];
        for (label, motif) in candidates {
            let mlen = motif.len();
            if upper.len() < mlen {
                continue;
            }
            for start in 0..=(upper.len() - mlen) {
                let mismatches = mlen - iupac_match_count(&upper[start..start + mlen], motif);
                if mismatches <= max_mismatches {
                    hits.push((label, start + 1, start + mlen));
                    break;
                }
            }
        }
    }

    hits
}

/// Compute lowercase hex SHA-256 of a single file using 64 KiB streaming chunks.
pub fn sha256_file(path: &PathBuf) -> Result<String, String> {
    let file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut reader = BufReader::with_capacity(HASH_CHUNK_SIZE, file);
    let mut hasher = Sha256::new();
    let mut buf = vec![0u8; HASH_CHUNK_SIZE];
    loop {
        let read = reader
            .read(&mut buf)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if read == 0 {
            break;
        }
        hasher.update(&buf[..read]);
    }
    let digest = hasher.finalize();
    let mut hex = String::with_capacity(64);
    for byte in digest {
        use std::fmt::Write;
        let _ = write!(&mut hex, "{byte:02x}");
    }
    Ok(hex)
}

/// Compute SHA-256 digests for multiple files in parallel using `rayon`.
pub fn hash_files_parallel(paths: &[PathBuf]) -> Vec<Result<String, String>> {
    paths.par_iter().map(sha256_file).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn test_screen_vectors_fwd_and_rc() {
        let seed = "CGCCAGGGTTTTCCCAGTCACGAC".to_string();
        let rc_seed = String::from_utf8(revcomp_bytes(seed.as_bytes())).unwrap();
        let seq = format!("AAAAAA{seed}TTTTTT{rc_seed}GGGG");
        let vectors = vec![("M13F".to_string(), seed.clone())];
        let hits = screen_vectors(&seq, &vectors, 18, 2);
        assert_eq!(hits.len(), 2);
        assert_eq!(hits[0].0, "M13F");
        assert_eq!(hits[0].1, 7);
        assert_eq!(hits[1].0, "M13F_rc");
    }

    #[test]
    fn test_detect_mixed_template() {
        let p1 = vec![100, 100, 100, 100, 100];
        let p2 = vec![50, 40, 10, 5, 0];
        let (is_mixed, frac) = detect_mixed_template(&p1, &p2, 0.35, 0.15);
        assert!(is_mixed);
        assert!((frac - 0.4).abs() < 1e-6);

        let (is_mixed_high, _) = detect_mixed_template(&p1, &p2, 0.35, 0.5);
        assert!(!is_mixed_high);
    }

    #[test]
    fn test_detect_dye_blobs_low_q_and_spike() {
        let quals = vec![10, 10, 10, 10, 10, 10, 35, 35, 35, 35];
        let p1am = vec![100, 100, 500, 500, 100, 100, 100, 100, 100, 100];
        let blobs = detect_dye_blobs(&p1am, &quals, 60);
        assert!(blobs.iter().any(|b| b.2 == "low_q_early" && b.0 == 1 && b.1 == 6));
        assert!(blobs.iter().any(|b| b.2 == "amp_spike" && b.0 == 3 && b.1 == 4));
    }

    #[test]
    fn test_hash_files_parallel_known_vector() {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let p1 = std::env::temp_dir().join(format!("sanger_hash_test_{nanos}_1.txt"));
        let p2 = std::env::temp_dir().join(format!("sanger_hash_test_{nanos}_2.txt"));
        {
            let mut f = File::create(&p1).unwrap();
            f.write_all(b"abc").unwrap();
        }
        {
            let mut f = File::create(&p2).unwrap();
            f.write_all(b"").unwrap();
        }
        let hashes = hash_files_parallel(&[p1.clone(), p2.clone()]);
        let _ = std::fs::remove_file(&p1);
        let _ = std::fs::remove_file(&p2);
        assert_eq!(
            hashes[0].as_deref().unwrap(),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(
            hashes[1].as_deref().unwrap(),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
    }
}

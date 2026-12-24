//! Forward + reverse Sanger read pairing and overlap consensus assembly.

use rayon::prelude::*;

/// Result of assembling a forward and reverse Sanger read pair.
#[derive(Debug, Clone, PartialEq)]
pub struct ConsensusResult {
    pub consensus_seq: String,
    pub consensus_quals: Vec<u8>,
    pub overlap_len: usize,
    pub identity_pct: f64,
    pub forward_len: usize,
    pub reverse_len: usize,
    pub conflicts: usize,
}

const MATCH_SCORE: i32 = 2;
const MISMATCH_PENALTY: i32 = -3;
const GAP_PENALTY: i32 = -4;

/// Return the IUPAC complement of a single DNA base (uppercase).
#[inline]
pub fn complement_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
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
        _ => b'N',
    }
}

/// Compute the reverse complement of a DNA sequence and reverse its quality vector.
pub fn reverse_complement_with_quals(seq: &str, quals: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let rc_seq: Vec<u8> = seq.bytes().rev().map(complement_base).collect();
    let rc_quals: Vec<u8> = quals.iter().copied().rev().collect();
    (rc_seq, rc_quals)
}

/// Return the IUPAC ambiguity code for two discordant uppercase DNA bases.
#[inline]
fn iupac_pair(a: u8, b: u8) -> u8 {
    let (x, y) = if a <= b { (a, b) } else { (b, a) };
    match (x, y) {
        (b'A', b'G') => b'R',
        (b'C', b'T') => b'Y',
        (b'C', b'G') => b'S',
        (b'A', b'T') => b'W',
        (b'G', b'T') => b'K',
        (b'A', b'C') => b'M',
        _ => b'N',
    }
}

#[inline]
fn base_score(a: u8, b: u8) -> i32 {
    if a == b && a != b'N' {
        MATCH_SCORE
    } else if a == b'N' || b == b'N' {
        -1
    } else {
        MISMATCH_PENALTY
    }
}

/// Assemble a forward read and a reverse read into a Phred-weighted consensus sequence.
///
/// `rev_seq` and `rev_quals` are reverse-complemented internally before overlap alignment.
/// `min_identity` is expressed as a fraction in `[0.0, 1.0]` (e.g. `0.75` for 75%).
pub fn assemble_forward_reverse(
    fwd_seq: &str,
    fwd_quals: &[u8],
    rev_seq: &str,
    rev_quals: &[u8],
    min_overlap: usize,
    min_identity: f64,
) -> Result<ConsensusResult, String> {
    if fwd_seq.is_empty() || rev_seq.is_empty() {
        return Err("Forward and reverse sequences must be non-empty".to_string());
    }
    if fwd_seq.len() != fwd_quals.len() {
        return Err(format!(
            "Forward sequence length ({}) does not match qualities length ({})",
            fwd_seq.len(),
            fwd_quals.len()
        ));
    }
    if rev_seq.len() != rev_quals.len() {
        return Err(format!(
            "Reverse sequence length ({}) does not match qualities length ({})",
            rev_seq.len(),
            rev_quals.len()
        ));
    }

    let min_id_frac = if min_identity > 1.0 {
        min_identity / 100.0
    } else {
        min_identity
    };

    let fwd: Vec<u8> = fwd_seq.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let (rc_rev, rc_quals) = reverse_complement_with_quals(rev_seq, rev_quals);

    let m = fwd.len();
    let n = rc_rev.len();
    let cols = n + 1;

    // Semi-global overlap DP: free leading and trailing gaps in both sequences.
    // Traceback codes: 0 = diag, 1 = up (gap in rc_rev), 2 = left (gap in fwd).
    let mut dp = vec![0i32; (m + 1) * cols];
    let mut tb = vec![0u8; (m + 1) * cols];

    for i in 1..=m {
        let fi = fwd[i - 1];
        for j in 1..=n {
            let diag = dp[(i - 1) * cols + (j - 1)] + base_score(fi, rc_rev[j - 1]);
            let up = dp[(i - 1) * cols + j] + GAP_PENALTY;
            let left = dp[i * cols + (j - 1)] + GAP_PENALTY;

            let idx = i * cols + j;
            if diag >= up && diag >= left {
                dp[idx] = diag;
                tb[idx] = 0;
            } else if up >= left {
                dp[idx] = up;
                tb[idx] = 1;
            } else {
                dp[idx] = left;
                tb[idx] = 2;
            }
        }
    }

    // Best end position on last row (i == m) or last column (j == n).
    let mut best_score = i32::MIN;
    let mut end_i = m;
    let mut end_j = n;

    for j in 1..=n {
        let s = dp[m * cols + j];
        if s > best_score {
            best_score = s;
            end_i = m;
            end_j = j;
        }
    }
    for i in 1..=m {
        let s = dp[i * cols + n];
        if s > best_score {
            best_score = s;
            end_i = i;
            end_j = n;
        }
    }

    // Traceback through the overlap region.
    let mut overlap_ops: Vec<(Option<usize>, Option<usize>)> = Vec::new();
    let mut i = end_i;
    let mut j = end_j;
    while i > 0 && j > 0 {
        let dir = tb[i * cols + j];
        match dir {
            0 => {
                overlap_ops.push((Some(i - 1), Some(j - 1)));
                i -= 1;
                j -= 1;
            }
            1 => {
                overlap_ops.push((Some(i - 1), None));
                i -= 1;
            }
            _ => {
                overlap_ops.push((None, Some(j - 1)));
                j -= 1;
            }
        }
    }
    overlap_ops.reverse();
    let start_i = i;
    let start_j = j;

    let overlap_len = overlap_ops.len();
    if overlap_len < min_overlap {
        return Err(format!(
            "Overlap length ({}) is below minimum required ({})",
            overlap_len, min_overlap
        ));
    }

    let mut matches = 0usize;
    for &(fi_opt, rj_opt) in &overlap_ops {
        if let (Some(fi), Some(rj)) = (fi_opt, rj_opt) {
            if fwd[fi] == rc_rev[rj] && fwd[fi] != b'N' {
                matches += 1;
            }
        }
    }
    let identity_frac = matches as f64 / overlap_len as f64;
    let identity_pct = identity_frac * 100.0;

    if identity_frac < min_id_frac {
        return Err(format!(
            "Overlap identity ({:.1}%) is below minimum required ({:.1}%)",
            identity_pct,
            min_id_frac * 100.0
        ));
    }

    let mut cons_seq: Vec<u8> = Vec::with_capacity(m + n);
    let mut cons_quals: Vec<u8> = Vec::with_capacity(m + n);
    let mut conflicts = 0usize;

    // 1. Leading overhang before the overlap.
    for idx in 0..start_i {
        cons_seq.push(fwd[idx]);
        cons_quals.push(fwd_quals[idx]);
    }
    for idx in 0..start_j {
        cons_seq.push(rc_rev[idx]);
        cons_quals.push(rc_quals[idx]);
    }

    // 2. Overlap region: Phred quality-weighted consensus.
    for (fi_opt, rj_opt) in overlap_ops {
        match (fi_opt, rj_opt) {
            (Some(fi), Some(rj)) => {
                let fb = fwd[fi];
                let fq = fwd_quals[fi];
                let rb = rc_rev[rj];
                let rq = rc_quals[rj];

                if fb == rb {
                    cons_seq.push(fb);
                    cons_quals.push(fq.max(rq));
                } else if fb == b'N' {
                    cons_seq.push(rb);
                    cons_quals.push(rq);
                } else if rb == b'N' {
                    cons_seq.push(fb);
                    cons_quals.push(fq);
                } else {
                    conflicts += 1;
                    let qdiff = fq.abs_diff(rq);
                    if qdiff >= 5 {
                        if fq >= rq {
                            cons_seq.push(fb);
                            cons_quals.push(fq);
                        } else {
                            cons_seq.push(rb);
                            cons_quals.push(rq);
                        }
                    } else {
                        cons_seq.push(iupac_pair(fb, rb));
                        cons_quals.push(((fq as u16 + rq as u16) / 2) as u8);
                    }
                }
            }
            (Some(fi), None) => {
                conflicts += 1;
                cons_seq.push(fwd[fi]);
                cons_quals.push(fwd_quals[fi]);
            }
            (None, Some(rj)) => {
                conflicts += 1;
                cons_seq.push(rc_rev[rj]);
                cons_quals.push(rc_quals[rj]);
            }
            (None, None) => {}
        }
    }

    // 3. Trailing overhang after the overlap.
    for idx in end_i..m {
        cons_seq.push(fwd[idx]);
        cons_quals.push(fwd_quals[idx]);
    }
    for idx in end_j..n {
        cons_seq.push(rc_rev[idx]);
        cons_quals.push(rc_quals[idx]);
    }

    let consensus_seq = String::from_utf8(cons_seq)
        .map_err(|e| format!("Invalid UTF-8 in consensus sequence: {e}"))?;

    Ok(ConsensusResult {
        consensus_seq,
        consensus_quals: cons_quals,
        overlap_len,
        identity_pct,
        forward_len: m,
        reverse_len: n,
        conflicts,
    })
}

/// Assemble multiple forward/reverse read pairs in parallel using `rayon`.
///
/// Each element in `pairs` is `(sample_name, fwd_seq, fwd_quals, rev_seq, rev_quals)`.
pub fn batch_assemble_pairs(
    pairs: &[(String, String, Vec<u8>, String, Vec<u8>)],
    min_overlap: usize,
    min_identity: f64,
) -> Vec<(String, Result<ConsensusResult, String>)> {
    pairs
        .par_iter()
        .map(|(name, fwd_seq, fwd_quals, rev_seq, rev_quals)| {
            let res = assemble_forward_reverse(
                fwd_seq,
                fwd_quals,
                rev_seq,
                rev_quals,
                min_overlap,
                min_identity,
            );
            (name.clone(), res)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn revcomp(s: &str) -> String {
        let bytes: Vec<u8> = s.bytes().rev().map(complement_base).collect();
        String::from_utf8(bytes).unwrap()
    }

    #[test]
    fn test_perfect_overlap_assembly() {
        let full = "ATGCGTACGTAGCTAGCTAGCATGCATGCATGCAATTGGCC";
        let fwd = &full[..30];
        let rev_region = &full[10..];
        let rev = revcomp(rev_region);

        let fwd_q = vec![35u8; fwd.len()];
        let rev_q = vec![40u8; rev.len()];

        let res = assemble_forward_reverse(fwd, &fwd_q, &rev, &rev_q, 15, 0.75).unwrap();
        assert_eq!(res.consensus_seq, full);
        assert_eq!(res.overlap_len, 20);
        assert!((res.identity_pct - 100.0).abs() < 1e-6);
        assert_eq!(res.conflicts, 0);
        assert_eq!(res.forward_len, fwd.len());
        assert_eq!(res.reverse_len, rev.len());
    }

    #[test]
    fn test_conflict_resolution_by_phred_quality() {
        let fwd = "ATGCGTACGTAGCTAGCTAGCATGCATGCA";
        let mut rev_region_bytes = fwd.as_bytes()[5..].to_vec();
        // Introduce a mismatch at position 15 of fwd (index 10 of rev_region)
        rev_region_bytes[10] = if rev_region_bytes[10] == b'G' { b'A' } else { b'G' };
        let rev_region = String::from_utf8(rev_region_bytes).unwrap();
        let rev = revcomp(&rev_region);

        let mut fwd_q = vec![30u8; fwd.len()];
        fwd_q[15] = 10; // low quality in forward
        let mut rev_q = vec![30u8; rev.len()];
        // Index 10 in rev_region corresponds to (rev.len() - 1 - 10) in rev
        let rev_idx = rev.len() - 1 - 10;
        rev_q[rev_idx] = 45; // high quality in reverse

        let res = assemble_forward_reverse(fwd, &fwd_q, &rev, &rev_q, 15, 0.75).unwrap();
        assert_eq!(res.conflicts, 1);
        assert_eq!(res.consensus_seq.as_bytes()[15], rev_region.as_bytes()[10]);
        assert_eq!(res.consensus_quals[15], 45);
    }

    #[test]
    fn test_conflict_iupac_on_equal_quality() {
        let fwd = "ATGCGTACGTAGCTAGCTAGCATGCATGCA";
        let mut rev_region_bytes = fwd.as_bytes()[5..].to_vec();
        // Original fwd[15] is 'G'; set rev_region[10] to 'A' -> G/A => 'R'
        assert_eq!(fwd.as_bytes()[15], b'G');
        rev_region_bytes[10] = b'A';
        let rev_region = String::from_utf8(rev_region_bytes).unwrap();
        let rev = revcomp(&rev_region);

        let fwd_q = vec![30u8; fwd.len()];
        let rev_q = vec![30u8; rev.len()];

        let res = assemble_forward_reverse(fwd, &fwd_q, &rev, &rev_q, 15, 0.75).unwrap();
        assert_eq!(res.conflicts, 1);
        assert_eq!(res.consensus_seq.as_bytes()[15], b'R');
    }

    #[test]
    fn test_rejects_insufficient_overlap() {
        let fwd = "AAAAAAAAAAAAAAAAAAAA";
        let rev = "TTTTTTTTTTTTTTTTTTTT";
        let fq = vec![30u8; fwd.len()];
        let rq = vec![30u8; rev.len()];
        // Identical after revcomp, but min_overlap=25 > 20
        let err = assemble_forward_reverse(fwd, &fq, rev, &rq, 25, 0.75).unwrap_err();
        assert!(err.contains("Overlap length"));
    }

    #[test]
    fn test_rejects_low_identity() {
        let fwd = "ATGCGTACGTAGCTAGCTAGCATGCATGCA";
        let rev = "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG";
        let fq = vec![30u8; fwd.len()];
        let rq = vec![30u8; rev.len()];
        let err = assemble_forward_reverse(fwd, &fq, rev, &rq, 10, 0.90).unwrap_err();
        assert!(err.contains("identity") || err.contains("Overlap"));
    }

    #[test]
    fn test_batch_assemble_pairs_parallel() {
        let full = "ATGCGTACGTAGCTAGCTAGCATGCATGCATGCAATTGGCC";
        let fwd = full[..30].to_string();
        let rev = revcomp(&full[10..]);
        let fq = vec![35u8; fwd.len()];
        let rq = vec![40u8; rev.len()];
        let pairs = vec![
            ("S1".to_string(), fwd.clone(), fq.clone(), rev.clone(), rq.clone()),
            ("S2".to_string(), "AAAA".to_string(), vec![30; 4], "GGGG".to_string(), vec![30; 4]),
        ];
        let results = batch_assemble_pairs(&pairs, 15, 0.75);
        assert_eq!(results.len(), 2);
        assert_eq!(results[0].0, "S1");
        assert_eq!(results[0].1.as_ref().unwrap().consensus_seq, full);
        assert_eq!(results[1].0, "S2");
        assert!(results[1].1.is_err());
    }

    #[test]
    fn test_pairwise_identity_matrix() {
        let seqs = vec![
            "ACGT-A".to_string(),
            "ACGTTA".to_string(),
            "TCGT--".to_string(),
        ];
        let mat = pairwise_identity_matrix(&seqs);
        assert_eq!(mat.len(), 3);
        assert!((mat[0][0] - 100.0).abs() < 1e-9);
        assert!((mat[0][1] - 100.0).abs() < 1e-9); // '-' skipped in both -> ACGTA == ACGTA
        assert!((mat[0][2] - 75.0).abs() < 1e-9);  // 4 non-gap cols, 3 match (C,G,T)
        assert!((mat[1][2] - 75.0).abs() < 1e-9);
        assert!((mat[2][0] - mat[0][2]).abs() < 1e-9);
    }
}

/// Compute an N x N pairwise sequence identity matrix (0.0..=100.0) in parallel.
///
/// Mirrors Python `export_pkg._write_identity_matrix`: compares uppercased bases
/// at each position, skipping columns where either sequence contains `'-'`.
pub fn pairwise_identity_matrix(seqs: &[String]) -> Vec<Vec<f64>> {
    let n = seqs.len();
    let upper: Vec<Vec<u8>> = seqs
        .iter()
        .map(|s| s.bytes().map(|b| b.to_ascii_uppercase()).collect())
        .collect();

    (0..n)
        .into_par_iter()
        .map(|i| {
            let s_i = &upper[i];
            let mut row = vec![0.0f64; n];
            for j in 0..n {
                let s_j = &upper[j];
                let mut comp = 0usize;
                let mut matched = 0usize;
                for (&a, &b) in s_i.iter().zip(s_j.iter()) {
                    if a == b'-' || b == b'-' {
                        continue;
                    }
                    comp += 1;
                    if a == b {
                        matched += 1;
                    }
                }
                row[j] = if comp > 0 {
                    (matched as f64 / comp as f64) * 100.0
                } else {
                    0.0
                };
            }
            row
        })
        .collect()
}

//! Quality trimming (edge & Modified Mott) and Sanger barcode primer trimming.

/// Common Sanger barcode primers: `(name, 5'->3' sequence with IUPAC codes)`.
pub const DEFAULT_BARCODE_PRIMERS: &[(&str, &str)] = &[
    ("27F", "AGAGTTTGATCMTGGCTCAG"),
    ("1492R", "TACGGYTACCTTGTTACGACTT"),
    ("ITS1", "TCCGTAGGTGAACCTGCGG"),
    ("ITS4", "TCCTCCGCTTATTGATATGC"),
    ("M13F", "TGTAAAACGACGGCCAGT"),
    ("M13R", "CAGGAAACAGCTATGACC"),
    ("COI-LCO1490", "GGTCAACAAATCATAAAGATATTGG"),
    ("COI-HCO2198", "TAAACTTCAGGGTGACCAAAAAATCA"),
];

/// Classic edge quality trimming: remove leading and trailing bases with `q < min_q`.
pub fn trim_by_quality(seq: &str, quals: &[u8], min_q: u8) -> (String, Vec<u8>) {
    let bytes = seq.as_bytes();
    if min_q == 0 || bytes.is_empty() || bytes.len() != quals.len() {
        return (seq.to_string(), quals.to_vec());
    }
    let mut start = 0;
    let mut end = bytes.len();
    while start < end && quals[start] < min_q {
        start += 1;
    }
    while end > start && quals[end - 1] < min_q {
        end -= 1;
    }
    (
        String::from_utf8_lossy(&bytes[start..end]).into_owned(),
        quals[start..end].to_vec(),
    )
}

/// Modified Mott quality trimming (Phred/bwa-style):
///
/// For each base `i`, error probability `p_i = 10^(-q_i / 10)` and score
/// `s_i = error_prob_cutoff - p_i`. Returns the contiguous slice maximizing
/// the cumulative score sum. If no positive-scoring region exists, returns empty.
pub fn mott_trim(seq: &str, quals: &[u8], error_prob_cutoff: f64) -> (String, Vec<u8>) {
    let bytes = seq.as_bytes();
    let n = bytes.len().min(quals.len());
    if n == 0 {
        return (String::new(), Vec::new());
    }

    let mut best_sum = 0.0f64;
    let mut best_start = 0usize;
    let mut best_end = 0usize;

    let mut cur_sum = 0.0f64;
    let mut cur_start = 0usize;

    for (i, &q) in quals[..n].iter().enumerate() {
        let p_err = 10.0f64.powf(-(q as f64) / 10.0);
        let score = error_prob_cutoff - p_err;
        cur_sum += score;
        if cur_sum <= 0.0 {
            cur_sum = 0.0;
            cur_start = i + 1;
        } else if cur_sum > best_sum {
            best_sum = cur_sum;
            best_start = cur_start;
            best_end = i + 1;
        }
    }

    if best_sum <= 0.0 || best_start >= best_end {
        return (String::new(), Vec::new());
    }

    (
        String::from_utf8_lossy(&bytes[best_start..best_end]).into_owned(),
        quals[best_start..best_end].to_vec(),
    )
}

#[inline]
fn iupac_complement(b: u8) -> u8 {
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

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| iupac_complement(b)).collect()
}

#[inline]
fn iupac_mask(b: u8) -> u8 {
    // Bitmask: A=1, C=2, G=4, T=8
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

#[inline]
fn bases_match(seq_base: u8, primer_base: u8) -> bool {
    let sm = iupac_mask(seq_base);
    let pm = iupac_mask(primer_base);
    (sm & pm) != 0
}

fn count_mismatches(window: &[u8], primer: &[u8]) -> usize {
    window
        .iter()
        .zip(primer.iter())
        .filter(|(&s, &p)| !bases_match(s, p))
        .count()
}

/// Automatically detect and trim Sanger barcode primers from the 5' end (forward)
/// and 3' end (reverse-complement) within up to `max_mismatches`.
pub fn trim_primers(
    seq: &str,
    quals: &[u8],
    primers: Option<&[(&str, &str)]>,
    max_mismatches: usize,
) -> (String, Vec<u8>) {
    let bytes = seq.as_bytes();
    let n = bytes.len();
    if n == 0 {
        return (String::new(), Vec::new());
    }

    let primer_list = primers.unwrap_or(DEFAULT_BARCODE_PRIMERS);
    let mut start = 0usize;
    let mut end = n;

    // 1. Check 5' end for forward primer match within the first `plen + 15` bases
    let mut best_5p_end = 0usize;
    let mut best_5p_mm = usize::MAX;
    for &(_name, p_str) in primer_list {
        let p = p_str.as_bytes();
        if p.is_empty() || p.len() > n {
            continue;
        }
        let max_offset = 15.min(n - p.len());
        for off in 0..=max_offset {
            let mm = count_mismatches(&bytes[off..off + p.len()], p);
            if mm <= max_mismatches
                && (mm < best_5p_mm || (mm == best_5p_mm && off + p.len() > best_5p_end))
            {
                best_5p_mm = mm;
                best_5p_end = off + p.len();
            }
        }
    }
    if best_5p_mm <= max_mismatches {
        start = best_5p_end;
    }

    // 2. Check 3' end for reverse-complement primer match within the last `plen + 15` bases
    let mut best_3p_start = end;
    let mut best_3p_mm = usize::MAX;
    for &(_name, p_str) in primer_list {
        let rc = reverse_complement(p_str.as_bytes());
        if rc.is_empty() || rc.len() > end.saturating_sub(start) {
            continue;
        }
        let min_pos = end.saturating_sub(rc.len() + 15).max(start);
        let max_pos = end - rc.len();
        for pos in min_pos..=max_pos {
            let mm = count_mismatches(&bytes[pos..pos + rc.len()], &rc);
            if mm <= max_mismatches
                && (mm < best_3p_mm || (mm == best_3p_mm && pos < best_3p_start))
            {
                best_3p_mm = mm;
                best_3p_start = pos;
            }
        }
    }
    if best_3p_mm <= max_mismatches && best_3p_start >= start {
        end = best_3p_start;
    }

    let trimmed_seq = String::from_utf8_lossy(&bytes[start..end]).into_owned();
    let trimmed_quals = if quals.len() == n {
        quals[start..end].to_vec()
    } else if quals.len() >= end {
        quals[start..end].to_vec()
    } else {
        Vec::new()
    };
    (trimmed_seq, trimmed_quals)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_trim_by_quality() {
        let seq = "AACGTTAA";
        let quals = vec![5, 10, 30, 35, 40, 32, 12, 8];
        let (ts, tq) = trim_by_quality(seq, &quals, 20);
        assert_eq!(ts, "CGTT");
        assert_eq!(tq, vec![30, 35, 40, 32]);
    }

    #[test]
    fn test_mott_trim_handles_internal_dip() {
        // Low quality flanks, high quality core with one minor dip that stays positive
        let mut quals = vec![5u8; 10];
        quals.extend(vec![35u8; 20]);
        quals.push(10); // p=0.1, score=0.05-0.1=-0.05 (still positive overall)
        quals.extend(vec![35u8; 20]);
        quals.extend(vec![5u8; 10]);
        let seq = "A".repeat(quals.len());
        let (ts, tq) = mott_trim(&seq, &quals, 0.05);
        assert_eq!(ts.len(), 41);
        assert_eq!(tq.len(), 41);
    }

    #[test]
    fn test_mott_trim_all_low_quality_returns_empty() {
        let seq = "ATCG";
        let quals = vec![2, 3, 4, 5]; // p_err > 0.3 >> 0.05
        let (ts, tq) = mott_trim(seq, &quals, 0.05);
        assert!(ts.is_empty());
        assert!(tq.is_empty());
    }

    #[test]
    fn test_trim_primers_5p_and_3p_rc() {
        // 27F at 5' (with M=A) and RC of 1492R at 3'
        let p27f = "AGAGTTTGATCATGGCTCAG";
        let core = "GGGGGGGGGGGGGGGGGGGG";
        let rc_1492r = String::from_utf8(reverse_complement(b"TACGGTTACCTTGTTACGACTT")).unwrap();
        let full_seq = format!("NN{}{}{}", p27f, core, rc_1492r);
        let quals = vec![30u8; full_seq.len()];

        let (ts, tq) = trim_primers(&full_seq, &quals, None, 2);
        assert_eq!(ts, core);
        assert_eq!(tq.len(), core.len());
    }
}

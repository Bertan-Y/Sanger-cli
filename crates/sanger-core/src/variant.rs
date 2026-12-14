//! Reference-based variant calling (SNP, INS, DEL) with chromatogram peak support.

/// A single variant call relative to a reference sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct VariantCall {
    pub pos: usize, // 1-based reference position
    pub ref_base: String,
    pub alt_base: String,
    pub var_type: String, // "SNP", "INS", "DEL"
    pub qual: u8,
    pub clean_peak: bool,
    pub support_ratio: f64,
}

const MATCH_SCORE: i32 = 2;
const MISMATCH_PENALTY: i32 = -3;
const GAP_PENALTY: i32 = -4;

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

#[inline]
fn peak_metrics(
    q_idx: usize,
    p1am: Option<&[i32]>,
    p2am: Option<&[i32]>,
) -> (bool, f64) {
    let p1 = p1am.and_then(|v| v.get(q_idx)).copied();
    let p2 = p2am.and_then(|v| v.get(q_idx)).copied();
    match (p1, p2) {
        (Some(a1), Some(a2)) if a1 > 0 => {
            let a2_pos = a2.max(0);
            let total = a1 + a2_pos;
            let ratio = if total > 0 {
                a1 as f64 / total as f64
            } else {
                1.0
            };
            let clean = a2_pos == 0 || (a2_pos as f64 / a1 as f64) < 0.25;
            (clean, ratio)
        }
        _ => (true, 1.0),
    }
}

/// Align `query_seq` against `ref_seq` using semi-global overlap DP and extract SNP, INS, and DEL variants.
///
/// `query_quals`, `p1am`, and `p2am` (if provided) supply per-base Phred quality and primary/secondary
/// chromatogram peak amplitudes for each query base.
pub fn call_variants(
    ref_seq: &str,
    query_seq: &str,
    query_quals: &[u8],
    p1am: Option<&[i32]>,
    p2am: Option<&[i32]>,
) -> Vec<VariantCall> {
    if ref_seq.is_empty() || query_seq.is_empty() {
        return Vec::new();
    }

    let ref_b: Vec<u8> = ref_seq.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let qry_b: Vec<u8> = query_seq.bytes().map(|b| b.to_ascii_uppercase()).collect();

    let m = ref_b.len();
    let n = qry_b.len();
    let cols = n + 1;

    // Semi-global overlap DP: free leading and trailing gaps in both sequences.
    // Traceback codes: 0 = diag, 1 = up (DEL in query / gap in query), 2 = left (INS in query / gap in ref).
    let mut dp = vec![0i32; (m + 1) * cols];
    let mut tb = vec![0u8; (m + 1) * cols];

    for i in 1..=m {
        let rb = ref_b[i - 1];
        for j in 1..=n {
            let diag = dp[(i - 1) * cols + (j - 1)] + base_score(rb, qry_b[j - 1]);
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

    let mut ops: Vec<(Option<usize>, Option<usize>)> = Vec::new();
    let mut i = end_i;
    let mut j = end_j;
    while i > 0 && j > 0 {
        match tb[i * cols + j] {
            0 => {
                ops.push((Some(i - 1), Some(j - 1)));
                i -= 1;
                j -= 1;
            }
            1 => {
                ops.push((Some(i - 1), None));
                i -= 1;
            }
            _ => {
                ops.push((None, Some(j - 1)));
                j -= 1;
            }
        }
    }
    ops.reverse();

    let mut variants: Vec<VariantCall> = Vec::new();
    let mut k = 0usize;
    while k < ops.len() {
        match ops[k] {
            (Some(ri), Some(qi)) => {
                let rb = ref_b[ri];
                let qb = qry_b[qi];
                if rb != qb && qb != b'N' && rb != b'N' {
                    let qual = query_quals.get(qi).copied().unwrap_or(30);
                    let (clean_peak, support_ratio) = peak_metrics(qi, p1am, p2am);
                    variants.push(VariantCall {
                        pos: ri + 1,
                        ref_base: (rb as char).to_string(),
                        alt_base: (qb as char).to_string(),
                        var_type: "SNP".to_string(),
                        qual,
                        clean_peak,
                        support_ratio,
                    });
                }
                k += 1;
            }
            (None, Some(_)) => {
                // Insertion in query relative to reference: merge consecutive insertions.
                let anchor_ri = if k > 0 {
                    // Find nearest preceding ref index
                    ops[..k]
                        .iter()
                        .rev()
                        .find_map(|&(r, _)| r)
                        .unwrap_or(0)
                } else {
                    0
                };
                let anchor_qi = if k > 0 {
                    ops[..k].iter().rev().find_map(|&(_, q)| q)
                } else {
                    None
                };

                let mut ins_bases: Vec<u8> = Vec::new();
                let mut qual_sum: u32 = 0;
                let mut count: u32 = 0;
                let mut all_clean = true;
                let mut min_ratio = 1.0f64;

                while k < ops.len() {
                    if let (None, Some(qi)) = ops[k] {
                        ins_bases.push(qry_b[qi]);
                        qual_sum += query_quals.get(qi).copied().unwrap_or(30) as u32;
                        count += 1;
                        let (cp, sr) = peak_metrics(qi, p1am, p2am);
                        if !cp {
                            all_clean = false;
                        }
                        if sr < min_ratio {
                            min_ratio = sr;
                        }
                        k += 1;
                    } else {
                        break;
                    }
                }

                let anchor_base = ref_b[anchor_ri] as char;
                let ins_str = String::from_utf8_lossy(&ins_bases);
                let (ref_str, alt_str) = if anchor_qi.is_some() || anchor_ri > 0 {
                    (
                        anchor_base.to_string(),
                        format!("{anchor_base}{ins_str}"),
                    )
                } else {
                    (
                        anchor_base.to_string(),
                        format!("{ins_str}{anchor_base}"),
                    )
                };
                let avg_qual = if count > 0 {
                    (qual_sum / count).min(255) as u8
                } else {
                    30
                };

                variants.push(VariantCall {
                    pos: anchor_ri + 1,
                    ref_base: ref_str,
                    alt_base: alt_str,
                    var_type: "INS".to_string(),
                    qual: avg_qual,
                    clean_peak: all_clean,
                    support_ratio: min_ratio,
                });
            }
            (Some(_), None) => {
                // Deletion in query relative to reference: merge consecutive deletions.
                let anchor_ri = if k > 0 {
                    ops[..k]
                        .iter()
                        .rev()
                        .find_map(|&(r, _)| r)
                } else {
                    None
                };
                let anchor_qi = if k > 0 {
                    ops[..k].iter().rev().find_map(|&(_, q)| q)
                } else {
                    None
                };

                let mut del_bases: Vec<u8> = Vec::new();
                let mut first_ri: Option<usize> = None;
                while k < ops.len() {
                    if let (Some(ri), None) = ops[k] {
                        if first_ri.is_none() {
                            first_ri = Some(ri);
                        }
                        del_bases.push(ref_b[ri]);
                        k += 1;
                    } else {
                        break;
                    }
                }

                let del_str = String::from_utf8_lossy(&del_bases);
                let (pos, ref_str, alt_str) = if let Some(ari) = anchor_ri {
                    let anchor_base = ref_b[ari] as char;
                    (
                        ari + 1,
                        format!("{anchor_base}{del_str}"),
                        anchor_base.to_string(),
                    )
                } else {
                    let start_ri = first_ri.unwrap_or(0);
                    (start_ri + 1, del_str.to_string(), "-".to_string())
                };

                let (qual, clean_peak, support_ratio) = if let Some(aqi) = anchor_qi {
                    let q = query_quals.get(aqi).copied().unwrap_or(30);
                    let (cp, sr) = peak_metrics(aqi, p1am, p2am);
                    (q, cp, sr)
                } else {
                    (30, true, 1.0)
                };

                variants.push(VariantCall {
                    pos,
                    ref_base: ref_str,
                    alt_base: alt_str,
                    var_type: "DEL".to_string(),
                    qual,
                    clean_peak,
                    support_ratio,
                });
            }
            (None, None) => {
                k += 1;
            }
        }
    }

    variants
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_no_variants_on_identical_sequence() {
        let ref_seq = "ATGCGTACGTAGCTAGCTAG";
        let qry_seq = "ATGCGTACGTAGCTAGCTAG";
        let quals = vec![40u8; qry_seq.len()];
        let vars = call_variants(ref_seq, qry_seq, &quals, None, None);
        assert!(vars.is_empty());
    }

    #[test]
    fn test_detect_snp_with_peak_metrics() {
        let ref_seq = "ATGCGTACGTAGCTAGCTAG";
        // Mutate pos 7 (0-based 6): 'A' -> 'G'
        let qry_seq = "ATGCGTGCGTAGCTAGCTAG";
        let mut quals = vec![40u8; qry_seq.len()];
        quals[6] = 28;
        let mut p1am = vec![1000i32; qry_seq.len()];
        let mut p2am = vec![50i32; qry_seq.len()];
        p1am[6] = 600;
        p2am[6] = 400; // 400/600 = 0.667 >= 0.25 -> mixed peak

        let vars = call_variants(ref_seq, qry_seq, &quals, Some(&p1am), Some(&p2am));
        assert_eq!(vars.len(), 1);
        assert_eq!(vars[0].pos, 7);
        assert_eq!(vars[0].ref_base, "A");
        assert_eq!(vars[0].alt_base, "G");
        assert_eq!(vars[0].var_type, "SNP");
        assert_eq!(vars[0].qual, 28);
        assert!(!vars[0].clean_peak);
        assert!((vars[0].support_ratio - 0.6).abs() < 1e-6);
    }

    #[test]
    fn test_detect_insertion_and_deletion() {
        let ref_seq = "ATGCGTACGTAGCTAGCTAG";
        // Insert "CC" after pos 6 ('T') -> unambiguous non-homopolymer insertion
        let qry_ins = "ATGCGTCCACGTAGCTAGCTAG";
        let quals_ins = vec![35u8; qry_ins.len()];
        let vars_ins = call_variants(ref_seq, qry_ins, &quals_ins, None, None);
        assert_eq!(vars_ins.len(), 1);
        assert_eq!(vars_ins[0].var_type, "INS");
        assert_eq!(vars_ins[0].pos, 6);
        assert_eq!(vars_ins[0].ref_base, "T");
        assert_eq!(vars_ins[0].alt_base, "TCC");

        // Delete 3 bases ("ACG", pos 7..=9)
        let qry_del = "ATGCGTTAGCTAGCTAG";
        let quals_del = vec![35u8; qry_del.len()];
        let vars_del = call_variants(ref_seq, qry_del, &quals_del, None, None);
        assert_eq!(vars_del.len(), 1);
        assert_eq!(vars_del[0].var_type, "DEL");
        assert_eq!(vars_del[0].pos, 6);
        assert_eq!(vars_del[0].ref_base, "TACG");
        assert_eq!(vars_del[0].alt_base, "T");
    }

    #[test]
    fn test_subsequence_query_against_longer_reference() {
        let ref_seq = "AAAAATTTTTATGCGTACGTAGCTAGCTAGCCCCCGGGGG";
        // Subsequence with 1 SNP at ref pos 17 (1-based)
        let qry_seq = "ATGCGTGCGTAGCTAGCTAG";
        let quals = vec![38u8; qry_seq.len()];
        let vars = call_variants(ref_seq, qry_seq, &quals, None, None);
        assert_eq!(vars.len(), 1);
        assert_eq!(vars[0].pos, 17);
        assert_eq!(vars[0].var_type, "SNP");
        assert_eq!(vars[0].ref_base, "A");
        assert_eq!(vars[0].alt_base, "G");
    }
}

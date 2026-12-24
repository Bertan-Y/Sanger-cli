//! Fast 2-bit k-mer indexed local FASTA search with affine-gap Banded Smith-Waterman.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use flate2::read::GzDecoder;
use rayon::prelude::*;

const MATCH_SCORE: i32 = 2;
const MISMATCH_PENALTY: i32 = -3;
const GAP_OPEN: i32 = -5;
const GAP_EXTEND: i32 = -2;
const N_PENALTY: i32 = -1;
const NEG_INF: i32 = i32::MIN / 4;
const DEFAULT_BAND_WIDTH: usize = 64;
const INDEX_K: usize = 11;

/// A single FASTA reference entry stored in memory.
#[derive(Debug, Clone)]
struct FastaEntry {
    header: String,
    seq: Vec<u8>,
}

/// Alignment and scoring result for a single hit.
#[derive(Debug, Clone)]
pub struct SearchHit {
    pub header: String,
    pub identity_pct: f64,
    pub query_cover_pct: f64,
    pub bit_score: f64,
    pub evalue: String,
    pub align_len: usize,
    pub mismatches: usize,
    pub gaps: usize,
    pub is_reverse: bool,
}

/// In-memory 2-bit k-mer inverted index for a plain or `.gz` FASTA database.
#[derive(Debug, Clone)]
pub struct LocalFastaIndex {
    entries: Vec<FastaEntry>,
    kmer_index: HashMap<u32, Vec<u32>>,
    k: usize,
}

#[inline]
fn encode_base_2bit(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

#[inline]
fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'U' => b'A',
        _ => b'N',
    }
}

fn clean_dna_bytes(seq: &str) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.as_bytes() {
        let up = b.to_ascii_uppercase();
        let mapped = match up {
            b'A' | b'C' | b'G' | b'T' | b'N' => up,
            b'U' => b'T',
            b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V' => b'N',
            _ => continue,
        };
        out.push(mapped);
    }
    out
}

fn reverse_complement_bytes(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

fn extract_kmers_2bit(seq: &[u8], k: usize) -> Vec<u32> {
    if seq.len() < k || k == 0 || k > 15 {
        return Vec::new();
    }
    let mask: u32 = (1u32 << (2 * k)) - 1;
    let mut out = Vec::with_capacity(seq.len().saturating_sub(k) + 1);
    let mut code: u32 = 0;
    let mut valid_len: usize = 0;
    for &b in seq {
        if let Some(bits) = encode_base_2bit(b) {
            code = ((code << 2) | bits) & mask;
            valid_len += 1;
            if valid_len >= k {
                out.push(code);
            }
        } else {
            code = 0;
            valid_len = 0;
        }
    }
    out
}

fn is_gzip_file(path: &Path) -> Result<bool, String> {
    if path
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.eq_ignore_ascii_case("gz"))
        .unwrap_or(false)
    {
        return Ok(true);
    }
    let mut f = File::open(path).map_err(|e| format!("Failed to open FASTA '{}': {e}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = f
        .read(&mut magic)
        .map_err(|e| format!("Failed to read FASTA '{}': {e}", path.display()))?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

fn read_fasta_entries(path: &Path) -> Result<Vec<FastaEntry>, String> {
    let gz = is_gzip_file(path)?;
    let file = File::open(path).map_err(|e| format!("Failed to open FASTA '{}': {e}", path.display()))?;
    let reader: Box<dyn BufRead> = if gz {
        Box::new(BufReader::with_capacity(64 * 1024, GzDecoder::new(file)))
    } else {
        Box::new(BufReader::with_capacity(64 * 1024, file))
    };

    let mut entries = Vec::new();
    let mut header: Option<String> = None;
    let mut seq_buf: Vec<u8> = Vec::new();

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("Failed reading FASTA '{}': {e}", path.display()))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(h) = header.take() {
                if !seq_buf.is_empty() {
                    entries.push(FastaEntry {
                        header: h,
                        seq: std::mem::take(&mut seq_buf),
                    });
                } else {
                    seq_buf.clear();
                }
            }
            header = Some(rest.trim().to_string());
        } else {
            for &b in trimmed.as_bytes() {
                let up = b.to_ascii_uppercase();
                match up {
                    b'A' | b'C' | b'G' | b'T' | b'N' => seq_buf.push(up),
                    b'U' => seq_buf.push(b'T'),
                    _ => {}
                }
            }
        }
    }
    if let Some(h) = header {
        if !seq_buf.is_empty() {
            entries.push(FastaEntry {
                header: h,
                seq: seq_buf,
            });
        }
    }
    Ok(entries)
}

#[derive(Debug, Clone, Copy)]
struct AlignStats {
    raw_score: i32,
    matches: usize,
    mismatches: usize,
    gaps: usize,
    align_len: usize,
    q_span: usize,
}

#[inline]
fn sub_score(a: u8, b: u8) -> i32 {
    if a == b'N' || b == b'N' {
        N_PENALTY
    } else if a == b {
        MATCH_SCORE
    } else {
        MISMATCH_PENALTY
    }
}

/// Find a reference window [r_start .. r_end) centered on k-mer seed diagonals.
fn select_ref_window(q: &[u8], r: &[u8], band_width: usize) -> (usize, usize) {
    let qlen = q.len();
    let rlen = r.len();
    let pad = band_width + 32;
    if rlen <= qlen + 2 * pad {
        return (0, rlen);
    }

    let seed_k = if qlen >= 8 { 8 } else if qlen >= 5 { 5 } else { return (0, rlen.min(qlen + 2 * pad)) };
    let mask: u32 = (1u32 << (2 * seed_k)) - 1;

    let mut q_pos_map: HashMap<u32, usize> = HashMap::with_capacity(qlen);
    let mut code: u32 = 0;
    let mut vlen: usize = 0;
    for (idx, &b) in q.iter().enumerate() {
        if let Some(bits) = encode_base_2bit(b) {
            code = ((code << 2) | bits) & mask;
            vlen += 1;
            if vlen >= seed_k {
                q_pos_map.entry(code).or_insert(idx + 1 - seed_k);
            }
        } else {
            code = 0;
            vlen = 0;
        }
    }

    let mut bin_counts: HashMap<isize, (usize, isize)> = HashMap::new();
    code = 0;
    vlen = 0;
    for (r_idx, &b) in r.iter().enumerate() {
        if let Some(bits) = encode_base_2bit(b) {
            code = ((code << 2) | bits) & mask;
            vlen += 1;
            if vlen >= seed_k {
                if let Some(&q_pos) = q_pos_map.get(&code) {
                    let r_pos = r_idx + 1 - seed_k;
                    let diag = r_pos as isize - q_pos as isize;
                    let bin = diag.div_euclid(16);
                    let entry = bin_counts.entry(bin).or_insert((0, 0));
                    entry.0 += 1;
                    entry.1 += diag;
                }
            }
        } else {
            code = 0;
            vlen = 0;
        }
    }

    if let Some((_bin, (cnt, sum_diag))) = bin_counts.into_iter().max_by_key(|&(_, (c, _))| c) {
        let mean_diag = sum_diag / cnt.max(1) as isize;
        let r_start = (mean_diag - pad as isize).max(0) as usize;
        let r_end = (mean_diag + qlen as isize + pad as isize)
            .min(rlen as isize)
            .max(r_start as isize) as usize;
        (r_start, r_end)
    } else {
        (0, rlen.min(qlen + 2 * pad))
    }
}

/// Affine-gap Banded Smith-Waterman (Gotoh 3-state DP with exact traceback).
fn banded_smith_waterman(q: &[u8], r_full: &[u8], band_width: usize) -> Option<AlignStats> {
    if q.is_empty() || r_full.is_empty() {
        return None;
    }

    let (r_start, r_end) = select_ref_window(q, r_full, band_width);
    let r = &r_full[r_start..r_end];
    let m = q.len();
    let n = r.len();
    if n == 0 {
        return None;
    }

    let eff_band = band_width + (m.abs_diff(n) / 2) + 16;
    let max_row_width = 2 * eff_band + 1;

    // Backtrack table: for each row i in 1..=m, store [j_lo ..= j_hi]
    // Layout: row_lo[i], row_hi[i], row_off[i]
    let mut row_lo = vec![0usize; m + 1];
    let mut row_hi = vec![0usize; m + 1];
    let mut row_off = vec![0usize; m + 1];
    let mut bt: Vec<u8> = Vec::with_capacity((m + 1) * max_row_width.min(n + 1));

    let mut prev_h = vec![0i32; n + 1];
    let mut prev_e = vec![NEG_INF; n + 1];
    let mut prev_f = vec![NEG_INF; n + 1];
    let mut curr_h = vec![0i32; n + 1];
    let mut curr_e = vec![NEG_INF; n + 1];
    let mut curr_f = vec![NEG_INF; n + 1];

    let mut best_score: i32 = 0;
    let mut best_i: usize = 0;
    let mut best_j: usize = 0;

    for i in 1..=m {
        let center = (i * n) / m;
        let lo = center.saturating_sub(eff_band).max(1);
        let hi = (center + eff_band).min(n);

        row_lo[i] = lo;
        row_hi[i] = hi;
        row_off[i] = bt.len();

        // Ensure boundary cells just outside [lo..=hi] are reset cleanly
        if lo > 0 {
            curr_h[lo - 1] = 0;
            curr_e[lo - 1] = NEG_INF;
            curr_f[lo - 1] = NEG_INF;
        }
        if hi < n {
            curr_h[hi + 1] = 0;
            curr_e[hi + 1] = NEG_INF;
            curr_f[hi + 1] = NEG_INF;
        }

        let qi = q[i - 1];
        for j in lo..=hi {
            // E[i][j]: gap in query (advancing j)
            let e_open = curr_h[j - 1].saturating_add(GAP_OPEN);
            let e_ext = curr_e[j - 1].saturating_add(GAP_EXTEND);
            let (e_val, e_ext_bit) = if e_ext >= e_open {
                (e_ext, 0b0100u8)
            } else {
                (e_open, 0u8)
            };
            curr_e[j] = e_val;

            // F[i][j]: gap in ref (advancing i)
            let f_open = prev_h[j].saturating_add(GAP_OPEN);
            let f_ext = prev_f[j].saturating_add(GAP_EXTEND);
            let (f_val, f_ext_bit) = if f_ext >= f_open {
                (f_ext, 0b1000u8)
            } else {
                (f_open, 0u8)
            };
            curr_f[j] = f_val;

            let diag = prev_h[j - 1].saturating_add(sub_score(qi, r[j - 1]));

            let mut h_val = 0i32;
            let mut h_dir = 0u8;
            if diag > h_val {
                h_val = diag;
                h_dir = 1;
            }
            if e_val > h_val {
                h_val = e_val;
                h_dir = 2;
            }
            if f_val > h_val {
                h_val = f_val;
                h_dir = 3;
            }
            curr_h[j] = h_val;
            bt.push(h_dir | e_ext_bit | f_ext_bit);

            if h_val > best_score {
                best_score = h_val;
                best_i = i;
                best_j = j;
            }
        }

        std::mem::swap(&mut prev_h, &mut curr_h);
        std::mem::swap(&mut prev_e, &mut curr_e);
        std::mem::swap(&mut prev_f, &mut curr_f);
    }

    if best_score <= 0 || best_i == 0 || best_j == 0 {
        return None;
    }

    // Exact traceback from (best_i, best_j)
    let mut i = best_i;
    let mut j = best_j;
    let mut state: u8 = 0; // 0 = H, 1 = E, 2 = F
    let mut matches: usize = 0;
    let mut mismatches: usize = 0;
    let mut gaps: usize = 0;

    while i > 0 && j > 0 {
        let lo = row_lo[i];
        let hi = row_hi[i];
        if j < lo || j > hi {
            break;
        }
        let cell_bt = bt[row_off[i] + (j - lo)];
        match state {
            0 => {
                let dir = cell_bt & 0b11;
                match dir {
                    0 => break,
                    1 => {
                        if q[i - 1] == r[j - 1] && q[i - 1] != b'N' {
                            matches += 1;
                        } else {
                            mismatches += 1;
                        }
                        i -= 1;
                        j -= 1;
                    }
                    2 => state = 1,
                    3 => state = 2,
                    _ => break,
                }
            }
            1 => {
                gaps += 1;
                let ext = (cell_bt & 0b0100) != 0;
                j -= 1;
                if !ext {
                    state = 0;
                }
            }
            2 => {
                gaps += 1;
                let ext = (cell_bt & 0b1000) != 0;
                i -= 1;
                if !ext {
                    state = 0;
                }
            }
            _ => break,
        }
    }

    let align_len = matches + mismatches + gaps;
    if align_len == 0 {
        return None;
    }
    let q_span = best_i.saturating_sub(i);

    Some(AlignStats {
        raw_score: best_score,
        matches,
        mismatches,
        gaps,
        align_len,
        q_span,
    })
}

impl LocalFastaIndex {
    /// Load a plain or `.gz` FASTA file and build a 2-bit k-mer inverted index.
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let entries = read_fasta_entries(path)?;
        let k = INDEX_K;
        let mask: u32 = (1u32 << (2 * k)) - 1;
        let mut kmer_index: HashMap<u32, Vec<u32>> = HashMap::new();

        for (idx, entry) in entries.iter().enumerate() {
            let seq_id = idx as u32;
            let mut code: u32 = 0;
            let mut valid_len: usize = 0;
            for &b in &entry.seq {
                if let Some(bits) = encode_base_2bit(b) {
                    code = ((code << 2) | bits) & mask;
                    valid_len += 1;
                    if valid_len >= k {
                        let list = kmer_index.entry(code).or_default();
                        if list.last().copied() != Some(seq_id) {
                            list.push(seq_id);
                        }
                    }
                } else {
                    code = 0;
                    valid_len = 0;
                }
            }
        }

        Ok(Self {
            entries,
            kmer_index,
            k,
        })
    }

    /// Number of sequences indexed.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` if the index contains no sequences.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Search a single query sequence against the index.
    pub fn search_single(&self, query: &str, hitlist_size: usize) -> Vec<SearchHit> {
        if self.entries.is_empty() || hitlist_size == 0 {
            return Vec::new();
        }
        let clean_q = clean_dna_bytes(query);
        if clean_q.is_empty() {
            return Vec::new();
        }
        let rc_q = reverse_complement_bytes(&clean_q);
        let qlen = clean_q.len();
        let n_entries = self.entries.len();
        let pool_size = (hitlist_size * 5).max(25);

        let mut candidates: Vec<(u32, usize, bool)> = Vec::new();

        if qlen >= 24 {
            let mut fwd_counts = vec![0u32; n_entries];
            let mut rev_counts = vec![0u32; n_entries];
            let mut seen_ids: Vec<u32> = Vec::new();

            for code in extract_kmers_2bit(&clean_q, self.k) {
                if let Some(ids) = self.kmer_index.get(&code) {
                    for &sid in ids {
                        let idx = sid as usize;
                        if fwd_counts[idx] == 0 && rev_counts[idx] == 0 {
                            seen_ids.push(sid);
                        }
                        fwd_counts[idx] += 1;
                    }
                }
            }
            for code in extract_kmers_2bit(&rc_q, self.k) {
                if let Some(ids) = self.kmer_index.get(&code) {
                    for &sid in ids {
                        let idx = sid as usize;
                        if fwd_counts[idx] == 0 && rev_counts[idx] == 0 {
                            seen_ids.push(sid);
                        }
                        rev_counts[idx] += 1;
                    }
                }
            }

            for sid in seen_ids {
                let idx = sid as usize;
                let f = fwd_counts[idx];
                let r = rev_counts[idx];
                let use_rc = r > f;
                let best = if use_rc { r } else { f };
                if best > 0 {
                    candidates.push((best, idx, use_rc));
                }
            }
        }

        // Short-query fallback (or when k=11 had 0 hits for short queries < 40 bp)
        if candidates.is_empty() && qlen < 40 {
            let short_k = if qlen >= 8 {
                8
            } else if qlen >= 5 {
                5
            } else {
                qlen.max(1)
            };
            let fwd_kmers: std::collections::HashSet<u32> =
                extract_kmers_2bit(&clean_q, short_k).into_iter().collect();
            let rev_kmers: std::collections::HashSet<u32> =
                extract_kmers_2bit(&rc_q, short_k).into_iter().collect();

            if !fwd_kmers.is_empty() || !rev_kmers.is_empty() {
                for (idx, entry) in self.entries.iter().enumerate() {
                    let mut f = 0u32;
                    let mut r = 0u32;
                    for code in extract_kmers_2bit(&entry.seq, short_k) {
                        if fwd_kmers.contains(&code) {
                            f += 1;
                        }
                        if rev_kmers.contains(&code) {
                            r += 1;
                        }
                    }
                    let use_rc = r > f;
                    let best = if use_rc { r } else { f };
                    if best > 0 {
                        candidates.push((best, idx, use_rc));
                    }
                }
            }
        }

        if candidates.is_empty() {
            return Vec::new();
        }

        candidates.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        candidates.truncate(pool_size);

        let band_width = DEFAULT_BAND_WIDTH.max(qlen / 4);
        let mut hits: Vec<SearchHit> = Vec::with_capacity(candidates.len());

        for (_score, idx, use_rc) in candidates {
            let entry = &self.entries[idx];
            let q_target = if use_rc { &rc_q } else { &clean_q };
            let Some(stats) = banded_smith_waterman(q_target, &entry.seq, band_width) else {
                continue;
            };

            let identity_pct = ((stats.matches as f64 / stats.align_len as f64) * 10000.0).round() / 100.0;
            let query_cover_pct =
                (((stats.q_span as f64 / qlen.max(1) as f64) * 100.0).min(100.0) * 100.0).round() / 100.0;
            let bit_score = ((stats.raw_score.max(0) as f64) * 10.0).round() / 10.0;
            let evalue = if identity_pct >= 98.0 && stats.matches >= 100 {
                "0.0".to_string()
            } else {
                let ev = (10.0_f64.powf(-bit_score / 10.0)).max(1e-180);
                format!("{ev:.2e}")
            };

            hits.push(SearchHit {
                header: entry.header.clone(),
                identity_pct,
                query_cover_pct,
                bit_score,
                evalue,
                align_len: stats.align_len,
                mismatches: stats.mismatches,
                gaps: stats.gaps,
                is_reverse: use_rc,
            });
        }

        hits.sort_by(|a, b| {
            b.identity_pct
                .partial_cmp(&a.identity_pct)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| {
                    b.bit_score
                        .partial_cmp(&a.bit_score)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
        });
        hits.truncate(hitlist_size);
        hits
    }

    /// Search a batch of query sequences in parallel using `rayon`.
    pub fn search_batch(&self, queries: &[String], hitlist_size: usize) -> Vec<Vec<SearchHit>> {
        queries
            .par_iter()
            .map(|q| self.search_single(q, hitlist_size))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_path(suffix: &str) -> std::path::PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!("sanger_search_test_{nanos}_{suffix}"))
    }

    #[test]
    fn test_plain_and_gz_fasta_forward_and_rc() {
        let seq1 = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let seq2 = "AACCGGTTACACACACACACACACACACACACGGATCCAGTCAGTCAGTCAGTCAGTCAG";
        let fasta_content = format!(
            ">NR_001.1 Escherichia coli strain K-12 16S rRNA\n{seq1}\n>NR_002.1 Bacillus subtilis strain 168\n{seq2}\n"
        );

        let plain_path = temp_path("db.fasta");
        std::fs::write(&plain_path, &fasta_content).unwrap();

        let gz_path = temp_path("db.fasta.gz");
        {
            let f = File::create(&gz_path).unwrap();
            let mut enc = GzEncoder::new(f, Compression::default());
            enc.write_all(fasta_content.as_bytes()).unwrap();
            enc.finish().unwrap();
        }

        let idx_plain = LocalFastaIndex::from_file(&plain_path).unwrap();
        let idx_gz = LocalFastaIndex::from_file(&gz_path).unwrap();
        assert_eq!(idx_plain.len(), 2);
        assert_eq!(idx_gz.len(), 2);

        // Forward hit
        let hits_fwd = idx_plain.search_single(seq1, 5);
        assert!(!hits_fwd.is_empty());
        assert!(hits_fwd[0].header.contains("Escherichia coli"));
        assert!((hits_fwd[0].identity_pct - 100.0).abs() < 1e-6);
        assert!(!hits_fwd[0].is_reverse);

        // Reverse-complement hit on .gz
        let rc_seq2 = String::from_utf8(reverse_complement_bytes(seq2.as_bytes())).unwrap();
        let hits_rc = idx_gz.search_single(&rc_seq2, 5);
        assert!(!hits_rc.is_empty());
        assert!(hits_rc[0].header.contains("Bacillus subtilis"));
        assert!((hits_rc[0].identity_pct - 100.0).abs() < 1e-6);
        assert!(hits_rc[0].is_reverse);

        let _ = std::fs::remove_file(&plain_path);
        let _ = std::fs::remove_file(&gz_path);
    }

    #[test]
    fn test_banded_smith_waterman_with_indel_and_mismatch() {
        let ref_seq = b"ACGTACGTACGTACGTGGGGTTTTACGTACGTACGTACGT";
        // Introduce 2-bp deletion ("GG" removed) and 1 mismatch (T -> C near end)
        let query   = b"ACGTACGTACGTACGTGGTTTTACGTACGTACGCACGT";

        let stats = banded_smith_waterman(query, ref_seq, 64).expect("alignment should succeed");
        assert_eq!(stats.gaps, 2);
        assert_eq!(stats.mismatches, 1);
        assert!(stats.matches >= 35);
        assert!(stats.raw_score > 0);
    }

    #[test]
    fn test_batch_search_parallel() {
        let seq1 = "ATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC";
        let seq2 = "GGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTT";
        let fasta_content = format!(">SEQ_A Alpha\n{seq1}\n>SEQ_B Beta\n{seq2}\n");
        let path = temp_path("batch.fasta");
        std::fs::write(&path, fasta_content).unwrap();

        let idx = LocalFastaIndex::from_file(&path).unwrap();
        let queries = vec![seq1.to_string(), seq2.to_string()];
        let batch = idx.search_batch(&queries, 5);
        assert_eq!(batch.len(), 2);
        assert!(batch[0][0].header.contains("SEQ_A"));
        assert!(batch[1][0].header.contains("SEQ_B"));

        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn test_clean_dna_bytes_iupac_and_uracil() {
        let raw = "acgtu n ry sw km bd hv - 123\n";
        let cleaned = clean_dna_bytes(raw);
        assert_eq!(cleaned, b"ACGTTNNNNNNNNNNN");
        assert_eq!(cleaned.len(), 16);
    }
}

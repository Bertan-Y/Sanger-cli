//! PyO3 Python bindings for `sanger-core`.

use std::path::{Path, PathBuf};

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

/// Returns the `sanger-core` crate version string.
#[pyfunction]
fn core_version() -> &'static str {
    sanger_core::core_version()
}

/// Returns the `sanger-core` health-check string.
#[pyfunction]
fn health_check() -> &'static str {
    sanger_core::health_check()
}

/// Returns backend identification metadata for the compiled extension.
#[pyfunction]
fn backend_info() -> &'static str {
    concat!("rust (sanger-core ", env!("CARGO_PKG_VERSION"), ")")
}

/// Read an `.ab1` file in full mode and return a Python dict of fields.
#[pyfunction]
fn read_ab1_py(py: Python<'_>, path: &str) -> PyResult<PyObject> {
    let p = PathBuf::from(path);
    let rec = py
        .allow_threads(|| sanger_core::abif::read_abif_full(&p))
        .map_err(PyValueError::new_err)?;

    let d = PyDict::new(py);
    d.set_item("sample_id", rec.sample_id)?;
    d.set_item("version", rec.version)?;
    d.set_item("fwo", rec.fwo)?;
    d.set_item("sequence", rec.sequence)?;
    d.set_item(
        "qualities",
        rec.qualities.iter().map(|&q| q as i32).collect::<Vec<i32>>(),
    )?;
    d.set_item("peak_locations", rec.peak_locations)?;

    let traces_dict = PyDict::new(py);
    for (k, v) in rec.traces {
        traces_dict.set_item(k, v)?;
    }
    d.set_item("traces", traces_dict)?;
    d.set_item("raw_traces", rec.raw_traces.to_vec())?;
    d.set_item("p1am", rec.p1am)?;
    d.set_item("p2am", rec.p2am)?;
    d.set_item("p2ba", rec.p2ba)?;
    d.set_item("p1rl", rec.p1rl)?;
    d.set_item("p1wd", rec.p1wd)?;
    d.set_item("p2rl", rec.p2rl)?;
    d.set_item("spac1", rec.spac1)?;
    d.set_item("spac3", rec.spac3)?;
    d.set_item("sn_ratio", rec.sn_ratio)?;
    d.set_item("nois1", rec.noise)?;
    d.set_item("b1pt", rec.b1pt)?;
    d.set_item("aspt", rec.aspt)?;
    d.set_item("is_recalled", rec.is_recalled)?;
    Ok(d.into())
}

/// Convert a single `.ab1` file to FASTA.
#[pyfunction]
#[pyo3(signature = (src, dst, min_q=0, trim_method="edge", trim_primers=false))]
fn ab1_to_fasta_py(
    py: Python<'_>,
    src: &str,
    dst: &str,
    min_q: u8,
    trim_method: &str,
    trim_primers: bool,
) -> PyResult<String> {
    let s = PathBuf::from(src);
    let d = PathBuf::from(dst);
    let method = trim_method.to_string();
    let out = py
        .allow_threads(|| sanger_core::fastx::ab1_to_fasta(&s, &d, min_q, &method, trim_primers))
        .map_err(PyValueError::new_err)?;
    Ok(out.to_string_lossy().into_owned())
}

/// Convert a single `.ab1` file to FASTQ.
#[pyfunction]
#[pyo3(signature = (src, dst, trim_method="none", trim_primers=false))]
fn ab1_to_fastq_py(
    py: Python<'_>,
    src: &str,
    dst: &str,
    trim_method: &str,
    trim_primers: bool,
) -> PyResult<String> {
    let s = PathBuf::from(src);
    let d = PathBuf::from(dst);
    let method = trim_method.to_string();
    let out = py
        .allow_threads(|| sanger_core::fastx::ab1_to_fastq(&s, &d, &method, trim_primers))
        .map_err(PyValueError::new_err)?;
    Ok(out.to_string_lossy().into_owned())
}

/// Convert a single/multi FASTA file to FASTQ.
#[pyfunction]
#[pyo3(signature = (src, dst, default_q=40))]
fn fasta_to_fastq_py(py: Python<'_>, src: &str, dst: &str, default_q: u8) -> PyResult<String> {
    let s = PathBuf::from(src);
    let d = PathBuf::from(dst);
    let out = py
        .allow_threads(|| sanger_core::fastx::fasta_to_fastq(&s, &d, default_q))
        .map_err(PyValueError::new_err)?;
    Ok(out.to_string_lossy().into_owned())
}

/// Convert multiple `.ab1` files to `.fastq` in parallel using `rayon`.
#[pyfunction]
#[pyo3(signature = (srcs, dsts, trim_method="none", trim_primers=false))]
fn batch_ab1_to_fastq_py(
    py: Python<'_>,
    srcs: Vec<String>,
    dsts: Vec<String>,
    trim_method: &str,
    trim_primers: bool,
) -> PyResult<Vec<String>> {
    let s_paths: Vec<PathBuf> = srcs.into_iter().map(PathBuf::from).collect();
    let d_paths: Vec<PathBuf> = dsts.into_iter().map(PathBuf::from).collect();
    let outs = py
        .allow_threads(|| {
            sanger_core::fastx::batch_ab1_to_fastq(&s_paths, &d_paths, trim_method, trim_primers)
        })
        .map_err(PyValueError::new_err)?;
    Ok(outs
        .into_iter()
        .map(|p| p.to_string_lossy().into_owned())
        .collect())
}

/// Convert multiple `.ab1` files to `.fasta` in parallel using `rayon`.
#[pyfunction]
#[pyo3(signature = (srcs, dsts, min_q=0, trim_method="edge", trim_primers=false))]
fn batch_ab1_to_fasta_py(
    py: Python<'_>,
    srcs: Vec<String>,
    dsts: Vec<String>,
    min_q: u8,
    trim_method: &str,
    trim_primers: bool,
) -> PyResult<Vec<String>> {
    let s_paths: Vec<PathBuf> = srcs.into_iter().map(PathBuf::from).collect();
    let d_paths: Vec<PathBuf> = dsts.into_iter().map(PathBuf::from).collect();
    let outs = py
        .allow_threads(|| {
            sanger_core::fastx::batch_ab1_to_fasta(
                &s_paths,
                &d_paths,
                min_q,
                trim_method,
                trim_primers,
            )
        })
        .map_err(PyValueError::new_err)?;
    Ok(outs
        .into_iter()
        .map(|p| p.to_string_lossy().into_owned())
        .collect())
}

/// Modified Mott quality trimming.
#[pyfunction]
#[pyo3(signature = (seq, quals, cutoff=0.05))]
fn mott_trim_py(seq: &str, quals: Vec<u8>, cutoff: f64) -> (String, Vec<u8>) {
    sanger_core::trim::mott_trim(seq, &quals, cutoff)
}

/// Automatic Sanger barcode primer trimming on 5' and 3' ends.
#[pyfunction]
#[pyo3(signature = (seq, quals, max_mismatches=2, custom_primers=None))]
fn trim_primers_py(
    seq: &str,
    quals: Vec<u8>,
    max_mismatches: usize,
    custom_primers: Option<Vec<(String, String)>>,
) -> (String, Vec<u8>) {
    match custom_primers {
        Some(ref pairs) => {
            let refs: Vec<(&str, &str)> = pairs
                .iter()
                .map(|(n, p)| (n.as_str(), p.as_str()))
                .collect();
            sanger_core::trim::trim_primers(seq, &quals, Some(&refs), max_mismatches)
        }
        None => sanger_core::trim::trim_primers(seq, &quals, None, max_mismatches),
    }
}

/// Slice a chromatogram window from an `.ab1` file (bases, QV, PLOC, 4-channel traces).
#[pyfunction]
#[pyo3(signature = (path, start_base=0, width=80))]
fn slice_ab1_trace_py(
    py: Python<'_>,
    path: &str,
    start_base: usize,
    width: usize,
) -> PyResult<PyObject> {
    let p = PathBuf::from(path);
    let sl = py
        .allow_threads(|| sanger_core::abif::slice_abif_trace(&p, start_base, width))
        .map_err(PyValueError::new_err)?;

    let d = PyDict::new(py);
    d.set_item("sample_id", sl.sample_id)?;
    d.set_item("total_bases", sl.total_bases)?;
    d.set_item("start_base", sl.start_base)?;
    d.set_item("end_base", sl.end_base)?;
    d.set_item("bases", sl.bases)?;
    d.set_item(
        "qualities",
        sl.qualities.iter().map(|&q| q as i32).collect::<Vec<i32>>(),
    )?;
    d.set_item("peak_locations", sl.peak_locations)?;
    d.set_item("trace_start", sl.trace_start)?;
    d.set_item("trace_end", sl.trace_end)?;
    let traces_dict = PyDict::new(py);
    for (k, v) in sl.traces {
        traces_dict.set_item(k, v)?;
    }
    d.set_item("traces", traces_dict)?;
    Ok(d.into())
}

/// Compute CRL20 metric (exact 1:1 parity with Python).
#[pyfunction]
#[pyo3(signature = (quals, window=20, min_avg_q=20.0))]
fn compute_crl20_py(quals: Vec<u8>, window: usize, min_avg_q: f64) -> usize {
    sanger_core::qc::compute_crl20(&quals, window, min_avg_q)
}

/// Evaluate QC for multiple `.ab1`/`.fastq` files in parallel using `rayon`.
#[pyfunction]
#[pyo3(signature = (paths, min_len=500, min_mean_qv=20.0, min_q20_pct=50.0, min_crl20=200))]
fn analyze_files_qc_py(
    py: Python<'_>,
    paths: Vec<String>,
    min_len: usize,
    min_mean_qv: f64,
    min_q20_pct: f64,
    min_crl20: usize,
) -> PyResult<PyObject> {
    let path_bufs: Vec<PathBuf> = paths.iter().map(|s| Path::new(s).to_path_buf()).collect();
    let metrics = py
        .allow_threads(|| {
            sanger_core::qc::analyze_files_parallel(
                &path_bufs,
                min_len,
                min_mean_qv,
                min_q20_pct,
                min_crl20,
            )
        })
        .map_err(PyValueError::new_err)?;

    let out = PyList::empty(py);
    for m in metrics {
        let d = PyDict::new(py);
        d.set_item("filename", m.filename)?;
        d.set_item("sample_id", m.sample_id)?;
        d.set_item("path", m.path.to_string_lossy().into_owned())?;
        d.set_item("is_recalled", m.is_recalled)?;
        d.set_item("length", m.length)?;
        d.set_item("mean_qv", m.mean_qv)?;
        d.set_item("median_qv", m.median_qv)?;
        d.set_item("q20_bp", m.q20_bp)?;
        d.set_item("q20_pct", m.q20_pct)?;
        d.set_item("q30_bp", m.q30_bp)?;
        d.set_item("q30_pct", m.q30_pct)?;
        d.set_item("crl20", m.crl20)?;
        d.set_item("gc_pct", m.gc_pct)?;
        d.set_item("n_count", m.n_count)?;
        d.set_item("clean_peak_pct", m.clean_peak_pct)?;
        d.set_item("spac", m.spac)?;
        d.set_item("sn_min", m.sn_min)?;
        d.set_item("passed", m.passed)?;
        d.set_item("fail_keys", m.fail_keys)?;
        out.append(d)?;
    }
    Ok(out.into())
}

fn recall_result_to_pydict(
    py: Python<'_>,
    r: sanger_core::recall::RecallResult,
) -> PyResult<PyObject> {
    let d = PyDict::new(py);
    d.set_item("source_path", r.source_path.to_string_lossy().into_owned())?;
    d.set_item("recalled_ab1", r.recalled_ab1.to_string_lossy().into_owned())?;
    d.set_item("recalled_fasta", r.recalled_fasta.to_string_lossy().into_owned())?;
    d.set_item("recalled_fastq", r.recalled_fastq.to_string_lossy().into_owned())?;
    d.set_item(
        "rescued_fasta",
        r.rescued_fasta.map(|p| p.to_string_lossy().into_owned()),
    )?;
    d.set_item("original_len", r.original_len)?;
    d.set_item("recalled_len", r.recalled_len)?;
    d.set_item("rescued_len", r.rescued_len)?;
    d.set_item("estimated_spacing", r.estimated_spacing)?;
    d.set_item("mixed_peak_count", r.mixed_peak_count)?;
    Ok(d.into())
}

/// Perform phase-tracking + 2nd-derivative base re-calling on a single `.ab1` file.
#[pyfunction]
#[pyo3(signature = (
    ab1_path,
    out_dir=None,
    start_mode="after_last_called",
    start_point=0,
    end_point=0,
    target_spacing=0.0,
    min_spacing=10.5,
    max_spacing=12.8,
    adapt_rate=0.10,
    curv_weight=1.5,
    min_amp=20,
    win_left=0.38,
    win_right=0.42,
    baseline_subtract=false,
    smooth=false,
    mixed_peak_ratio=0.0
))]
#[allow(clippy::too_many_arguments)]
fn recall_ab1_py(
    py: Python<'_>,
    ab1_path: &str,
    out_dir: Option<&str>,
    start_mode: &str,
    start_point: usize,
    end_point: usize,
    target_spacing: f64,
    min_spacing: f64,
    max_spacing: f64,
    adapt_rate: f64,
    curv_weight: f64,
    min_amp: i32,
    win_left: f64,
    win_right: f64,
    baseline_subtract: bool,
    smooth: bool,
    mixed_peak_ratio: f64,
) -> PyResult<PyObject> {
    let src = PathBuf::from(ab1_path);
    let out_p = out_dir.map(PathBuf::from);
    let params = sanger_core::recall::RecallParams {
        start_mode: start_mode.to_string(),
        start_point,
        end_point,
        target_spacing,
        min_spacing,
        max_spacing,
        adapt_rate,
        curv_weight,
        min_amp,
        win_left,
        win_right,
        baseline_subtract,
        smooth,
        mixed_peak_ratio,
    };
    let res = py
        .allow_threads(|| sanger_core::recall::recall_ab1(&src, &params, out_p.as_deref()))
        .map_err(PyValueError::new_err)?;
    recall_result_to_pydict(py, res)
}

/// Perform parallel base re-calling across multiple `.ab1` files using `rayon`.
#[pyfunction]
#[pyo3(signature = (
    paths,
    out_dir=None,
    start_mode="after_last_called",
    start_point=0,
    end_point=0,
    target_spacing=0.0,
    min_spacing=10.5,
    max_spacing=12.8,
    adapt_rate=0.10,
    curv_weight=1.5,
    min_amp=20,
    win_left=0.38,
    win_right=0.42,
    baseline_subtract=false,
    smooth=false,
    mixed_peak_ratio=0.0
))]
#[allow(clippy::too_many_arguments)]
fn batch_recall_ab1_py(
    py: Python<'_>,
    paths: Vec<String>,
    out_dir: Option<&str>,
    start_mode: &str,
    start_point: usize,
    end_point: usize,
    target_spacing: f64,
    min_spacing: f64,
    max_spacing: f64,
    adapt_rate: f64,
    curv_weight: f64,
    min_amp: i32,
    win_left: f64,
    win_right: f64,
    baseline_subtract: bool,
    smooth: bool,
    mixed_peak_ratio: f64,
) -> PyResult<PyObject> {
    let path_bufs: Vec<PathBuf> = paths.into_iter().map(PathBuf::from).collect();
    let out_p = out_dir.map(PathBuf::from);
    let params = sanger_core::recall::RecallParams {
        start_mode: start_mode.to_string(),
        start_point,
        end_point,
        target_spacing,
        min_spacing,
        max_spacing,
        adapt_rate,
        curv_weight,
        min_amp,
        win_left,
        win_right,
        baseline_subtract,
        smooth,
        mixed_peak_ratio,
    };
    let results = py
        .allow_threads(|| {
            sanger_core::recall::batch_recall_parallel(&path_bufs, &params, out_p.as_deref())
        })
        .map_err(PyValueError::new_err)?;

    let out = PyList::empty(py);
    for r in results {
        out.append(recall_result_to_pydict(py, r)?)?;
    }
    Ok(out.into())
}

fn search_hit_to_pydict(py: Python<'_>, h: sanger_core::search::SearchHit) -> PyResult<PyObject> {
    let d = PyDict::new(py);
    d.set_item("header", h.header)?;
    d.set_item("identity_pct", h.identity_pct)?;
    d.set_item("query_cover_pct", h.query_cover_pct)?;
    d.set_item("bit_score", h.bit_score)?;
    d.set_item("evalue", h.evalue)?;
    d.set_item("align_len", h.align_len)?;
    d.set_item("mismatches", h.mismatches)?;
    d.set_item("gaps", h.gaps)?;
    d.set_item("is_reverse", h.is_reverse)?;
    Ok(d.into())
}

fn search_hits_to_pylist(
    py: Python<'_>,
    hits: Vec<sanger_core::search::SearchHit>,
) -> PyResult<PyObject> {
    let out = PyList::empty(py);
    for h in hits {
        out.append(search_hit_to_pydict(py, h)?)?;
    }
    Ok(out.into())
}

/// In-memory 2-bit k-mer inverted index for fast local FASTA search.
#[pyclass]
struct PyLocalFastaIndex {
    inner: sanger_core::search::LocalFastaIndex,
}

#[pymethods]
impl PyLocalFastaIndex {
    /// Load a plain or `.gz` FASTA file into an indexed `PyLocalFastaIndex`.
    #[staticmethod]
    fn from_file(py: Python<'_>, path: &str) -> PyResult<Self> {
        let p = PathBuf::from(path);
        let inner = py
            .allow_threads(|| sanger_core::search::LocalFastaIndex::from_file(&p))
            .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    /// Return the number of indexed FASTA sequences.
    fn len(&self) -> usize {
        self.inner.len()
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Search a single DNA sequence against the indexed FASTA database.
    #[pyo3(signature = (seq, hitlist_size=10))]
    fn search(&self, py: Python<'_>, seq: &str, hitlist_size: usize) -> PyResult<PyObject> {
        let q = seq.to_string();
        let hits = py.allow_threads(|| self.inner.search_single(&q, hitlist_size));
        search_hits_to_pylist(py, hits)
    }

    /// Search a batch of DNA sequences in parallel using `rayon`.
    #[pyo3(signature = (seqs, hitlist_size=10))]
    fn search_batch(
        &self,
        py: Python<'_>,
        seqs: Vec<String>,
        hitlist_size: usize,
    ) -> PyResult<PyObject> {
        let batch_hits = py.allow_threads(|| self.inner.search_batch(&seqs, hitlist_size));
        let out = PyList::empty(py);
        for hits in batch_hits {
            out.append(search_hits_to_pylist(py, hits)?)?;
        }
        Ok(out.into())
    }
}

/// Build an index from `fasta_path` and search a single sequence.
#[pyfunction]
#[pyo3(signature = (seq, fasta_path, hitlist_size=10))]
fn search_fasta_single_py(
    py: Python<'_>,
    seq: &str,
    fasta_path: &str,
    hitlist_size: usize,
) -> PyResult<PyObject> {
    let p = PathBuf::from(fasta_path);
    let q = seq.to_string();
    let hits = py
        .allow_threads(|| {
            let idx = sanger_core::search::LocalFastaIndex::from_file(&p)?;
            Ok::<_, String>(idx.search_single(&q, hitlist_size))
        })
        .map_err(PyValueError::new_err)?;
    search_hits_to_pylist(py, hits)
}

/// Build an index from `fasta_path` and search a batch of sequences in parallel.
#[pyfunction]
#[pyo3(signature = (seqs, fasta_path, hitlist_size=10))]
fn search_fasta_batch_py(
    py: Python<'_>,
    seqs: Vec<String>,
    fasta_path: &str,
    hitlist_size: usize,
) -> PyResult<PyObject> {
    let p = PathBuf::from(fasta_path);
    let batch_hits = py
        .allow_threads(|| {
            let idx = sanger_core::search::LocalFastaIndex::from_file(&p)?;
            Ok::<_, String>(idx.search_batch(&seqs, hitlist_size))
        })
        .map_err(PyValueError::new_err)?;
    let out = PyList::empty(py);
    for hits in batch_hits {
        out.append(search_hits_to_pylist(py, hits)?)?;
    }
    Ok(out.into())
}

/// Assemble a forward and reverse Sanger read pair into a Phred-weighted consensus.
#[pyfunction]
#[pyo3(signature = (fwd_seq, fwd_quals, rev_seq, rev_quals, min_overlap=20, min_identity=0.75))]
fn assemble_pair_py(
    py: Python<'_>,
    fwd_seq: &str,
    fwd_quals: Vec<u8>,
    rev_seq: &str,
    rev_quals: Vec<u8>,
    min_overlap: usize,
    min_identity: f64,
) -> PyResult<PyObject> {
    let fwd_s = fwd_seq.to_string();
    let rev_s = rev_seq.to_string();
    let res = py
        .allow_threads(|| {
            sanger_core::align::assemble_forward_reverse(
                &fwd_s,
                &fwd_quals,
                &rev_s,
                &rev_quals,
                min_overlap,
                min_identity,
            )
        })
        .map_err(PyValueError::new_err)?;

    let d = PyDict::new(py);
    d.set_item("consensus_seq", res.consensus_seq)?;
    d.set_item(
        "consensus_quals",
        res.consensus_quals
            .iter()
            .map(|&q| q as i32)
            .collect::<Vec<i32>>(),
    )?;
    d.set_item("overlap_len", res.overlap_len)?;
    d.set_item("identity_pct", res.identity_pct)?;
    d.set_item("forward_len", res.forward_len)?;
    d.set_item("reverse_len", res.reverse_len)?;
    d.set_item("conflicts", res.conflicts)?;
    Ok(d.into())
}

/// Assemble multiple forward/reverse Sanger read pairs in parallel using `rayon`.
///
/// Each item in `pairs` is `(sample_name, fwd_seq, fwd_quals, rev_seq, rev_quals)`.
#[pyfunction]
#[pyo3(signature = (pairs, min_overlap=20, min_identity=0.75))]
fn batch_assemble_py(
    py: Python<'_>,
    pairs: Vec<(String, String, Vec<u8>, String, Vec<u8>)>,
    min_overlap: usize,
    min_identity: f64,
) -> PyResult<PyObject> {
    let results = py.allow_threads(|| {
        sanger_core::align::batch_assemble_pairs(&pairs, min_overlap, min_identity)
    });

    let out = PyList::empty(py);
    for (sample_name, res) in results {
        let d = PyDict::new(py);
        d.set_item("sample_name", sample_name)?;
        match res {
            Ok(c) => {
                d.set_item("ok", true)?;
                d.set_item("consensus_seq", c.consensus_seq)?;
                d.set_item(
                    "consensus_quals",
                    c.consensus_quals
                        .iter()
                        .map(|&q| q as i32)
                        .collect::<Vec<i32>>(),
                )?;
                d.set_item("overlap_len", c.overlap_len)?;
                d.set_item("identity_pct", c.identity_pct)?;
                d.set_item("forward_len", c.forward_len)?;
                d.set_item("reverse_len", c.reverse_len)?;
                d.set_item("conflicts", c.conflicts)?;
            }
            Err(err) => {
                d.set_item("ok", false)?;
                d.set_item("error", err)?;
            }
        }
        out.append(d)?;
    }
    Ok(out.into())
}

/// Call SNP/INS/DEL variants relative to a reference sequence.
#[pyfunction]
#[pyo3(signature = (ref_seq, query_seq, query_quals, p1am=None, p2am=None))]
fn call_variants_py(
    py: Python<'_>,
    ref_seq: &str,
    query_seq: &str,
    query_quals: Vec<u8>,
    p1am: Option<Vec<i32>>,
    p2am: Option<Vec<i32>>,
) -> PyResult<PyObject> {
    let ref_s = ref_seq.to_string();
    let qry_s = query_seq.to_string();
    let calls = py.allow_threads(|| {
        sanger_core::variant::call_variants(
            &ref_s,
            &qry_s,
            &query_quals,
            p1am.as_deref(),
            p2am.as_deref(),
        )
    });

    let out = PyList::empty(py);
    for v in calls {
        let d = PyDict::new(py);
        d.set_item("pos", v.pos)?;
        d.set_item("ref_base", v.ref_base)?;
        d.set_item("alt_base", v.alt_base)?;
        d.set_item("var_type", v.var_type)?;
        d.set_item("qual", v.qual as i32)?;
        d.set_item("clean_peak", v.clean_peak)?;
        d.set_item("support_ratio", v.support_ratio)?;
        out.append(d)?;
    }
    Ok(out.into())
}

/// Screen a sequence for vector/polylinker residue hits (forward and revcomp).
#[pyfunction]
#[pyo3(signature = (seq, vectors, min_match=18, max_mismatches=2))]
fn screen_vectors_py(
    py: Python<'_>,
    seq: &str,
    vectors: Vec<(String, String)>,
    min_match: usize,
    max_mismatches: usize,
) -> Vec<(String, usize, usize)> {
    let s = seq.to_string();
    py.allow_threads(|| {
        sanger_core::screen::screen_vectors(&s, &vectors, min_match, max_mismatches)
    })
}

/// Detect likely dye-blob artifacts in the first `scan_bp` bases.
#[pyfunction]
#[pyo3(signature = (p1am, qualities=None, scan_bp=60))]
fn detect_dye_blobs_py(
    p1am: Vec<i32>,
    qualities: Option<Vec<u8>>,
    scan_bp: usize,
) -> Vec<(usize, usize, String)> {
    let q = qualities.unwrap_or_default();
    sanger_core::screen::detect_dye_blobs(&p1am, &q, scan_bp)
}

/// Detect mixed-template signal using secondary/primary peak ratio (P2AM/P1AM).
#[pyfunction]
#[pyo3(signature = (p1am, p2am, ratio_threshold=0.35, min_fraction=0.15))]
fn detect_mixed_template_py(
    p1am: Vec<i32>,
    p2am: Vec<i32>,
    ratio_threshold: f64,
    min_fraction: f64,
) -> (bool, f64) {
    sanger_core::screen::detect_mixed_template(&p1am, &p2am, ratio_threshold, min_fraction)
}

/// Inspect multiple `.ab1`/`.fastq`/`.fasta` files in parallel using `rayon`.
#[pyfunction]
fn inspect_files_py(py: Python<'_>, paths: Vec<String>) -> PyResult<PyObject> {
    let path_bufs: Vec<PathBuf> = paths.into_iter().map(PathBuf::from).collect();
    let summaries =
        py.allow_threads(|| sanger_core::inspect::inspect_files_parallel(&path_bufs));

    let out = PyList::empty(py);
    for s in summaries {
        let d = PyDict::new(py);
        d.set_item("path", s.path)?;
        d.set_item("filename", s.filename)?;
        d.set_item("kind", s.kind)?;
        d.set_item("length", s.length)?;
        d.set_item("mean_qv", s.mean_qv)?;
        d.set_item("q20_pct", s.q20_pct)?;
        d.set_item("crl20", s.crl20)?;
        d.set_item("clean_peak_pct", s.clean_peak_pct)?;
        d.set_item("mixed_peak_count", s.mixed_peak_count)?;
        d.set_item("mixed_template_suspect", s.mixed_template_suspect)?;
        d.set_item("mixed_fraction", s.mixed_fraction)?;
        d.set_item("dye_blob_suspect", s.dye_blob_suspect)?;
        d.set_item("qc_status", s.qc_status)?;
        d.set_item("error", s.error)?;
        out.append(d)?;
    }
    Ok(out.into())
}

/// Compute an N x N pairwise sequence identity matrix (0.0..=100.0) in parallel.
#[pyfunction]
fn pairwise_identity_matrix_py(py: Python<'_>, seqs: Vec<String>) -> Vec<Vec<f64>> {
    py.allow_threads(|| sanger_core::align::pairwise_identity_matrix(&seqs))
}

/// Compute streaming SHA-256 hex digests for multiple files in parallel using `rayon`.
///
/// Returns a list of `(hex_digest_or_none, error_or_none)` aligned with `paths`.
#[pyfunction]
fn hash_files_parallel_py(py: Python<'_>, paths: Vec<String>) -> Vec<(Option<String>, Option<String>)> {
    let path_bufs: Vec<PathBuf> = paths.into_iter().map(PathBuf::from).collect();
    let results = py.allow_threads(|| sanger_core::screen::hash_files_parallel(&path_bufs));
    results
        .into_iter()
        .map(|r| match r {
            Ok(hex) => (Some(hex), None),
            Err(err) => (None, Some(err)),
        })
        .collect()
}

/// Python extension module `sanger_cli._core`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyLocalFastaIndex>()?;
    m.add_function(wrap_pyfunction!(core_version, m)?)?;
    m.add_function(wrap_pyfunction!(health_check, m)?)?;
    m.add_function(wrap_pyfunction!(backend_info, m)?)?;
    m.add_function(wrap_pyfunction!(read_ab1_py, m)?)?;
    m.add_function(wrap_pyfunction!(ab1_to_fasta_py, m)?)?;
    m.add_function(wrap_pyfunction!(ab1_to_fastq_py, m)?)?;
    m.add_function(wrap_pyfunction!(fasta_to_fastq_py, m)?)?;
    m.add_function(wrap_pyfunction!(batch_ab1_to_fastq_py, m)?)?;
    m.add_function(wrap_pyfunction!(batch_ab1_to_fasta_py, m)?)?;
    m.add_function(wrap_pyfunction!(mott_trim_py, m)?)?;
    m.add_function(wrap_pyfunction!(trim_primers_py, m)?)?;
    m.add_function(wrap_pyfunction!(slice_ab1_trace_py, m)?)?;
    m.add_function(wrap_pyfunction!(compute_crl20_py, m)?)?;
    m.add_function(wrap_pyfunction!(analyze_files_qc_py, m)?)?;
    m.add_function(wrap_pyfunction!(recall_ab1_py, m)?)?;
    m.add_function(wrap_pyfunction!(batch_recall_ab1_py, m)?)?;
    m.add_function(wrap_pyfunction!(search_fasta_single_py, m)?)?;
    m.add_function(wrap_pyfunction!(search_fasta_batch_py, m)?)?;
    m.add_function(wrap_pyfunction!(assemble_pair_py, m)?)?;
    m.add_function(wrap_pyfunction!(batch_assemble_py, m)?)?;
    m.add_function(wrap_pyfunction!(call_variants_py, m)?)?;
    m.add_function(wrap_pyfunction!(screen_vectors_py, m)?)?;
    m.add_function(wrap_pyfunction!(detect_dye_blobs_py, m)?)?;
    m.add_function(wrap_pyfunction!(detect_mixed_template_py, m)?)?;
    m.add_function(wrap_pyfunction!(inspect_files_py, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise_identity_matrix_py, m)?)?;
    m.add_function(wrap_pyfunction!(hash_files_parallel_py, m)?)?;
    Ok(())
}

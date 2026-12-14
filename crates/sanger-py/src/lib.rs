//! PyO3 Python bindings for `sanger-core`.

use pyo3::prelude::*;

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

/// Python extension module `sanger_cli._core`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(core_version, m)?)?;
    m.add_function(wrap_pyfunction!(health_check, m)?)?;
    m.add_function(wrap_pyfunction!(backend_info, m)?)?;
    Ok(())
}

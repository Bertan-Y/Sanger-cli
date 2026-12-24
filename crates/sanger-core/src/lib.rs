//! Pure Rust core library for sanger-cli.

pub mod abif;
pub mod align;
pub mod fastx;
pub mod inspect;
pub mod qc;
pub mod recall;
pub mod screen;
pub mod search;
pub mod trim;
pub mod variant;

/// Returns the crate version of `sanger-core`.
pub fn core_version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

/// Returns a static health-check identifier for `sanger-core`.
pub fn health_check() -> &'static str {
    "sanger-core-ok"
}

#[cfg(test)]
mod tests {
    use super::{core_version, health_check};

    #[test]
    fn test_core_version_non_empty() {
        let ver = core_version();
        assert!(!ver.is_empty());
        assert_eq!(ver, env!("CARGO_PKG_VERSION"));
    }

    #[test]
    fn test_health_check_returns_ok() {
        assert_eq!(health_check(), "sanger-core-ok");
    }
}

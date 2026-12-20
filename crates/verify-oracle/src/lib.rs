//! # verify-oracle
//!
//! Unified multi-oracle verification harness and performance gate runner for BondSmith
//!:
//! * **V1**: Chemistry Oracle (`chem-rdkit-bridge` vs 601-molecule CIAAW 2021 / CODATA 2022 / CIP / InChIKey / CoordGen corpus)
//! * **V4**: `nmrglue` Golden (`L2 < 1e-12`, 75 `DSPFVS 10-13` rows, `raw diff == 0.0`, `ppm < 1e-12`) + Live Python `.venv-oracle` cross-check
//! * **V5**: Real CC0 BMRB Bruker TopSpin `1r` parity (`r > 0.99999` on `BC_mod=0`, `DTYPA 0/2`, `BYTORDA 0/1`, `DIGMOD=3` `baseopt`, `DEPT-135` polarity)
//! * **V6**: 120-case Synthetic Ground-Truth 1D NMR oracle (`|dPH0| < 1 deg`, `|dPH1| < 3 deg`, Fulmer `< 0.002 ppm`, `baseopt`, humps/presat, DEPT-135, low-SNR)
//! * **V7**: Full `chem-layout` (`parley`+`swash`+`rstar`) + `chem-render` (PDF 1.4, SVG, 600-DPI PNG) + `chem-clipboard` parity across all 5 canonical `styles/*.toml`
//! * **V8**: Latency gates (`64K FFT < 1.0 ms`, `256K drag-phase < 1.0 ms`, `64K arPLS < 20.0 ms`)

pub mod figure_export;
pub mod v1_chemistry;
pub mod v4_v5_nmr;
pub mod v6_synthetic;
pub mod v7_layout_render;
pub mod v8_perf;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use serde::Serialize;
use thiserror::Error;

/// Errors raised while running oracle verification suites.
#[derive(Debug, Error)]
pub enum OracleError {
    /// Filesystem I/O failure.
    #[error("I/O error at {path}: {source}")]
    Io {
        /// Path accessed.
        path: PathBuf,
        /// Underlying OS error.
        #[source]
        source: std::io::Error,
    },
    /// JSON parsing error.
    #[error("JSON parse error: {0}")]
    Json(#[from] serde_json::Error),
    /// Unexpected golden schema.
    #[error("oracle schema error: {0}")]
    Schema(String),
    /// `chem-rdkit-bridge` failure.
    #[error(transparent)]
    Rdkit(#[from] chem_rdkit_bridge::BridgeError),
    /// `chem-layout` failure.
    #[error(transparent)]
    Layout(#[from] chem_layout::LayoutError),
    /// `chem-render` failure.
    #[error(transparent)]
    Render(#[from] chem_render::RenderError),
    /// `chem-clipboard` failure.
    #[error(transparent)]
    Clipboard(#[from] chem_clipboard::ClipboardError),
    /// `spectra-io` failure.
    #[error(transparent)]
    SpectraIo(#[from] spectra_io::SpectraIoError),
    /// `nmr-dsp` failure.
    #[error(transparent)]
    NmrDsp(#[from] nmr_dsp::NmrDspError),
    /// Live Python oracle subprocess error.
    #[error("live oracle subprocess failed: {0}")]
    Subprocess(String),
}

/// Verification report for one oracle suite.
#[derive(Debug, Clone, Serialize)]
pub struct SuiteReport {
    /// Suite identifier.
    pub suite: String,
    /// `true` iff zero failures occurred.
    pub passed: bool,
    /// Number of individual quantitative assertions checked.
    pub assertions: usize,
    /// Any failure messages (empty on pass).
    pub failures: Vec<String>,
    /// Key summary metrics (max drifts, correlations, timings).
    pub metrics: BTreeMap<String, String>,
}

/// Combined scorecard across all suites.
#[derive(Debug, Clone, Serialize)]
pub struct VerificationSummary {
    /// `true` iff every executed suite passed.
    pub all_passed: bool,
    /// Total assertions executed across all suites.
    pub total_assertions: usize,
    /// Per-suite reports.
    pub suites: Vec<SuiteReport>,
}

/// Resolve workspace root (`BondSmith/`) from `CARGO_MANIFEST_DIR`.
#[must_use]
pub fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .unwrap_or_else(|_| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../.."))
}

/// Run V1, V4 (golden + live Python `nmrglue`), V5, V6, V7 hook, and V8 suites.
///
/// # Errors
/// Returns [`OracleError`] if a required oracle file or runtime fails to load.
pub fn run_all_suites(repo_root: &Path, include_live_python: bool) -> Result<VerificationSummary, OracleError> {
    let oracle_root = repo_root.join("tests/oracle");
    let mut suites = vec![
        v1_chemistry::run_v1_chemistry(&oracle_root)?,
        v4_v5_nmr::run_v4_nmrglue_golden(&oracle_root)?,
    ];
    if include_live_python {
        suites.push(v4_v5_nmr::run_v4_live_python_nmrglue(repo_root)?);
    }
    suites.push(v4_v5_nmr::run_v5_bmrb_topspin(&oracle_root)?);
    suites.push(v6_synthetic::run_v6_synthetic_nmr(&oracle_root)?);
    suites.push(v7_layout_render::run_v7_layout_render(repo_root)?);
    suites.push(v8_perf::run_v8_latency_gates());

    let total_assertions = suites.iter().map(|s| s.assertions).sum();
    let all_passed = suites.iter().all(|s| s.passed);
    Ok(VerificationSummary { all_passed, total_assertions, suites })
}

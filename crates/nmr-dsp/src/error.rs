//! Error type for `nmr-dsp`.

use thiserror::Error;

/// Errors raised by 1D NMR DSP operations.
#[derive(Debug, Error)]
pub enum NmrDspError {
    /// Underlying I/O or parser error from `spectra-io`.
    #[error(transparent)]
    Io(#[from] spectra_io::SpectraIoError),
    /// Empty input buffer where at least one point is required.
    #[error("empty {what} buffer")]
    EmptyInput {
        /// Description of the empty input.
        what: &'static str,
    },
    /// Invalid numeric parameter (non-finite, zero width, etc.).
    #[error("invalid DSP parameter {param}: {reason}")]
    InvalidParameter {
        /// Parameter name.
        param: &'static str,
        /// Explanation.
        reason: String,
    },
    /// Failed to converge or solve a linear system.
    #[error("numerical failure in {stage}: {detail}")]
    Numerical {
        /// DSP stage name.
        stage: &'static str,
        /// Explanation.
        detail: String,
    },
}

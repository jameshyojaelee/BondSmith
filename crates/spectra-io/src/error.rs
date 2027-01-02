//! Error type for `spectra-io`.

use std::path::PathBuf;

/// Errors raised while reading spectroscopy files.
#[derive(Debug, thiserror::Error)]
pub enum SpectraIoError {
    /// Underlying filesystem error.
    #[error("I/O error reading {path}: {source}")]
    Io {
        /// File that failed.
        path: PathBuf,
        /// OS error.
        #[source]
        source: std::io::Error,
    },
    /// A required parameter is missing or unparsable.
    #[error("missing or invalid parameter {key} in {file}")]
    MissingParameter {
        /// Parameter file (`acqus`, `procs`).
        file: &'static str,
        /// Parameter key.
        key: String,
    },
    /// `DTYPA`/`DTYPP` code not supported.
    #[error("unsupported Bruker data type code {0} (expected 0=i32, 1=f32, 2=f64)")]
    UnsupportedDataType(i64),
    /// Binary length is not a whole number of samples.
    #[error("{what} is truncated: {bytes} bytes is not a multiple of sample width {width}")]
    Truncated {
        /// File label.
        what: String,
        /// File size.
        bytes: usize,
        /// Sample width.
        width: usize,
    },
    /// FID has an odd number of real samples (cannot form complex pairs).
    #[error("fid holds an odd number of real samples ({0})")]
    OddSampleCount(usize),
    /// A JCAMP-DX file holds only 2D data, which is not read.
    #[error(
        "this JCAMP-DX file holds a 2D spectrum, and only 1D spectra can be read from JCAMP-DX; \
         open the original data folder of the spectrometer instead"
    )]
    MultiDimensionalJcamp,
    /// File exceeds the maximum allowed byte size.
    #[error("{path} exceeds maximum allowed size of {max_bytes} bytes ({actual_bytes} bytes)")]
    TooLarge {
        /// File that exceeded the limit.
        path: PathBuf,
        /// Observed or lower-bound size in bytes.
        actual_bytes: u64,
        /// Maximum permitted size in bytes.
        max_bytes: usize,
    },
}

impl SpectraIoError {
    pub(crate) fn missing(file: &'static str, key: &str) -> Self {
        Self::MissingParameter { file, key: key.to_string() }
    }
}

impl From<osi_ms_core::MsCoreError> for SpectraIoError {
    fn from(err: osi_ms_core::MsCoreError) -> Self {
        match err {
            osi_ms_core::MsCoreError::Io { path, source } => Self::Io { path, source },
            osi_ms_core::MsCoreError::MissingParameter { file, key } => {
                Self::MissingParameter { file, key }
            }
            osi_ms_core::MsCoreError::Truncated { what, bytes, width } => {
                Self::Truncated { what, bytes, width }
            }
            osi_ms_core::MsCoreError::TooLarge {
                path,
                actual_bytes,
                max_bytes,
            } => Self::TooLarge {
                path,
                actual_bytes,
                max_bytes,
            },
            osi_ms_core::MsCoreError::NotFound { kind, id } => Self::MissingParameter {
                file: kind,
                key: format!("{kind} not found: {id}"),
            },
        }
    }
}

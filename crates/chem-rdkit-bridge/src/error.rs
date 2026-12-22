//! Error types for the bridge.

use std::path::PathBuf;

/// Status codes returned by the C ABI (`chem_bridge_status` in `chem_bridge.h`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum StatusCode {
    /// NULL pointer, empty input, interior NUL.
    InvalidArgument,
    /// SMILES / molblock could not be parsed.
    Parse,
    /// Sanitization, valence or kekulization failure.
    Chemistry,
    /// Any other failure inside the native library.
    Internal,
    /// A status code this crate does not know about (newer library?).
    Unknown(i32),
}

impl StatusCode {
    #[cfg(any(not(any(target_os = "ios", target_arch = "wasm32")), bondsmith_ios_static_rdkit))]
    pub(crate) fn from_raw(code: i32) -> Self {
        match code {
            1 => Self::InvalidArgument,
            2 => Self::Parse,
            3 => Self::Chemistry,
            4 => Self::Internal,
            other => Self::Unknown(other),
        }
    }
}

/// Everything that can go wrong when locating, loading or calling `libchem_rdkit`.
#[derive(Debug, thiserror::Error)]
pub enum BridgeError {
    /// No candidate path contained the library.
    #[error("libchem_rdkit not found; searched: {searched:?} (set BONDSMITH_RDKIT_LIB)")]
    LibraryNotFound {
        /// Every path that was probed, in order.
        searched: Vec<PathBuf>,
    },
    /// The file exists but the dynamic loader rejected it.
    #[cfg_attr(not(any(target_os = "ios", target_arch = "wasm32")), error("failed to load {path}: {source}"))]
    #[cfg_attr(any(target_os = "ios", target_arch = "wasm32"), error("failed to load {path}"))]
    Load {
        /// Library path.
        path: PathBuf,
        /// Loader error.
        #[cfg(not(any(target_os = "ios", target_arch = "wasm32")))]
        #[source]
        source: libloading::Error,
    },
    /// A required `chem_bridge_*` symbol is missing.
    #[cfg_attr(
        not(any(target_os = "ios", target_arch = "wasm32")),
        error("symbol {name} missing from {path}: {source}")
    )]
    #[cfg_attr(any(target_os = "ios", target_arch = "wasm32"), error("symbol {name} missing from {path}"))]
    Symbol {
        /// Symbol name.
        name: &'static str,
        /// Library path.
        path: PathBuf,
        /// Loader error.
        #[cfg(not(any(target_os = "ios", target_arch = "wasm32")))]
        #[source]
        source: libloading::Error,
    },
    /// The library speaks a different C ABI revision.
    #[error("libchem_rdkit ABI {found} is incompatible with this crate (expects {expected})")]
    AbiMismatch {
        /// ABI this crate was written against.
        expected: u32,
        /// ABI reported by the library.
        found: u32,
    },
    /// The process-wide bridge failed to initialise earlier; the original error text.
    #[error("libchem_rdkit unavailable: {0}")]
    Unavailable(String),
    /// Input rejected before reaching the library.
    #[error("invalid input: {0}")]
    InvalidInput(String),
    /// The native call returned a non-OK status.
    #[error("libchem_rdkit {code:?}: {message}")]
    Native {
        /// Decoded status.
        code: StatusCode,
        /// Message produced by the library.
        message: String,
    },
    /// The library returned JSON this crate could not decode.
    #[error("malformed JSON from libchem_rdkit: {0}")]
    Json(#[from] serde_json::Error),
    /// Mass / formula computation failed.
    #[error(transparent)]
    Mass(#[from] MassError),
}

/// Errors from the pure-Rust formula / mass layer.
#[derive(Clone, Debug, PartialEq, thiserror::Error)]
pub enum MassError {
    /// Atomic number outside 1..=118 (e.g. a dummy `*` atom).
    #[error("atomic number {0} has no mass data (dummy or query atom?)")]
    UnknownElement(u8),
    /// Element has no CIAAW standard atomic weight (e.g. Tc, Pm) and no isotope label.
    #[error("{0} has no CIAAW standard atomic weight; specify an isotope")]
    NoStandardAtomicWeight(&'static str),
    /// Element has no stable isotope to define a monoisotopic mass.
    #[error("{0} has no naturally occurring isotope; specify an isotope")]
    NoMonoisotopicMass(&'static str),
    /// Isotope label not present in AME2020 (experimental masses only).
    #[error("no AME2020 experimental mass for {mass_number}{symbol}")]
    UnknownIsotope {
        /// Element symbol.
        symbol: &'static str,
        /// Mass number.
        mass_number: u16,
    },
}

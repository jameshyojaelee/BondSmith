//! # spectra-io
//!
//! Pure-Rust, zero-vendor-DLL NMR data readers for BondSmith.
//!
//! Current scope (`v0.1`): **Bruker 1D** (`fid`, `acqus`, `pdata/<n>/{procs,1r,1i}`) and JCAMP-DX.
//! Varian/Agilent, JEOL, JCAMP-DX, NMReData and 2D (`ser`/`2rr`) are deliberately not
//! implemented yet.
//!
//! ```no_run
//! use spectra_io::Bruker1D;
//! let exp = Bruker1D::read("tests/oracle/fixtures/bmrb/bmse000001_13C")?;
//! let (grpdly, source) = exp.group_delay();
//! println!("{} complex points, GRPDLY {grpdly} from {source:?}", exp.fid.len());
//! # Ok::<(), spectra_io::SpectraIoError>(())
//! ```

// Browser build: `std::fs` & co. resolve to the in-memory stand-in shared with `bondsmith-wasm`.
#[cfg(target_arch = "wasm32")]
extern crate bondsmith_memfs as std;

pub mod bruker;
pub mod bruker2d;
pub mod csv_spectrum;
pub mod dsp_table;
pub mod error;
pub mod jcamp;
pub mod jeol_jdf;
pub mod magritek;
pub mod mzml;
pub mod nmrpipe2d;
pub mod varian;
pub mod varian2d;

pub use bruker::{
    AcquisitionParams, Bruker1D, BrukerReadOptions, ByteOrder, GroupDelaySource,
    MAX_BRUKER_FID_BYTES, MAX_BRUKER_PARAM_BYTES, NmrglueUnitConversion, ProcessedSpectrum,
    ProcessingParams, RawDigests, SampleType, decode_samples, find_dir_case_insensitive,
    find_file_case_insensitive, path_exists, path_is_dir, path_is_file, resolve_group_delay,
    resolve_pdata_dir, sha256_hex,
};
pub use dsp_table::{BRUKER_DSPFVS_TABLE, dspfvs_group_delay};
pub use error::SpectraIoError;
pub use jcamp::{ParamSet, ParamValue};
pub use num_complex::Complex64;

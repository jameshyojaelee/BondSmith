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
pub mod nmrpipe2d;
pub mod varian;
pub mod varian2d;

pub use osi_ms_core::{
    MsCoreError, adductome, chromatography, indexed_mzml, mzml, pda,
};

pub use adductome::{
    ADE_PROTONATED_MZ, AdductBuildRequest, AdductConfidenceTier, AdductMechanism, AdductPanelKind,
    AdductScreenConfig, AdductScreenHit, AdductScreenReport, AdductomeError, CYT_PROTONATED_MZ,
    ChargeStateEnvelope, CovalentAdductSpec, CustomElectrophile, CustomNucleophile,
    DEOXYRIBOSE_NEUTRAL_LOSS_DA, DiagnosticMs2Rule, DiagnosticRuleKind, ELECTRON_MASS_DA,
    ElectrophileCategory, ElectrophileInput, ElectrophilePreset, Element, ElementalFormula,
    EsiChargeState, FORMIC_ACID_NEUTRAL_LOSS_DA, GSH_GLYCINE_NEUTRAL_LOSS_DA, GSH_PROTONATED_MZ,
    GSH_PYROGLUTAMATE_NEUTRAL_LOSS_DA, GUA_PROTONATED_MZ, MAX_ADDUCT_STOICHIOMETRY,
    MAX_ESI_CHARGE, MAX_FORMULA_DEPTH, MAX_FORMULA_LEN, MAX_ISOTOPE_OFFSET, MAX_SCREEN_CANDIDATES,
    MAX_TOTAL_ATOMS, MatchedMs2Diagnostic, NucleophileClass, NucleophileInput, NucleophilePreset,
    NucleophileSite, PROTON_MASS_DA, RIBOSE_NEUTRAL_LOSS_DA, SODIUM_ION_MASS_DA, THY_PROTONATED_MZ,
    TheoreticalIsotopePeak, average_molecular_weight, build_adduct_panel, build_covalent_adduct,
    builtin_electrophiles, builtin_nucleophiles, exact_monoisotopic_mass, format_formula_hill,
    isotope_envelope_to_mzml_pairs, lookup_electrophile, lookup_nucleophile, nucleophile_preset,
    parse_formula, screen_mzml_for_adducts, simulate_isotope_envelope,
};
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

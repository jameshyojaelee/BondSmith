//! FAIR-compliant **NMReData v2.0** `.sdf` exporter and parser (also accepting v1.1 imports).
//!
//! Serializes a chemical structure (`SceneGraph` via CTfile V2000 / V3000) together with
//! canonical NMReData v2.0 SDF tags (`NMREDATA_VERSION`, `NMREDATA_LEVEL`, `NMREDATA_SOLVENT`,
//! `NMREDATA_TEMPERATURE`, `NMREDATA_ASSIGNMENT`, `NMREDATA_1D_1H`, `NMREDATA_1D_13C`,
//! `NMREDATA_1D_19F`, `NMREDATA_1D_31P`, `NMREDATA_2D_1H_NJ_1H`, `NMREDATA_2D_13C_1J_1H`,
//! `NMREDATA_2D_13C_NJ_1H`, `NMREDATA_2D_1H_D_1H`, `NMREDATA_J`, `NMREDATA_SMILES`,
//! `NMREDATA_FORMULA`, and `NMREDATA_ID` SHA-256 provenance) and parses them back losslessly.
//!
//! All exported tag keys and values are strictly sanitized/validated to reject SDF record
//! separator (`$$$$`) and header (`>  <` / `> <`) delimiter injection.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::export::{ExportError, export_mol_v2000, export_mol_v3000, superatoms_by_atom};
use crate::ids::{AtomId, ChemTargetId, SpectralTargetId, SuperatomId};
use crate::import::{ImportError, MAX_IMPORT_BYTES, MAX_IMPORT_RECORDS, import_mol};
use crate::package::sha256_hex;
use crate::scene::SceneGraph;
use crate::study::{Compound, Study};

/// Canonical NMReData format version emitted by this codec.
pub const NMREDATA_VERSION: &str = "2.0";

/// Maximum CTfile header title width in characters.
const MAX_CTFILE_TITLE_CHARS: usize = 80;
/// Maximum number of assignments parsed in a single record.
const MAX_ASSIGNMENTS: usize = 100_000;
/// Maximum number of peaks, J-couplings, or 2D correlations parsed in a single spectrum block.
const MAX_SPECTRUM_ENTRIES: usize = 200_000;
/// Maximum number of SDF data tags parsed in a single record.
const MAX_TAGS_PER_RECORD: usize = 4_096;
/// Maximum byte length of a single shift or shift-range token (`parse_shift_or_range`).
const MAX_SHIFT_TOKEN_BYTES: usize = 64;

/// Errors returned by the NMReData `.sdf` exporter and parser.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum NmreDataError {
    /// Structure export failed (invalid scene or unsupported CTfile chemistry).
    #[error("CTfile export failed: {0}")]
    Export(#[from] ExportError),
    /// Structure import failed.
    #[error("CTfile import failed: {0}")]
    Import(#[from] ImportError),
    /// A tag key or value contains an SDF delimiter injection sequence (`$$$$`, `>  <`, etc.).
    #[error("SDF delimiter injection rejected in `{field}`: {detail}")]
    SdfInjection { field: String, detail: String },
    /// A numeric or semantic field is invalid (non-finite float, out-of-range atom index, etc.).
    #[error("invalid NMReData field `{field}`: {detail}")]
    InvalidField { field: String, detail: String },
    /// The input NMReData SDF text could not be parsed.
    #[error("invalid NMReData SDF: {0}")]
    ParseError(String),
    /// Empty record slice or input text.
    #[error("NMReData input contains no records")]
    EmptyInput,
    /// Input exceeded safe resource limits.
    #[error("NMReData resource limit exceeded: {0}")]
    ResourceLimitExceeded(String),
}

/// CTfile connection-table version preference for NMReData `.sdf` export.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CtfileVersion {
    /// Use V2000 when the structure fits (<= 999 atoms and bonds), otherwise V3000.
    #[default]
    Auto,
    /// Force V2000 CTfile format.
    V2000,
    /// Force V3000 CTfile format.
    V3000,
}

/// NMReData completeness level (`0` = peak/assignment metadata, `1` = full raw-data provenance).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum NmreDataLevel {
    /// Level 0: chemical structure, assignments, and 1D/2D peak/correlation tables.
    #[default]
    Level0,
    /// Level 1: includes links/provenance to raw spectrometer data.
    Level1,
}

impl NmreDataLevel {
    /// Numeric NMReData level value (`0` or `1`).
    #[must_use]
    pub const fn as_u8(self) -> u8 {
        match self {
            Self::Level0 => 0,
            Self::Level1 => 1,
        }
    }

    /// Parses an NMReData level token (`"0"` or `"1"`).
    pub fn parse(raw: &str) -> Result<Self, NmreDataError> {
        match raw.trim() {
            "0" => Ok(Self::Level0),
            "1" => Ok(Self::Level1),
            other => Err(NmreDataError::ParseError(format!(
                "unsupported NMREDATA_LEVEL `{other}` (expected `0` or `1`)"
            ))),
        }
    }
}

/// Supported 1D NMR nuclei with canonical NMReData tags.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum NmreDataNucleus {
    /// Proton (`>  <NMREDATA_1D_1H>`).
    H1,
    /// Carbon-13 (`>  <NMREDATA_1D_13C>`).
    C13,
    /// Fluorine-19 (`>  <NMREDATA_1D_19F>`).
    F19,
    /// Phosphorus-31 (`>  <NMREDATA_1D_31P>`).
    P31,
}

impl NmreDataNucleus {
    /// Canonical NMReData v1.1 SDF tag name (without angle brackets).
    #[must_use]
    pub const fn tag_name(self) -> &'static str {
        match self {
            Self::H1 => "NMREDATA_1D_1H",
            Self::C13 => "NMREDATA_1D_13C",
            Self::F19 => "NMREDATA_1D_19F",
            Self::P31 => "NMREDATA_1D_31P",
        }
    }

    /// Short isotope symbol (`"1H"`, `"13C"`, `"19F"`, `"31P"`).
    #[must_use]
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::H1 => "1H",
            Self::C13 => "13C",
            Self::F19 => "19F",
            Self::P31 => "31P",
        }
    }

    /// Matches a canonical 1D NMReData tag name.
    #[must_use]
    pub fn from_tag_name(tag: &str) -> Option<Self> {
        if tag.eq_ignore_ascii_case("NMREDATA_1D_1H") {
            Some(Self::H1)
        } else if tag.eq_ignore_ascii_case("NMREDATA_1D_13C") {
            Some(Self::C13)
        } else if tag.eq_ignore_ascii_case("NMREDATA_1D_19F") {
            Some(Self::F19)
        } else if tag.eq_ignore_ascii_case("NMREDATA_1D_31P") {
            Some(Self::P31)
        } else {
            None
        }
    }

    /// Parses a BondSmith nucleus label such as `"1H"`, `"13C"`, `"13C{1H}"`, `"19F"`, `"31P"`.
    #[must_use]
    pub fn from_nucleus_label(label: &str) -> Option<Self> {
        let upper = label.trim().to_ascii_uppercase();
        if upper == "1H" || upper.starts_with("1H{") {
            Some(Self::H1)
        } else if upper == "13C" || upper.starts_with("13C{") {
            Some(Self::C13)
        } else if upper == "19F" || upper.starts_with("19F{") {
            Some(Self::F19)
        } else if upper == "31P" || upper.starts_with("31P{") {
            Some(Self::P31)
        } else {
            None
        }
    }
}

/// Supported 2D NMR experiment types with canonical NMReData v2.0 tags.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum NmreDataExperiment2D {
    /// Homonuclear scalar correlation: COSY (`>  <NMREDATA_2D_1H_NJ_1H>`).
    Cosy,
    /// One-bond heteronuclear correlation: HSQC / HMQC (`>  <NMREDATA_2D_13C_1J_1H>`).
    Hsqc,
    /// Long-range heteronuclear correlation: HMBC (`>  <NMREDATA_2D_13C_NJ_1H>`).
    Hmbc,
    /// Dipolar through-space correlation: NOESY / ROESY (`>  <NMREDATA_2D_1H_D_1H>`).
    Noesy,
}

impl NmreDataExperiment2D {
    /// Canonical NMReData v2.0 SDF tag name (without angle brackets).
    #[must_use]
    pub const fn tag_name(self) -> &'static str {
        match self {
            Self::Cosy => "NMREDATA_2D_1H_NJ_1H",
            Self::Hsqc => "NMREDATA_2D_13C_1J_1H",
            Self::Hmbc => "NMREDATA_2D_13C_NJ_1H",
            Self::Noesy => "NMREDATA_2D_1H_D_1H",
        }
    }

    /// Canonical NMReData `CorType=` header value (`"COSY"`, `"HSQC"`, `"HMBC"`, or `"NOESY"`).
    #[must_use]
    pub const fn cor_type(self) -> &'static str {
        match self {
            Self::Cosy => "COSY",
            Self::Hsqc => "HSQC",
            Self::Hmbc => "HMBC",
            Self::Noesy => "NOESY",
        }
    }

    /// Returns `true` for legacy swapped-axis heteronuclear tags where `1H` (F2) precedes `13C` (F1).
    #[must_use]
    pub fn is_legacy_f2_first_tag(tag: &str) -> bool {
        tag.eq_ignore_ascii_case("NMREDATA_2D_1H_1J_13C")
            || tag.eq_ignore_ascii_case("NMREDATA_2D_1H_NJ_13C")
    }

    /// Matches a canonical 2D NMReData tag name (also accepting legacy swapped-axis aliases).
    #[must_use]
    pub fn from_tag_name(tag: &str) -> Option<Self> {
        if tag.eq_ignore_ascii_case("NMREDATA_2D_1H_NJ_1H") {
            Some(Self::Cosy)
        } else if tag.eq_ignore_ascii_case("NMREDATA_2D_13C_1J_1H")
            || tag.eq_ignore_ascii_case("NMREDATA_2D_1H_1J_13C")
        {
            Some(Self::Hsqc)
        } else if tag.eq_ignore_ascii_case("NMREDATA_2D_13C_NJ_1H")
            || tag.eq_ignore_ascii_case("NMREDATA_2D_1H_NJ_13C")
        {
            Some(Self::Hmbc)
        } else if tag.eq_ignore_ascii_case("NMREDATA_2D_1H_D_1H") {
            Some(Self::Noesy)
        } else {
            None
        }
    }
}

/// Atom-to-chemical-shift assignment line in `>  <NMREDATA_ASSIGNMENT>`.
///
/// Format: `label, shift_ppm, atom_idx_1based[, atom_idx_2, ...][, Comment=...]`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataAssignment {
    /// Unique signal label referenced by 1D and 2D tags (e.g., `"H2"`, `"C4"`, `"Me"`).
    pub label: String,
    /// Chemical shift in ppm.
    pub shift_ppm: f64,
    /// One or more 1-based CTfile atom indices assigned to this shift.
    pub atom_indices_1based: Vec<usize>,
    /// Optional human-readable comment.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub comment: Option<String>,
}

/// Scalar coupling constant entry (`J=8.4` or `J=8.4(H3)`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataCoupling {
    /// Coupling constant in Hz (must be finite and non-negative).
    pub j_hz: f64,
    /// Optional coupling partner assignment label (e.g., `"H3"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub partner_label: Option<String>,
}

/// Explicit spin-spin scalar coupling entry in `>  <NMREDATA_J>`.
///
/// Format: `label_a, label_b, j_hz[, Comment=...]\`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataJCoupling {
    /// First spin/assignment label (e.g., `"H2"`).
    pub label_a: String,
    /// Second spin/assignment label (e.g., `"H3"`).
    pub label_b: String,
    /// Scalar coupling constant in Hz (finite; signed values allowed for geminal couplings).
    pub j_hz: f64,
    /// Optional human-readable comment (e.g., `"3J ortho"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub comment: Option<String>,
}

/// Single peak or multiplet entry in a 1D NMReData block.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataPeak1D {
    /// Chemical shift center in ppm.
    pub shift_ppm: f64,
    /// Optional `(high_ppm, low_ppm)` multiplet bounds (e.g., `7.38-7.27`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shift_range_ppm: Option<(f64, f64)>,
    /// Signal label (`L=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    /// Multiplicity (`S=s`, `S=d`, `S=dd`, `S=t`, `S=q`, `S=m`, `S=br s`, etc.).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub multiplicity: Option<String>,
    /// Coupling constants in Hz (`J=...`).
    #[serde(default)]
    pub couplings_hz: Vec<NmreDataCoupling>,
    /// Integral / number of nuclei (`N=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub integral: Option<f64>,
    /// Optional relative intensity (`I=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub intensity: Option<f64>,
}

/// 1D NMR spectrum block (`NMREDATA_1D_1H`, `13C`, `19F`, or `31P`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataSpectrum1D {
    pub nucleus: NmreDataNucleus,
    /// Spectrometer Larmor frequency in MHz (`Larmor=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub larmor_mhz: Option<f64>,
    /// Optional pulse program identifier (`Pulseprogram=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulse_program: Option<String>,
    /// Optional raw spectrum file/archive reference (`Spectrum_Location=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum_location: Option<String>,
    /// Peak / multiplet list.
    #[serde(default)]
    pub peaks: Vec<NmreDataPeak1D>,
}

/// Single 2D cross-peak correlation entry (serialized in tag axis order `shift_f1/shift_f2, L=label_f1/label_f2, ...`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataCorrelation2D {
    /// Direct dimension (F2) chemical shift in ppm.
    pub shift_f2_ppm: f64,
    /// Indirect dimension (F1) chemical shift in ppm.
    pub shift_f1_ppm: f64,
    /// Optional F2 assignment label.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label_f2: Option<String>,
    /// Optional F1 assignment label.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label_f1: Option<String>,
    /// Optional signed intensity (`I=...`, e.g., negative for multiplicity-edited HSQC CH2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub intensity: Option<f64>,
    /// Optional annotation (`Comment=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub comment: Option<String>,
}

/// 2D NMR correlation block (COSY, HSQC, HMBC, or NOESY).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataSpectrum2D {
    pub experiment: NmreDataExperiment2D,
    /// Direct dimension (F2) Larmor frequency in MHz (`Larmor=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub larmor_f2_mhz: Option<f64>,
    /// Optional indirect dimension (F1) Larmor frequency in MHz (`Larmor_F1=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub larmor_f1_mhz: Option<f64>,
    /// Optional pulse program identifier (`Pulseprogram=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulse_program: Option<String>,
    /// Optional raw spectrum reference (`Spectrum_Location=...`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum_location: Option<String>,
    /// 2D cross-peak correlations.
    #[serde(default)]
    pub correlations: Vec<NmreDataCorrelation2D>,
}

/// Complete FAIR NMReData v2.0 record uniting molecular structure, metadata, assignments,
/// spin-spin couplings, and 1D/2D NMR spectroscopic tables.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmreDataRecord {
    /// Compound title (written to the CTfile title line).
    #[serde(default)]
    pub title: String,
    /// Canonical chemical structure.
    pub structure: SceneGraph,
    /// CTfile format version preference (`Auto`, `V2000`, or `V3000`).
    #[serde(default)]
    pub ctfile_version: CtfileVersion,
    /// NMReData version string (defaults to `"2.0"`).
    #[serde(default = "default_nmredata_version")]
    pub version: String,
    /// NMReData level (`0` or `1`).
    #[serde(default)]
    pub level: NmreDataLevel,
    /// Acquisition solvent (e.g., `"CDCl3"`, `"DMSO-d6"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    /// Acquisition temperature in Kelvin (e.g., `298.15`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_k: Option<f64>,
    /// Atom-to-shift assignments (`NMREDATA_ASSIGNMENT`).
    #[serde(default)]
    pub assignments: Vec<NmreDataAssignment>,
    /// 1D NMR spectra keyed by nucleus (`1H`, `13C`, `19F`, `31P`).
    #[serde(default)]
    pub spectra_1d: BTreeMap<NmreDataNucleus, NmreDataSpectrum1D>,
    /// 2D NMR spectra keyed by experiment type (`Cosy`, `Hsqc`, `Hmbc`, `Noesy`).
    #[serde(default)]
    pub spectra_2d: BTreeMap<NmreDataExperiment2D, NmreDataSpectrum2D>,
    /// Explicit spin-spin coupling table (`NMREDATA_J`).
    #[serde(default)]
    pub j_couplings: Vec<NmreDataJCoupling>,
    /// Canonical SMILES string (`NMREDATA_SMILES`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    /// Molecular formula string (`NMREDATA_FORMULA`, e.g., `"C13H12O"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    /// Provenance identifier (`NMREDATA_ID`). When `None`, export automatically computes
    /// a deterministic `SHA256=<64-hex>` digest over the canonical record payload.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub provenance_id: Option<String>,
    /// Optional additional sanitized SDF properties preserved across round-trips.
    #[serde(default)]
    pub extra_tags: BTreeMap<String, String>,
}

fn default_nmredata_version() -> String {
    NMREDATA_VERSION.to_owned()
}

impl NmreDataRecord {
    /// Creates a minimal NMReData v2.0 record for `structure` at `298.15 K`.
    #[must_use]
    pub fn new(title: impl Into<String>, structure: SceneGraph) -> Self {
        Self {
            title: title.into(),
            structure,
            ctfile_version: CtfileVersion::Auto,
            version: NMREDATA_VERSION.to_owned(),
            level: NmreDataLevel::Level0,
            solvent: None,
            temperature_k: Some(298.15),
            assignments: Vec::new(),
            spectra_1d: BTreeMap::new(),
            spectra_2d: BTreeMap::new(),
            j_couplings: Vec::new(),
            smiles: None,
            formula: None,
            provenance_id: None,
            extra_tags: BTreeMap::new(),
        }
    }

    /// Builds an [`NmreDataRecord`] from a BondSmith [`Compound`].
    ///
    /// Converts 1D spectra (`1H`, `13C`, `19F`, `31P`) and atom assignments that resolve to
    /// atoms in `compound.structure`.
    pub fn from_compound(compound: &Compound) -> Result<Self, NmreDataError> {
        let title = compound
            .meta
            .name
            .clone()
            .unwrap_or_else(|| compound.meta.display_label.clone());
        let mut record = Self::new(title, compound.structure.clone());
        record.smiles = compound.meta.smiles.clone();
        record.formula = compound.meta.formula.clone();
        for (raw_k, raw_v) in &compound.meta.properties {
            if let Ok(clean_k) = validate_tag_key(raw_k)
                && !clean_k.eq_ignore_ascii_case("NAME")
                && !is_managed_nmredata_tag(&clean_k)
            {
                let mut clean_lines = Vec::new();
                let mut all_valid = true;
                for line in raw_v.split(['\n', '\r']) {
                    if line.trim().is_empty() {
                        continue;
                    }
                    match sanitize_sdf_tag_value(&clean_k, line) {
                        Ok(cl) if !cl.is_empty() => clean_lines.push(cl),
                        Ok(_) => {}
                        Err(_) => {
                            all_valid = false;
                            break;
                        }
                    }
                }
                if all_valid && !clean_lines.is_empty() {
                    record.extra_tags.insert(clean_k, clean_lines.join("\n"));
                }
            }
        }

        // Compute 1-based CTfile atom indices using the exact superatom-expansion slot walk
        // performed by `export::Ctab::build` so `NMREDATA_ASSIGNMENT` indices remain accurate
        // after superatoms expand in exported V2000/V3000 connection tables.
        let superatoms = superatoms_by_atom(&compound.structure);
        let mut atom_index_1based: BTreeMap<AtomId, usize> = BTreeMap::new();
        let mut sub_atom_index_1based: BTreeMap<(SuperatomId, AtomId), usize> = BTreeMap::new();
        let mut next_slot_1based: usize = 1;
        for atom in &compound.structure.atoms {
            if let Some(sup) = superatoms.get(&atom.id) {
                let sub = &sup.internal_subgraph;
                for inner in &sub.atoms {
                    let slot = next_slot_1based;
                    next_slot_1based += 1;
                    if inner.id == sub.internal_attachment_atom {
                        atom_index_1based.insert(atom.id, slot);
                    }
                    sub_atom_index_1based.insert((sup.id, inner.id), slot);
                }
            } else {
                atom_index_1based.insert(atom.id, next_slot_1based);
                next_slot_1based += 1;
            }
        }

        let mut has_raw_ref = false;
        let mut multiplet_lookup: BTreeMap<(String, String), (f64, Option<String>)> =
            BTreeMap::new();

        for (sid, spec) in &compound.spectra {
            if record.solvent.is_none()
                && let Some(ref solv) = spec.meta.solvent
                && !solv.trim().is_empty()
            {
                record.solvent = Some(solv.clone());
            }
            let sanitized_location = spec
                .meta
                .raw_ref
                .as_deref()
                .and_then(sanitize_spectrum_location_from_raw_ref);
            if sanitized_location.is_some() || !spec.meta.raw_sha256.is_empty() {
                has_raw_ref = true;
            }
            let Some(nucleus) = NmreDataNucleus::from_nucleus_label(&spec.meta.nucleus) else {
                continue;
            };
            let mut peaks = Vec::with_capacity(spec.multiplets.len());
            for (idx, m) in spec.multiplets.iter().enumerate() {
                let label = m
                    .label
                    .clone()
                    .or_else(|| Some(format!("{}_{}", nucleus.symbol(), idx + 1)));
                multiplet_lookup.insert(
                    (sid.clone(), m.id.to_string()),
                    (m.ppm_center, label.clone()),
                );
                let range = if m.multiplicity.eq_ignore_ascii_case("m")
                    && (m.ppm_high - m.ppm_low).abs() > 1e-6
                {
                    Some((m.ppm_high.max(m.ppm_low), m.ppm_high.min(m.ppm_low)))
                } else {
                    None
                };
                let couplings_hz = m
                    .j_hz
                    .iter()
                    .copied()
                    .filter(|v| v.is_finite() && *v >= 0.0)
                    .map(|j_hz| NmreDataCoupling {
                        j_hz,
                        partner_label: None,
                    })
                    .collect();
                peaks.push(NmreDataPeak1D {
                    shift_ppm: m.ppm_center,
                    shift_range_ppm: range,
                    label,
                    multiplicity: (!m.multiplicity.trim().is_empty())
                        .then(|| m.multiplicity.clone()),
                    couplings_hz,
                    integral: m.n_h,
                    intensity: None,
                });
            }
            record.spectra_1d.insert(
                nucleus,
                NmreDataSpectrum1D {
                    nucleus,
                    larmor_mhz: (spec.meta.spectrometer_mhz.is_finite()
                        && spec.meta.spectrometer_mhz > 0.0)
                        .then_some(spec.meta.spectrometer_mhz),
                    pulse_program: spec.meta.pulse_program.clone(),
                    spectrum_location: sanitized_location,
                    peaks,
                },
            );
        }

        if has_raw_ref {
            record.level = NmreDataLevel::Level1;
        }

        for (i, link) in compound.assignments.iter().enumerate() {
            let mut indices: Vec<usize> = Vec::new();
            for target in &link.targets {
                let resolved = match target {
                    ChemTargetId::HeavyAtom { atom_id } => atom_index_1based.get(atom_id).copied(),
                    ChemTargetId::AttachedHydrogens { parent, .. } => {
                        atom_index_1based.get(parent).copied()
                    }
                    ChemTargetId::SuperatomSubAtom { sup_id, internal } => {
                        sub_atom_index_1based.get(&(*sup_id, *internal)).copied()
                    }
                };
                if let Some(idx_1based) = resolved
                    && !indices.contains(&idx_1based)
                {
                    indices.push(idx_1based);
                }
            }
            if indices.is_empty() {
                continue;
            }
            let (shift_ppm, label) = match &link.spectral_target {
                SpectralTargetId::Multiplet { multiplet_id }
                    if let Some((ppm, lbl)) =
                        multiplet_lookup.get(&(link.spectrum_id.clone(), multiplet_id.clone())) =>
                {
                    (*ppm, lbl.clone().unwrap_or_else(|| format!("A{}", i + 1)))
                }
                _ => continue,
            };
            record.assignments.push(NmreDataAssignment {
                label,
                shift_ppm,
                atom_indices_1based: indices,
                comment: None,
            });
        }

        Ok(record)
    }
}

/// Sanitizes a `SpectrumMeta::raw_ref` path for FAIR NMReData `Spectrum_Location=` export.
///
/// Never leaks absolute local paths (`/Users/...`, `C:\Users\...`, `\\server\...`, `~/...`,
/// `file://...`) or parent-traversal segments (`..`), and normalizes/strips Windows backslashes
/// so NMReData line-terminator validation (`\`) never fails on Windows-originating studies.
fn sanitize_spectrum_location_from_raw_ref(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return None;
    }

    let bytes = trimmed.as_bytes();
    let has_drive_prefix = bytes.len() >= 2 && bytes[0].is_ascii_alphabetic() && bytes[1] == b':';
    let is_file_uri = bytes
        .get(..5)
        .is_some_and(|p| p.eq_ignore_ascii_case(b"file:"));
    let is_home_path = trimmed.starts_with("~/") || trimmed.starts_with("~\\") || trimmed == "~";
    let is_abs_or_unsafe = trimmed.starts_with('/')
        || trimmed.starts_with('\\')
        || has_drive_prefix
        || is_file_uri
        || is_home_path
        || trimmed.split(['/', '\\']).any(|seg| seg == "..");

    let candidate = if is_abs_or_unsafe {
        // Directory-only absolute paths (ending in separator) have no safe filename to retain.
        if trimmed.ends_with('/') || trimmed.ends_with('\\') {
            return None;
        }
        let leaf = trimmed
            .rsplit(['/', '\\'])
            .next()
            .unwrap_or("")
            .replace('\\', "");
        let leaf = leaf.trim();
        if leaf.is_empty() || leaf == "." || leaf == ".." || leaf.contains(':') {
            return None;
        }
        leaf.to_owned()
    } else {
        // Relative in-package reference (e.g. `raw/10/fid` or `raw\10\fid`): normalize `\` to `/`.
        let normalized: Vec<&str> = trimmed
            .split(['/', '\\'])
            .filter(|seg| !seg.is_empty() && *seg != ".")
            .collect();
        if normalized.is_empty() {
            return None;
        }
        normalized.join("/").replace('\\', "")
    };

    let clean = sanitize_sdf_tag_value("Spectrum_Location", &candidate).ok()?;
    let clean = clean.replace('\\', "");
    (!clean.is_empty()).then_some(clean)
}

// =================================================================================================
// Sanitization & SDF delimiter injection defense
// =================================================================================================

/// Validates and sanitizes a single-line SDF tag value, rejecting SDF delimiter injection
/// (`$$$$`, `>  <`, `> <`, `M  END`, newlines, and control characters).
pub fn sanitize_sdf_tag_value(field: &str, value: &str) -> Result<String, NmreDataError> {
    if value.contains('\0') {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: "NUL byte is forbidden in SDF fields".to_owned(),
        });
    }
    if value.contains(['\n', '\r']) {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: "newline characters are forbidden in single-line SDF fields".to_owned(),
        });
    }
    if value.chars().any(|c| c.is_control()) {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: "ASCII/Unicode control characters are forbidden in SDF fields".to_owned(),
        });
    }
    reject_sdf_delimiters(field, value)?;
    Ok(value.trim().to_owned())
}

/// Validates a structured NMReData token (such as an assignment label or multiplicity) against
/// both SDF delimiter injection and NMReData structural field separators.
fn validate_structured_token(
    field: &str,
    value: &str,
    forbid_slash: bool,
) -> Result<String, NmreDataError> {
    let clean = sanitize_sdf_tag_value(field, value)?;
    if clean.is_empty() {
        return Err(NmreDataError::InvalidField {
            field: field.to_owned(),
            detail: "must not be empty".to_owned(),
        });
    }
    if clean.contains([',', '\\', '=']) {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: format!(
                "token `{clean}` must not contain NMReData delimiters (`,`, `\\`, or `=`)"
            ),
        });
    }
    if forbid_slash && clean.contains('/') {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: format!("label `{clean}` must not contain 2D separator `/`"),
        });
    }
    Ok(clean)
}

fn validate_tag_key(key: &str) -> Result<String, NmreDataError> {
    let trimmed = key.trim();
    if trimmed.is_empty() {
        return Err(NmreDataError::SdfInjection {
            field: "tag_key".to_owned(),
            detail: "SDF tag name must not be empty".to_owned(),
        });
    }
    if !trimmed
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.'))
    {
        return Err(NmreDataError::SdfInjection {
            field: format!("tag_key:{trimmed}"),
            detail: "SDF tag name may only contain ASCII alphanumerics, `_`, `-`, and `.`"
                .to_owned(),
        });
    }
    Ok(trimmed.to_owned())
}

fn reject_sdf_delimiters(field: &str, text: &str) -> Result<(), NmreDataError> {
    if text.contains("$$$$") {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: "value contains forbidden SDF record delimiter `$$$$`".to_owned(),
        });
    }
    if has_sdf_tag_header_pattern(text) {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: "value contains forbidden SDF data header pattern `>  <...>`".to_owned(),
        });
    }
    if text.trim() == "M  END" {
        return Err(NmreDataError::SdfInjection {
            field: field.to_owned(),
            detail: "value must not equal CTfile terminator `M  END`".to_owned(),
        });
    }
    Ok(())
}

/// Detects `>  <`, `> <`, or any `>...<...>` SDF tag header injection sequence anywhere in `text`.
fn has_sdf_tag_header_pattern(text: &str) -> bool {
    if text.contains(">  <") || text.contains("> <") || text.contains("><") {
        return true;
    }
    let trimmed = text.trim_start();
    if let Some(after_gt) = trimmed.strip_prefix('>')
        && let Some((_, after_lt)) = after_gt.split_once('<')
        && after_lt.contains('>')
    {
        return true;
    }
    false
}

fn check_finite(field: &str, value: f64) -> Result<f64, NmreDataError> {
    if !value.is_finite() {
        return Err(NmreDataError::InvalidField {
            field: field.to_owned(),
            detail: "value must be finite".to_owned(),
        });
    }
    Ok(value)
}

fn format_decimal(value: f64, max_decimals: usize) -> String {
    let raw = format!("{value:.max_decimals$}");
    let normalized = if raw.starts_with('-') && raw.chars().skip(1).all(|c| c == '0' || c == '.') {
        raw.trim_start_matches('-').to_owned()
    } else {
        raw
    };
    if let Some((int_part, frac_part)) = normalized.split_once('.') {
        let trimmed = frac_part.trim_end_matches('0');
        if trimmed.is_empty() {
            int_part.to_owned()
        } else {
            format!("{int_part}.{trimmed}")
        }
    } else {
        normalized
    }
}

fn write_nmredata_tag(out: &mut String, tag: &str, lines: &[String]) -> Result<(), NmreDataError> {
    let key = validate_tag_key(tag)?;
    let _ = writeln!(out, ">  <{key}>");
    for line in lines {
        if line.contains(['\n', '\r', '\0']) {
            return Err(NmreDataError::SdfInjection {
                field: key.clone(),
                detail: "embedded line break or NUL in SDF tag line".to_owned(),
            });
        }
        reject_sdf_delimiters(&key, line)?;
        if !line.trim().is_empty() {
            out.push_str(line);
            out.push('\n');
        }
    }
    out.push('\n');
    Ok(())
}

// =================================================================================================
// Exporter
// =================================================================================================

/// Exports a single [`NmreDataRecord`] as a FAIR-compliant NMReData v2.0 `.sdf` string.
///
/// Uses [`export_mol_v2000`] / [`export_mol_v3000`] for the CTfile block, emits canonical
/// NMReData v2.0 tags, computes deterministic SHA-256 provenance for `NMREDATA_ID` when
/// `record.provenance_id` is `None`, and rejects any SDF delimiter injection (`$$$$`, `>  <`).
pub fn export_nmredata_sdf(record: &NmreDataRecord) -> Result<String, NmreDataError> {
    export_single_record(record)
}

/// Exports multiple [`NmreDataRecord`] entries as a multi-record NMReData v2.0 `.sdf` string.
pub fn export_nmredata_sdf_multi(records: &[NmreDataRecord]) -> Result<String, NmreDataError> {
    if records.is_empty() {
        return Err(NmreDataError::EmptyInput);
    }
    let mut out = String::new();
    for record in records {
        out.push_str(&export_single_record(record)?);
    }
    Ok(out)
}

/// Exports **all** compounds in a [`Study`] (ordered by `study.manifest.compound_order`, followed
/// by any remaining entries in `study.compounds`) into a single valid multi-record NMReData v2.0
/// `.sdf` document.
pub fn export_study_nmredata_sdf(study: &Study) -> Result<String, NmreDataError> {
    if study.compounds.is_empty() {
        return Err(NmreDataError::EmptyInput);
    }
    let mut visited = std::collections::BTreeSet::new();
    let mut records = Vec::with_capacity(study.compounds.len());
    for cid in &study.manifest.compound_order {
        if visited.insert(cid.as_str())
            && let Some(compound) = study.compounds.get(cid)
        {
            records.push(NmreDataRecord::from_compound(compound)?);
        }
    }
    for (cid, compound) in &study.compounds {
        if visited.insert(cid.as_str()) {
            records.push(NmreDataRecord::from_compound(compound)?);
        }
    }
    export_nmredata_sdf_multi(&records)
}

/// Verifies that every NMReData `.sdf` record in `sdf` carries a matching `SHA256=<64-hex>`
/// provenance digest in `>  <NMREDATA_ID>`.
pub fn verify_nmredata_provenance(sdf: &str) -> Result<bool, NmreDataError> {
    if sdf.len() > MAX_IMPORT_BYTES {
        return Err(NmreDataError::ResourceLimitExceeded(format!(
            "NMReData input size {} exceeds {MAX_IMPORT_BYTES} bytes",
            sdf.len()
        )));
    }
    if sdf.trim().is_empty() {
        return Err(NmreDataError::EmptyInput);
    }
    let normalized = sdf.replace("\r\n", "\n");
    let mut record_chunks: Vec<String> = Vec::new();
    let mut cur = String::new();
    for line in normalized.split('\n') {
        if line.trim() == "$$$$" {
            if !cur.trim().is_empty() {
                cur.push_str("$$$$\n");
                record_chunks.push(std::mem::take(&mut cur));
            } else {
                cur.clear();
            }
        } else {
            cur.push_str(line);
            cur.push('\n');
        }
    }
    if !cur.trim().is_empty() {
        record_chunks.push(cur);
    }
    if record_chunks.is_empty() {
        return Err(NmreDataError::EmptyInput);
    }
    for chunk in &record_chunks {
        let (canonical_without_id, embedded_id) = extract_provenance_parts(chunk)?;
        let Some(id_val) = embedded_id else {
            return Ok(false);
        };
        let Some(expected_hex) = id_val.strip_prefix("SHA256=") else {
            return Ok(false);
        };
        let actual_hex = sha256_hex(canonical_without_id.as_bytes());
        if !actual_hex.eq_ignore_ascii_case(expected_hex) {
            return Ok(false);
        }
    }
    Ok(true)
}

fn export_single_record(record: &NmreDataRecord) -> Result<String, NmreDataError> {
    // 1. Validate title and build CTfile via export_mol_v2000 / export_mol_v3000.
    let clean_title = sanitize_sdf_tag_value("title", &record.title)?;
    let header_title: String = clean_title.chars().take(MAX_CTFILE_TITLE_CHARS).collect();
    let header_title = if header_title.trim() == "M  END" {
        String::new()
    } else {
        header_title
    };

    let raw_mol = match record.ctfile_version {
        CtfileVersion::Auto => match export_mol_v2000(&record.structure) {
            Ok(mol) => mol,
            Err(ExportError::TooLargeForV2000 { .. }) => export_mol_v3000(&record.structure)?,
            Err(err) => return Err(NmreDataError::Export(err)),
        },
        CtfileVersion::V2000 => export_mol_v2000(&record.structure)?,
        CtfileVersion::V3000 => export_mol_v3000(&record.structure)?,
    };

    let exported_atom_count = count_ctfile_atoms(&raw_mol)?;

    // `export_mol_v2000` / `export_mol_v3000` emit an empty line 1; inject sanitized title there.
    let mut out = String::with_capacity(raw_mol.len() + 512);
    out.push_str(&header_title);
    out.push_str(&raw_mol);
    if !out.ends_with('\n') {
        out.push('\n');
    }

    // Preserve full title in `NAME` if it was truncated to 80 chars for the CTfile header.
    if header_title != clean_title && !clean_title.is_empty() {
        write_nmredata_tag(&mut out, "NAME", &[clean_title])?;
    }

    // 2. Canonical header tags: VERSION & LEVEL.
    let version_str = if record.version.trim().is_empty() {
        NMREDATA_VERSION.to_owned()
    } else {
        let clean_v = sanitize_sdf_tag_value("NMREDATA_VERSION", &record.version)?;
        if !clean_v.bytes().next().is_some_and(|b| b.is_ascii_digit())
            || !clean_v
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'-' | b'_'))
        {
            return Err(NmreDataError::InvalidField {
                field: "NMREDATA_VERSION".to_owned(),
                detail: format!("invalid version string `{clean_v}`"),
            });
        }
        clean_v
    };
    write_nmredata_tag(&mut out, "NMREDATA_VERSION", &[version_str])?;
    write_nmredata_tag(
        &mut out,
        "NMREDATA_LEVEL",
        &[record.level.as_u8().to_string()],
    )?;

    // 3. Solvent & Temperature.
    if let Some(ref solvent) = record.solvent {
        let clean_solvent = sanitize_sdf_tag_value("NMREDATA_SOLVENT", solvent)?;
        if !clean_solvent.is_empty() {
            write_nmredata_tag(&mut out, "NMREDATA_SOLVENT", &[clean_solvent])?;
        }
    }
    if let Some(temp_k) = record.temperature_k {
        let t = check_finite("NMREDATA_TEMPERATURE", temp_k)?;
        if t <= 0.0 {
            return Err(NmreDataError::InvalidField {
                field: "NMREDATA_TEMPERATURE".to_owned(),
                detail: format!("temperature {t} K must be > 0"),
            });
        }
        write_nmredata_tag(&mut out, "NMREDATA_TEMPERATURE", &[format!("{t:.2}")])?;
    }

    // 4. Assignments: `label, shift_ppm, atom_idx_1based, ...`
    if !record.assignments.is_empty() {
        let mut lines = Vec::with_capacity(record.assignments.len());
        for (i, asgn) in record.assignments.iter().enumerate() {
            let label = validate_structured_token(
                &format!("NMREDATA_ASSIGNMENT[{i}].label"),
                &asgn.label,
                true,
            )?;
            let shift = check_finite(&format!("NMREDATA_ASSIGNMENT[{i}].shift_ppm"), asgn.shift_ppm)?;
            if asgn.atom_indices_1based.is_empty() {
                return Err(NmreDataError::InvalidField {
                    field: format!("NMREDATA_ASSIGNMENT[{i}].atom_indices_1based"),
                    detail: "assignment must reference at least one 1-based atom index".to_owned(),
                });
            }
            let mut line = format!("{label}, {}", format_decimal(shift, 4));
            for &atom_idx in &asgn.atom_indices_1based {
                if atom_idx == 0 || atom_idx > exported_atom_count {
                    return Err(NmreDataError::InvalidField {
                        field: format!("NMREDATA_ASSIGNMENT[{i}].atom_indices_1based"),
                        detail: format!(
                            "atom index {atom_idx} out of range 1..={exported_atom_count}"
                        ),
                    });
                }
                let _ = write!(line, ", {atom_idx}");
            }
            if let Some(ref comment) = asgn.comment {
                let clean_comment = sanitize_sdf_tag_value(
                    &format!("NMREDATA_ASSIGNMENT[{i}].comment"),
                    comment,
                )?;
                if clean_comment.contains('\\') {
                    return Err(NmreDataError::SdfInjection {
                        field: format!("NMREDATA_ASSIGNMENT[{i}].comment"),
                        detail: "comment must not contain NMReData terminator `\\`".to_owned(),
                    });
                }
                if !clean_comment.is_empty() {
                    let _ = write!(line, ", Comment={clean_comment}");
                }
            }
            line.push('\\');
            lines.push(line);
        }
        write_nmredata_tag(&mut out, "NMREDATA_ASSIGNMENT", &lines)?;
    }

    // 5. 1D NMR spectra (`1H`, `13C`, `19F`, `31P`).
    for (&nucleus, spec) in &record.spectra_1d {
        if spec.nucleus != nucleus {
            return Err(NmreDataError::InvalidField {
                field: nucleus.tag_name().to_owned(),
                detail: format!(
                    "map key {:?} does not match spectrum nucleus {:?}",
                    nucleus, spec.nucleus
                ),
            });
        }
        let lines = format_spectrum_1d_lines(spec)?;
        if !lines.is_empty() {
            write_nmredata_tag(&mut out, nucleus.tag_name(), &lines)?;
        }
    }

    // 6. 2D NMR spectra (`COSY`, `HSQC`, `HMBC`, `NOESY`).
    for (&exp, spec) in &record.spectra_2d {
        if spec.experiment != exp {
            return Err(NmreDataError::InvalidField {
                field: exp.tag_name().to_owned(),
                detail: format!(
                    "map key {:?} does not match spectrum experiment {:?}",
                    exp, spec.experiment
                ),
            });
        }
        let lines = format_spectrum_2d_lines(spec)?;
        if !lines.is_empty() {
            write_nmredata_tag(&mut out, exp.tag_name(), &lines)?;
        }
    }

    // 7. Explicit spin-spin couplings (`NMREDATA_J`).
    if !record.j_couplings.is_empty() {
        let mut j_lines = Vec::with_capacity(record.j_couplings.len());
        for (i, jc) in record.j_couplings.iter().enumerate() {
            let label_a = validate_structured_token(
                &format!("NMREDATA_J[{i}].label_a"),
                &jc.label_a,
                true,
            )?;
            let label_b = validate_structured_token(
                &format!("NMREDATA_J[{i}].label_b"),
                &jc.label_b,
                true,
            )?;
            let j_hz = check_finite(&format!("NMREDATA_J[{i}].j_hz"), jc.j_hz)?;
            let mut line = format!("{label_a}, {label_b}, {}", format_decimal(j_hz, 4));
            if let Some(ref comment) = jc.comment {
                let clean_c =
                    sanitize_sdf_tag_value(&format!("NMREDATA_J[{i}].comment"), comment)?;
                if clean_c.contains('\\') {
                    return Err(NmreDataError::SdfInjection {
                        field: format!("NMREDATA_J[{i}].comment"),
                        detail: "comment must not contain NMReData terminator `\\`".to_owned(),
                    });
                }
                if !clean_c.is_empty() {
                    let _ = write!(line, ", Comment={clean_c}");
                }
            }
            line.push('\\');
            j_lines.push(line);
        }
        write_nmredata_tag(&mut out, "NMREDATA_J", &j_lines)?;
    }

    // 8. SMILES & Molecular Formula.
    if let Some(ref smiles) = record.smiles {
        let clean_smiles = sanitize_sdf_tag_value("NMREDATA_SMILES", smiles)?;
        if !clean_smiles.is_empty() {
            write_nmredata_tag(&mut out, "NMREDATA_SMILES", &[clean_smiles])?;
        }
    }
    if let Some(ref formula) = record.formula {
        let clean_formula = sanitize_sdf_tag_value("NMREDATA_FORMULA", formula)?;
        if !clean_formula.is_empty() {
            write_nmredata_tag(&mut out, "NMREDATA_FORMULA", &[clean_formula])?;
        }
    }

    // 9. Additional sanitized tags (excluding reserved NMReData tags to prevent duplicate headers).
    for (key, value) in &record.extra_tags {
        let clean_key = validate_tag_key(key)?;
        if is_managed_nmredata_tag(&clean_key) {
            return Err(NmreDataError::InvalidField {
                field: format!("extra_tags.{clean_key}"),
                detail: "reserved NMReData tag must be set via its structured field".to_owned(),
            });
        }
        let mut val_lines = Vec::new();
        for raw_line in value.split(['\n', '\r']) {
            if raw_line.trim().is_empty() {
                continue;
            }
            val_lines.push(sanitize_sdf_tag_value(&clean_key, raw_line)?);
        }
        if !val_lines.is_empty() {
            write_nmredata_tag(&mut out, &clean_key, &val_lines)?;
        }
    }

    // 9. Provenance ID (`NMREDATA_ID`): deterministic SHA-256 over canonical payload unless explicit.
    let provenance_val = match &record.provenance_id {
        Some(custom) => {
            let clean = sanitize_sdf_tag_value("NMREDATA_ID", custom)?;
            if clean.is_empty() {
                format!("SHA256={}", sha256_hex(out.as_bytes()))
            } else {
                clean
            }
        }
        None => format!("SHA256={}", sha256_hex(out.as_bytes())),
    };
    write_nmredata_tag(&mut out, "NMREDATA_ID", &[provenance_val])?;

    out.push_str("$$$$\n");
    Ok(out)
}

fn format_spectrum_1d_lines(spec: &NmreDataSpectrum1D) -> Result<Vec<String>, NmreDataError> {
    let tag = spec.nucleus.tag_name();
    let mut lines = Vec::new();
    if let Some(larmor) = spec.larmor_mhz {
        let f = check_finite(&format!("{tag}.larmor_mhz"), larmor)?;
        if f <= 0.0 {
            return Err(NmreDataError::InvalidField {
                field: format!("{tag}.larmor_mhz"),
                detail: format!("Larmor frequency {f} MHz must be > 0"),
            });
        }
        lines.push(format!("Larmor={}\\", format_decimal(f, 4)));
    }
    if let Some(ref pp) = spec.pulse_program {
        let clean_pp = validate_structured_token(&format!("{tag}.pulse_program"), pp, false)?;
        lines.push(format!("Pulseprogram={clean_pp}\\"));
    }
    if let Some(ref loc) = spec.spectrum_location {
        let clean_loc = sanitize_sdf_tag_value(&format!("{tag}.spectrum_location"), loc)?;
        if clean_loc.contains('\\') {
            return Err(NmreDataError::SdfInjection {
                field: format!("{tag}.spectrum_location"),
                detail: "spectrum_location must not contain `\\`".to_owned(),
            });
        }
        if !clean_loc.is_empty() {
            lines.push(format!("Spectrum_Location={clean_loc}\\"));
        }
    }

    for (i, peak) in spec.peaks.iter().enumerate() {
        let shift = check_finite(&format!("{tag}.peaks[{i}].shift_ppm"), peak.shift_ppm)?;
        let mut line = if let Some((hi, lo)) = peak.shift_range_ppm {
            let hi = check_finite(&format!("{tag}.peaks[{i}].shift_range_ppm.0"), hi)?;
            let lo = check_finite(&format!("{tag}.peaks[{i}].shift_range_ppm.1"), lo)?;
            let (high, low) = if hi >= lo { (hi, lo) } else { (lo, hi) };
            format!("{}-{}", format_decimal(high, 4), format_decimal(low, 4))
        } else {
            format_decimal(shift, 4)
        };

        if let Some(ref lbl) = peak.label {
            let clean_lbl =
                validate_structured_token(&format!("{tag}.peaks[{i}].label"), lbl, true)?;
            let _ = write!(line, ", L={clean_lbl}");
        }
        if let Some(ref mult) = peak.multiplicity {
            let clean_mult = validate_structured_token(
                &format!("{tag}.peaks[{i}].multiplicity"),
                mult,
                false,
            )?;
            let _ = write!(line, ", S={clean_mult}");
        }
        if !peak.couplings_hz.is_empty() {
            let mut j_parts = Vec::with_capacity(peak.couplings_hz.len());
            for (k, c) in peak.couplings_hz.iter().enumerate() {
                let j = check_finite(&format!("{tag}.peaks[{i}].couplings_hz[{k}].j_hz"), c.j_hz)?;
                if j < 0.0 {
                    return Err(NmreDataError::InvalidField {
                        field: format!("{tag}.peaks[{i}].couplings_hz[{k}].j_hz"),
                        detail: format!("J coupling {j} Hz must be >= 0"),
                    });
                }
                if let Some(ref partner) = c.partner_label {
                    let clean_p = validate_structured_token(
                        &format!("{tag}.peaks[{i}].couplings_hz[{k}].partner_label"),
                        partner,
                        true,
                    )?;
                    if clean_p.contains(['(', ')']) {
                        return Err(NmreDataError::SdfInjection {
                            field: format!("{tag}.peaks[{i}].couplings_hz[{k}].partner_label"),
                            detail: "partner label must not contain parentheses".to_owned(),
                        });
                    }
                    j_parts.push(format!("{}({clean_p})", format_decimal(j, 2)));
                } else {
                    j_parts.push(format_decimal(j, 2));
                }
            }
            let _ = write!(line, ", J={}", j_parts.join(", "));
        }
        if let Some(n) = peak.integral {
            let n = check_finite(&format!("{tag}.peaks[{i}].integral"), n)?;
            if n < 0.0 {
                return Err(NmreDataError::InvalidField {
                    field: format!("{tag}.peaks[{i}].integral"),
                    detail: format!("integral {n} must be >= 0"),
                });
            }
            let _ = write!(line, ", N={}", format_decimal(n, 2));
        }
        if let Some(intensity) = peak.intensity {
            let inten = check_finite(&format!("{tag}.peaks[{i}].intensity"), intensity)?;
            let _ = write!(line, ", I={}", format_decimal(inten, 4));
        }
        line.push('\\');
        lines.push(line);
    }

    Ok(lines)
}

fn format_spectrum_2d_lines(spec: &NmreDataSpectrum2D) -> Result<Vec<String>, NmreDataError> {
    let tag = spec.experiment.tag_name();
    if spec.correlations.is_empty()
        && spec.larmor_f2_mhz.is_none()
        && spec.larmor_f1_mhz.is_none()
        && spec.pulse_program.is_none()
        && spec.spectrum_location.is_none()
    {
        return Ok(Vec::new());
    }
    let mut lines = Vec::new();
    lines.push(format!("CorType={}\\", spec.experiment.cor_type()));
    if let Some(f2) = spec.larmor_f2_mhz {
        let f = check_finite(&format!("{tag}.larmor_f2_mhz"), f2)?;
        if f <= 0.0 {
            return Err(NmreDataError::InvalidField {
                field: format!("{tag}.larmor_f2_mhz"),
                detail: format!("F2 Larmor frequency {f} MHz must be > 0"),
            });
        }
        lines.push(format!("Larmor={}\\", format_decimal(f, 4)));
    }
    if let Some(f1) = spec.larmor_f1_mhz {
        let f = check_finite(&format!("{tag}.larmor_f1_mhz"), f1)?;
        if f <= 0.0 {
            return Err(NmreDataError::InvalidField {
                field: format!("{tag}.larmor_f1_mhz"),
                detail: format!("F1 Larmor frequency {f} MHz must be > 0"),
            });
        }
        lines.push(format!("Larmor_F1={}\\", format_decimal(f, 4)));
    }
    if let Some(ref pp) = spec.pulse_program {
        let clean_pp = validate_structured_token(&format!("{tag}.pulse_program"), pp, false)?;
        lines.push(format!("Pulseprogram={clean_pp}\\"));
    }
    if let Some(ref loc) = spec.spectrum_location {
        let clean_loc = sanitize_sdf_tag_value(&format!("{tag}.spectrum_location"), loc)?;
        if clean_loc.contains('\\') {
            return Err(NmreDataError::SdfInjection {
                field: format!("{tag}.spectrum_location"),
                detail: "spectrum_location must not contain `\\`".to_owned(),
            });
        }
        if !clean_loc.is_empty() {
            lines.push(format!("Spectrum_Location={clean_loc}\\"));
        }
    }

    // Per NMReData v2.0 (Pupier et al., 2018), every `NMREDATA_2D_<F1>_<mix>_<F2>` tag
    // serializes coordinates and labels in tag order `F1/F2` (e.g. `13C/1H` for HSQC/HMBC).
    for (i, corr) in spec.correlations.iter().enumerate() {
        let s1 = check_finite(
            &format!("{tag}.correlations[{i}].shift_f1_ppm"),
            corr.shift_f1_ppm,
        )?;
        let s2 = check_finite(
            &format!("{tag}.correlations[{i}].shift_f2_ppm"),
            corr.shift_f2_ppm,
        )?;
        let mut line = format!("{}/{}", format_decimal(s1, 4), format_decimal(s2, 4));
        if corr.label_f1.is_some() || corr.label_f2.is_some() {
            let l1 = match &corr.label_f1 {
                Some(s) => validate_structured_token(
                    &format!("{tag}.correlations[{i}].label_f1"),
                    s,
                    true,
                )?,
                None => String::new(),
            };
            let l2 = match &corr.label_f2 {
                Some(s) => validate_structured_token(
                    &format!("{tag}.correlations[{i}].label_f2"),
                    s,
                    true,
                )?,
                None => String::new(),
            };
            let _ = write!(line, ", L={l1}/{l2}");
        }
        if let Some(intensity) = corr.intensity {
            let inten = check_finite(&format!("{tag}.correlations[{i}].intensity"), intensity)?;
            let _ = write!(line, ", I={}", format_decimal(inten, 4));
        }
        if let Some(ref comment) = corr.comment {
            let clean_c = sanitize_sdf_tag_value(
                &format!("{tag}.correlations[{i}].comment"),
                comment,
            )?;
            if clean_c.contains('\\') {
                return Err(NmreDataError::SdfInjection {
                    field: format!("{tag}.correlations[{i}].comment"),
                    detail: "comment must not contain `\\`".to_owned(),
                });
            }
            if !clean_c.is_empty() {
                let _ = write!(line, ", Comment={clean_c}");
            }
        }
        line.push('\\');
        lines.push(line);
    }

    Ok(lines)
}

fn is_managed_nmredata_tag(tag: &str) -> bool {
    tag.eq_ignore_ascii_case("NMREDATA_VERSION")
        || tag.eq_ignore_ascii_case("NMREDATA_LEVEL")
        || tag.eq_ignore_ascii_case("NMREDATA_SOLVENT")
        || tag.eq_ignore_ascii_case("NMREDATA_TEMPERATURE")
        || tag.eq_ignore_ascii_case("NMREDATA_ASSIGNMENT")
        || tag.eq_ignore_ascii_case("NMREDATA_J")
        || tag.eq_ignore_ascii_case("NMREDATA_SMILES")
        || tag.eq_ignore_ascii_case("NMREDATA_FORMULA")
        || tag.eq_ignore_ascii_case("NMREDATA_ID")
        || NmreDataNucleus::from_tag_name(tag).is_some()
        || NmreDataExperiment2D::from_tag_name(tag).is_some()
}

fn count_ctfile_atoms(molblock: &str) -> Result<usize, NmreDataError> {
    let lines: Vec<&str> = molblock
        .split('\n')
        .map(|l| l.strip_suffix('\r').unwrap_or(l))
        .collect();
    if lines.len() < 4 {
        return Err(NmreDataError::ParseError(
            "exported CTfile missing counts line".to_owned(),
        ));
    }
    if lines[3].contains("V3000") {
        for line in &lines[4..] {
            if let Some(rest) = line.trim().strip_prefix("M  V30 COUNTS")
                && let Some(first) = rest.split_whitespace().next()
                && let Ok(n) = first.parse::<usize>()
            {
                return Ok(n);
            }
        }
        return Err(NmreDataError::ParseError(
            "exported V3000 CTfile missing M  V30 COUNTS line".to_owned(),
        ));
    }
    let counts = lines[3];
    if counts.len() >= 3
        && let Ok(n) = counts[0..3].trim().parse::<usize>()
    {
        return Ok(n);
    }
    Err(NmreDataError::ParseError(
        "failed to parse V2000 atom count".to_owned(),
    ))
}

// =================================================================================================
// Parser / Importer
// =================================================================================================

/// Parses a single-record NMReData `.sdf` string into a validated [`NmreDataRecord`].
///
/// Extracts the molecular structure (V2000 or V3000), solvent, temperature, atom assignments,
/// 1D peaks (`1H`, `13C`, `19F`, `31P`), 2D correlations (COSY, HSQC, HMBC, NOESY), SMILES,
/// and SHA-256 provenance ID.
pub fn import_nmredata_sdf(sdf: &str) -> Result<NmreDataRecord, NmreDataError> {
    let mut records = import_nmredata_sdf_multi(sdf)?;
    if records.len() > 1 {
        return Err(NmreDataError::ParseError(format!(
            "expected a single NMReData SDF record, found {} (use `import_nmredata_sdf_multi`)",
            records.len()
        )));
    }
    records.pop().ok_or(NmreDataError::EmptyInput)
}

/// Parses a multi-record NMReData `.sdf` string into [`NmreDataRecord`] entries.
pub fn import_nmredata_sdf_multi(sdf: &str) -> Result<Vec<NmreDataRecord>, NmreDataError> {
    if sdf.len() > MAX_IMPORT_BYTES {
        return Err(NmreDataError::ResourceLimitExceeded(format!(
            "NMReData input size {} exceeds {MAX_IMPORT_BYTES} bytes",
            sdf.len()
        )));
    }
    if sdf.trim().is_empty() {
        return Err(NmreDataError::EmptyInput);
    }

    let mut records = Vec::new();
    let mut current_lines: Vec<&str> = Vec::new();

    for raw_line in sdf.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l)) {
        if raw_line.trim() == "$$$$" {
            if !current_lines.iter().all(|l| l.trim().is_empty()) {
                if records.len() >= MAX_IMPORT_RECORDS {
                    return Err(NmreDataError::ResourceLimitExceeded(format!(
                        "SDF record count exceeds {MAX_IMPORT_RECORDS}"
                    )));
                }
                records.push(parse_single_record(&current_lines)?);
            }
            current_lines.clear();
        } else {
            current_lines.push(raw_line);
        }
    }
    if !current_lines.iter().all(|l| l.trim().is_empty()) {
        if records.len() >= MAX_IMPORT_RECORDS {
            return Err(NmreDataError::ResourceLimitExceeded(format!(
                "SDF record count exceeds {MAX_IMPORT_RECORDS}"
            )));
        }
        records.push(parse_single_record(&current_lines)?);
    }

    if records.is_empty() {
        return Err(NmreDataError::EmptyInput);
    }
    Ok(records)
}

fn parse_single_record(lines: &[&str]) -> Result<NmreDataRecord, NmreDataError> {
    let m_end_idx = lines
        .iter()
        .position(|l| l.trim_end() == "M  END")
        .ok_or_else(|| NmreDataError::ParseError("SDF record missing `M  END`".to_owned()))?;

    let mol_lines = &lines[..=m_end_idx];
    let title_line = mol_lines.first().map(|s| s.trim()).unwrap_or("").to_owned();
    let mol_block = mol_lines.join("\n");
    let ctfile_version = if mol_lines.get(3).is_some_and(|l| l.contains("V3000"))
        || mol_lines
            .iter()
            .any(|l| l.trim_start().starts_with("M  V30 BEGIN CTAB"))
    {
        CtfileVersion::V3000
    } else {
        CtfileVersion::V2000
    };
    let structure = import_mol(&mol_block)?;
    let atom_count = structure.atoms.len();

    let tags = parse_sdf_tags(&lines[m_end_idx + 1..])?;

    let mut version = NMREDATA_VERSION.to_owned();
    let mut level = NmreDataLevel::Level0;
    let mut solvent = None;
    let mut temperature_k = None;
    let mut assignments = Vec::new();
    let mut spectra_1d = BTreeMap::new();
    let mut spectra_2d = BTreeMap::new();
    let mut j_couplings = Vec::new();
    let mut smiles = None;
    let mut formula = None;
    let mut provenance_id = None;
    let mut name_override = None;
    let mut extra_tags = BTreeMap::new();

    // First pass: scalar tags & assignments so 2D label-only entries can resolve shifts if needed.
    for (tag, val_lines) in &tags {
        if tag.eq_ignore_ascii_case("NAME") {
            let joined = val_lines
                .iter()
                .map(|l| strip_nmredata_eol(l))
                .collect::<Vec<_>>()
                .join(" ");
            if !joined.is_empty() {
                name_override = Some(joined);
            }
        } else if tag.eq_ignore_ascii_case("NMREDATA_VERSION") {
            let raw = first_non_empty_value(val_lines);
            if raw.is_empty()
                || !raw.bytes().next().is_some_and(|b| b.is_ascii_digit())
                || !raw
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'-' | b'_'))
            {
                return Err(NmreDataError::ParseError(format!(
                    "invalid NMREDATA_VERSION `{raw}`"
                )));
            }
            version = raw;
        } else if tag.eq_ignore_ascii_case("NMREDATA_LEVEL") {
            let raw = first_non_empty_value(val_lines);
            level = NmreDataLevel::parse(&raw)?;
        } else if tag.eq_ignore_ascii_case("NMREDATA_SOLVENT") {
            let raw = first_non_empty_value(val_lines);
            if !raw.is_empty() {
                solvent = Some(raw);
            }
        } else if tag.eq_ignore_ascii_case("NMREDATA_TEMPERATURE") {
            let raw = first_non_empty_value(val_lines);
            if !raw.is_empty() {
                let t: f64 = raw.parse().map_err(|_| {
                    NmreDataError::ParseError(format!("invalid NMREDATA_TEMPERATURE `{raw}`"))
                })?;
                if !t.is_finite() || t <= 0.0 {
                    return Err(NmreDataError::ParseError(format!(
                        "NMREDATA_TEMPERATURE `{raw}` must be finite and > 0"
                    )));
                }
                temperature_k = Some(t);
            }
        } else if tag.eq_ignore_ascii_case("NMREDATA_ASSIGNMENT") {
            assignments = parse_assignments_tag(val_lines, atom_count)?;
        } else if tag.eq_ignore_ascii_case("NMREDATA_J") {
            j_couplings = parse_j_couplings_tag(val_lines)?;
        } else if tag.eq_ignore_ascii_case("NMREDATA_SMILES") {
            let raw = first_non_empty_value(val_lines);
            if !raw.is_empty() {
                smiles = Some(raw);
            }
        } else if tag.eq_ignore_ascii_case("NMREDATA_FORMULA") {
            let raw = first_non_empty_value(val_lines);
            if !raw.is_empty() {
                formula = Some(raw);
            }
        } else if tag.eq_ignore_ascii_case("NMREDATA_ID") {
            let raw = first_non_empty_value(val_lines);
            if !raw.is_empty() {
                provenance_id = Some(raw);
            }
        }
    }

    let assignment_shifts: BTreeMap<String, f64> = assignments
        .iter()
        .map(|a| (a.label.clone(), a.shift_ppm))
        .collect();

    // Second pass: 1D, 2D, and extra tags.
    for (tag, val_lines) in &tags {
        if let Some(nucleus) = NmreDataNucleus::from_tag_name(tag) {
            let spec = parse_spectrum_1d_tag(nucleus, val_lines)?;
            spectra_1d.insert(nucleus, spec);
        } else if let Some(exp) = NmreDataExperiment2D::from_tag_name(tag) {
            let f2_first = NmreDataExperiment2D::is_legacy_f2_first_tag(tag);
            let spec = parse_spectrum_2d_tag(exp, f2_first, val_lines, &assignment_shifts)?;
            spectra_2d.insert(exp, spec);
        } else if !is_managed_nmredata_tag(tag) && !tag.eq_ignore_ascii_case("NAME") {
            let joined = val_lines
                .iter()
                .map(|l| l.trim())
                .filter(|l| !l.is_empty())
                .collect::<Vec<_>>()
                .join("\n");
            if !joined.is_empty() {
                extra_tags.insert(tag.clone(), joined);
            }
        }
    }

    Ok(NmreDataRecord {
        title: name_override.unwrap_or(title_line),
        structure,
        ctfile_version,
        version,
        level,
        solvent,
        temperature_k,
        assignments,
        spectra_1d,
        spectra_2d,
        j_couplings,
        smiles,
        formula,
        provenance_id,
        extra_tags,
    })
}

fn parse_sdf_tags(lines: &[&str]) -> Result<Vec<(String, Vec<String>)>, NmreDataError> {
    let mut tags = Vec::new();
    let mut i = 0usize;
    while i < lines.len() {
        let trimmed = lines[i].trim();
        if trimmed.is_empty() {
            i += 1;
            continue;
        }
        let Some(tag_name) = parse_sdf_tag_header(trimmed) else {
            return Err(NmreDataError::ParseError(format!(
                "malformed SDF tag header `{trimmed}`"
            )));
        };
        if tags.len() >= MAX_TAGS_PER_RECORD {
            return Err(NmreDataError::ResourceLimitExceeded(format!(
                "SDF tag count exceeds {MAX_TAGS_PER_RECORD}"
            )));
        }
        i += 1;
        let mut value_lines = Vec::new();
        while i < lines.len() && !lines[i].trim().is_empty() {
            let line_trimmed = lines[i].trim();
            // Stop if an external input omits the blank line before the next header.
            if parse_sdf_tag_header(line_trimmed).is_some() {
                break;
            }
            if line_trimmed.starts_with('>') && line_trimmed.contains('<') {
                return Err(NmreDataError::ParseError(format!(
                    "malformed SDF tag header `{line_trimmed}`"
                )));
            }
            value_lines.push(lines[i].to_owned());
            i += 1;
        }
        tags.push((tag_name.to_owned(), value_lines));
    }
    Ok(tags)
}

fn parse_sdf_tag_header(line: &str) -> Option<&str> {
    if !line.starts_with('>') {
        return None;
    }
    let open = line.find('<')?;
    let rest = &line[open + 1..];
    let close = rest.find('>')?;
    let name = rest[..close].trim();
    if name.is_empty() || name.contains('<') || name.chars().any(char::is_control) {
        return None;
    }
    Some(name)
}

fn strip_nmredata_eol(line: &str) -> &str {
    line.trim().trim_end_matches('\\').trim()
}

fn first_non_empty_value(lines: &[String]) -> String {
    lines
        .iter()
        .map(|l| strip_nmredata_eol(l))
        .find(|s| !s.is_empty())
        .unwrap_or("")
        .to_owned()
}

fn parse_assignments_tag(
    lines: &[String],
    atom_count: usize,
) -> Result<Vec<NmreDataAssignment>, NmreDataError> {
    let mut out = Vec::new();
    for raw in lines {
        let line = strip_nmredata_eol(raw);
        if line.is_empty() || line.starts_with(';') {
            continue;
        }
        if out.len() >= MAX_ASSIGNMENTS {
            return Err(NmreDataError::ResourceLimitExceeded(format!(
                "assignment count exceeds {MAX_ASSIGNMENTS}"
            )));
        }
        let parts: Vec<&str> = line.split(',').map(str::trim).collect();
        if parts.len() < 3 {
            return Err(NmreDataError::ParseError(format!(
                "NMREDATA_ASSIGNMENT line `{line}` must have at least label, shift, and atom index"
            )));
        }
        let label = parts[0].to_owned();
        if label.is_empty() {
            return Err(NmreDataError::ParseError(format!(
                "empty assignment label in `{line}`"
            )));
        }
        let shift_ppm: f64 = parts[1].parse().map_err(|_| {
            NmreDataError::ParseError(format!(
                "invalid chemical shift `{}` in NMREDATA_ASSIGNMENT",
                parts[1]
            ))
        })?;
        if !shift_ppm.is_finite() {
            return Err(NmreDataError::ParseError(format!(
                "non-finite chemical shift in `{line}`"
            )));
        }

        let mut atom_indices_1based = Vec::new();
        let mut comment: Option<String> = None;
        for (idx, &part) in parts[2..].iter().enumerate() {
            if let Some(rest) = part
                .strip_prefix("Comment=")
                .or_else(|| part.strip_prefix("comment="))
            {
                // Preserve any commas inside a trailing comment.
                let tail = parts[2 + idx..].join(", ");
                let cleaned = tail
                    .strip_prefix("Comment=")
                    .or_else(|| tail.strip_prefix("comment="))
                    .unwrap_or(rest)
                    .trim();
                if !cleaned.is_empty() {
                    comment = Some(cleaned.to_owned());
                }
                break;
            }
            if part.contains('=') {
                continue;
            }
            // Support standard integer indices (`1`) as well as implicit-H syntax (`h1` / `H1`).
            let num_str = part
                .strip_prefix('h')
                .or_else(|| part.strip_prefix('H'))
                .unwrap_or(part);
            let atom_idx: usize = num_str.parse().map_err(|_| {
                NmreDataError::ParseError(format!(
                    "invalid atom index `{part}` in NMREDATA_ASSIGNMENT `{line}`"
                ))
            })?;
            if atom_idx == 0 || atom_idx > atom_count {
                return Err(NmreDataError::ParseError(format!(
                    "NMREDATA_ASSIGNMENT atom index {atom_idx} out of range 1..={atom_count}"
                )));
            }
            atom_indices_1based.push(atom_idx);
        }

        if atom_indices_1based.is_empty() {
            return Err(NmreDataError::ParseError(format!(
                "NMREDATA_ASSIGNMENT line `{line}` has no atom indices"
            )));
        }

        out.push(NmreDataAssignment {
            label,
            shift_ppm,
            atom_indices_1based,
            comment,
        });
    }
    Ok(out)
}

fn parse_j_couplings_tag(lines: &[String]) -> Result<Vec<NmreDataJCoupling>, NmreDataError> {
    let mut out = Vec::new();
    for raw in lines {
        let line = strip_nmredata_eol(raw);
        if line.is_empty() || line.starts_with(';') {
            continue;
        }
        if out.len() >= MAX_SPECTRUM_ENTRIES {
            return Err(NmreDataError::ResourceLimitExceeded(format!(
                "NMREDATA_J coupling count exceeds {MAX_SPECTRUM_ENTRIES}"
            )));
        }
        let parts: Vec<&str> = line.split(',').map(str::trim).collect();
        if parts.len() < 3 {
            return Err(NmreDataError::ParseError(format!(
                "NMREDATA_J line `{line}` must have label_a, label_b, and j_hz"
            )));
        }
        let label_a = parts[0].to_owned();
        let label_b = parts[1].to_owned();
        if label_a.is_empty() || label_b.is_empty() {
            return Err(NmreDataError::ParseError(format!(
                "empty spin label in NMREDATA_J line `{line}`"
            )));
        }
        let j_hz: f64 = parts[2].parse().map_err(|_| {
            NmreDataError::ParseError(format!(
                "invalid J-coupling value `{}` in NMREDATA_J",
                parts[2]
            ))
        })?;
        if !j_hz.is_finite() {
            return Err(NmreDataError::ParseError(format!(
                "non-finite J-coupling value `{}` in NMREDATA_J",
                parts[2]
            )));
        }
        let mut comment: Option<String> = None;
        for (idx, &part) in parts[3..].iter().enumerate() {
            if let Some(rest) = part
                .strip_prefix("Comment=")
                .or_else(|| part.strip_prefix("comment="))
            {
                let tail = parts[3 + idx..].join(", ");
                let cleaned = tail
                    .strip_prefix("Comment=")
                    .or_else(|| tail.strip_prefix("comment="))
                    .unwrap_or(rest)
                    .trim();
                if !cleaned.is_empty() {
                    comment = Some(cleaned.to_owned());
                }
                break;
            }
        }
        out.push(NmreDataJCoupling {
            label_a,
            label_b,
            j_hz,
            comment,
        });
    }
    Ok(out)
}

fn parse_spectrum_1d_tag(
    nucleus: NmreDataNucleus,
    lines: &[String],
) -> Result<NmreDataSpectrum1D, NmreDataError> {
    let mut spec = NmreDataSpectrum1D {
        nucleus,
        larmor_mhz: None,
        pulse_program: None,
        spectrum_location: None,
        peaks: Vec::new(),
    };

    for raw in lines {
        let line = strip_nmredata_eol(raw);
        if line.is_empty() || line.starts_with(';') {
            continue;
        }
        if let Some((k, v)) = line.split_once('=')
            && !k.contains(',')
            && !k.trim().is_empty()
            && !is_peak_shift_prefix(k.trim())
        {
            let key = k.trim();
            let val = v.trim();
            if key.eq_ignore_ascii_case("Larmor") {
                let f: f64 = val.parse().map_err(|_| {
                    NmreDataError::ParseError(format!("invalid Larmor frequency `{val}`"))
                })?;
                if !f.is_finite() || f <= 0.0 {
                    return Err(NmreDataError::ParseError(format!(
                        "Larmor frequency `{val}` must be finite and > 0"
                    )));
                }
                spec.larmor_mhz = Some(f);
            } else if key.eq_ignore_ascii_case("Pulseprogram") {
                if !val.is_empty() {
                    spec.pulse_program = Some(val.to_owned());
                }
            } else if key.eq_ignore_ascii_case("Spectrum_Location") && !val.is_empty() {
                spec.spectrum_location = Some(val.to_owned());
            }
            continue;
        }

        if spec.peaks.len() >= MAX_SPECTRUM_ENTRIES {
            return Err(NmreDataError::ResourceLimitExceeded(format!(
                "1D peak count exceeds {MAX_SPECTRUM_ENTRIES}"
            )));
        }
        spec.peaks.push(parse_peak_1d_line(line)?);
    }

    Ok(spec)
}

fn is_peak_shift_prefix(token: &str) -> bool {
    parse_shift_or_range(token).is_ok()
}

fn parse_shift_or_range(token: &str) -> Result<(f64, Option<(f64, f64)>), NmreDataError> {
    let trimmed = token.trim();
    if trimmed.is_empty() || trimmed.len() > MAX_SHIFT_TOKEN_BYTES {
        return Err(NmreDataError::ParseError(format!(
            "shift or range token length {} out of bounds (1..={MAX_SHIFT_TOKEN_BYTES})",
            trimmed.len()
        )));
    }
    if let Ok(val) = trimmed.parse::<f64>() {
        if !val.is_finite() {
            return Err(NmreDataError::ParseError(format!(
                "non-finite shift `{trimmed}`"
            )));
        }
        return Ok((val, None));
    }

    // Parse range `high-low` including negative chemical shifts (e.g. `-62.1--62.5`).
    let bytes = trimmed.as_bytes();
    for i in 1..bytes.len() {
        if bytes[i] == b'-' && !matches!(bytes[i - 1], b'e' | b'E') {
            let left = trimmed[..i].trim();
            let right = trimmed[i + 1..].trim();
            if let (Ok(a), Ok(b)) = (left.parse::<f64>(), right.parse::<f64>())
                && a.is_finite()
                && b.is_finite()
            {
                let high = a.max(b);
                let low = a.min(b);
                return Ok(((high + low) * 0.5, Some((high, low))));
            }
        }
    }

    Err(NmreDataError::ParseError(format!(
        "invalid shift or range `{trimmed}`"
    )))
}

fn parse_peak_1d_line(line: &str) -> Result<NmreDataPeak1D, NmreDataError> {
    let tokens: Vec<&str> = line.split(',').map(str::trim).collect();
    if tokens.is_empty() {
        return Err(NmreDataError::ParseError("empty 1D peak line".to_owned()));
    }
    let (shift_ppm, shift_range_ppm) = parse_shift_or_range(tokens[0])?;

    let mut label = None;
    let mut multiplicity = None;
    let mut couplings_hz = Vec::new();
    let mut integral = None;
    let mut intensity = None;
    let mut in_j_list = false;

    for &tok in &tokens[1..] {
        if tok.is_empty() {
            continue;
        }
        if let Some((k, v)) = tok.split_once('=') {
            let key = k.trim();
            let val = v.trim();
            in_j_list = false;
            if key.eq_ignore_ascii_case("L") {
                if !val.is_empty() {
                    label = Some(val.to_owned());
                }
            } else if key.eq_ignore_ascii_case("S") {
                if !val.is_empty() {
                    multiplicity = Some(val.to_owned());
                }
            } else if key.eq_ignore_ascii_case("J") {
                in_j_list = true;
                if !val.is_empty() {
                    couplings_hz.push(parse_coupling_token(val)?);
                }
            } else if key.eq_ignore_ascii_case("N") {
                let n: f64 = val.parse().map_err(|_| {
                    NmreDataError::ParseError(format!("invalid integral `N={val}`"))
                })?;
                if !n.is_finite() || n < 0.0 {
                    return Err(NmreDataError::ParseError(format!(
                        "integral `N={val}` must be finite and >= 0"
                    )));
                }
                integral = Some(n);
            } else if key.eq_ignore_ascii_case("I") {
                let inten: f64 = val.parse().map_err(|_| {
                    NmreDataError::ParseError(format!("invalid intensity `I={val}`"))
                })?;
                if !inten.is_finite() {
                    return Err(NmreDataError::ParseError(format!(
                        "non-finite intensity `I={val}`"
                    )));
                }
                intensity = Some(inten);
            }
        } else if in_j_list {
            couplings_hz.push(parse_coupling_token(tok)?);
        }
    }

    Ok(NmreDataPeak1D {
        shift_ppm,
        shift_range_ppm,
        label,
        multiplicity,
        couplings_hz,
        integral,
        intensity,
    })
}

fn parse_coupling_token(raw: &str) -> Result<NmreDataCoupling, NmreDataError> {
    let trimmed = raw.trim();
    if let Some((num_part, rest)) = trimmed.split_once('(')
        && let Some(partner) = rest.strip_suffix(')')
    {
        let j_hz: f64 = num_part.trim().parse().map_err(|_| {
            NmreDataError::ParseError(format!("invalid coupling constant `{trimmed}`"))
        })?;
        if !j_hz.is_finite() || j_hz < 0.0 {
            return Err(NmreDataError::ParseError(format!(
                "coupling constant `{trimmed}` must be finite and >= 0"
            )));
        }
        let p = partner.trim();
        return Ok(NmreDataCoupling {
            j_hz,
            partner_label: (!p.is_empty()).then(|| p.to_owned()),
        });
    }

    let j_hz: f64 = trimmed.parse().map_err(|_| {
        NmreDataError::ParseError(format!("invalid coupling constant `{trimmed}`"))
    })?;
    if !j_hz.is_finite() || j_hz < 0.0 {
        return Err(NmreDataError::ParseError(format!(
            "coupling constant `{trimmed}` must be finite and >= 0"
        )));
    }
    Ok(NmreDataCoupling {
        j_hz,
        partner_label: None,
    })
}

fn parse_spectrum_2d_tag(
    experiment: NmreDataExperiment2D,
    f2_first: bool,
    lines: &[String],
    assignment_shifts: &BTreeMap<String, f64>,
) -> Result<NmreDataSpectrum2D, NmreDataError> {
    let mut spec = NmreDataSpectrum2D {
        experiment,
        larmor_f2_mhz: None,
        larmor_f1_mhz: None,
        pulse_program: None,
        spectrum_location: None,
        correlations: Vec::new(),
    };

    for raw in lines {
        let line = strip_nmredata_eol(raw);
        if line.is_empty() || line.starts_with(';') {
            continue;
        }
        if let Some((k, v)) = line.split_once('=')
            && !k.contains('/')
            && !k.contains(',')
        {
            let key = k.trim();
            let val = v.trim();
            if key.eq_ignore_ascii_case("CorType") {
                // Informational experiment type already determined by the SDF tag name.
            } else if key.eq_ignore_ascii_case("Larmor") {
                let f: f64 = val.parse().map_err(|_| {
                    NmreDataError::ParseError(format!("invalid 2D Larmor `{val}`"))
                })?;
                if !f.is_finite() || f <= 0.0 {
                    return Err(NmreDataError::ParseError(format!(
                        "2D Larmor `{val}` must be finite and > 0"
                    )));
                }
                spec.larmor_f2_mhz = Some(f);
            } else if key.eq_ignore_ascii_case("Larmor_F1") {
                let f: f64 = val.parse().map_err(|_| {
                    NmreDataError::ParseError(format!("invalid 2D Larmor_F1 `{val}`"))
                })?;
                if !f.is_finite() || f <= 0.0 {
                    return Err(NmreDataError::ParseError(format!(
                        "2D Larmor_F1 `{val}` must be finite and > 0"
                    )));
                }
                spec.larmor_f1_mhz = Some(f);
            } else if key.eq_ignore_ascii_case("Pulseprogram") {
                if !val.is_empty() {
                    spec.pulse_program = Some(val.to_owned());
                }
            } else if key.eq_ignore_ascii_case("Spectrum_Location") && !val.is_empty() {
                spec.spectrum_location = Some(val.to_owned());
            }
            continue;
        }

        if spec.correlations.len() >= MAX_SPECTRUM_ENTRIES {
            return Err(NmreDataError::ResourceLimitExceeded(format!(
                "2D correlation count exceeds {MAX_SPECTRUM_ENTRIES}"
            )));
        }
        spec.correlations
            .push(parse_correlation_2d_line(line, f2_first, assignment_shifts)?);
    }

    Ok(spec)
}

fn parse_correlation_2d_line(
    line: &str,
    f2_first: bool,
    assignment_shifts: &BTreeMap<String, f64>,
) -> Result<NmreDataCorrelation2D, NmreDataError> {
    let tokens: Vec<&str> = line.split(',').map(str::trim).collect();
    let first = tokens
        .first()
        .copied()
        .ok_or_else(|| NmreDataError::ParseError("empty 2D correlation line".to_owned()))?;
    let (lhs, rhs) = first.split_once('/').ok_or_else(|| {
        NmreDataError::ParseError(format!(
            "2D correlation `{first}` must be formatted as `f1/f2`"
        ))
    })?;
    let lhs = lhs.trim();
    let rhs = rhs.trim();
    if lhs.is_empty() || rhs.is_empty() {
        return Err(NmreDataError::ParseError(format!(
            "2D correlation `{first}` must have non-empty f1 and f2 values"
        )));
    }

    let (first_shift, second_shift, first_label, second_label) =
        match (lhs.parse::<f64>(), rhs.parse::<f64>()) {
            (Ok(s_a), Ok(s_b)) => {
                if !s_a.is_finite() || !s_b.is_finite() {
                    return Err(NmreDataError::ParseError(format!(
                        "non-finite 2D correlation shifts in `{first}`"
                    )));
                }
                (s_a, s_b, None, None)
            }
            (Ok(s), Err(_)) | (Err(_), Ok(s)) => {
                if !s.is_finite() {
                    return Err(NmreDataError::ParseError(format!(
                        "non-finite 2D correlation shift in `{first}`"
                    )));
                }
                return Err(NmreDataError::ParseError(format!(
                    "2D correlation `{first}` mixes numeric shift and non-numeric token"
                )));
            }
            (Err(_), Err(_)) => {
                // External NMReData label-pair form (e.g. `C2/H2`, or legacy `H2/C2`): resolve via assignments.
                let s_a = assignment_shifts.get(lhs).copied().unwrap_or(0.0);
                let s_b = assignment_shifts.get(rhs).copied().unwrap_or(0.0);
                (s_a, s_b, Some(lhs.to_owned()), Some(rhs.to_owned()))
            }
        };

    let (shift_f2_ppm, shift_f1_ppm, mut label_f2, mut label_f1) = if f2_first {
        (first_shift, second_shift, first_label, second_label)
    } else {
        (second_shift, first_shift, second_label, first_label)
    };

    let mut intensity = None;
    let mut comment = None;

    for (idx, &tok) in tokens[1..].iter().enumerate() {
        if let Some(rest) = tok
            .strip_prefix("Comment=")
            .or_else(|| tok.strip_prefix("comment="))
        {
            let tail = tokens[1 + idx..].join(", ");
            let cleaned = tail
                .strip_prefix("Comment=")
                .or_else(|| tail.strip_prefix("comment="))
                .unwrap_or(rest)
                .trim();
            if !cleaned.is_empty() {
                comment = Some(cleaned.to_owned());
            }
            break;
        }
        if let Some((k, v)) = tok.split_once('=') {
            let key = k.trim();
            let val = v.trim();
            if key.eq_ignore_ascii_case("L") {
                if let Some((l_a, l_b)) = val.split_once('/') {
                    let l_a = l_a.trim();
                    let l_b = l_b.trim();
                    let opt_a = (!l_a.is_empty()).then(|| l_a.to_owned());
                    let opt_b = (!l_b.is_empty()).then(|| l_b.to_owned());
                    if f2_first {
                        label_f2 = opt_a;
                        label_f1 = opt_b;
                    } else {
                        label_f1 = opt_a;
                        label_f2 = opt_b;
                    }
                }
            } else if key.eq_ignore_ascii_case("I") {
                let inten: f64 = val.parse().map_err(|_| {
                    NmreDataError::ParseError(format!("invalid 2D intensity `I={val}`"))
                })?;
                if !inten.is_finite() {
                    return Err(NmreDataError::ParseError(format!(
                        "non-finite 2D intensity `I={val}`"
                    )));
                }
                intensity = Some(inten);
            }
        }
    }

    Ok(NmreDataCorrelation2D {
        shift_f2_ppm,
        shift_f1_ppm,
        label_f2,
        label_f1,
        intensity,
        comment,
    })
}

fn extract_provenance_parts(sdf: &str) -> Result<(String, Option<String>), NmreDataError> {
    if sdf.len() > MAX_IMPORT_BYTES {
        return Err(NmreDataError::ResourceLimitExceeded(format!(
            "NMReData input size {} exceeds {MAX_IMPORT_BYTES} bytes",
            sdf.len()
        )));
    }
    if sdf.trim().is_empty() {
        return Err(NmreDataError::EmptyInput);
    }
    let normalized = sdf.replace("\r\n", "\n");
    let all_lines: Vec<&str> = normalized.split('\n').collect();
    let record_end = all_lines
        .iter()
        .position(|l| l.trim() == "$$$$")
        .unwrap_or(all_lines.len());
    let lines = &all_lines[..record_end];
    let mut canonical = String::with_capacity(normalized.len());
    let mut embedded_id: Option<String> = None;

    let mut i = 0usize;
    while i < lines.len() {
        let line = lines[i];
        if let Some(tag) = parse_sdf_tag_header(line.trim())
            && tag.eq_ignore_ascii_case("NMREDATA_ID")
        {
            i += 1;
            while i < lines.len() && !lines[i].trim().is_empty() {
                if embedded_id.is_none() {
                    embedded_id = Some(strip_nmredata_eol(lines[i]).to_owned());
                }
                i += 1;
            }
            // Skip the trailing blank line belonging to the NMREDATA_ID tag block.
            if i < lines.len() && lines[i].trim().is_empty() {
                i += 1;
            }
            continue;
        }
        // Avoid trailing empty element from final `\n` split.
        if i + 1 < lines.len() || !line.is_empty() {
            canonical.push_str(line);
            canonical.push('\n');
        }
        i += 1;
    }

    Ok((canonical, embedded_id))
}

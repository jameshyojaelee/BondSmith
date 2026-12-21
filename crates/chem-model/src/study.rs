//! Canonical `Study`, `Compound`, `SpectrumMeta`, and `DspRecipe` domain models.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use uuid::Uuid;

use crate::ids::AssignmentLink;
use crate::scene::{DEFAULT_STYLE_ID, SceneGraph, StyleOverrides};

const fn default_schema_version() -> u32 {
    1
}

const fn default_zero_fill_factor() -> u32 {
    2
}

const fn default_true() -> bool {
    true
}

fn default_style_id() -> String {
    DEFAULT_STYLE_ID.to_owned()
}

/// Policy controlling whether raw spectrometer FIDs are linked externally or embedded in `.chem/`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "mode", content = "threshold_mb", rename_all = "snake_case")]
pub enum RawDataPolicy {
    LinkedOnly,
    EmbedUnderThresholdMb(u32),
    AlwaysEmbed,
}

impl Default for RawDataPolicy {
    fn default() -> Self {
        Self::EmbedUnderThresholdMb(25)
    }
}

/// Root manifest stored in `.chem/manifest.json`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct StudyManifest {
    #[serde(default = "default_schema_version")]
    pub schema_version: u32,
    pub study_id: Uuid,
    pub title: String,
    #[serde(default)]
    pub raw_data_policy: RawDataPolicy,
    /// Ordered symbolic compound IDs (e.g., `["cmpd_001", "cmpd_002"]`).
    #[serde(default)]
    pub compound_order: Vec<String>,
    /// Mapping from immutable symbolic compound ID (`"cmpd_001"`) to display label (`"4a"`).
    #[serde(default)]
    pub compound_labels: BTreeMap<String, String>,
}

impl StudyManifest {
    #[must_use]
    pub fn new(title: impl Into<String>) -> Self {
        Self {
            schema_version: 1,
            study_id: Uuid::now_v7(),
            title: title.into(),
            raw_data_policy: RawDataPolicy::default(),
            compound_order: Vec::new(),
            compound_labels: BTreeMap::new(),
        }
    }
}

/// Active journal style selection and overrides stored in `.chem/style.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StyleDocument {
    #[serde(default = "default_schema_version")]
    pub schema_version: u32,
    #[serde(default = "default_style_id")]
    pub active_style_id: String,
    #[serde(default)]
    pub overrides: StyleOverrides,
}

impl Default for StyleDocument {
    fn default() -> Self {
        Self {
            schema_version: 1,
            active_style_id: DEFAULT_STYLE_ID.to_owned(),
            overrides: StyleOverrides::default(),
        }
    }
}

/// Baseline correction algorithm (`arpls` is the mandatory default).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BaselineMethod {
    #[default]
    Arpls,
    Asls,
    Bernstein,
    Spline,
}

/// Apodization window function for 1D/2D NMR FID processing.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ApodizationFunction {
    None,
    Exponential { lb_hz: f64 },
    Gaussian { lb_hz: f64, gb: f64 },
    SineBell { ssb: f64 },
    SquaredSineBell { ssb: f64 },
    Traf { lb_hz: f64 },
}

impl Default for ApodizationFunction {
    fn default() -> Self {
        Self::Exponential { lb_hz: 0.3 }
    }
}

/// Digital filter group-delay removal mode.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DigitalFilterMode {
    #[default]
    Auto,
    ConvDta,
    Efp,
    None,
}

/// Phase correction parameters in degrees + pivot chemical shift (ppm).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PhaseParams {
    pub ph0_deg: f64,
    pub ph1_deg: f64,
    pub pivot_ppm: f64,
    #[serde(default)]
    pub auto_phased: bool,
}

/// Baseline correction parameters (defaults to `arpls`).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct BaselineParams {
    #[serde(default)]
    pub method: BaselineMethod,
    pub lambda: f64,
    pub ratio: f64,
    pub max_iter: u32,
}

impl Default for BaselineParams {
    fn default() -> Self {
        Self {
            method: BaselineMethod::Arpls,
            lambda: 1.0e5,
            ratio: 1.0e-6,
            max_iter: 50,
        }
    }
}

/// Solvent or manual chemical shift referencing metadata.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SolventReference {
    pub solvent: String,
    pub target_ppm: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub detected_ppm: Option<f64>,
    pub delta_ppm: f64,
    #[serde(default)]
    pub locked: bool,
}

/// Non-destructive deterministic NMR DSP recipe stored in `spectra/<sid>/recipe.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DspRecipe {
    #[serde(default = "default_schema_version")]
    pub schema_version: u32,
    #[serde(default)]
    pub digital_filter: DigitalFilterMode,
    #[serde(default = "default_true")]
    pub dc_offset: bool,
    #[serde(default)]
    pub apodization: ApodizationFunction,
    #[serde(default = "default_zero_fill_factor")]
    pub zero_fill_factor: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zero_fill_size: Option<usize>,
    #[serde(default)]
    pub phase: PhaseParams,
    #[serde(default)]
    pub baseline: BaselineParams,
    #[serde(default = "default_true")]
    pub auto_reference: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pivot_frac: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent_ref: Option<SolventReference>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub manual_delta_ppm: Option<f64>,
    #[serde(default)]
    pub flip_f1_sign: bool,
}

impl Default for DspRecipe {
    fn default() -> Self {
        Self {
            schema_version: 1,
            digital_filter: DigitalFilterMode::Auto,
            dc_offset: true,
            apodization: ApodizationFunction::default(),
            zero_fill_factor: 2,
            zero_fill_size: None,
            phase: PhaseParams::default(),
            baseline: BaselineParams::default(),
            auto_reference: true,
            pivot_frac: None,
            solvent_ref: None,
            manual_delta_ppm: None,
            flip_f1_sign: false,
        }
    }
}

/// Immutable spectrometer acquisition metadata stored in `spectra/<sid>/meta.json`.
/// On-disk raw FID references use lowercase hex SHA-256.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectrumMeta {
    pub id: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulse_program: Option<String>,
    pub vendor: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_ref: Option<String>,
    /// Lowercase 64-character SHA-256 hex digest of the immutable raw FID file/archive.
    #[serde(default)]
    pub raw_sha256: String,
}

/// Persisted 1D NMR multiplet analysis record stored in `spectra/<sid>/multiplets.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MultipletRecord {
    pub id: Uuid,
    pub k_start: usize,
    pub k_end: usize,
    pub ppm_center: f64,
    pub ppm_high: f64,
    pub ppm_low: f64,
    pub raw_area: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub n_h: Option<f64>,
    #[serde(default)]
    pub lines_hz: Vec<f64>,
    pub multiplicity: String,
    #[serde(default)]
    pub j_hz: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
}

/// Complete spectrum entry attached to a [`Compound`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectrumRecord {
    pub meta: SpectrumMeta,
    #[serde(default)]
    pub recipe: DspRecipe,
    #[serde(default)]
    pub multiplets: Vec<MultipletRecord>,
    /// Raw spectrometer files (e.g., `"fid"`, `"acqus"`, `"procs"`) stored separately under
    /// `spectra/<sid>/raw/<filename>` when permitted by [`RawDataPolicy`].
    #[serde(skip)]
    pub raw_files: BTreeMap<String, Vec<u8>>,
}

/// Compound metadata stored in `compounds/<id>/compound.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CompoundMetadata {
    /// Immutable symbolic ID (e.g., `"cmpd_001"`).
    pub id: String,
    /// User-facing label (e.g., `"4a"`, `"S1"`).
    pub display_label: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inchi_key: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molecular_weight: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exact_mass: Option<f64>,
}

impl CompoundMetadata {
    #[must_use]
    pub fn new(id: impl Into<String>, display_label: impl Into<String>) -> Self {
        Self {
            id: id.into(),
            display_label: display_label.into(),
            name: None,
            notes: None,
            smiles: None,
            inchi_key: None,
            formula: None,
            molecular_weight: None,
            exact_mass: None,
        }
    }
}

/// A chemical compound uniting its sole-source-of-truth `SceneGraph`, NMR spectra, and assignments.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Compound {
    pub meta: CompoundMetadata,
    /// Sole authoritative chemical structure (`structure.scene.json`).
    pub structure: SceneGraph,
    #[serde(default)]
    pub assignments: Vec<AssignmentLink>,
    #[serde(default)]
    pub spectra: BTreeMap<String, SpectrumRecord>,
}

impl Compound {
    #[must_use]
    pub fn new(id: impl Into<String>, display_label: impl Into<String>, structure: SceneGraph) -> Self {
        Self {
            meta: CompoundMetadata::new(id, display_label),
            structure,
            assignments: Vec::new(),
            spectra: BTreeMap::new(),
        }
    }
}

/// Top-level BondSmith study document persisted as `.chem/` or `.chemz`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Study {
    pub manifest: StudyManifest,
    #[serde(default)]
    pub style: StyleDocument,
    /// Optional caller-rendered cached vector preview (`< 30 KB`, written to `preview.svg`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub preview_svg: Option<String>,
    #[serde(default)]
    pub compounds: BTreeMap<String, Compound>,
}

impl Study {
    #[must_use]
    pub fn new(title: impl Into<String>) -> Self {
        Self {
            manifest: StudyManifest::new(title),
            style: StyleDocument::default(),
            preview_svg: None,
            compounds: BTreeMap::new(),
        }
    }

    /// Inserts or replaces a compound and synchronizes `manifest.compound_order` and `compound_labels`.
    pub fn insert_compound(&mut self, compound: Compound) {
        let id = compound.meta.id.clone();
        let label = compound.meta.display_label.clone();
        if !self.manifest.compound_order.contains(&id) {
            self.manifest.compound_order.push(id.clone());
        }
        self.manifest.compound_labels.insert(id.clone(), label);
        self.compounds.insert(id, compound);
    }
}

//! Canonical `Study`, `Compound`, `SpectrumMeta`, and `DspRecipe` domain models.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use uuid::Uuid;

use crate::ids::AssignmentLink;
use crate::package::sha256_hex;
use crate::scene::{DEFAULT_STYLE_ID, SceneGraph, StyleOverrides};

/// Maximum permissible absolute HRMS relative mass error (`|delta_ppm|`) for automatic
/// `CharacterizationRecord::hrms_verified` certification (ACS/RSC 5.0 ppm threshold).
pub const MAX_HRMS_VERIFIED_DELTA_PPM: f64 = 5.0;

const fn default_schema_version() -> u32 {
    1
}

const fn default_zero_fill_factor() -> u32 {
    2
}

const fn default_true() -> bool {
    true
}

const fn default_one_f64() -> f64 {
    1.0
}

const fn default_ppm_high() -> f64 {
    10.5
}

const fn default_ppm_low() -> f64 {
    -0.5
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
    /// Append-only ALCOA+ raw-data & study provenance audit log.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub provenance_log: Vec<ProvenanceEntry>,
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
            provenance_log: Vec::new(),
        }
    }

    /// Resolves symbolic `@ref{cmpd_id}` tokens in `text` to their current display labels in
    /// `self.compound_labels`. Unknown compound IDs and malformed tokens are preserved verbatim.
    #[must_use]
    pub fn resolve_compound_refs(&self, text: &str) -> String {
        const PREFIX: &str = "@ref{";
        if !text.contains(PREFIX) {
            return text.to_owned();
        }
        let mut out = String::with_capacity(text.len());
        let mut cursor = text;
        while let Some(pos) = cursor.find(PREFIX) {
            out.push_str(&cursor[..pos]);
            let after_open = &cursor[pos + PREFIX.len()..];
            if let Some(close_rel) = after_open.find('}') {
                let raw_id = &after_open[..close_rel];
                let trimmed_id = raw_id.trim();
                if !trimmed_id.is_empty()
                    && !trimmed_id.contains('{')
                    && let Some(label) = self.compound_labels.get(trimmed_id)
                {
                    out.push_str(label);
                } else {
                    out.push_str(&cursor[pos..pos + PREFIX.len() + close_rel + 1]);
                }
                cursor = &after_open[close_rel + 1..];
            } else {
                out.push_str(&cursor[pos..]);
                return out;
            }
        }
        out.push_str(cursor);
        out
    }

    /// Atomically updates the display label for `compound_id`, returning the previous display label.
    ///
    /// Rejects unknown compound IDs, empty display labels, and duplicate display-label collisions
    /// with any other compound in the study.
    pub fn renumber_compound(
        &mut self,
        compound_id: &str,
        new_label: impl Into<String>,
    ) -> Result<String, String> {
        let label = new_label.into().trim().to_owned();
        if label.is_empty() {
            return Err("compound display label must not be empty".to_owned());
        }
        if !self.compound_labels.contains_key(compound_id) {
            return Err(format!("unknown compound_id `{compound_id}`"));
        }
        for (other_id, existing_label) in &self.compound_labels {
            if other_id != compound_id && existing_label == &label {
                return Err(format!(
                    "display label `{label}` is already assigned to `{other_id}`"
                ));
            }
        }
        let prev = self
            .compound_labels
            .insert(compound_id.to_owned(), label)
            .unwrap_or_default();
        Ok(prev)
    }

    /// Atomically applies a batch of `(compound_id, new_label)` renumberings (including swaps
    /// such as `4a <-> 4b` or sequential shifts), rolling back if any ID is unknown, any label
    /// is empty, or the resulting label table contains duplicates.
    pub fn renumber_compounds_atomic(
        &mut self,
        updates: &[(String, String)],
    ) -> Result<(), String> {
        let mut candidate = self.compound_labels.clone();
        for (cid, raw_label) in updates {
            let label = raw_label.trim();
            if label.is_empty() {
                return Err(format!("empty display label for `{cid}`"));
            }
            if !candidate.contains_key(cid) {
                return Err(format!("unknown compound_id `{cid}`"));
            }
            candidate.insert(cid.clone(), label.to_owned());
        }
        let mut seen_labels: BTreeMap<&str, &str> = BTreeMap::new();
        for (cid, lbl) in &candidate {
            if let Some(&prev_cid) = seen_labels.get(lbl.as_str()) {
                return Err(format!(
                    "duplicate display label `{lbl}` assigned to both `{prev_cid}` and `{cid}`"
                ));
            }
            seen_labels.insert(lbl.as_str(), cid.as_str());
        }
        self.compound_labels = candidate;
        Ok(())
    }

    /// Appends a hash-chained ALCOA+ [`ProvenanceEntry`] to `self.provenance_log`.
    pub fn append_provenance(
        &mut self,
        timestamp_utc: impl Into<String>,
        actor: impl Into<String>,
        action: impl Into<String>,
        target_id: impl Into<String>,
        raw_sha256: Option<String>,
        detail: Option<String>,
    ) -> Result<&ProvenanceEntry, String> {
        let prev_entry_sha256 = match self.provenance_log.last() {
            Some(last) => Some(sha256_hex(
                last.to_json_line()
                    .map_err(|e| format!("failed to serialize previous provenance entry: {e}"))?
                    .as_bytes(),
            )),
            None => None,
        };
        let seq = self.provenance_log.len() as u64 + 1;
        let entry = ProvenanceEntry {
            seq,
            timestamp_utc: timestamp_utc.into(),
            actor: actor.into(),
            action: action.into(),
            target_id: target_id.into(),
            raw_sha256,
            prev_entry_sha256,
            detail,
        };
        self.provenance_log.push(entry);
        Ok(self.provenance_log.last().expect("just pushed"))
    }

    /// Exports `self.provenance_log` as an append-only ALCOA+ JSON Lines (`.jsonl`) document.
    pub fn export_provenance_jsonl(&self) -> Result<String, serde_json::Error> {
        let mut out = String::new();
        for entry in &self.provenance_log {
            out.push_str(&entry.to_json_line()?);
            out.push('\n');
        }
        Ok(out)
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lp_mode: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lp_order: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lp_forward_points: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lp_backward_points: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f1_lp_enabled: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f1_lp_order: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f1_lp_points: Option<usize>,
    /// Manual baseline spline knots (ppm) of a 1D spectrum.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub manual_baseline_knots_ppm: Vec<f64>,
    /// `true` when TopSpin's `1r` is shown instead of the reprocessed FID.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub show_vendor_processed: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vendor_shift_delta_ppm: Option<f64>,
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
            lp_mode: None,
            lp_order: None,
            lp_forward_points: None,
            lp_backward_points: None,
            f1_lp_enabled: None,
            f1_lp_order: None,
            f1_lp_points: None,
            manual_baseline_knots_ppm: Vec::new(),
            show_vendor_processed: false,
            vendor_shift_delta_ppm: None,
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
    /// Original spectrometer acquisition folder name (e.g. `"10"`, `"sample_1H"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub folder_name: Option<String>,
    /// Human-readable spectrum title (e.g. from Bruker `pdata/1/title` or user rename).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
    /// Key into [`Study::raw_2d_blobs`] (`spectra_2d_raw/<key>`) for persisted raw 2D datasets.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_blob_key: Option<String>,
}

/// Persisted manual peak marker stored alongside a spectrum (`spectra/<sid>/manual_peaks.json`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PersistedManualPeak {
    pub id: String,
    pub ppm: f64,
    #[serde(default)]
    pub intensity: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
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
    /// Lines taken from a line-shape fit; the integral is then the sum of their areas.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fit: Option<SignalFit>,
}

/// The lines of a signal that came from fitting a region where signals overlap.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SignalFit {
    /// The region that was fitted, and its integral then: later processing scales the areas by it.
    pub ppm_high: f64,
    pub ppm_low: f64,
    pub region_area: f64,
    /// Position in Hz and area of every line.
    pub lines: Vec<[f64; 2]>,
}

/// Complete spectrum entry attached to a [`Compound`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectrumRecord {
    pub meta: SpectrumMeta,
    #[serde(default)]
    pub recipe: DspRecipe,
    #[serde(default)]
    pub multiplets: Vec<MultipletRecord>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub manual_peaks: Vec<PersistedManualPeak>,
    /// Raw spectrometer files (e.g., `"fid"`, `"acqus"`, `"procs"`) stored separately under
    /// `spectra/<sid>/raw/<filename>` when permitted by [`RawDataPolicy`].
    #[serde(skip)]
    pub raw_files: BTreeMap<String, Vec<u8>>,
}

/// Append-only ALCOA+ provenance log entry for raw spectrometer FIDs, HRMS `.mzML` archives,
/// and deterministic study state transitions.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProvenanceEntry {
    /// Monotonic 1-based sequence number.
    pub seq: u64,
    /// ISO-8601 UTC timestamp string (e.g., `"2026-12-25T15:30:00Z"`).
    pub timestamp_utc: String,
    /// Attributable user, instrument, or tool identifier.
    pub actor: String,
    /// Operation performed (e.g., `"ingest_raw_fid"`, `"verify_hrms"`, `"renumber_compound"`).
    pub action: String,
    /// Target study/compound/spectrum identifier (e.g., `"cmpd_001/spec_01_1H"`).
    pub target_id: String,
    /// Lowercase 64-hex SHA-256 of the immutable raw data artifact (`fid`, `mzML`, etc.).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_sha256: Option<String>,
    /// Lowercase 64-hex SHA-256 of the preceding entry's canonical JSON line (`None` for `seq == 1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub prev_entry_sha256: Option<String>,
    /// Optional human-readable audit detail.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
}

impl ProvenanceEntry {
    /// Serializes this entry as a single canonical key-sorted JSON line (no trailing newline).
    pub fn to_json_line(&self) -> Result<String, serde_json::Error> {
        let val = serde_json::to_value(self)?;
        serde_json::to_string(&sort_json_compact(val))
    }
}

fn sort_json_compact(val: serde_json::Value) -> serde_json::Value {
    match val {
        serde_json::Value::Object(map) => {
            let mut entries: Vec<(String, serde_json::Value)> = map
                .into_iter()
                .map(|(k, v)| (k, sort_json_compact(v)))
                .collect();
            entries.sort_by(|a, b| a.0.cmp(&b.0));
            let mut sorted = serde_json::Map::with_capacity(entries.len());
            for (k, v) in entries {
                sorted.insert(k, v);
            }
            serde_json::Value::Object(sorted)
        }
        serde_json::Value::Array(items) => {
            serde_json::Value::Array(items.into_iter().map(sort_json_compact).collect())
        }
        other => other,
    }
}

/// Parses an ALCOA+ provenance `.jsonl` stream and validates monotonic sequence numbers.
pub fn parse_provenance_jsonl(jsonl: &str) -> Result<Vec<ProvenanceEntry>, String> {
    let mut entries = Vec::new();
    for (idx, raw_line) in jsonl.lines().enumerate() {
        let trimmed = raw_line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let entry: ProvenanceEntry = serde_json::from_str(trimmed)
            .map_err(|e| format!("invalid provenance JSONL at line {}: {e}", idx + 1))?;
        entries.push(entry);
    }
    Ok(entries)
}

/// Verifies the cryptographic SHA-256 hash chain and 1-based monotonic sequence integrity of
/// an ALCOA+ provenance log.
#[must_use]
pub fn verify_provenance_chain(entries: &[ProvenanceEntry]) -> bool {
    let mut expected_prev: Option<String> = None;
    for (idx, entry) in entries.iter().enumerate() {
        if entry.seq != (idx as u64 + 1) {
            return false;
        }
        if entry.prev_entry_sha256 != expected_prev {
            return false;
        }
        let Ok(line) = entry.to_json_line() else {
            return false;
        };
        expected_prev = Some(sha256_hex(line.as_bytes()));
    }
    true
}

/// Appends a new hash-chained [`ProvenanceEntry`] onto an existing `.jsonl` buffer, verifying
/// the existing chain before appending so tampering is never silently extended.
pub fn append_provenance_jsonl(
    existing_jsonl: &str,
    timestamp_utc: impl Into<String>,
    actor: impl Into<String>,
    action: impl Into<String>,
    target_id: impl Into<String>,
    raw_sha256: Option<String>,
    detail: Option<String>,
) -> Result<(String, ProvenanceEntry), String> {
    let existing = parse_provenance_jsonl(existing_jsonl)?;
    if !verify_provenance_chain(&existing) {
        return Err("existing provenance JSONL failed hash-chain verification".to_owned());
    }
    let prev_entry_sha256 = match existing.last() {
        Some(last) => Some(sha256_hex(
            last.to_json_line()
                .map_err(|e| format!("failed to serialize previous provenance entry: {e}"))?
                .as_bytes(),
        )),
        None => None,
    };
    let entry = ProvenanceEntry {
        seq: existing.len() as u64 + 1,
        timestamp_utc: timestamp_utc.into(),
        actor: actor.into(),
        action: action.into(),
        target_id: target_id.into(),
        raw_sha256,
        prev_entry_sha256,
        detail,
    };
    let line = entry
        .to_json_line()
        .map_err(|e| format!("failed to serialize provenance entry: {e}"))?;
    let mut out = existing_jsonl.to_owned();
    if !out.is_empty() && !out.ends_with('\n') {
        out.push('\n');
    }
    out.push_str(&line);
    out.push('\n');
    Ok((out, entry))
}

/// Zoomed inset region on a 1D NMR spectrum canvas.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectrumInsetWindow {
    pub ppm_high: f64,
    pub ppm_low: f64,
    #[serde(default = "default_one_f64")]
    pub vertical_scale: f64,
}

/// Persisted interactive view state for a spectrum canvas (zoom bounds, vertical gain, insets,
/// overlaid comparison spectra, and inline chemical structure overlay toggle).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectrumViewState {
    #[serde(default = "default_ppm_high")]
    pub ppm_high: f64,
    #[serde(default = "default_ppm_low")]
    pub ppm_low: f64,
    #[serde(default = "default_one_f64")]
    pub vertical_scale: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub inset_windows: Vec<SpectrumInsetWindow>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub overlay_ids: Vec<String>,
    #[serde(default)]
    pub show_structure_overlay: bool,
}

impl Default for SpectrumViewState {
    fn default() -> Self {
        Self {
            ppm_high: default_ppm_high(),
            ppm_low: default_ppm_low(),
            vertical_scale: 1.0,
            inset_windows: Vec::new(),
            overlay_ids: Vec::new(),
            show_structure_overlay: false,
        }
    }
}

/// Counterion or solvate adduct stoichiometry attached to a parent compound (e.g., `1.4 equiv TFA`
/// quantified by `19F qNMR`), allowing bench stoichiometry/yield calculations to use the full
/// salt+solvate MW while HRMS mass verification uses the dissociated parent free-base exact mass.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SaltForm {
    /// Chemical formula or recognized counterion/solvate alias (e.g., `"TFA"`, `"C2HF3O2"`, `"HCl"`, `"H2O"`).
    pub counterion_formula: String,
    /// Human-readable counterion or solvate name (e.g., `"trifluoroacetate"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub counterion_name: Option<String>,
    /// Molar equivalents relative to `1.0` equiv of the parent compound (e.g., `1.4`).
    #[serde(default = "default_one_f64")]
    pub equivalents: f64,
    /// Analytical determination source (e.g., `"19F qNMR"`, `"elemental analysis"`, `"IC"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

impl SaltForm {
    #[must_use]
    pub fn new(counterion_formula: impl Into<String>, equivalents: f64) -> Self {
        Self {
            counterion_formula: counterion_formula.into(),
            counterion_name: None,
            equivalents,
            source: None,
        }
    }

    #[must_use]
    pub fn with_name(mut self, name: impl Into<String>) -> Self {
        self.counterion_name = Some(name.into());
        self
    }

    #[must_use]
    pub fn with_source(mut self, source: impl Into<String>) -> Self {
        self.source = Some(source.into());
        self
    }
}

#[derive(Clone, Debug, Default, Deserialize)]
struct RawCharacterizationRecord {
    #[serde(default)]
    hrms_found_mz: Option<f64>,
    #[serde(default)]
    hrms_calcd_mz: Option<f64>,
    #[serde(default)]
    hrms_delta_ppm: Option<f64>,
    #[serde(default)]
    hrms_mzml_sha256: Option<String>,
    #[serde(default)]
    hrms_verified: bool,
    #[serde(default)]
    mp_c: Option<String>,
    #[serde(default)]
    rf: Option<String>,
    #[serde(default)]
    ir_cm1: Option<String>,
    #[serde(default)]
    optical_rotation: Option<String>,
    #[serde(default)]
    ee_pct: Option<f64>,
    #[serde(default)]
    er: Option<String>,
    #[serde(default)]
    yield_pct: Option<f64>,
    #[serde(default)]
    qnmr_purity_pct: Option<f64>,
    #[serde(default)]
    experimental_paragraph: Option<String>,
}

/// Experimental physical & analytical characterization metadata for a [`Compound`].
///
/// Enforces the invariant that `hrms_verified` is strictly `false` unless an experimental
/// `hrms_found_mz` is present (`> 0`, finite) and `|hrms_delta_ppm| <= 5.0` ppm.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(from = "RawCharacterizationRecord")]
pub struct CharacterizationRecord {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms_found_mz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms_calcd_mz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms_delta_ppm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms_mzml_sha256: Option<String>,
    #[serde(default)]
    pub hrms_verified: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mp_c: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rf: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ir_cm1: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub optical_rotation: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ee_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub er: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub yield_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub qnmr_purity_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub experimental_paragraph: Option<String>,
}

impl From<RawCharacterizationRecord> for CharacterizationRecord {
    fn from(raw: RawCharacterizationRecord) -> Self {
        let mut rec = Self {
            hrms_found_mz: raw.hrms_found_mz,
            hrms_calcd_mz: raw.hrms_calcd_mz,
            hrms_delta_ppm: raw.hrms_delta_ppm,
            hrms_mzml_sha256: raw.hrms_mzml_sha256,
            hrms_verified: raw.hrms_verified,
            mp_c: raw.mp_c,
            rf: raw.rf,
            ir_cm1: raw.ir_cm1,
            optical_rotation: raw.optical_rotation,
            ee_pct: raw.ee_pct,
            er: raw.er,
            yield_pct: raw.yield_pct,
            qnmr_purity_pct: raw.qnmr_purity_pct,
            experimental_paragraph: raw.experimental_paragraph,
        };
        if rec.hrms_delta_ppm.is_none()
            && let (Some(found), Some(calcd)) = (rec.hrms_found_mz, rec.hrms_calcd_mz)
        {
            rec.hrms_delta_ppm = Self::compute_hrms_delta_ppm(found, calcd);
        }
        // Strictly enforce: never `true` unless experimental found m/z is present and |delta| <= 5.0 ppm.
        if !rec.meets_hrms_verification_criteria() {
            rec.hrms_verified = false;
        }
        rec
    }
}

impl CharacterizationRecord {
    /// Computes relative HRMS mass error `(found_mz - calcd_mz) / calcd_mz * 1e6` in ppm.
    #[must_use]
    pub fn compute_hrms_delta_ppm(found_mz: f64, calcd_mz: f64) -> Option<f64> {
        if found_mz.is_finite() && found_mz > 0.0 && calcd_mz.is_finite() && calcd_mz > 0.0 {
            let delta = ((found_mz - calcd_mz) / calcd_mz) * 1.0e6;
            delta.is_finite().then_some(delta)
        } else {
            None
        }
    }

    /// Constructs a characterization record with HRMS fields and automatically computes
    /// `hrms_delta_ppm` and strict `hrms_verified` (`|delta_ppm| <= 5.0`).
    #[must_use]
    pub fn with_hrms(
        found_mz: Option<f64>,
        calcd_mz: Option<f64>,
        mzml_sha256: Option<String>,
    ) -> Self {
        let mut rec = Self {
            hrms_found_mz: found_mz,
            hrms_calcd_mz: calcd_mz,
            hrms_mzml_sha256: mzml_sha256,
            ..Self::default()
        };
        rec.recompute_hrms();
        rec
    }

    /// Returns `true` iff experimental `hrms_found_mz` is finite and `> 0`, `hrms_delta_ppm` is
    /// finite with `|delta_ppm| <= 5.0`, and (when `hrms_calcd_mz` is present) the computed error
    /// also satisfies `|delta_ppm| <= 5.0`.
    #[must_use]
    pub fn meets_hrms_verification_criteria(&self) -> bool {
        let Some(found) = self.hrms_found_mz.filter(|f| f.is_finite() && *f > 0.0) else {
            return false;
        };
        let Some(delta) = self
            .hrms_delta_ppm
            .filter(|d| d.is_finite() && d.abs() <= MAX_HRMS_VERIFIED_DELTA_PPM)
        else {
            return false;
        };
        if let Some(calcd) = self.hrms_calcd_mz {
            let Some(actual_delta) = Self::compute_hrms_delta_ppm(found, calcd) else {
                return false;
            };
            if actual_delta.abs() > MAX_HRMS_VERIFIED_DELTA_PPM
                || (actual_delta - delta).abs() > 0.05
            {
                return false;
            }
        }
        true
    }

    /// Recomputes `hrms_delta_ppm` (when both `hrms_found_mz` and `hrms_calcd_mz` are present)
    /// and updates `hrms_verified` strictly according to `|delta_ppm| <= 5.0`.
    pub fn recompute_hrms(&mut self) {
        if let (Some(found), Some(calcd)) = (self.hrms_found_mz, self.hrms_calcd_mz) {
            self.hrms_delta_ppm = Self::compute_hrms_delta_ppm(found, calcd);
        }
        self.hrms_verified = self.meets_hrms_verification_criteria();
    }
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
    /// Preserved SAR / SDF assay & registry tags (`IC50`, `Batch_ID`, `ELN_ID`, `Purity`, etc.).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub properties: BTreeMap<String, String>,
    /// Physical & spectroscopic characterization data (HRMS, mp, Rf, IR, `[α]D`, ee/er, qNMR).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub characterization: Option<CharacterizationRecord>,
    /// Counterion and solvate salt stoichiometry adducts (e.g., `1.4 equiv TFA` from `19F qNMR`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub salt_forms: Vec<SaltForm>,
    /// Persisted per-spectrum view state keyed by `spectrum_id`.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub spectrum_views: BTreeMap<String, SpectrumViewState>,
    /// Display order of the attached spectra (`spectrum_id`s); empty in older files.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectrum_order: Vec<String>,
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
            properties: BTreeMap::new(),
            characterization: None,
            salt_forms: Vec::new(),
            spectrum_views: BTreeMap::new(),
            spectrum_order: Vec::new(),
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
    /// Raw 2D binary blobs keyed by validated filename key, persisted under `spectra_2d_raw/<key>`.
    #[serde(skip)]
    pub raw_2d_blobs: BTreeMap<String, Vec<u8>>,
}

impl Study {
    #[must_use]
    pub fn new(title: impl Into<String>) -> Self {
        Self {
            manifest: StudyManifest::new(title),
            style: StyleDocument::default(),
            preview_svg: None,
            compounds: BTreeMap::new(),
            raw_2d_blobs: BTreeMap::new(),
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

    /// Resolves symbolic `@ref{cmpd_id}` tokens in `text` against `self.manifest.compound_labels`.
    #[must_use]
    pub fn resolve_compound_refs(&self, text: &str) -> String {
        self.manifest.resolve_compound_refs(text)
    }

    /// Atomically updates `display_label` for `compound_id` in both `self.manifest` and
    /// `self.compounds`, returning the previous display label.
    pub fn renumber_compound(
        &mut self,
        compound_id: &str,
        new_label: impl Into<String>,
    ) -> Result<String, String> {
        let label = new_label.into().trim().to_owned();
        let prev = self.manifest.renumber_compound(compound_id, &label)?;
        if let Some(cmpd) = self.compounds.get_mut(compound_id) {
            cmpd.meta.display_label = label;
        }
        Ok(prev)
    }

    /// Atomically applies a batch of `(compound_id, new_label)` renumberings (including swaps)
    /// across `self.manifest` and `self.compounds`.
    pub fn renumber_compounds_atomic(
        &mut self,
        updates: &[(String, String)],
    ) -> Result<(), String> {
        self.manifest.renumber_compounds_atomic(updates)?;
        for (cid, raw_label) in updates {
            if let Some(cmpd) = self.compounds.get_mut(cid) {
                cmpd.meta.display_label = raw_label.trim().to_owned();
            }
        }
        Ok(())
    }
}

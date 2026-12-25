//! `bondsmith-cli`: Headless CLI engine, metadata-only local PhD Vault indexer,
//! deterministic JSON/Python macro recorder, and semantic study/structure/`DspRecipe` diff engine.

pub mod diff;
pub mod macro_recorder;
pub mod vault;

use std::collections::{BTreeSet, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use chem_layout::FontRegistry;
use chem_model::si_docx::{
    CompoundExperimentalEntry, ExperimentalDocxJournal, ExperimentalDocxSpec, HrmsSpec, Nmr1DSpec,
    NmrPeakSpec, generate_experimental_docx,
};
use chem_model::stoich::calculate_scene_formula;
use chem_model::{
    Compound, FontWeight, JournalStyle, StyleGeometry, StylePage, StyleTypography, Study,
    load_chem_dir, load_chemz, to_canonical_json_string,
};
use chem_render::{
    AuditCompoundInput, AuditMultiplet, AuditSpectrumInput, CoupledMultipletPair, HardBlocker,
    LatexCompoundMacro, PhysicsAdvisory, QnmrAcquisitionClaim, RenderError, SiCompoundEntry,
    SiJournalPreset, StudyAuditInput, StudyAuditReport, SupportingInfoDocument,
    compile_supporting_info_pdf, generate_overleaf_compounds_sty, run_pre_submission_audit,
};
use nmr_dsp::pipeline2d::Pipeline2D;
use nmr_dsp::{DspRecipe1D, NmrDspError, Pipeline1D};
use serde::{Deserialize, Serialize};
use spectra_io::bruker2d::{Bruker2D, is_2d_experiment_dir};
use spectra_io::{Bruker1D, SpectraIoError, find_file_case_insensitive};
use thiserror::Error;

pub use diff::{
    AtomChange, BondChange, CompoundDiff, CompoundRenumbering, DspRecipeDiff, IntegralBoundDelta,
    SceneDiff, SnapshotDiffReport, SpectrumDiff, StereocenterDelta, StudyDiffReport,
    diff_dsp_recipes, diff_scenes, diff_snapshots, diff_studies,
};
pub use macro_recorder::{
    BondSmithMacro, MACRO_SCHEMA_VERSION, MacroError, MacroRecorder, MacroStep,
    compile_macro_to_recipe_1d, compile_macro_to_recipe_2d, emit_cli_shell_script,
    emit_python_replay_script, replay_macro_1d, replay_macro_2d,
};
pub use vault::{
    Fingerprint128, MAX_VAULT_CRAWL_DEPTH, MAX_VAULT_TEXT_HEADER_BYTES, VAULT_INDEX_SCHEMA_VERSION,
    VaultEntry, VaultEntryKind, VaultError, VaultIndex, VaultIndexStats, VaultQuery,
    VaultSearchResult, fingerprint_scene_graph, fingerprint_smiles,
};

/// Errors returned by headless `bondsmith` CLI operations.
#[derive(Debug, Error)]
pub enum CliError {
    #[error("I/O error at `{path}`: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("JSON error: {0}")]
    Json(#[from] serde_json::Error),
    #[error("vault error: {0}")]
    Vault(#[from] VaultError),
    #[error("macro error: {0}")]
    Macro(#[from] MacroError),
    #[error("study package error: {0}")]
    Package(#[from] chem_model::PackageError),
    #[error("NMR I/O error: {0}")]
    SpectraIo(#[from] SpectraIoError),
    #[error("NMR DSP error: {0}")]
    Dsp(#[from] NmrDspError),
    #[error("render error: {0}")]
    Render(#[from] RenderError),
    #[error("{0}")]
    InvalidInput(String),
}

// =================================================================================================
// Study Loader (.chem/, .chemz, or canonical Study JSON)
// =================================================================================================

/// Loads a [`Study`] from a `.chem/` directory, `.chemz` ZIP archive, or JSON file.
pub fn load_study(path: impl AsRef<Path>) -> Result<Study, CliError> {
    let path = path.as_ref();
    if path.is_dir() {
        return Ok(load_chem_dir(path)?);
    }
    if path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("chemz"))
    {
        return Ok(load_chemz(path)?);
    }
    let text = fs::read_to_string(path).map_err(|source| CliError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(serde_json::from_str(&text)?)
}

// =================================================================================================
// Pre-Submission Audit (`bondsmith audit`)
// =================================================================================================

/// Serializable JSON wrapper for a [`HardBlocker`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CliHardBlocker {
    pub kind: String,
    pub compound_id: String,
    pub compound_label: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peer_compound_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peer_spectrum_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub measured_value: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub threshold_value: Option<f64>,
    pub message: String,
}

impl From<&HardBlocker> for CliHardBlocker {
    fn from(b: &HardBlocker) -> Self {
        Self {
            kind: format!("{:?}", b.kind),
            compound_id: b.compound_id.clone(),
            compound_label: b.compound_label.clone(),
            spectrum_id: b.spectrum_id.clone(),
            peer_compound_id: b.peer_compound_id.clone(),
            peer_spectrum_id: b.peer_spectrum_id.clone(),
            measured_value: b.measured_value,
            threshold_value: b.threshold_value,
            message: b.message.clone(),
        }
    }
}

/// Serializable JSON wrapper for a [`PhysicsAdvisory`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CliPhysicsAdvisory {
    pub kind: String,
    pub compound_id: String,
    pub compound_label: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum_id: Option<String>,
    pub message: String,
    pub overridden: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub override_author: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub override_rationale: Option<String>,
}

impl From<&PhysicsAdvisory> for CliPhysicsAdvisory {
    fn from(a: &PhysicsAdvisory) -> Self {
        Self {
            kind: format!("{:?}", a.kind),
            compound_id: a.compound_id.clone(),
            compound_label: a.compound_label.clone(),
            spectrum_id: a.spectrum_id.clone(),
            message: a.message.clone(),
            overridden: a.overridden,
            override_author: a.override_author.clone(),
            override_rationale: a.override_rationale.clone(),
        }
    }
}

/// Serializable JSON wrapper for a raw FID provenance row.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CliFidProvenance {
    pub compound_id: String,
    pub compound_label: String,
    pub spectrum_id: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    pub vendor: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_ref: Option<String>,
    pub raw_sha256: String,
}

/// Canonical JSON output emitted by `bondsmith audit --json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CliAuditReport {
    pub is_submittable: bool,
    pub exit_code: i32,
    pub hard_blocker_count: usize,
    pub physics_advisory_count: usize,
    pub hard_blockers: Vec<CliHardBlocker>,
    pub physics_advisories: Vec<CliPhysicsAdvisory>,
    pub provenance_records: Vec<CliFidProvenance>,
    pub audit_summary_markdown: String,
}

impl CliAuditReport {
    /// Converts a [`StudyAuditReport`] into a canonical serializable report.
    #[must_use]
    pub fn from_report(report: &StudyAuditReport) -> Self {
        Self {
            is_submittable: report.is_submittable,
            exit_code: if report.is_submittable { 0 } else { 2 },
            hard_blocker_count: report.hard_blockers.len(),
            physics_advisory_count: report.physics_advisories.len(),
            hard_blockers: report.hard_blockers.iter().map(CliHardBlocker::from).collect(),
            physics_advisories: report
                .physics_advisories
                .iter()
                .map(CliPhysicsAdvisory::from)
                .collect(),
            provenance_records: report
                .provenance_records
                .iter()
                .map(|r| CliFidProvenance {
                    compound_id: r.compound_id.clone(),
                    compound_label: r.compound_label.clone(),
                    spectrum_id: r.spectrum_id.clone(),
                    nucleus: r.nucleus.clone(),
                    spectrometer_mhz: r.spectrometer_mhz,
                    solvent: r.solvent.clone(),
                    vendor: r.vendor.clone(),
                    raw_ref: r.raw_ref.clone(),
                    raw_sha256: r.raw_sha256.clone(),
                })
                .collect(),
            audit_summary_markdown: report.audit_summary_markdown.clone(),
        }
    }
}

/// Optional direct JSON representation of [`StudyAuditInput`] accepted by `bondsmith audit`.
#[derive(Clone, Debug, Deserialize)]
struct DirectAuditInputJson {
    #[serde(default)]
    study_title: String,
    compounds: Vec<DirectAuditCompoundJson>,
}

#[derive(Clone, Debug, Deserialize)]
struct DirectAuditCompoundJson {
    compound_id: String,
    #[serde(default)]
    display_label: String,
    #[serde(default)]
    name: String,
    #[serde(default)]
    formula: Option<String>,
    #[serde(default)]
    structure: chem_model::SceneGraph,
    #[serde(default)]
    hrms_calcd_mz: Option<f64>,
    #[serde(default)]
    hrms_found_mz: Option<f64>,
    #[serde(default)]
    optical_rotation_provided: bool,
    #[serde(default)]
    chiral_authentication_provided: bool,
    #[serde(default)]
    disclosed_impurities: Vec<String>,
    #[serde(default)]
    assignments: Vec<chem_model::AssignmentLink>,
    #[serde(default)]
    spectra: Vec<DirectAuditSpectrumJson>,
}

#[derive(Clone, Debug, Deserialize)]
struct DirectAuditSpectrumJson {
    spectrum_id: String,
    nucleus: String,
    #[serde(default = "default_500_mhz")]
    spectrometer_mhz: f64,
    #[serde(default)]
    solvent: Option<String>,
    #[serde(default = "default_bruker_vendor")]
    vendor: String,
    #[serde(default)]
    raw_ref: Option<String>,
    #[serde(default)]
    raw_sha256: String,
    #[serde(default)]
    ppm_axis: Vec<f64>,
    #[serde(default)]
    intensities: Vec<f64>,
    #[serde(default)]
    digital_res_hz: Option<f64>,
    #[serde(default)]
    multiplets: Vec<DirectAuditMultipletJson>,
    #[serde(default)]
    peak_ids: Vec<String>,
    #[serde(default)]
    cross_peak_ids: Vec<String>,
    #[serde(default)]
    qnmr_claim: Option<DirectQnmrJson>,
    #[serde(default)]
    coupled_pairs: Vec<DirectCoupledPairJson>,
}

#[derive(Clone, Debug, Deserialize)]
struct DirectAuditMultipletJson {
    id: String,
    ppm_center: f64,
    ppm_high: f64,
    ppm_low: f64,
    #[serde(default)]
    n_h: Option<f64>,
    #[serde(default)]
    multiplicity: String,
    #[serde(default)]
    j_hz: Vec<f64>,
    #[serde(default)]
    label: Option<String>,
}

#[derive(Clone, Debug, Deserialize)]
struct DirectQnmrJson {
    d1_s: f64,
    aq_s: f64,
    longest_t1_s: f64,
    #[serde(default)]
    internal_standard: Option<String>,
}

#[derive(Clone, Debug, Deserialize)]
struct DirectCoupledPairJson {
    multiplet_a_id: String,
    label_a: String,
    j_a_hz: f64,
    multiplet_b_id: String,
    label_b: String,
    j_b_hz: f64,
}

const fn default_500_mhz() -> f64 {
    500.0
}

fn default_bruker_vendor() -> String {
    "bruker".to_owned()
}

/// Converts a canonical [`Study`] into a [`StudyAuditInput`], hydrating HRMS, optical rotation,
/// chiral authentication, and disclosed impurities from `compound.meta.characterization` and
/// `compound.meta.properties`.
#[must_use]
pub fn study_to_audit_input(study: &Study) -> StudyAuditInput {
    let mut input = StudyAuditInput::from_study(study);
    for cmpd_in in &mut input.compounds {
        if let Some(cmpd) = study.compounds.get(&cmpd_in.compound_id) {
            hydrate_audit_compound_from_study(cmpd_in, cmpd);
        }
    }
    input
}

fn hydrate_audit_compound_from_study(target: &mut AuditCompoundInput, cmpd: &Compound) {
    if let Some(ref char_rec) = cmpd.meta.characterization {
        if char_rec.hrms_calcd_mz.is_some() {
            target.hrms_calcd_mz = char_rec.hrms_calcd_mz;
        }
        if char_rec.hrms_found_mz.is_some() {
            target.hrms_found_mz = char_rec.hrms_found_mz;
        }
        if char_rec
            .optical_rotation
            .as_deref()
            .is_some_and(|s| !s.trim().is_empty())
        {
            target.optical_rotation_provided = true;
        }
        if char_rec.ee_pct.is_some()
            || char_rec
                .er
                .as_deref()
                .is_some_and(|s| !s.trim().is_empty())
        {
            target.chiral_authentication_provided = true;
        }
    }
    let parse_prop_f64 = |keys: &[&str]| -> Option<f64> {
        keys.iter()
            .find_map(|k| cmpd.meta.properties.get(*k))
            .and_then(|v| v.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v > 0.0)
    };
    if target.hrms_calcd_mz.is_none() {
        target.hrms_calcd_mz = parse_prop_f64(&["hrms_calcd_mz", "hrms_calcd"])
            .or(cmpd.meta.exact_mass);
    }
    if target.hrms_found_mz.is_none() {
        target.hrms_found_mz = parse_prop_f64(&["hrms_found_mz", "hrms_found"]);
    }
    if let Some(v) = cmpd.meta.properties.get("optical_rotation_provided")
        && v.eq_ignore_ascii_case("true")
    {
        target.optical_rotation_provided = true;
    }
    if let Some(v) = cmpd.meta.properties.get("chiral_authentication_provided")
        && v.eq_ignore_ascii_case("true")
    {
        target.chiral_authentication_provided = true;
    }
    if let Some(raw_imp) = cmpd.meta.properties.get("disclosed_impurities") {
        for tok in raw_imp.split([',', ';']) {
            let t = tok.trim();
            if !t.is_empty() {
                target.disclosed_impurities.push(t.to_owned());
            }
        }
    }
}

/// Loads a `.chemz`, `.chem/`, canonical `Study` JSON, or direct audit JSON file and runs
/// [`run_pre_submission_audit`].
pub fn audit_path(path: impl AsRef<Path>) -> Result<(StudyAuditReport, CliAuditReport), CliError> {
    let path = path.as_ref();
    let audit_input = if path.is_dir()
        || path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("chemz"))
    {
        let study = load_study(path)?;
        study_to_audit_input(&study)
    } else {
        let text = fs::read_to_string(path).map_err(|source| CliError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        if let Ok(study) = serde_json::from_str::<Study>(&text) {
            study_to_audit_input(&study)
        } else {
            let direct: DirectAuditInputJson = serde_json::from_str(&text)?;
            direct_json_to_audit_input(direct)
        }
    };

    let report = run_pre_submission_audit(&audit_input);
    let cli_report = CliAuditReport::from_report(&report);
    Ok((report, cli_report))
}

fn direct_json_to_audit_input(raw: DirectAuditInputJson) -> StudyAuditInput {
    StudyAuditInput {
        study_title: raw.study_title,
        compounds: raw
            .compounds
            .into_iter()
            .map(|c| AuditCompoundInput {
                compound_id: c.compound_id,
                display_label: c.display_label,
                name: c.name,
                formula: c.formula,
                structure: c.structure,
                hrms_calcd_mz: c.hrms_calcd_mz,
                hrms_found_mz: c.hrms_found_mz,
                optical_rotation_provided: c.optical_rotation_provided,
                chiral_authentication_provided: c.chiral_authentication_provided,
                disclosed_impurities: c.disclosed_impurities,
                assignments: c.assignments,
                spectra: c
                    .spectra
                    .into_iter()
                    .map(|s| AuditSpectrumInput {
                        spectrum_id: s.spectrum_id,
                        nucleus: s.nucleus,
                        spectrometer_mhz: s.spectrometer_mhz,
                        solvent: s.solvent,
                        vendor: s.vendor,
                        raw_ref: s.raw_ref,
                        raw_sha256: s.raw_sha256,
                        ppm_axis: s.ppm_axis,
                        intensities: s.intensities,
                        digital_res_hz: s.digital_res_hz,
                        multiplets: s
                            .multiplets
                            .into_iter()
                            .map(|m| AuditMultiplet {
                                id: m.id,
                                ppm_center: m.ppm_center,
                                ppm_high: m.ppm_high,
                                ppm_low: m.ppm_low,
                                n_h: m.n_h,
                                multiplicity: m.multiplicity,
                                j_hz: m.j_hz,
                                label: m.label,
                            })
                            .collect(),
                        peak_ids: s.peak_ids,
                        cross_peak_ids: s.cross_peak_ids,
                        qnmr_claim: s.qnmr_claim.map(|q| QnmrAcquisitionClaim {
                            d1_s: q.d1_s,
                            aq_s: q.aq_s,
                            longest_t1_s: q.longest_t1_s,
                            internal_standard: q.internal_standard,
                        }),
                        coupled_pairs: s
                            .coupled_pairs
                            .into_iter()
                            .map(|p| CoupledMultipletPair {
                                multiplet_a_id: p.multiplet_a_id,
                                label_a: p.label_a,
                                j_a_hz: p.j_a_hz,
                                multiplet_b_id: p.multiplet_b_id,
                                label_b: p.label_b,
                                j_b_hz: p.j_b_hz,
                            })
                            .collect(),
                    })
                    .collect(),
            })
            .collect(),
        advisory_overrides: Vec::new(),
    }
}

// =================================================================================================
// Headless Deterministic Batch NMR Processor (`bondsmith batch`)
// =================================================================================================

/// Per-dataset result emitted by [`run_batch`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BatchDatasetReport {
    pub rel_path: String,
    pub dimension: String,
    pub nucleus: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f1_nucleus: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulse_program: Option<String>,
    pub points_f2: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points_f1: Option<usize>,
    pub offset_ppm_f2: f64,
    pub sw_ppm_f2: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ph0_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ph1_deg: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub noise_sigma: Option<f64>,
    pub stage_digest_hex: String,
}

/// Summary emitted by [`run_batch`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BatchSummary {
    pub root_dir: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub macro_name: Option<String>,
    pub processed_1d: usize,
    pub processed_2d: usize,
    pub failed_count: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub errors: Vec<String>,
    pub datasets: Vec<BatchDatasetReport>,
}

/// Deterministically discovers and processes all 1D and 2D Bruker NMR directories under `root_dir`.
pub fn run_batch(
    root_dir: impl AsRef<Path>,
    macro_path: Option<&Path>,
    out_json: Option<&Path>,
) -> Result<BatchSummary, CliError> {
    let root = root_dir.as_ref();
    if !root.is_dir() {
        return Err(CliError::InvalidInput(format!(
            "batch input directory does not exist: `{}`",
            root.display()
        )));
    }
    let canonical_root = fs::canonicalize(root).unwrap_or_else(|_| root.to_path_buf());
    let macro_def = macro_path.map(BondSmithMacro::load).transpose()?;

    let mut targets: Vec<(String, PathBuf, bool)> = Vec::new();
    let mut visited: HashSet<PathBuf> = HashSet::new();
    discover_bruker_dirs(&canonical_root, &canonical_root, 0, &mut visited, &mut targets);
    targets.sort_by(|a, b| a.0.cmp(&b.0));

    let mut pipe_1d = Pipeline1D::new();
    let mut pipe_2d = Pipeline2D::new();
    let mut datasets = Vec::with_capacity(targets.len());
    let mut errors = Vec::new();
    let mut processed_1d = 0usize;
    let mut processed_2d = 0usize;

    for (rel_path, dir, is_2d) in targets {
        if is_2d {
            match Bruker2D::read(&dir) {
                Ok(exp) => {
                    let proc_res = match macro_def.as_ref() {
                        Some(m) => replay_macro_2d(m, &exp, &mut pipe_2d).map_err(CliError::from),
                        None => pipe_2d
                            .process_bruker2d(&exp, None)
                            .map_err(CliError::from),
                    };
                    match proc_res {
                        Ok(proc2d) => {
                            processed_2d += 1;
                            let offset_ppm = proc2d.f2_ppm_axis.first().copied().unwrap_or(0.0);
                            let sw_ppm = proc2d
                                .f2_ppm_axis
                                .last()
                                .map(|&last| (offset_ppm - last).abs())
                                .unwrap_or(0.0);
                            datasets.push(BatchDatasetReport {
                                rel_path,
                                dimension: "2D".to_owned(),
                                nucleus: exp.acqus.nuc1.clone(),
                                f1_nucleus: Some(exp.acqu2s.nuc1.clone()),
                                solvent: (!exp.acqus.solvent.trim().is_empty())
                                    .then(|| exp.acqus.solvent.clone()),
                                pulse_program: (!exp.acqus.pulprog.trim().is_empty())
                                    .then(|| exp.acqus.pulprog.clone()),
                                points_f2: proc2d.cols_f2,
                                points_f1: Some(proc2d.rows_f1),
                                offset_ppm_f2: offset_ppm,
                                sw_ppm_f2: sw_ppm,
                                ph0_deg: None,
                                ph1_deg: None,
                                noise_sigma: Some(proc2d.noise_sigma),
                                stage_digest_hex: bytes_to_hex(&proc2d.recipe_hash),
                            });
                        }
                        Err(e) => errors.push(format!("{rel_path}: {e}")),
                    }
                }
                Err(e) => errors.push(format!("{rel_path}: {e}")),
            }
        } else {
            match Bruker1D::read(&dir) {
                Ok(exp) => {
                    let proc_res = match macro_def.as_ref() {
                        Some(m) => replay_macro_1d(m, &exp, &mut pipe_1d).map_err(CliError::from),
                        None => {
                            let recipe = DspRecipe1D::for_experiment(&exp);
                            pipe_1d
                                .process_bruker(&exp, &recipe)
                                .map_err(CliError::from)
                        }
                    };
                    match proc_res {
                        Ok(proc1d) => {
                            processed_1d += 1;
                            datasets.push(BatchDatasetReport {
                                rel_path,
                                dimension: "1D".to_owned(),
                                nucleus: exp.acqus.nuc1.clone(),
                                f1_nucleus: None,
                                solvent: (!exp.acqus.solvent.trim().is_empty())
                                    .then(|| exp.acqus.solvent.clone()),
                                pulse_program: (!exp.acqus.pulprog.trim().is_empty())
                                    .then(|| exp.acqus.pulprog.clone()),
                                points_f2: proc1d.real.len(),
                                points_f1: None,
                                offset_ppm_f2: proc1d.offset_ppm,
                                sw_ppm_f2: proc1d.sw_ppm,
                                ph0_deg: Some(proc1d.phase.ph0_deg),
                                ph1_deg: Some(proc1d.phase.ph1_deg),
                                noise_sigma: None,
                                stage_digest_hex: bytes_to_hex(&proc1d.stage_blake3),
                            });
                        }
                        Err(e) => errors.push(format!("{rel_path}: {e}")),
                    }
                }
                Err(e) => errors.push(format!("{rel_path}: {e}")),
            }
        }
    }

    let summary = BatchSummary {
        root_dir: canonical_root.display().to_string(),
        macro_name: macro_def.map(|m| m.name),
        processed_1d,
        processed_2d,
        failed_count: errors.len(),
        errors,
        datasets,
    };

    if let Some(dest) = out_json {
        let json = to_canonical_json_string(&summary)?;
        write_file_atomic(dest, json.as_bytes())?;
    }

    Ok(summary)
}

fn discover_bruker_dirs(
    root: &Path,
    dir: &Path,
    depth: usize,
    visited: &mut HashSet<PathBuf>,
    out: &mut Vec<(String, PathBuf, bool)>,
) {
    if depth > MAX_VAULT_CRAWL_DEPTH {
        return;
    }
    let canonical = fs::canonicalize(dir).unwrap_or_else(|_| dir.to_path_buf());
    if !visited.insert(canonical) {
        return;
    }

    let rel = dir
        .strip_prefix(root)
        .unwrap_or(dir)
        .components()
        .map(|c| c.as_os_str().to_string_lossy())
        .collect::<Vec<_>>()
        .join("/");
    let rel_label = if rel.is_empty() { ".".to_owned() } else { rel };

    if is_2d_experiment_dir(dir) && find_file_case_insensitive(dir, "ser").is_some() {
        out.push((rel_label, dir.to_path_buf(), true));
        return;
    }
    if find_file_case_insensitive(dir, "acqus").is_some()
        && find_file_case_insensitive(dir, "fid").is_some()
        && find_file_case_insensitive(dir, "acqu2s").is_none()
    {
        out.push((rel_label, dir.to_path_buf(), false));
        return;
    }

    let Ok(rd) = fs::read_dir(dir) else {
        return;
    };
    let mut subdirs: Vec<(String, PathBuf)> = Vec::new();
    for item in rd.flatten() {
        let Ok(ft) = item.file_type() else { continue };
        if ft.is_dir() && !ft.is_symlink() {
            let name = item.file_name().to_string_lossy().into_owned();
            if !name.starts_with('.') && !name.eq_ignore_ascii_case("pdata") {
                subdirs.push((name, item.path()));
            }
        }
    }
    subdirs.sort_by(|a, b| a.0.cmp(&b.0));
    for (_, sub) in subdirs {
        discover_bruker_dirs(root, &sub, depth + 1, visited, out);
    }
}

fn bytes_to_hex(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(bytes.len() * 2);
    for b in bytes {
        use std::fmt::Write as _;
        let _ = write!(out, "{b:02x}");
    }
    out
}

// =================================================================================================
// Study Diff (`bondsmith diff`)
// =================================================================================================

/// Loads two studies (`.chem/`, `.chemz`, or canonical `Study` JSON) and computes their semantic diff.
pub fn diff_paths(
    path_a: impl AsRef<Path>,
    path_b: impl AsRef<Path>,
) -> Result<StudyDiffReport, CliError> {
    let study_a = load_study(path_a)?;
    let study_b = load_study(path_b)?;
    Ok(diff_studies(&study_a, &study_b))
}

// =================================================================================================
// Supporting Information Compiler (`bondsmith compile-si`)
// =================================================================================================

/// Output summary emitted by [`compile_si_from_study_path`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CompileSiSummary {
    pub study_title: String,
    pub compounds_compiled: usize,
    pub pdf_path: String,
    pub pdf_bytes: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub docx_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub docx_bytes: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sty_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sty_bytes: Option<usize>,
}

/// Compiles a study (`.chem/`, `.chemz`, or `Study` JSON) into strict PDF 1.4 Supporting
/// Information (`out_pdf`), and optionally OOXML `.docx` (`out_docx`) and Overleaf `.sty` (`out_sty`).
pub fn compile_si_from_study_path(
    study_path: impl AsRef<Path>,
    out_pdf: impl AsRef<Path>,
    out_docx: Option<&Path>,
    out_sty: Option<&Path>,
) -> Result<CompileSiSummary, CliError> {
    let study = load_study(study_path)?;
    let ordered = ordered_compounds(&study);
    let default_style = builtin_acs_style();

    let mut pdf_entries: Vec<SiCompoundEntry> = Vec::with_capacity(ordered.len());
    let mut docx_entries: Vec<CompoundExperimentalEntry> = Vec::with_capacity(ordered.len());
    let mut latex_macros: Vec<LatexCompoundMacro> = Vec::with_capacity(ordered.len());

    for cmpd in &ordered {
        let label = study
            .manifest
            .compound_labels
            .get(&cmpd.meta.id)
            .cloned()
            .filter(|s| !s.trim().is_empty())
            .unwrap_or_else(|| cmpd.meta.display_label.clone());
        let name = cmpd
            .meta
            .name
            .clone()
            .filter(|s| !s.trim().is_empty())
            .unwrap_or_else(|| format!("Compound {label}"));
        let summary = calculate_scene_formula(&cmpd.structure);
        let formula = cmpd
            .meta
            .formula
            .clone()
            .filter(|s| !s.trim().is_empty())
            .unwrap_or(summary.formula);
        let char_rec = cmpd.meta.characterization.as_ref();
        let hrms_calcd = char_rec
            .and_then(|c| c.hrms_calcd_mz)
            .or(cmpd.meta.exact_mass);
        let hrms_found = char_rec.and_then(|c| c.hrms_found_mz);
        let mp_c = char_rec.and_then(|c| c.mp_c.clone());
        let rf = char_rec.and_then(|c| c.rf.clone());
        let ir_cm1 = char_rec.and_then(|c| c.ir_cm1.clone());
        let exp_para = char_rec
            .and_then(|c| c.experimental_paragraph.clone())
            .or_else(|| cmpd.meta.notes.clone())
            .unwrap_or_default();

        pdf_entries.push(SiCompoundEntry {
            code: label.clone(),
            name: name.clone(),
            scene: cmpd.structure.clone(),
            style: default_style.clone(),
            formula: formula.clone(),
            hrms_calcd,
            hrms_found,
            mp_c: mp_c.clone(),
            rf,
            ir_cm1,
            experimental_paragraph: exp_para.clone(),
            spectra_1d: Vec::new(),
            spectra_2d: Vec::new(),
        });

        let mut docx_entry = CompoundExperimentalEntry::new(label.clone(), name.clone());
        if !formula.is_empty() {
            docx_entry.formula = Some(formula.clone());
        }
        if !exp_para.is_empty() {
            docx_entry.procedure = Some(exp_para);
        }
        docx_entry.melting_point = mp_c;
        if let Some(y) = char_rec.and_then(|c| c.yield_pct) {
            docx_entry.appearance_and_yield = Some(format!("{y:.0}% yield"));
        }
        if let (Some(calcd), Some(found)) = (hrms_calcd, hrms_found) {
            docx_entry.hrms = Some(HrmsSpec {
                method: "ESI-TOF".to_owned(),
                formula: if formula.is_empty() {
                    "C0".to_owned()
                } else {
                    formula.clone()
                },
                adduct: "[M + H]+".to_owned(),
                calculated_mz: calcd,
                found_mz: found,
            });
        }
        for spec in cmpd.spectra.values() {
            let nmr_spec = Nmr1DSpec {
                frequency_mhz: spec.meta.spectrometer_mhz,
                solvent: spec
                    .meta
                    .solvent
                    .clone()
                    .unwrap_or_else(|| "CDCl3".to_owned()),
                proton_decoupled: !spec.meta.nucleus.eq_ignore_ascii_case("1H"),
                peaks: spec
                    .multiplets
                    .iter()
                    .map(|m| NmrPeakSpec {
                        shift_ppm: m.ppm_center,
                        shift_range_ppm: ((m.ppm_high - m.ppm_low).abs() > 0.02)
                            .then_some((m.ppm_high, m.ppm_low)),
                        multiplicity: (!m.multiplicity.trim().is_empty())
                            .then(|| m.multiplicity.clone()),
                        j_hz: m.j_hz.clone(),
                        integral: m.n_h,
                        assignment: m.label.clone(),
                    })
                    .collect(),
                raw_text: None,
            };
            match spec.meta.nucleus.trim().to_ascii_uppercase().as_str() {
                "1H" | "H1" => docx_entry.nmr_1h = Some(nmr_spec),
                "13C" | "C13" => docx_entry.nmr_13c = Some(nmr_spec),
                "19F" | "F19" => docx_entry.nmr_19f = Some(nmr_spec),
                "31P" | "P31" => docx_entry.nmr_31p = Some(nmr_spec),
                _ => {}
            }
        }

        latex_macros.push(LatexCompoundMacro::from_experimental_entry(
            cmpd.meta.id.clone(),
            &docx_entry,
        ));
        docx_entries.push(docx_entry);
    }

    let si_doc = SupportingInfoDocument {
        manuscript_title: study.manifest.title.clone(),
        authors: Vec::new(),
        journal: SiJournalPreset::JacsAcs,
        include_toc: true,
        include_hrms_summary_table: pdf_entries
            .iter()
            .any(|e| e.hrms_calcd.is_some() || e.hrms_found.is_some()),
        compounds: pdf_entries,
    };

    let mut fonts = FontRegistry::new();
    let pdf_bytes = compile_supporting_info_pdf(&si_doc, &mut fonts)?;
    let out_pdf = out_pdf.as_ref();
    write_file_atomic(out_pdf, &pdf_bytes)?;

    let (docx_path, docx_bytes) = if let Some(dp) = out_docx {
        let docx_spec = ExperimentalDocxSpec {
            title: format!("Supporting Information — {}", study.manifest.title),
            subtitle: None,
            general_methods: None,
            journal: ExperimentalDocxJournal::JacsAcs,
            compounds: docx_entries,
            include_hrms_summary_table: true,
        };
        let bytes = generate_experimental_docx(&docx_spec).map_err(CliError::InvalidInput)?;
        write_file_atomic(dp, &bytes)?;
        (Some(dp.display().to_string()), Some(bytes.len()))
    } else {
        (None, None)
    };

    let (sty_path, sty_bytes) = if let Some(sp) = out_sty {
        let sty_text = generate_overleaf_compounds_sty(&latex_macros);
        write_file_atomic(sp, sty_text.as_bytes())?;
        (Some(sp.display().to_string()), Some(sty_text.len()))
    } else {
        (None, None)
    };

    let compounds_compiled = ordered.len();
    Ok(CompileSiSummary {
        study_title: study.manifest.title,
        compounds_compiled,
        pdf_path: out_pdf.display().to_string(),
        pdf_bytes: pdf_bytes.len(),
        docx_path,
        docx_bytes,
        sty_path,
        sty_bytes,
    })
}

fn ordered_compounds(study: &Study) -> Vec<&Compound> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(study.compounds.len());
    for cid in &study.manifest.compound_order {
        if let Some(c) = study.compounds.get(cid)
            && seen.insert(cid.as_str())
        {
            out.push(c);
        }
    }
    for (cid, c) in &study.compounds {
        if seen.insert(cid.as_str()) {
            out.push(c);
        }
    }
    out
}

fn builtin_acs_style() -> JournalStyle {
    JournalStyle {
        schema_version: 1,
        id: "acs_journal_14_4pt".to_owned(),
        name: "ACS Journal (14.4 pt)".to_owned(),
        publisher: "ACS".to_owned(),
        guideline_url: "https://pubs.acs.org".to_owned(),
        geometry: StyleGeometry {
            fixed_bond_length_pt: 14.4,
            plain_line_width_pt: 0.60,
            bold_wedge_width_pt: 2.00,
            hash_spacing_pt: 2.50,
            margin_width_pt: 1.60,
            double_bond_spacing_pct: 18.0,
            chain_angle_deg: 120.0,
        },
        typography: StyleTypography {
            atom_font_family: "Arimo".to_owned(),
            atom_font_size_pt: 10.0,
            atom_font_weight: FontWeight::Regular,
            caption_font_family: "Arimo".to_owned(),
            caption_font_size_pt: 10.0,
            caption_font_weight: FontWeight::Regular,
            math_font_family: "STIX Two Math".to_owned(),
        },
        page: StylePage {
            single_column_width_cm: Some(8.25),
            double_column_width_cm: Some(17.78),
            canvas_width_px: None,
            canvas_height_px: None,
        },
        standard_variant: None,
    }
}

fn write_file_atomic(dest: &Path, bytes: &[u8]) -> Result<(), CliError> {
    if let Some(parent) = dest.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).map_err(|source| CliError::Io {
            path: parent.to_path_buf(),
            source,
        })?;
    }
    let tmp_name = format!(
        ".{}.tmp-{}",
        dest.file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("bondsmith-out"),
        std::process::id()
    );
    let tmp_path = dest.with_file_name(tmp_name);
    fs::write(&tmp_path, bytes).map_err(|source| CliError::Io {
        path: tmp_path.clone(),
        source,
    })?;
    fs::rename(&tmp_path, dest).map_err(|source| {
        let _ = fs::remove_file(&tmp_path);
        CliError::Io {
            path: dest.to_path_buf(),
            source,
        }
    })?;
    Ok(())
}

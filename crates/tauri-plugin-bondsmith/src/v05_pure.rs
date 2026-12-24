//! Pure-Rust v0.5 compute commands shared by `tauri-plugin-bondsmith` and `bondsmith-wasm`.
//!
//! All six operations (`chem_export_chemfig`, `chem_export_nmredata`, `chem_export_si_docx`,
//! `chem_build_helm_biopolymer`, `nmr_detect_impurities`, `nmr_deconvolve_region`) execute
//! strictly in memory with zero OS clipboard, dialog, or direct filesystem access. Optional
//! file writes on native hosts are handled exclusively by the Tauri command wrapper after
//! OSI Vault confinement checks.

use std::time::Instant;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chem_model::helm::{BiopolymerBuildResult, BiopolymerKind, build_biopolymer};
use chem_model::nmredata::{CtfileVersion, NmreDataLevel, NmreDataRecord, export_nmredata_sdf};
use chem_model::si_docx::{
    CompoundExperimentalEntry, ExperimentalDocxJournal, ExperimentalDocxSpec, HrmsSpec, IrSpec,
    Nmr1DSpec, NmrPeakSpec, OpticalRotationSpec, RfSpec, generate_experimental_docx,
};
use chem_model::{
    Compound, DspRecipe, SceneGraph, SpectrumMeta, SpectrumRecord, is_valid_sha256_hex,
};
use chem_render::chemfig::{ChemfigOptions, export_chemfig, export_tikz_standalone};
use nmr_dsp::deconv::{
    DeconvConfig, DeconvPeak, DeconvSubtractionResult, LineShapeModel, MAX_DECONV_PEAKS,
    deconvolve_region, subtract_components_in_windows,
};
use nmr_dsp::impurities::{
    ImpurityMatch, MatchedImpurityPeak, detect_trace_impurities, impurity_exclusion_windows,
    impurity_exclusion_windows_with_options,
};
use nmr_dsp::{MultipletConfig, Peak1D, Solvent, pick_peaks_1d};
use serde::{Deserialize, Serialize};

use crate::backend::{EngineCore, LoadedBrukerSession};
use crate::draw_ops;

/// Maximum 1D spectral points accepted via explicit IPC payloads (`2 Mi` points).
pub const MAX_1D_IPC_POINTS: usize = 2_097_152;
/// Maximum explicit 1D peaks accepted by trace-impurity detection.
pub const MAX_IPC_PEAKS: usize = 100_000;
/// Maximum compounds included in a single Supporting Information DOCX export.
pub const MAX_SI_COMPOUNDS: usize = 256;

// =============================================================================
// 1. LaTeX chemfig / TikZ Export (`chem_export_chemfig`)
// =============================================================================

#[derive(Debug, Clone, Default, Deserialize)]
pub struct ExportChemfigRequest {
    #[serde(default)]
    pub standalone: Option<bool>,
    #[serde(default, alias = "includeSettings")]
    pub include_settings: Option<bool>,
    #[serde(default, alias = "includeColors")]
    pub include_colors: Option<bool>,
    #[serde(default, alias = "mode")]
    pub format: Option<String>,
    /// Handled by the frontend / `plugin:osi-platform` after receiving `latex`.
    #[serde(default, alias = "copyToClipboard")]
    pub copy_to_clipboard: Option<bool>,
    #[serde(default, alias = "sceneOverride")]
    pub scene_override: Option<SceneGraph>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ExportChemfigResult {
    pub ok: bool,
    pub latex: String,
    pub format: String,
    pub standalone: bool,
    pub warnings: Vec<String>,
    pub elapsed_ms: f64,
}

/// Exports the active scene (or `req.scene_override`) as editable LaTeX `chemfig` or exact
/// standalone TikZ source.
pub fn run_export_chemfig(
    engine: &EngineCore,
    req: &ExportChemfigRequest,
) -> Result<ExportChemfigResult, String> {
    let started = Instant::now();
    let scene = req.scene_override.as_ref().unwrap_or(&engine.scene);
    scene
        .validate()
        .map_err(|e| format!("invalid scene for LaTeX export: {e}"))?;

    let raw_fmt = req
        .format
        .as_deref()
        .unwrap_or("chemfig")
        .trim()
        .to_ascii_lowercase();
    let (format, standalone, latex) = match raw_fmt.as_str() {
        "" | "chemfig" => {
            let standalone = req.standalone.unwrap_or(false);
            let opts = ChemfigOptions {
                standalone,
                include_settings: req.include_settings.unwrap_or(true),
                include_colors: req.include_colors.unwrap_or(true),
            };
            (
                "chemfig".to_owned(),
                standalone,
                export_chemfig(scene, &opts),
            )
        }
        "tikz" | "tikz_standalone" => ("tikz".to_owned(), true, export_tikz_standalone(scene)),
        other => {
            return Err(format!(
                "unsupported LaTeX export format `{other}` (expected \"chemfig\" or \"tikz\")"
            ));
        }
    };

    let warnings: Vec<String> = latex
        .lines()
        .filter_map(|line| {
            let trimmed = line.trim();
            let note = trimmed.strip_prefix("% ")?;
            if note.starts_with("Requires in the preamble")
                || note.starts_with("\\usepackage")
                || note.starts_with("\\usetikzlibrary")
            {
                None
            } else {
                Some(note.to_owned())
            }
        })
        .collect();

    Ok(ExportChemfigResult {
        ok: true,
        latex,
        format,
        standalone,
        warnings,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// =============================================================================
// 2. FAIR NMReData v2.0 Export (`chem_export_nmredata`)
// =============================================================================

#[derive(Debug, Clone, Default, Deserialize)]
pub struct ExportNmreDataRequest {
    #[serde(default, alias = "compoundId")]
    pub compound_id: Option<String>,
    #[serde(default)]
    pub title: Option<String>,
    #[serde(default)]
    pub level: Option<u8>,
    #[serde(default, alias = "ctfileVersion")]
    pub ctfile_version: Option<String>,
    #[serde(default)]
    pub solvent: Option<String>,
    #[serde(default, alias = "temperatureK")]
    pub temperature_k: Option<f64>,
    #[serde(default, alias = "includeActive1d")]
    pub include_active_1d: Option<bool>,
    #[serde(
        default,
        alias = "include_active_2d",
        alias = "include2d",
        alias = "includeActive2d"
    )]
    pub include_2d: Option<bool>,
    #[serde(default)]
    pub path: Option<String>,
    #[serde(default, alias = "recordOverride")]
    pub record_override: Option<NmreDataRecord>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ExportNmreDataResult {
    pub ok: bool,
    pub sdf_text: String,
    pub version: String,
    pub provenance_id: String,
    pub assignment_count: usize,
    pub path: Option<String>,
    pub elapsed_ms: f64,
}

fn spectrum_record_metadata_only(
    session: &LoadedBrukerSession,
    multiplets: &[chem_model::MultipletRecord],
) -> SpectrumRecord {
    let acq = &session.exp.acqus;
    let raw_sha256 = if is_valid_sha256_hex(&session.exp.digests.fid_sha256) {
        session.exp.digests.fid_sha256.clone()
    } else {
        String::new()
    };
    SpectrumRecord {
        meta: SpectrumMeta {
            id: session.spectrum_id.clone(),
            nucleus: acq.nuc1.clone(),
            spectrometer_mhz: session.processed.sf_mhz,
            solvent: (!acq.solvent.trim().is_empty()).then(|| acq.solvent.clone()),
            pulse_program: (!acq.pulprog.trim().is_empty()).then(|| acq.pulprog.clone()),
            vendor: "bruker".to_owned(),
            raw_ref: Some(session.path.to_string_lossy().into_owned()),
            raw_sha256,
        },
        recipe: DspRecipe::default(),
        multiplets: multiplets.to_vec(),
        raw_files: std::collections::BTreeMap::new(),
    }
}

fn compound_from_slot(engine: &EngineCore, slot_index: usize) -> Result<Compound, String> {
    let slot = engine
        .slots
        .get(slot_index)
        .ok_or_else(|| format!("compound slot index {slot_index} out of bounds"))?;
    let is_active = slot_index == engine.active_slot;
    let (scene, label, bruker_opt, multiplets, assignments, persisted_opt, extra_spectra) =
        if is_active {
            (
                engine.scene.clone(),
                engine.properties.label.clone(),
                engine.bruker.as_ref(),
                &engine.multiplets,
                &engine.assignments,
                engine.persisted_spectrum.as_ref(),
                &engine.extra_spectra,
            )
        } else {
            (
                slot.scene.clone(),
                slot.label.clone(),
                slot.bruker.as_ref(),
                &slot.multiplets,
                &slot.assignments,
                slot.persisted_spectrum.as_ref(),
                &slot.extra_spectra,
            )
        };

    let mut compound = Compound::new(&slot.id, &label, scene);
    if is_active {
        compound.meta.smiles =
            crate::v04_dto::clean_live_smiles(&engine.properties.smiles).map(str::to_owned);
        let key = engine.properties.inchi_key.trim();
        if crate::commands::is_valid_inchikey(key) {
            compound.meta.inchi_key = Some(key.to_owned());
        }
        if engine.properties.ciaaw_mw.is_finite() && engine.properties.ciaaw_mw > 0.0 {
            compound.meta.molecular_weight = Some(engine.properties.ciaaw_mw);
        }
        if engine.properties.codata_exact_mass.is_finite()
            && engine.properties.codata_exact_mass > 0.0
        {
            compound.meta.exact_mass = Some(engine.properties.codata_exact_mass);
        }
    } else if let Some(ref cached) = slot.cached_rdkit_props {
        compound.meta.smiles =
            crate::v04_dto::clean_live_smiles(&cached.smiles).map(str::to_owned);
        let key = cached.inchi_key.trim();
        if crate::commands::is_valid_inchikey(key) {
            compound.meta.inchi_key = Some(key.to_owned());
        }
        if cached.ciaaw_mw.is_finite() && cached.ciaaw_mw > 0.0 {
            compound.meta.molecular_weight = Some(cached.ciaaw_mw);
        }
        if cached.codata_exact_mass.is_finite() && cached.codata_exact_mass > 0.0 {
            compound.meta.exact_mass = Some(cached.codata_exact_mass);
        }
    }
    let flat = draw_ops::flatten_superatoms(&compound.structure);
    if !flat.atoms.is_empty() {
        compound.meta.formula = Some(draw_ops::composition_of(&flat).0.hill_formula());
    }
    compound.assignments = assignments.clone();

    for extra in extra_spectra {
        if let Some(ref session) = extra.live_1d {
            let rec = spectrum_record_metadata_only(session, &extra.multiplets);
            compound.spectra.insert(rec.meta.id.clone(), rec);
        } else if let Some(ref persisted) = extra.persisted {
            let mut rec = persisted.clone();
            if !extra.multiplets.is_empty() {
                rec.multiplets = extra.multiplets.clone();
            }
            compound.spectra.insert(rec.meta.id.clone(), rec);
        }
    }
    if let Some(session) = bruker_opt {
        let rec = spectrum_record_metadata_only(session, multiplets);
        compound.spectra.insert(rec.meta.id.clone(), rec);
    } else if let Some(persisted) = persisted_opt {
        let mut rec = persisted.clone();
        rec.multiplets = multiplets.clone();
        compound.spectra.insert(rec.meta.id.clone(), rec);
    }

    Ok(compound)
}

fn extract_nmredata_id(sdf: &str) -> String {
    let mut lines = sdf.lines();
    while let Some(line) = lines.next() {
        let trimmed = line.trim();
        if trimmed.eq_ignore_ascii_case(">  <NMREDATA_ID>")
            || trimmed.eq_ignore_ascii_case("> <NMREDATA_ID>")
        {
            if let Some(val) = lines.next() {
                return val.trim().to_owned();
            }
            break;
        }
    }
    String::new()
}

/// Builds a FAIR NMReData v2.0 `.sdf` document in memory (no filesystem writes).
pub fn run_export_nmredata(
    engine: &EngineCore,
    req: &ExportNmreDataRequest,
) -> Result<ExportNmreDataResult, String> {
    let started = Instant::now();
    let mut record = if let Some(override_record) = req.record_override.clone() {
        override_record
    } else {
        let slot_index = match req
            .compound_id
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(wanted) => engine
                .slots
                .iter()
                .position(|s| s.id == wanted)
                .ok_or_else(|| format!("compound `{wanted}` not found in active study"))?,
            None => engine.active_slot,
        };
        let mut compound = compound_from_slot(engine, slot_index)?;
        if req.include_active_1d == Some(false) {
            compound.spectra.clear();
            compound.assignments.clear();
        }
        NmreDataRecord::from_compound(&compound).map_err(|e| e.to_string())?
    };

    if let Some(title) = req
        .title
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        record.title = title.to_owned();
    }
    if let Some(solvent) = req
        .solvent
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        record.solvent = Some(solvent.to_owned());
    }
    if let Some(temp_k) = req.temperature_k {
        if !temp_k.is_finite() || temp_k <= 0.0 || temp_k > 1_000.0 {
            return Err(format!(
                "temperature_k must be finite and in (0, 1000] (got {temp_k})"
            ));
        }
        record.temperature_k = Some(temp_k);
    }
    if let Some(level) = req.level {
        record.level = match level {
            0 => NmreDataLevel::Level0,
            1 => NmreDataLevel::Level1,
            other => {
                return Err(format!(
                    "unsupported NMReData level `{other}` (expected 0 or 1)"
                ));
            }
        };
    }
    if let Some(ver) = req.ctfile_version.as_deref() {
        record.ctfile_version = match ver.trim().to_ascii_lowercase().as_str() {
            "auto" => CtfileVersion::Auto,
            "v2000" => CtfileVersion::V2000,
            "v3000" => CtfileVersion::V3000,
            other => {
                return Err(format!(
                    "unsupported CTfile version `{other}` (expected Auto, V2000, or V3000)"
                ));
            }
        };
    }
    if req.include_2d == Some(false) {
        record.spectra_2d.clear();
    }

    let sdf_text = export_nmredata_sdf(&record).map_err(|e| e.to_string())?;
    let provenance_id = extract_nmredata_id(&sdf_text);
    let version = if record.version.trim().is_empty() {
        chem_model::nmredata::NMREDATA_VERSION.to_owned()
    } else {
        record.version
    };
    let assignment_count = record.assignments.len();

    Ok(ExportNmreDataResult {
        ok: true,
        sdf_text,
        version,
        provenance_id,
        assignment_count,
        path: None,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// =============================================================================
// 3. Supporting Information `.docx` Export (`chem_export_si_docx`)
// =============================================================================

#[derive(Debug, Clone, Deserialize)]
#[serde(untagged)]
pub enum AuthorsInput {
    Single(String),
    Multiple(Vec<String>),
}

impl AuthorsInput {
    fn into_subtitle(self) -> Option<String> {
        let joined = match self {
            Self::Single(s) => s.trim().to_owned(),
            Self::Multiple(list) => list
                .into_iter()
                .map(|s| s.trim().to_owned())
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join(", "),
        };
        (!joined.is_empty()).then_some(joined)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxRfInputDto {
    pub value: f64,
    #[serde(default)]
    pub eluent: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxIrInputDto {
    #[serde(default)]
    pub medium: Option<String>,
    #[serde(default, alias = "wavenumbersCm1")]
    pub wavenumbers_cm1: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxOpticalRotationInputDto {
    #[serde(alias = "temperatureC")]
    pub temperature_c: f64,
    pub value: f64,
    pub concentration: f64,
    pub solvent: String,
    #[serde(default)]
    pub line: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxNmrPeakInputDto {
    #[serde(alias = "shiftPpm")]
    pub shift_ppm: f64,
    #[serde(default, alias = "shiftRangePpm")]
    pub shift_range_ppm: Option<[f64; 2]>,
    #[serde(default)]
    pub multiplicity: Option<String>,
    #[serde(default, alias = "jHz")]
    pub j_hz: Vec<f64>,
    #[serde(default)]
    pub integral: Option<f64>,
    #[serde(default)]
    pub assignment: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxNmr1DInputDto {
    #[serde(alias = "frequencyMhz")]
    pub frequency_mhz: f64,
    pub solvent: String,
    #[serde(default, alias = "protonDecoupled")]
    pub proton_decoupled: bool,
    #[serde(default)]
    pub peaks: Vec<DocxNmrPeakInputDto>,
    #[serde(default, alias = "rawText")]
    pub raw_text: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxHrmsInputDto {
    pub method: String,
    pub formula: String,
    pub adduct: String,
    #[serde(alias = "calculatedMz")]
    pub calculated_mz: f64,
    #[serde(alias = "foundMz")]
    pub found_mz: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxCompoundInputDto {
    pub label: String,
    pub name: String,
    #[serde(default)]
    pub formula: Option<String>,
    #[serde(default, alias = "appearanceAndYield")]
    pub appearance_and_yield: Option<String>,
    #[serde(default)]
    pub procedure: Option<String>,
    #[serde(default, alias = "meltingPoint")]
    pub melting_point: Option<String>,
    #[serde(default)]
    pub rf: Option<DocxRfInputDto>,
    #[serde(default)]
    pub ir: Option<DocxIrInputDto>,
    #[serde(default, alias = "opticalRotation")]
    pub optical_rotation: Option<DocxOpticalRotationInputDto>,
    #[serde(default, alias = "nmr1h", alias = "nmr1H")]
    pub nmr_1h: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr13c", alias = "nmr13C")]
    pub nmr_13c: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr19f", alias = "nmr19F")]
    pub nmr_19f: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr31p", alias = "nmr31P")]
    pub nmr_31p: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr2dSummary", alias = "nmr2DSummary")]
    pub nmr_2d_summary: Option<String>,
    #[serde(default)]
    pub hrms: Option<DocxHrmsInputDto>,
}

impl From<&DocxNmr1DInputDto> for Nmr1DSpec {
    fn from(n: &DocxNmr1DInputDto) -> Self {
        Self {
            frequency_mhz: n.frequency_mhz,
            solvent: n.solvent.clone(),
            proton_decoupled: n.proton_decoupled,
            peaks: n
                .peaks
                .iter()
                .map(|p| NmrPeakSpec {
                    shift_ppm: p.shift_ppm,
                    shift_range_ppm: p.shift_range_ppm.map(|[hi, lo]| (hi, lo)),
                    multiplicity: p.multiplicity.clone(),
                    j_hz: p.j_hz.clone(),
                    integral: p.integral,
                    assignment: p.assignment.clone(),
                })
                .collect(),
            raw_text: n.raw_text.clone(),
        }
    }
}

impl From<&DocxCompoundInputDto> for CompoundExperimentalEntry {
    fn from(c: &DocxCompoundInputDto) -> Self {
        Self {
            label: c.label.clone(),
            name: c.name.clone(),
            formula: c.formula.clone(),
            appearance_and_yield: c.appearance_and_yield.clone(),
            procedure: c.procedure.clone(),
            melting_point: c.melting_point.clone(),
            rf: c.rf.as_ref().map(|r| RfSpec {
                value: r.value,
                eluent: r.eluent.clone(),
            }),
            ir: c.ir.as_ref().map(|i| IrSpec {
                medium: i.medium.clone(),
                wavenumbers_cm1: i.wavenumbers_cm1.clone(),
            }),
            optical_rotation: c.optical_rotation.as_ref().map(|o| OpticalRotationSpec {
                temperature_c: o.temperature_c,
                value: o.value,
                concentration: o.concentration,
                solvent: o.solvent.clone(),
                line: o.line.clone().unwrap_or_else(|| "D".to_owned()),
            }),
            nmr_1h: c.nmr_1h.as_ref().map(Into::into),
            nmr_13c: c.nmr_13c.as_ref().map(Into::into),
            nmr_19f: c.nmr_19f.as_ref().map(Into::into),
            nmr_31p: c.nmr_31p.as_ref().map(Into::into),
            nmr_2d_summary: c.nmr_2d_summary.clone(),
            hrms: c.hrms.as_ref().map(|h| HrmsSpec {
                method: h.method.clone(),
                formula: h.formula.clone(),
                adduct: h.adduct.clone(),
                calculated_mz: h.calculated_mz,
                found_mz: h.found_mz,
            }),
        }
    }
}

/// Accepts either desktop `DocxCompoundInputDto` (with camelCase and snake_case aliases) or a
/// core [`CompoundExperimentalEntry`] directly.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum DocxCompoundInput {
    Dto(Box<DocxCompoundInputDto>),
    Core(Box<CompoundExperimentalEntry>),
}

impl From<&DocxCompoundInput> for CompoundExperimentalEntry {
    fn from(input: &DocxCompoundInput) -> Self {
        match input {
            DocxCompoundInput::Dto(dto) => Self::from(dto.as_ref()),
            DocxCompoundInput::Core(core) => core.as_ref().clone(),
        }
    }
}

impl From<DocxCompoundInputDto> for DocxCompoundInput {
    fn from(dto: DocxCompoundInputDto) -> Self {
        Self::Dto(Box::new(dto))
    }
}

impl From<CompoundExperimentalEntry> for DocxCompoundInput {
    fn from(core: CompoundExperimentalEntry) -> Self {
        Self::Core(Box::new(core))
    }
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct ExportSiDocxRequest {
    #[serde(default, alias = "title", alias = "manuscriptTitle")]
    pub manuscript_title: Option<String>,
    #[serde(default)]
    pub authors: Option<AuthorsInput>,
    #[serde(default)]
    pub subtitle: Option<String>,
    #[serde(default, alias = "journalStyle")]
    pub journal_style: Option<String>,
    #[serde(default, alias = "compoundIds")]
    pub compound_ids: Option<Vec<String>>,
    #[serde(default, alias = "generalMethods")]
    pub general_methods: Option<String>,
    #[serde(
        default,
        alias = "include_hrms_summary_table",
        alias = "includeHrmsTable",
        alias = "includeHrmsSummaryTable"
    )]
    pub include_hrms_table: Option<bool>,
    #[serde(default, alias = "outputPath")]
    pub output_path: Option<String>,
    /// Optional explicit structured compound entries (accepting desktop `DocxCompoundInputDto`
    /// camelCase/snake_case aliases or core `CompoundExperimentalEntry`); when omitted, entries
    /// are built from the open study's compounds.
    #[serde(default)]
    pub compounds: Option<Vec<DocxCompoundInput>>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ExportSiDocxResult {
    pub ok: bool,
    pub kind: String,
    pub output_path: String,
    pub summary: String,
    pub compound_count: usize,
    pub bytes_base64: Option<String>,
    pub warnings: Vec<String>,
    pub elapsed_ms: f64,
}

fn parse_docx_journal(raw: Option<&str>) -> Result<ExperimentalDocxJournal, String> {
    match raw
        .unwrap_or("jacs_acs")
        .trim()
        .to_ascii_lowercase()
        .as_str()
    {
        "" | "jacs_acs" | "jacs" | "acs" => Ok(ExperimentalDocxJournal::JacsAcs),
        "org_lett" | "orglett" => Ok(ExperimentalDocxJournal::OrgLett),
        "angew_wiley" | "angew" | "wiley" => Ok(ExperimentalDocxJournal::AngewWiley),
        "rsc" => Ok(ExperimentalDocxJournal::Rsc),
        "nature_chem" | "nature" => Ok(ExperimentalDocxJournal::NatureChem),
        other => Err(format!(
            "unsupported SI DOCX journal style `{other}` \
             (expected jacs_acs, org_lett, angew_wiley, rsc, or nature_chem)"
        )),
    }
}

/// Generates an OOXML Supporting Information `.docx` document in memory and returns both the
/// raw bytes and the serialized response DTO (no filesystem writes).
pub fn run_export_si_docx(
    engine: &EngineCore,
    req: &ExportSiDocxRequest,
) -> Result<(ExportSiDocxResult, Vec<u8>), String> {
    let started = Instant::now();
    let journal = parse_docx_journal(req.journal_style.as_deref())?;

    let title = req
        .manuscript_title
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or_else(|| {
            let doc = engine.document_name();
            if doc.trim().is_empty() {
                "Supporting Information - Experimental Section".to_owned()
            } else {
                format!("{doc} - Supporting Information")
            }
        });

    let subtitle = req
        .subtitle
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .or_else(|| req.authors.clone().and_then(AuthorsInput::into_subtitle));

    let mut warnings = Vec::new();
    let compounds: Vec<CompoundExperimentalEntry> = if let Some(ref explicit) = req.compounds {
        if explicit.is_empty() {
            return Err("SI DOCX export requires at least one compound entry".to_owned());
        }
        if explicit.len() > MAX_SI_COMPOUNDS {
            return Err(format!(
                "compound count {} exceeds safety limit of {MAX_SI_COMPOUNDS}",
                explicit.len()
            ));
        }
        explicit.iter().map(CompoundExperimentalEntry::from).collect()
    } else {
        let selected_indices: Vec<usize> = match req.compound_ids.as_deref() {
            Some(ids) if !ids.is_empty() => {
                let mut indices = Vec::with_capacity(ids.len());
                for wanted in ids {
                    if let Some(pos) = engine.slots.iter().position(|s| s.id == *wanted) {
                        if !indices.contains(&pos) {
                            indices.push(pos);
                        }
                    } else {
                        warnings.push(format!("compound id `{wanted}` was not found and skipped"));
                    }
                }
                if indices.is_empty() {
                    return Err(
                        "none of the requested compound_ids exist in the active study".to_owned(),
                    );
                }
                indices
            }
            _ => (0..engine.slots.len()).collect(),
        };
        if selected_indices.is_empty() {
            return Err("SI DOCX export requires at least one compound entry".to_owned());
        }
        if selected_indices.len() > MAX_SI_COMPOUNDS {
            return Err(format!(
                "compound count {} exceeds safety limit of {MAX_SI_COMPOUNDS}",
                selected_indices.len()
            ));
        }

        let mut entries = Vec::with_capacity(selected_indices.len());
        for (ord, slot_idx) in selected_indices.into_iter().enumerate() {
            let compound = compound_from_slot(engine, slot_idx)?;
            let label = if compound.meta.display_label.trim().is_empty() {
                format!("Compound {}", ord + 1)
            } else {
                compound.meta.display_label.clone()
            };
            let entry = match NmreDataRecord::from_compound(&compound) {
                Ok(rec) => CompoundExperimentalEntry::from_nmredata(&rec, label),
                Err(_) => {
                    let mut fallback = CompoundExperimentalEntry::new(label.clone(), label);
                    fallback.formula = compound.meta.formula.clone();
                    fallback
                }
            };
            entries.push(entry);
        }
        entries
    };

    let compound_count = compounds.len();
    let spec = ExperimentalDocxSpec {
        title,
        subtitle,
        general_methods: req
            .general_methods
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned),
        journal,
        compounds,
        include_hrms_summary_table: req.include_hrms_table.unwrap_or(true),
    };

    let bytes = generate_experimental_docx(&spec)?;
    let default_name = "Supporting_Information_Experimental.docx".to_owned();
    let summary = format!(
        "Exported {} OOXML experimental section for {compound_count} compound{}",
        journal.display_name(),
        if compound_count == 1 { "" } else { "s" }
    );
    let dto = ExportSiDocxResult {
        ok: true,
        kind: "docx".to_owned(),
        output_path: default_name,
        summary,
        compound_count,
        bytes_base64: Some(BASE64.encode(&bytes)),
        warnings,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    };
    Ok((dto, bytes))
}

// =============================================================================
// 4. HELM Biopolymer Builder (`chem_build_helm_biopolymer`)
// =============================================================================

#[derive(Debug, Clone, Deserialize)]
pub struct BuildHelmBiopolymerRequest {
    pub sequence: String,
    pub kind: String,
    #[serde(default)]
    pub cyclic: Option<bool>,
    #[serde(default, alias = "insertIntoCanvas")]
    pub insert_into_canvas: Option<bool>,
}

#[derive(Debug, Clone, Serialize)]
pub struct BuildHelmBiopolymerResult {
    #[serde(flatten)]
    pub result: BiopolymerBuildResult,
    pub elapsed_ms: f64,
}

fn parse_biopolymer_kind(raw: &str) -> Result<BiopolymerKind, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "peptide" => Ok(BiopolymerKind::Peptide),
        "dna" => Ok(BiopolymerKind::Dna),
        "rna" => Ok(BiopolymerKind::Rna),
        "modified_oligo" | "modifiedoligo" | "oligo" => Ok(BiopolymerKind::ModifiedOligo),
        other => Err(format!(
            "unsupported biopolymer kind `{other}` (expected peptide, dna, rna, or modified_oligo)"
        )),
    }
}

/// Builds a peptide, DNA, RNA, or modified oligonucleotide from 1-letter, 3-letter, or HELM 1.0
/// notation and optionally inserts the generated atomic scene into the active canvas.
pub fn run_build_helm_biopolymer(
    engine: &mut EngineCore,
    req: &BuildHelmBiopolymerRequest,
) -> Result<BuildHelmBiopolymerResult, String> {
    let started = Instant::now();
    let kind = parse_biopolymer_kind(&req.kind)?;
    let built = build_biopolymer(&req.sequence, kind, req.cyclic.unwrap_or(false))?;

    if req.insert_into_canvas == Some(true) && !built.scene.atoms.is_empty() {
        let mut scene = built.scene.clone();
        scene.style_id = engine.active_style_id.clone();
        let label = format!("Insert biopolymer {}", built.normalized_sequence);
        engine.commit_external_scene(scene, &label)?;
        engine.refresh_properties(false);
    }

    Ok(BuildHelmBiopolymerResult {
        result: built,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// =============================================================================
// 5. Fulmer (2010) Trace-Impurity Detector (`nmr_detect_impurities`)
// =============================================================================

#[derive(Debug, Clone, Deserialize)]
pub struct Peak1DInput {
    pub ppm: f64,
    pub intensity: f64,
    #[serde(default)]
    pub snr: Option<f64>,
    #[serde(default)]
    pub index: Option<usize>,
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct DetectNmrImpuritiesRequest {
    #[serde(default)]
    pub peaks: Option<Vec<Peak1DInput>>,
    #[serde(default)]
    pub solvent: Option<String>,
    #[serde(default)]
    pub nucleus: Option<String>,
    #[serde(default, alias = "tolerancePpm")]
    pub tolerance_ppm: Option<f64>,
    #[serde(default, alias = "minConfidence")]
    pub min_confidence: Option<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ImpurityMatchDto {
    pub compound: String,
    pub short_name: String,
    pub solvent: String,
    pub nucleus: String,
    pub matched_peaks: Vec<MatchedImpurityPeak>,
    pub matched_signal_count: usize,
    pub expected_signal_count: usize,
    pub coverage: f64,
    pub mean_abs_delta_ppm: f64,
    pub confidence: f64,
    pub multi_signal_confirmed: bool,
}

fn solvent_label(s: Solvent) -> &'static str {
    match s {
        Solvent::CdCl3 => "CDCl3",
        Solvent::DmsoD6 => "DMSO-d6",
        Solvent::Cd3Od => "CD3OD",
        Solvent::D2O => "D2O",
        Solvent::AcetoneD6 => "Acetone-d6",
        Solvent::C6D6 => "C6D6",
        Solvent::Cd2Cl2 => "CD2Cl2",
        Solvent::Cd3Cn => "CD3CN",
        Solvent::ThfD8 => "THF-d8",
        Solvent::DmfD7 => "DMF-d7",
        Solvent::TolueneD8 => "Toluene-d8",
        Solvent::PyridineD5 => "Pyridine-d5",
    }
}

impl From<&ImpurityMatch> for ImpurityMatchDto {
    fn from(m: &ImpurityMatch) -> Self {
        Self {
            compound: m.compound.clone(),
            short_name: m.short_name.clone(),
            solvent: solvent_label(m.solvent).to_owned(),
            nucleus: m.nucleus.clone(),
            matched_peaks: m.matched_peaks.clone(),
            matched_signal_count: m.matched_signal_count,
            expected_signal_count: m.expected_signal_count,
            coverage: m.coverage,
            mean_abs_delta_ppm: m.mean_abs_delta_ppm,
            confidence: m.confidence,
            multi_signal_confirmed: m.multi_signal_confirmed,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct DetectNmrImpuritiesResult {
    pub solvent: String,
    pub nucleus: String,
    pub matches: Vec<ImpurityMatchDto>,
    pub exclusion_windows: Vec<[f64; 2]>,
    pub elapsed_ms: f64,
}

/// Runs Fulmer (2010) multi-signal trace-impurity detection on explicit peaks or the active
/// 1D NMR spectrum.
pub fn run_detect_impurities(
    engine: &EngineCore,
    req: &DetectNmrImpuritiesRequest,
) -> Result<DetectNmrImpuritiesResult, String> {
    let started = Instant::now();

    let (default_solvent, default_nucleus) = if let Some(session) = engine.bruker.as_ref() {
        let solv = session.exp.acqus.solvent.trim();
        let nuc = session.exp.acqus.nuc1.trim();
        (
            if solv.is_empty() { "CDCl3" } else { solv }.to_owned(),
            if nuc.is_empty() { "1H" } else { nuc }.to_owned(),
        )
    } else if let Some(spec) = engine.persisted_spectrum.as_ref() {
        (
            spec.meta
                .solvent
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .unwrap_or("CDCl3")
                .to_owned(),
            if spec.meta.nucleus.trim().is_empty() {
                "1H".to_owned()
            } else {
                spec.meta.nucleus.trim().to_owned()
            },
        )
    } else {
        ("CDCl3".to_owned(), "1H".to_owned())
    };

    let solvent = req
        .solvent
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or(default_solvent);
    let nucleus = req
        .nucleus
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or(default_nucleus);

    let default_tol = if nucleus.to_ascii_uppercase().starts_with("13C") {
        0.50
    } else {
        0.05
    };
    let tolerance_ppm = req.tolerance_ppm.unwrap_or(default_tol);
    if !tolerance_ppm.is_finite() || tolerance_ppm <= 0.0 {
        return Err(format!(
            "tolerance_ppm ({tolerance_ppm}) must be finite and > 0"
        ));
    }

    let peaks: Vec<Peak1D> = if let Some(ref explicit) = req.peaks {
        if explicit.len() > MAX_IPC_PEAKS {
            return Err(format!(
                "peak list length {} exceeds limit of {MAX_IPC_PEAKS}",
                explicit.len()
            ));
        }
        explicit
            .iter()
            .enumerate()
            .map(|(i, p)| Peak1D {
                index: p.index.unwrap_or(i),
                ppm: p.ppm,
                hz_unrounded: p.ppm * 500.0,
                intensity: p.intensity,
                snr: p.snr.unwrap_or(10.0),
            })
            .collect()
    } else if let Some(session) = engine.bruker.as_ref() {
        let p = &session.processed;
        let mut cfg =
            MultipletConfig::for_experiment(&session.exp.acqus.nuc1, &session.exp.acqus.pulprog);
        // Keep residual solvent, water, and impurity resonances visible to the detector.
        cfg.exclude_solvent_and_ref = false;
        pick_peaks_1d(
            &p.real,
            p.offset_ppm,
            p.sw_hz,
            p.sf_mhz,
            &session.exp.acqus.solvent,
            &cfg,
        )
    } else if !engine.multiplets.is_empty() {
        engine
            .multiplets
            .iter()
            .enumerate()
            .map(|(i, m)| Peak1D {
                index: i,
                ppm: m.ppm_center,
                hz_unrounded: m.ppm_center * 500.0,
                intensity: m.raw_area.abs().max(1.0),
                snr: 10.0,
            })
            .collect()
    } else {
        return Err(
            "no 1D NMR spectrum loaded; open a spectrum or supply explicit `peaks`".to_owned(),
        );
    };

    let mut raw_matches = detect_trace_impurities(&peaks, &solvent, &nucleus, tolerance_ppm);
    if let Some(min_conf) = req.min_confidence {
        if !min_conf.is_finite() || !(0.0..=1.0).contains(&min_conf) {
            return Err(format!(
                "min_confidence ({min_conf}) must be finite and within 0.0..=1.0"
            ));
        }
        raw_matches.retain(|m| m.confidence >= min_conf);
    }

    let windows: Vec<[f64; 2]> = match req.min_confidence {
        Some(min_conf) => impurity_exclusion_windows_with_options(&raw_matches, min_conf, None),
        None => impurity_exclusion_windows(&raw_matches),
    }
    .into_iter()
    .map(|(lo, hi)| [lo, hi])
    .collect();

    let canonical_solvent = nmr_dsp::parse_solvent(&solvent)
        .map(|s| solvent_label(s).to_owned())
        .unwrap_or(solvent);
    let matches = raw_matches.iter().map(ImpurityMatchDto::from).collect();

    Ok(DetectNmrImpuritiesResult {
        solvent: canonical_solvent,
        nucleus,
        matches,
        exclusion_windows: windows,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// =============================================================================
// 6. 1D NMR Peak Line-Shape Deconvolution (`nmr_deconvolve_region`)
// =============================================================================

#[derive(Debug, Clone, Deserialize)]
pub struct DeconvolveNmrRegionRequest {
    #[serde(alias = "ppmHigh", alias = "regionHighPpm", alias = "region_high_ppm")]
    pub ppm_high: f64,
    #[serde(alias = "ppmLow", alias = "regionLowPpm", alias = "region_low_ppm")]
    pub ppm_low: f64,
    #[serde(default, alias = "ppmAxis")]
    pub ppm_axis: Option<Vec<f64>>,
    #[serde(default)]
    pub spectrum: Option<Vec<f64>>,
    #[serde(default)]
    pub model: Option<String>,
    #[serde(default, alias = "maxPeaks")]
    pub max_peaks: Option<usize>,
    #[serde(default, alias = "minSnr")]
    pub min_snr: Option<f64>,
    #[serde(default, alias = "maxIterations")]
    pub max_iterations: Option<usize>,
    #[serde(default, alias = "sfo1Mhz")]
    pub sfo1_mhz: Option<f64>,
    #[serde(default, alias = "subtractWindows")]
    pub subtract_windows: Option<Vec<[f64; 2]>>,
}

#[derive(Debug, Clone, Serialize)]
pub struct DeconvolveNmrRegionResult {
    pub components: Vec<DeconvPeak>,
    pub ppm_axis: Vec<f64>,
    pub fitted_curve: Vec<f64>,
    pub residual: Vec<f64>,
    pub residual_rms: f64,
    pub r_squared: f64,
    pub iterations: usize,
    pub converged: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub subtraction: Option<DeconvSubtractionResult>,
    pub elapsed_ms: f64,
}

fn parse_line_shape_model(raw: Option<&str>) -> Result<LineShapeModel, String> {
    match raw
        .unwrap_or("pseudo_voigt")
        .trim()
        .to_ascii_lowercase()
        .as_str()
    {
        "" | "pseudo_voigt" | "pseudovoigt" | "voigt" => Ok(LineShapeModel::PseudoVoigt),
        "lorentzian" => Ok(LineShapeModel::Lorentzian),
        "gaussian" => Ok(LineShapeModel::Gaussian),
        other => Err(format!(
            "unsupported deconvolution line shape `{other}` \
             (expected lorentzian, gaussian, or pseudo_voigt)"
        )),
    }
}

/// Runs bounded nonlinear least-squares 1D line-shape deconvolution on the active 1D NMR
/// spectrum (or explicit `ppm_axis` + `spectrum` arrays).
pub fn run_deconvolve_region(
    engine: &EngineCore,
    req: &DeconvolveNmrRegionRequest,
) -> Result<DeconvolveNmrRegionResult, String> {
    let started = Instant::now();
    if !req.ppm_high.is_finite() || !req.ppm_low.is_finite() {
        return Err("deconvolution region bounds must be finite numbers".to_owned());
    }
    let model = parse_line_shape_model(req.model.as_deref())?;

    let (ppm_axis, spectrum, default_sfo1): (Vec<f64>, Vec<f64>, f64) =
        match (&req.ppm_axis, &req.spectrum) {
            (Some(axis), Some(spec)) => {
                if axis.len() != spec.len() {
                    return Err(format!(
                        "ppm_axis length ({}) must match spectrum length ({})",
                        axis.len(),
                        spec.len()
                    ));
                }
                if axis.is_empty() {
                    return Err("ppm_axis and spectrum must not be empty".to_owned());
                }
                if axis.len() > MAX_1D_IPC_POINTS {
                    return Err(format!(
                        "1D spectrum length {} exceeds limit of {MAX_1D_IPC_POINTS}",
                        axis.len()
                    ));
                }
                (axis.clone(), spec.clone(), 0.0)
            }
            (Some(_), None) | (None, Some(_)) => {
                return Err("both `ppm_axis` and `spectrum` must be provided together".to_owned());
            }
            (None, None) => {
                let session = engine
                    .bruker
                    .as_ref()
                    .ok_or_else(|| "no 1D NMR spectrum loaded".to_owned())?;
                let p = &session.processed;
                let n = p.real.len();
                if n < 3 {
                    return Err("loaded 1D spectrum has fewer than 3 points".to_owned());
                }
                let axis: Vec<f64> = (0..n).map(|k| p.ppm_at(k as f64)).collect();
                (axis, p.real.to_vec(), p.sf_mhz)
            }
        };

    let sfo1_mhz = req.sfo1_mhz.unwrap_or(default_sfo1);
    if !sfo1_mhz.is_finite() || sfo1_mhz < 0.0 {
        return Err(format!("sfo1_mhz ({sfo1_mhz}) must be finite and >= 0"));
    }
    let min_snr = req.min_snr.unwrap_or(5.0);
    if !min_snr.is_finite() || min_snr < 0.0 {
        return Err(format!("min_snr ({min_snr}) must be finite and >= 0"));
    }
    let max_peaks = req
        .max_peaks
        .unwrap_or(MAX_DECONV_PEAKS)
        .clamp(1, MAX_DECONV_PEAKS);
    let max_iterations = req.max_iterations.unwrap_or(60).clamp(1, 500);

    let cfg = DeconvConfig {
        model,
        max_peaks,
        min_snr,
        max_iterations,
        sfo1_mhz,
    };

    let res = deconvolve_region(&ppm_axis, &spectrum, (req.ppm_high, req.ppm_low), &cfg);
    let (lo, hi) = (req.ppm_high.min(req.ppm_low), req.ppm_high.max(req.ppm_low));
    let region_ppm_axis: Vec<f64> = ppm_axis
        .iter()
        .zip(&spectrum)
        .filter_map(|(&x, _)| (x.is_finite() && x >= lo && x <= hi).then_some(x))
        .collect();

    let subtraction = req
        .subtract_windows
        .as_deref()
        .filter(|w| !w.is_empty())
        .map(|windows| {
            let pairs: Vec<(f64, f64)> = windows.iter().map(|&[a, b]| (a, b)).collect();
            let region_spec: Vec<f64> = ppm_axis
                .iter()
                .zip(&spectrum)
                .filter_map(|(&x, &y)| (x.is_finite() && x >= lo && x <= hi).then_some(y))
                .collect();
            subtract_components_in_windows(&region_ppm_axis, &region_spec, &res.components, &pairs)
        });

    Ok(DeconvolveNmrRegionResult {
        components: res.components,
        ppm_axis: region_ppm_axis,
        fitted_curve: res.fitted_curve,
        residual: res.residual,
        residual_rms: res.residual_rms,
        r_squared: res.r_squared,
        iterations: res.iterations,
        converged: res.converged,
        subtraction,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

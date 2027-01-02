//! Shared Chemistry & NMR Tool Engine used identically by in-app BYO AI providers and
//! the `bondsmith-mcp` stdio server.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::OpenOptions;
use std::io::{Read as _, Write as _};
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use chem_layout::{FontRegistry, LayoutOptions, compile_scene};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, Compound, DEFAULT_STYLE_ID, JournalStyle, LintReport,
    SceneBond, SceneGraph, StructureWarning, Study, SuperatomGroup, WarningCategory,
    WarningSeverity,
    cdx::export_cdx,
    conformer::{export_xyz, generate_conformer_3d},
    export::{export_cdxml, export_mol_v2000, export_mol_v3000, export_sdf},
    helm::{BiopolymerKind, build_biopolymer},
    import::{MAX_IMPORT_ATOMS, MAX_IMPORT_BONDS},
    load_chem_dir, load_chemz, load_styles_dir,
    naming::{
        parse_iupac_to_smiles, resolve_name_or_cas as naming_resolve_name_or_cas,
        scene_from_smiles, search_chemicals, structure_to_name,
    },
    nmredata::{
        NmreDataCoupling, NmreDataNucleus, NmreDataPeak1D, NmreDataRecord, NmreDataSpectrum1D,
        export_nmredata_sdf, export_nmredata_sdf_multi,
    },
    sha256_hex,
    si_docx::{
        CompoundExperimentalEntry, ExperimentalDocxJournal, ExperimentalDocxSpec, HrmsSpec, IrSpec,
        Nmr1DSpec, NmrPeakSpec, RfSpec, generate_experimental_docx,
    },
    stoich::{
        StoichRole, StoichRowInput, calculate_scene_formula, compute_stoichiometry,
        extract_arrow_conditions, extract_reaction_components,
    },
};
use chem_rdkit_bridge::{
    BondKind, Composition, Molecule2D,
    conformer_etkdg::{boltzmann_weights_at_temperature, generate_conformer_ensemble},
    descriptors::{
        DescriptorAtom, DescriptorBond, DescriptorGraph, compute_descriptors,
        compute_descriptors_from_graph,
    },
    isotope::{IsotopeAdduct, simulate_isotope_pattern},
};
use chem_render::{
    SvgOptions,
    chemfig::{ChemfigOptions, export_chemfig, export_tikz_standalone},
    render_pdf_1_4, render_png_600dpi, render_svg,
    si_pdf::{SiCompoundEntry, SiJournalPreset, SupportingInfoDocument, compile_supporting_info_pdf},
};
use nmr_dsp::{
    BaselineMethod, DspRecipe1D, Multiplet1D, Peak1D, Pipeline1D, Solvent,
    contour2d::{CrossPeakConfig2D, pick_cross_peaks_2d},
    deconv::{DeconvConfig, LineShapeModel, deconvolve_region},
    dft_giao::{
        BoltzmannNmrOptions, CustomDftLevel, DEFAULT_TEMPERATURE_K as DFT_DEFAULT_TEMP_K,
        DftDeckRequest, DftFunctionalPreset, Dp4CandidateInput, Dp4Computed, Dp4Hybridization,
        Dp4Level, Dp4Observation, Dp4Options, EnergySource, ExperimentalShift,
        HARTREE_TO_KCAL_MOL, LinearScalingParams, MAX_QM_CONFORMERS, MAX_QM_OUTPUT_BYTES,
        ParsedQmConformer, QmAtom,
        QmConformerGeometry, QmEngine, QmNucleus, ScalingProvenance, SolventModel, TmsShielding,
        compute_boltzmann_dft_nmr, generate_ensemble_dft_decks, parse_gaussian_nmr_output,
        parse_orca_nmr_output, parse_xtb_ensemble_xyz, score_dp4_plus,
    },
    forward_nmr_3d::{DEFAULT_TEMPERATURE_K as FORWARD_3D_DEFAULT_TEMP_K, Nucleus3D},
    impurities::{
        DEFAULT_EXCLUSION_MIN_CONFIDENCE, detect_trace_impurities,
        impurity_exclusion_windows_with_options,
    },
    is_phase_edited_pulprog, parse_solvent,
    pipeline2d::{Apodization2D, AxisParams2D, DspRecipe2D, Pipeline2D, QuadMode2D, RawMatrix2D},
    predict::{
        PredictAtom, PredictBond, PredictBondOrder, PredictMolecule, auto_assign_multiplets,
        infer_implicit_h, predict_nmr_1d,
    },
    qnmr::{QnmrAnalyteInput, QnmrMode, QnmrSignal, compute_qnmr_purity as dsp_compute_qnmr_purity},
};
use reqwest::redirect::Policy;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use spectra_io::{
    Bruker1D,
    adductome::{
        AdductBuildRequest, AdductMechanism, AdductPanelKind, AdductScreenConfig,
        CustomElectrophile, CustomNucleophile, ElectrophileCategory, ElectrophileInput,
        EsiChargeState, MAX_ADDUCT_STOICHIOMETRY, MAX_ISOTOPE_OFFSET, MAX_SCREEN_CANDIDATES,
        NucleophileClass, NucleophileInput, build_adduct_panel, build_covalent_adduct,
        builtin_electrophiles, builtin_nucleophiles, lookup_electrophile, lookup_nucleophile,
        parse_formula as parse_adduct_formula, screen_mzml_for_adducts,
    },
    bruker2d::{Bruker2D, Experiment2DType, FnMode2D, classify_experiment_2d, is_2d_experiment_dir},
    find_file_case_insensitive,
    mzml::{MzmlRun, Polarity},
    nmrpipe2d::NmrPipe2D,
    resolve_group_delay,
    varian2d::{Varian2D, VarianQuadrature},
};

use crate::case_referee::{
    CaseCandidate, CaseRefereeRequest, compute_candidate_hrms_mh, referee_candidates,
};
use crate::config::{
    LiveBridgeDiscovery, LiveBridgeInfo, discover_live_bridge, is_process_alive,
    validate_loopback_bridge_url,
};
use crate::error::AiError;
use crate::nmr_assist::{
    DEFAULT_NMR_MAX_PEAKS, ExperimentalDraftRequest, LiveNmrSnapshot, NmrPeak,
    check_nmr_structure_consistency_with_temp, draft_experimental_section, is_carbon_nucleus,
    process_bruker_1d_with_pipeline, process_live_nmr_snapshot,
};
use crate::providers::ImageAttachment;
use crate::rdkit_gates::{
    CandidateProposal, CarbonMultiplicityCounts, CaseObservedEvidence, CaseVerificationRequest,
    MAX_COHORT_CANDIDATES, predict_nmr_3d_from_smiles, run_case_verification_request,
};
use crate::reagents::lookup_reagent;
use crate::scheme_builder::{
    ReactionSchemeSpec, StyleAnnotateSpec, add_molecule_to_scene, build_reaction_scheme,
    molblock_to_molecule2d, molecule_to_fragment, smiles_to_molecule2d, style_and_annotate_scene,
};

/// Maximum inline SVG size returned directly in JSON tool outputs (512 KiB).
/// Larger SVGs are still written in full to `output_path` when provided, while the inline
/// string is omitted to prevent oversized JSON-RPC frames.
pub const MAX_INLINE_SVG_BYTES: usize = 512 * 1024;

/// Output format requested from [`FigureExporter`] or chemical interchange exporters.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExportFormat {
    Svg,
    Pdf,
    #[serde(rename = "png_600dpi")]
    Png600Dpi,
    Cdx,
    Cdxml,
    #[serde(rename = "mol_v2000")]
    MolV2000,
    #[serde(rename = "mol_v3000")]
    MolV3000,
    Sdf,
    Xyz,
    Chemfig,
    Tikz,
    #[serde(rename = "nmredata_sdf")]
    NmreDataSdf,
}

impl ExportFormat {
    pub fn parse(raw: &str) -> Result<Self, AiError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "svg" => Ok(Self::Svg),
            "pdf" | "pdf_1_4" => Ok(Self::Pdf),
            "png" | "png_600dpi" | "png600" => Ok(Self::Png600Dpi),
            "cdx" => Ok(Self::Cdx),
            "cdxml" => Ok(Self::Cdxml),
            "mol" | "mol_v2000" | "v2000" => Ok(Self::MolV2000),
            "mol_v3000" | "v3000" => Ok(Self::MolV3000),
            "sdf" => Ok(Self::Sdf),
            "xyz" => Ok(Self::Xyz),
            "chemfig" => Ok(Self::Chemfig),
            "tikz" | "tikz_standalone" => Ok(Self::Tikz),
            "nmredata" | "nmredata_sdf" => Ok(Self::NmreDataSdf),
            other => Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "unsupported format `{other}` (expected svg, pdf, png_600dpi, cdx, cdxml, mol_v2000, mol_v3000, sdf, xyz, chemfig, tikz, or nmredata_sdf)"
                ),
            }),
        }
    }

    #[must_use]
    pub const fn is_chemical_interchange(self) -> bool {
        matches!(
            self,
            Self::Cdx
                | Self::Cdxml
                | Self::MolV2000
                | Self::MolV3000
                | Self::Sdf
                | Self::Xyz
                | Self::Chemfig
                | Self::Tikz
                | Self::NmreDataSdf
        )
    }

    #[must_use]
    pub const fn is_text_interchange(self) -> bool {
        matches!(
            self,
            Self::Cdxml
                | Self::MolV2000
                | Self::MolV3000
                | Self::Sdf
                | Self::Xyz
                | Self::Chemfig
                | Self::Tikz
                | Self::NmreDataSdf
        )
    }

    #[must_use]
    pub const fn mime_type(self) -> &'static str {
        match self {
            Self::Svg => "image/svg+xml",
            Self::Pdf => "application/pdf",
            Self::Png600Dpi => "image/png",
            Self::Cdx => "chemical/x-cdx",
            Self::Cdxml => "chemical/x-cdxml",
            Self::MolV2000 | Self::MolV3000 => "chemical/x-mdl-molfile",
            Self::Sdf | Self::NmreDataSdf => "chemical/x-mdl-sdfile",
            Self::Xyz => "chemical/x-xyz",
            Self::Chemfig | Self::Tikz => "application/x-tex",
        }
    }

    #[must_use]
    pub const fn extension(self) -> &'static str {
        match self {
            Self::Svg => "svg",
            Self::Pdf => "pdf",
            Self::Png600Dpi => "png",
            Self::Cdx => "cdx",
            Self::Cdxml => "cdxml",
            Self::MolV2000 | Self::MolV3000 => "mol",
            Self::Sdf | Self::NmreDataSdf => "sdf",
            Self::Xyz => "xyz",
            Self::Chemfig | Self::Tikz => "tex",
        }
    }
}

/// Exported publication figure payload returned by a [`FigureExporter`].
#[derive(Clone, Debug)]
pub struct ExportedFigure {
    pub format: ExportFormat,
    pub bytes: Vec<u8>,
    pub width_pt: f64,
    pub height_pt: f64,
}

/// Pluggable figure exporter trait so `chem-render` wires into `bondsmith-ai` cleanly.
pub trait FigureExporter: Send + Sync {
    fn export(
        &self,
        scene: &SceneGraph,
        style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, AiError>;
}

/// Built-in publication renderer powered by `chem-layout` + `chem-render`, producing
/// strict PDF 1.4, standalone SVG, and 600-DPI PNG (`pHYs = 23622`) with round-trippable
/// embedded `SceneGraph` metadata.
pub struct ChemRenderExporter {
    fonts: Mutex<FontRegistry>,
}

impl std::fmt::Debug for ChemRenderExporter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ChemRenderExporter").finish_non_exhaustive()
    }
}

impl Default for ChemRenderExporter {
    fn default() -> Self {
        Self::new()
    }
}

impl ChemRenderExporter {
    /// Creates a new exporter with bundled permissive `OFL-1.1` fonts pre-registered.
    #[must_use]
    pub fn new() -> Self {
        Self {
            fonts: Mutex::new(FontRegistry::new()),
        }
    }
}

impl FigureExporter for ChemRenderExporter {
    fn export(
        &self,
        scene: &SceneGraph,
        style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, AiError> {
        if format.is_chemical_interchange() {
            return export_chemical_interchange(scene, format, None, true, false, None);
        }
        let mut fonts = self
            .fonts
            .lock()
            .map_err(|_| AiError::Scene("font registry lock poisoned".to_owned()))?;
        let display = compile_scene(scene, style, &mut fonts, LayoutOptions::default())
            .map_err(|e| AiError::Scene(format!("layout compile failed: {e}")))?;
        let b = display.bounds;
        let width_pt = f64::from(b.max_x - b.min_x).max(0.0);
        let height_pt = f64::from(b.max_y - b.min_y).max(0.0);

        let bytes = match format {
            ExportFormat::Svg => render_svg(&display, scene, &SvgOptions::default())
                .map_err(|e| AiError::Scene(format!("SVG render failed: {e}")))?
                .into_bytes(),
            ExportFormat::Pdf => render_pdf_1_4(&display, scene)
                .map_err(|e| AiError::Scene(format!("PDF 1.4 render failed: {e}")))?,
            ExportFormat::Png600Dpi => render_png_600dpi(&display, scene)
                .map_err(|e| AiError::Scene(format!("600-DPI PNG render failed: {e}")))?,
            ExportFormat::Cdx
            | ExportFormat::Cdxml
            | ExportFormat::MolV2000
            | ExportFormat::MolV3000
            | ExportFormat::Sdf
            | ExportFormat::Xyz
            | ExportFormat::Chemfig
            | ExportFormat::Tikz
            | ExportFormat::NmreDataSdf => unreachable!("handled above"),
        };

        Ok(ExportedFigure {
            format,
            bytes,
            width_pt,
            height_pt,
        })
    }
}

/// Privacy posture controlling metadata redaction in MCP and AI tool responses.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrivacyTier {
    /// Default OSI v2 privacy posture: redact raw absolute filesystem paths in returned JSON
    /// metadata (emitting vault-relative handles or basenames instead of `/Users/...`).
    #[default]
    SummaryOnly,
    /// Strictly offline mode; retains full local paths when explicitly permitted.
    StrictOffline,
    /// Local developer mode; retains full local paths in tool metadata.
    OpenLocalDefault,
}

impl PrivacyTier {
    pub fn parse(raw: &str) -> Result<Self, AiError> {
        match raw.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "summary_only" => Ok(Self::SummaryOnly),
            "strict_offline" => Ok(Self::StrictOffline),
            "open_local_default" => Ok(Self::OpenLocalDefault),
            other => Err(AiError::Config(format!(
                "invalid privacy tier `{other}` (expected summary_only, strict_offline, or open_local_default)"
            ))),
        }
    }

    /// Returns `true` when raw host filesystem paths must be redacted in tool responses,
    /// error diagnostics, and active-study snapshots.
    #[must_use]
    pub const fn redacts_paths(self) -> bool {
        matches!(self, Self::SummaryOnly | Self::StrictOffline)
    }
}

/// Returns `true` when strict offline mode is active via explicit [`PrivacyTier::StrictOffline`]
/// or process environment (`OSI_PRIVACY_TIER=strict_offline`, `OSI_STRICT_OFFLINE=1|true|yes|on`,
/// or `BONDSMITH_ZERO_EGRESS=1|true|yes|on`).
#[must_use]
pub fn is_strict_offline(explicit: Option<PrivacyTier>) -> bool {
    if explicit == Some(PrivacyTier::StrictOffline) {
        return true;
    }
    if let Ok(tier) = std::env::var("OSI_PRIVACY_TIER")
        && tier
            .trim()
            .to_ascii_lowercase()
            .replace('-', "_")
            == "strict_offline"
    {
        return true;
    }
    for env_key in ["OSI_STRICT_OFFLINE", "BONDSMITH_ZERO_EGRESS"] {
        if let Ok(flag) = std::env::var(env_key) {
            let lower = flag.trim().to_ascii_lowercase();
            if matches!(lower.as_str(), "1" | "true" | "yes" | "on") {
                return true;
            }
        }
    }
    false
}

/// Redacts raw host filesystem paths in active-study and NMR summary JSON payloads down to
/// their safe leaf basename when privacy redaction is active.
pub(crate) fn redact_active_study_host_paths(study: &mut Value) {
    fn to_basename(raw: &str) -> String {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return String::new();
        }
        trimmed
            .rsplit(['/', '\\'])
            .find(|s| !s.is_empty())
            .unwrap_or("redacted")
            .to_owned()
    }

    if let Some(obj) = study.as_object_mut() {
        if let Some(dp) = obj.get("document_path").and_then(Value::as_str) {
            let basename = to_basename(dp);
            obj.insert(
                "document_path".to_owned(),
                if basename.is_empty() {
                    Value::Null
                } else {
                    Value::String(basename)
                },
            );
        }
        if let Some(folder) = obj.get("folder").and_then(Value::as_str) {
            let basename = to_basename(folder);
            obj.insert("folder".to_owned(), Value::String(basename));
        }
        if let Some(nmr) = obj.get_mut("nmr_experiment").and_then(Value::as_object_mut)
            && let Some(folder) = nmr.get("folder").and_then(Value::as_str)
        {
            let basename = to_basename(folder);
            nmr.insert("folder".to_owned(), Value::String(basename));
        }
        if let Some(nmr) = obj.get_mut("live_nmr").and_then(Value::as_object_mut)
            && let Some(folder) = nmr.get("folder").and_then(Value::as_str)
        {
            let basename = to_basename(folder);
            nmr.insert("folder".to_owned(), Value::String(basename));
        }
    }
}

/// Refuses outbound cloud LLM API or cloud CLI execution whenever [`is_strict_offline`] is active.
/// Permits only verified loopback Ollama (`127.0.0.1` / `::1` / `localhost`) in strict offline mode.
pub fn enforce_privacy_egress(
    provider: crate::config::ProviderKind,
    endpoint_url: Option<&str>,
    explicit_tier: Option<PrivacyTier>,
) -> Result<(), AiError> {
    if !is_strict_offline(explicit_tier) {
        return Ok(());
    }
    match provider {
        crate::config::ProviderKind::OllamaLocal => {
            if let Some(url_str) = endpoint_url {
                let parsed = reqwest::Url::parse(url_str.trim()).map_err(|_| {
                    AiError::Config(
                        "STRICT_OFFLINE_BLOCKED: invalid Ollama endpoint URL".to_owned(),
                    )
                })?;
                if !crate::async_stream::is_loopback_url(&parsed) {
                    return Err(AiError::Config(format!(
                        "STRICT_OFFLINE_BLOCKED: non-loopback Ollama endpoint `{}` is blocked under PrivacyTier::StrictOffline",
                        parsed.host_str().unwrap_or("<unknown>")
                    )));
                }
            }
            Ok(())
        }
        other => Err(AiError::Config(format!(
            "STRICT_OFFLINE_BLOCKED: provider `{}` requires external network egress and is disabled under PrivacyTier::StrictOffline (use local loopback Ollama instead)",
            other.display_name()
        ))),
    }
}

/// Resolves the workspace root directory with unified precedence across `bondsmith-mcp`,
/// `bondsmith-desktop --mcp`, and the in-app AI drawer:
/// explicit CLI `--workspace-root` -> `$BONDSMITH_WORKSPACE_ROOT` -> `$OSI_VAULT_ROOT` ->
/// `$HOME/OSI-Vault` (or `$USERPROFILE/OSI-Vault`) -> `<temp>/OSI-Vault`.
#[must_use]
pub fn resolve_workspace_root(explicit: Option<PathBuf>) -> PathBuf {
    if let Some(root) = explicit
        && !root.as_os_str().is_empty()
        && !root.to_string_lossy().trim().is_empty()
    {
        return root;
    }
    if let Ok(v) = std::env::var("BONDSMITH_WORKSPACE_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    if let Ok(v) = std::env::var("OSI_VAULT_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    if let Some(home) = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .filter(|h| !h.is_empty())
    {
        return PathBuf::from(home).join("OSI-Vault");
    }
    std::env::temp_dir().join("OSI-Vault")
}

/// Resolves the default OSI vault root directory:
/// `$OSI_VAULT_ROOT` -> `$BONDSMITH_WORKSPACE_ROOT` -> `$HOME/OSI-Vault` -> `<temp>/OSI-Vault`.
#[must_use]
pub fn default_osi_vault_root() -> PathBuf {
    if let Ok(v) = std::env::var("OSI_VAULT_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    if let Ok(v) = std::env::var("BONDSMITH_WORKSPACE_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    if let Some(home) = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .filter(|h| !h.is_empty())
    {
        return PathBuf::from(home).join("OSI-Vault");
    }
    std::env::temp_dir().join("OSI-Vault")
}

const WORKSPACE_ROOT_HINT: &str =
    "(configure via --workspace-root <DIR> or BONDSMITH_WORKSPACE_ROOT)";

fn is_verbatim_local_drive(raw: &str) -> bool {
    let bytes = raw.as_bytes();
    bytes.len() >= 7
        && (raw.starts_with(r"\\?\") || raw.starts_with("//?/"))
        && bytes[4].is_ascii_alphabetic()
        && bytes[5] == b':'
        && matches!(bytes[6], b'\\' | b'/')
}

fn detect_forbidden_unc_or_windows_path(path: &Path) -> Option<&'static str> {
    let raw = path.to_string_lossy();
    let allow_verbatim_local_drive = cfg!(windows) && is_verbatim_local_drive(&raw);
    if !allow_verbatim_local_drive {
        if raw.starts_with(r"\\") || raw.starts_with("//?/") || raw.starts_with("//./") {
            return Some("UNC or device namespace path");
        }
        if raw.starts_with('\\') {
            return Some("non-absolute Windows root-relative path");
        }
    }
    let bytes = raw.as_bytes();
    if bytes.len() >= 2
        && bytes[0].is_ascii_alphabetic()
        && bytes[1] == b':'
        && (bytes.len() == 2 || !matches!(bytes[2], b'/' | b'\\'))
    {
        return Some("non-absolute Windows drive-relative path");
    }
    #[cfg(windows)]
    {
        use std::path::Prefix;
        let mut has_prefix = false;
        let mut has_root = false;
        for comp in path.components() {
            match comp {
                Component::Prefix(p) => {
                    has_prefix = true;
                    if matches!(
                        p.kind(),
                        Prefix::UNC(..) | Prefix::VerbatimUNC(..) | Prefix::DeviceNS(..)
                    ) {
                        return Some("UNC or device namespace path");
                    }
                }
                Component::RootDir => has_root = true,
                _ => {}
            }
        }
        if has_prefix != has_root {
            return Some("non-absolute Windows path");
        }
    }
    None
}

fn is_hidden_osi_segment(seg: &std::ffi::OsStr) -> bool {
    let lossy = seg.to_string_lossy();
    let base = lossy.split(':').next().unwrap_or(&lossy);
    base.trim_end_matches(['.', ' '])
        .eq_ignore_ascii_case(".osi")
}

fn detect_invalid_normal_segment(seg: &std::ffi::OsStr) -> Option<&'static str> {
    let raw = seg.to_string_lossy();
    if raw.contains(':') {
        return Some("colon or NTFS alternate data stream path segment");
    }
    if raw.chars().any(char::is_control) {
        return Some("control-character path segment");
    }
    if raw.ends_with('.') || raw.ends_with(' ') {
        return Some("trailing dot or space path segment");
    }
    None
}

fn format_path_for_traversal_error(
    path: &Path,
    canon_root: Option<&Path>,
    raw_root: Option<&Path>,
    privacy_tier: PrivacyTier,
) -> String {
    if !privacy_tier.redacts_paths() {
        return path.display().to_string();
    }
    if let Some(cr) = canon_root
        && let Ok(rel) = path.strip_prefix(cr)
        && !rel.as_os_str().is_empty()
    {
        return rel.display().to_string();
    }
    if let Some(rr) = raw_root
        && let Ok(rel) = path.strip_prefix(rr)
        && !rel.as_os_str().is_empty()
    {
        return rel.display().to_string();
    }
    let raw = path.to_string_lossy();
    let looks_host_prefixed = path.is_absolute()
        || raw.starts_with('/')
        || raw.starts_with(r"\\")
        || raw.starts_with('\\')
        || (raw.len() >= 2 && raw.as_bytes()[0].is_ascii_alphabetic() && raw.as_bytes()[1] == b':');
    if !looks_host_prefixed
        && !path
            .components()
            .any(|c| matches!(c, Component::ParentDir))
    {
        let s = path.display().to_string();
        if !s.is_empty() {
            return s;
        }
    }
    raw.rsplit(['/', '\\'])
        .find(|s| !s.is_empty())
        .map(ToOwned::to_owned)
        .unwrap_or_else(|| "<redacted>".to_owned())
}

fn format_workspace_root_label(root: &Path, privacy_tier: PrivacyTier) -> String {
    if privacy_tier.redacts_paths() {
        "<workspace_root>".to_owned()
    } else {
        root.display().to_string()
    }
}

/// Strictly confines `path` within `root` for both reads and writes:
/// - Rejects UNC / DeviceNS prefixes and non-absolute Windows `C:foo` / `\foo` paths BEFORE any I/O
/// - Rejects hidden `.osi` path segments (including trailing dots/spaces and mixed case)
/// - Rejects leaf or non-system parent directory symlinks escaping `root`
/// - Walks parent ancestors strictly on `ErrorKind::NotFound` (propagating permission/IO errors)
/// - Canonicalizes the deepest existing ancestor and verifies `starts_with(canonical_root)`
/// - Returns `AiError::InvalidArgs` containing `PATH_TRAVERSAL` whenever outside `root`
///   (redacting raw host paths under `PrivacyTier::SummaryOnly`).
pub fn validate_path_within_workspace(
    root: &Path,
    path: &Path,
    must_exist: bool,
) -> Result<PathBuf, AiError> {
    validate_path_within_workspace_with_privacy(root, path, must_exist, PrivacyTier::SummaryOnly)
}

/// Strictly confines `path` within `root`, applying `privacy_tier` redaction to error diagnostics.
pub fn validate_path_within_workspace_with_privacy(
    root: &Path,
    path: &Path,
    must_exist: bool,
    privacy_tier: PrivacyTier,
) -> Result<PathBuf, AiError> {
    // Reject UNC / DeviceNS prefixes and non-absolute Windows paths BEFORE any filesystem metadata/canonicalize call.
    if let Some(reason) = detect_forbidden_unc_or_windows_path(path) {
        let disp = format_path_for_traversal_error(path, None, Some(root), privacy_tier);
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing {reason} `{disp}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    let canon_root = std::fs::canonicalize(root).map_err(|e| AiError::InvalidArgs {
        tool: "workspace_root".to_owned(),
        message: format!(
            "PATH_TRAVERSAL: workspace root `{}` is not accessible: {e} {WORKSPACE_ROOT_HINT}",
            format_workspace_root_label(root, privacy_tier)
        ),
    })?;

    let display_path = format_path_for_traversal_error(path, Some(&canon_root), Some(root), privacy_tier);
    let display_root = format_workspace_root_label(&canon_root, privacy_tier);

    // Reject any hidden `.osi` or invalid NTFS/control path segment in the user-supplied path
    // (before resolving `..`). Valid `Component::Prefix` is ignored automatically.
    let check_input_segments: &Path = path
        .strip_prefix(&canon_root)
        .or_else(|_| path.strip_prefix(root))
        .unwrap_or(path);
    for comp in check_input_segments.components() {
        if let Component::Normal(part) = comp {
            if is_hidden_osi_segment(part) {
                return Err(AiError::InvalidArgs {
                    tool: "workspace_root".to_owned(),
                    message: format!(
                        "PATH_TRAVERSAL: refusing access to hidden `.osi` path `{display_path}` {WORKSPACE_ROOT_HINT}"
                    ),
                });
            }
            if let Some(reason) = detect_invalid_normal_segment(part) {
                return Err(AiError::InvalidArgs {
                    tool: "workspace_root".to_owned(),
                    message: format!(
                        "PATH_TRAVERSAL: refusing {reason} in `{display_path}` {WORKSPACE_ROOT_HINT}"
                    ),
                });
            }
        }
    }

    let abs_target = if path.is_absolute() {
        path.to_path_buf()
    } else {
        canon_root.join(path)
    };

    // Walk components incrementally to reject any user/leaf symlink (live or dangling) before
    // collapsing `..`, while tolerating root-owned OS links (e.g. `/tmp -> /private/tmp`) and
    // ancestors of `root` itself.
    let mut normalized = PathBuf::new();
    for comp in abs_target.components() {
        match comp {
            Component::Prefix(p) => normalized.push(p.as_os_str()),
            Component::RootDir => normalized.push(Component::RootDir.as_os_str()),
            Component::CurDir => {}
            Component::ParentDir => {
                normalized.pop();
            }
            Component::Normal(part) => {
                normalized.push(part);
                if !root.starts_with(&normalized) && !canon_root.starts_with(&normalized) {
                    if is_hidden_osi_segment(part) {
                        return Err(AiError::InvalidArgs {
                            tool: "workspace_root".to_owned(),
                            message: format!(
                                "PATH_TRAVERSAL: refusing access to hidden `.osi` path `{display_path}` {WORKSPACE_ROOT_HINT}"
                            ),
                        });
                    }
                    if let Some(reason) = detect_invalid_normal_segment(part) {
                        return Err(AiError::InvalidArgs {
                            tool: "workspace_root".to_owned(),
                            message: format!(
                                "PATH_TRAVERSAL: refusing {reason} in `{display_path}` {WORKSPACE_ROOT_HINT}"
                            ),
                        });
                    }
                }
                if let Ok(meta) = std::fs::symlink_metadata(&normalized)
                    && meta.file_type().is_symlink()
                    && !is_allowed_system_parent_symlink(&normalized, &meta)
                    && !root.starts_with(&normalized)
                    && !canon_root.starts_with(&normalized)
                {
                    let disp_norm = format_path_for_traversal_error(
                        &normalized,
                        Some(&canon_root),
                        Some(root),
                        privacy_tier,
                    );
                    return Err(AiError::InvalidArgs {
                        tool: "workspace_root".to_owned(),
                        message: format!(
                            "PATH_TRAVERSAL: refusing symlink `{disp_norm}` while accessing `{display_path}` {WORKSPACE_ROOT_HINT}"
                        ),
                    });
                }
            }
        }
    }

    // Check leaf symlink explicitly as well (covers any trailing separator edge case).
    if let Ok(meta) = std::fs::symlink_metadata(&normalized)
        && meta.file_type().is_symlink()
        && !is_allowed_system_parent_symlink(&normalized, &meta)
        && !root.starts_with(&normalized)
        && !canon_root.starts_with(&normalized)
    {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing symlink `{display_path}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    // Canonicalize the deepest existing ancestor of `normalized` and append any non-existent tail.
    // Only walk upward on `ErrorKind::NotFound`; propagate permission and other I/O errors!
    let mut existing = normalized.as_path();
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    loop {
        match existing.symlink_metadata() {
            Ok(_) => break,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                let Some(name) = existing.file_name() else {
                    break;
                };
                tail.push(name.to_os_string());
                let Some(parent) = existing.parent() else {
                    break;
                };
                existing = parent;
            }
            Err(e) => {
                return Err(AiError::InvalidArgs {
                    tool: "workspace_root".to_owned(),
                    message: format!(
                        "PATH_TRAVERSAL: cannot inspect path `{display_path}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
                    ),
                });
            }
        }
    }

    if let Ok(meta) = std::fs::symlink_metadata(existing)
        && meta.file_type().is_symlink()
        && !is_allowed_system_parent_symlink(existing, &meta)
        && !root.starts_with(existing)
        && !canon_root.starts_with(existing)
    {
        let disp_existing = format_path_for_traversal_error(
            existing,
            Some(&canon_root),
            Some(root),
            privacy_tier,
        );
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing symlink ancestor `{disp_existing}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    let mut resolved = std::fs::canonicalize(existing).map_err(|e| AiError::InvalidArgs {
        tool: "workspace_root".to_owned(),
        message: format!(
            "PATH_TRAVERSAL: cannot resolve path `{display_path}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
        ),
    })?;
    for part in tail.into_iter().rev() {
        resolved.push(part);
    }

    if !resolved.starts_with(&canon_root) {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: path `{display_path}` is outside allowed workspace root `{display_root}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    if !must_exist
        && (resolved == canon_root
            || !resolved
                .parent()
                .is_some_and(|p| p.starts_with(&canon_root)))
    {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: write target `{display_path}` must be a file inside allowed workspace root `{display_root}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    if let Ok(rel) = resolved.strip_prefix(&canon_root)
        && rel.components().any(|c| match c {
            Component::Normal(seg) => is_hidden_osi_segment(seg),
            _ => false,
        })
    {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing access to hidden `.osi` path `{display_path}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    if must_exist && !resolved.exists() {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!("path `{display_path}` does not exist"),
        });
    }

    if must_exist && resolved.is_dir() {
        validate_dataset_dir_children_within_workspace(root, &canon_root, &resolved, privacy_tier)?;
    }

    Ok(resolved)
}

/// Maximum number of top-level entries inspected inside a workspace dataset directory before
/// failing closed with `PATH_TRAVERSAL`.
const MAX_DATASET_TOP_ENTRIES: usize = 512;
/// Maximum number of entries inspected inside a Bruker `pdata` directory before failing closed.
const MAX_DATASET_PDATA_ENTRIES: usize = 64;
/// Maximum number of immediate children inspected inside each `pdata/<procno>` directory before
/// failing closed.
const MAX_DATASET_PROC_ENTRIES: usize = 64;

/// Known spectroscopy dataset child files checked inside validated directories so a workspace
/// folder cannot smuggle a symlinked `acqus`, `fid`, `ser`, `procpar`, or `pdata/1/2rr` that
/// escapes the workspace root.
const KNOWN_DATASET_CHILD_PATHS: &[&str] = &[
    "fid",
    "ser",
    "acqus",
    "acqu2s",
    "procpar",
    "pdata/1/1r",
    "pdata/1/2rr",
    "pdata/1/procs",
    "pdata/1/proc2s",
    "acqu.par",
    "data.1d",
    "spectrum.1d",
];

fn validate_child_symlink_within_workspace(
    root: &Path,
    canon_root: &Path,
    candidate: &Path,
    privacy_tier: PrivacyTier,
) -> Result<bool, AiError> {
    let display_root = format_workspace_root_label(root, privacy_tier);
    let meta = match std::fs::symlink_metadata(candidate) {
        Ok(m) => m,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(e) => {
            let disp = format_path_for_traversal_error(
                candidate,
                Some(canon_root),
                Some(root),
                privacy_tier,
            );
            return Err(AiError::InvalidArgs {
                tool: "workspace_root".to_owned(),
                message: format!(
                    "PATH_TRAVERSAL: cannot inspect dataset child `{disp}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
                ),
            });
        }
    };

    if meta.file_type().is_symlink() {
        let disp = format_path_for_traversal_error(
            candidate,
            Some(canon_root),
            Some(root),
            privacy_tier,
        );
        let canon_target = std::fs::canonicalize(candidate).map_err(|e| AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing unresolvable dataset child symlink `{disp}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
            ),
        })?;
        if !canon_target.starts_with(canon_root) {
            return Err(AiError::InvalidArgs {
                tool: "workspace_root".to_owned(),
                message: format!(
                    "PATH_TRAVERSAL: dataset child symlink `{disp}` escapes allowed workspace root `{display_root}` {WORKSPACE_ROOT_HINT}"
                ),
            });
        }
        if let Ok(rel) = canon_target.strip_prefix(canon_root)
            && rel.components().any(|c| match c {
                Component::Normal(seg) => is_hidden_osi_segment(seg),
                _ => false,
            })
        {
            return Err(AiError::InvalidArgs {
                tool: "workspace_root".to_owned(),
                message: format!(
                    "PATH_TRAVERSAL: dataset child symlink `{disp}` targets hidden `.osi` path {WORKSPACE_ROOT_HINT}"
                ),
            });
        }
    }
    Ok(true)
}

fn read_dir_bounded_within_workspace(
    dir: &Path,
    max_entries: usize,
    root: &Path,
    canon_root: &Path,
    privacy_tier: PrivacyTier,
) -> Result<Vec<std::fs::DirEntry>, AiError> {
    let display_root = format_workspace_root_label(root, privacy_tier);
    let display_dir = format_path_for_traversal_error(dir, Some(canon_root), Some(root), privacy_tier);
    let iter = std::fs::read_dir(dir).map_err(|e| AiError::InvalidArgs {
        tool: "workspace_root".to_owned(),
        message: format!(
            "PATH_TRAVERSAL: cannot inspect dataset directory `{display_dir}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
        ),
    })?;
    let mut entries = Vec::new();
    for entry_res in iter {
        let entry = entry_res.map_err(|e| AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: failed reading entry in dataset directory `{display_dir}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
            ),
        })?;
        if entries.len() >= max_entries {
            return Err(AiError::InvalidArgs {
                tool: "workspace_root".to_owned(),
                message: format!(
                    "PATH_TRAVERSAL: dataset directory `{display_dir}` exceeds maximum inspected entry limit ({max_entries}) within `{display_root}` {WORKSPACE_ROOT_HINT}"
                ),
            });
        }
        entries.push(entry);
    }
    Ok(entries)
}

fn inspect_verified_child_is_dir(
    candidate: &Path,
    root: &Path,
    canon_root: &Path,
    privacy_tier: PrivacyTier,
) -> Result<bool, AiError> {
    match std::fs::metadata(candidate) {
        Ok(meta) => Ok(meta.is_dir()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(e) => {
            let display_root = format_workspace_root_label(root, privacy_tier);
            let disp = format_path_for_traversal_error(
                candidate,
                Some(canon_root),
                Some(root),
                privacy_tier,
            );
            Err(AiError::InvalidArgs {
                tool: "workspace_root".to_owned(),
                message: format!(
                    "PATH_TRAVERSAL: cannot inspect dataset child `{disp}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
                ),
            })
        }
    }
}

fn validate_dataset_dir_children_within_workspace(
    root: &Path,
    canon_root: &Path,
    resolved_dir: &Path,
    privacy_tier: PrivacyTier,
) -> Result<(), AiError> {
    // 1. Check exact known dataset child paths (and every intermediate directory component).
    for rel in KNOWN_DATASET_CHILD_PATHS {
        let mut acc = resolved_dir.to_path_buf();
        for part in Path::new(rel).components() {
            acc.push(part.as_os_str());
            if !validate_child_symlink_within_workspace(root, canon_root, &acc, privacy_tier)? {
                break;
            }
        }
    }

    // 2. Validate EVERY top-level child entry and EVERY child under `pdata` (including non-digit
    //    forms such as `pdata/+1` accepted by `u32::from_str`), failing closed on I/O errors or
    //    directories exceeding the bounded entry cap instead of silently truncating.
    let top_entries = read_dir_bounded_within_workspace(
        resolved_dir,
        MAX_DATASET_TOP_ENTRIES,
        root,
        canon_root,
        privacy_tier,
    )?;
    for entry in top_entries {
        let child_path = entry.path();
        validate_child_symlink_within_workspace(root, canon_root, &child_path, privacy_tier)?;
        let lower = entry.file_name().to_string_lossy().to_ascii_lowercase();
        if lower == "pdata"
            && inspect_verified_child_is_dir(&child_path, root, canon_root, privacy_tier)?
        {
            let p_entries = read_dir_bounded_within_workspace(
                &child_path,
                MAX_DATASET_PDATA_ENTRIES,
                root,
                canon_root,
                privacy_tier,
            )?;
            for p_entry in p_entries {
                let proc_dir = p_entry.path();
                validate_child_symlink_within_workspace(
                    root,
                    canon_root,
                    &proc_dir,
                    privacy_tier,
                )?;
                if inspect_verified_child_is_dir(&proc_dir, root, canon_root, privacy_tier)? {
                    let f_entries = read_dir_bounded_within_workspace(
                        &proc_dir,
                        MAX_DATASET_PROC_ENTRIES,
                        root,
                        canon_root,
                        privacy_tier,
                    )?;
                    for f_entry in f_entries {
                        validate_child_symlink_within_workspace(
                            root,
                            canon_root,
                            &f_entry.path(),
                            privacy_tier,
                        )?;
                    }
                }
            }
        }
    }

    Ok(())
}

fn resolve_workspace_path(
    ctx: &ToolContext,
    path: &Path,
    must_exist: bool,
) -> Result<PathBuf, AiError> {
    if let Some(ref root) = ctx.allowed_workspace_root {
        validate_path_within_workspace_with_privacy(root, path, must_exist, ctx.privacy_tier)
    } else {
        Ok(path.to_path_buf())
    }
}

pub(crate) fn redact_path_for_privacy(path: &Path, ctx: &ToolContext) -> String {
    if !ctx.privacy_tier.redacts_paths() {
        return path.display().to_string();
    }
    if let Some(ref root) = ctx.allowed_workspace_root {
        let canon_root = std::fs::canonicalize(root).unwrap_or_else(|_| root.clone());
        let canon_path = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
        if let Ok(rel) = canon_path.strip_prefix(&canon_root)
            && !rel.as_os_str().is_empty()
        {
            return rel.display().to_string();
        }
        if let Ok(rel) = path.strip_prefix(root)
            && !rel.as_os_str().is_empty()
        {
            return rel.display().to_string();
        }
    }
    let raw = path.to_string_lossy();
    raw.rsplit(['/', '\\'])
        .find(|s| !s.is_empty())
        .map(ToOwned::to_owned)
        .unwrap_or_else(|| "redacted".to_owned())
}

fn is_abs_path_boundary(prev: Option<char>) -> bool {
    matches!(
        prev,
        None | Some(
            ' ' | '\t' | '\r' | '\n' | '`' | '\'' | '"' | '(' | '[' | '{' | ':' | '=' | ','
        )
    )
}

fn is_path_token_stop(c: char) -> bool {
    c.is_whitespace() || matches!(c, '`' | '\'' | '"' | '(' | ')' | '[' | ']' | '{' | '}' | ',' | ';')
}

fn starts_with_windows_drive(s: &str) -> bool {
    s.len() >= 3
        && s.as_bytes()[0].is_ascii_alphabetic()
        && s.as_bytes()[1] == b':'
        && (s.as_bytes()[2] == b'\\' || s.as_bytes()[2] == b'/')
}

fn starts_with_leading_slash_win_path(s: &str) -> bool {
    if !s.starts_with('/') {
        return false;
    }
    let stripped = s.trim_start_matches('/');
    if stripped.starts_with(r"\\") {
        return true;
    }
    let stripped_seps = stripped.trim_start_matches(['/', '\\']);
    starts_with_windows_drive(stripped_seps)
        || (stripped_seps.len() >= 2
            && stripped_seps.as_bytes()[0] == b'?'
            && (stripped_seps.as_bytes()[1] == b'\\' || stripped_seps.as_bytes()[1] == b'/'))
}

fn looks_like_abs_path_prefix(s: &str) -> bool {
    s.starts_with('/') || s.starts_with(r"\\") || starts_with_windows_drive(s)
}

fn is_prose_stopword(tok: &str) -> bool {
    matches!(
        tok.to_ascii_lowercase().as_str(),
        "a" | "an"
            | "and"
            | "are"
            | "as"
            | "at"
            | "because"
            | "before"
            | "after"
            | "but"
            | "by"
            | "cannot"
            | "could"
            | "does"
            | "failed"
            | "for"
            | "found"
            | "from"
            | "in"
            | "into"
            | "is"
            | "missing"
            | "no"
            | "not"
            | "of"
            | "on"
            | "or"
            | "that"
            | "the"
            | "to"
            | "was"
            | "when"
            | "while"
            | "with"
    )
}

/// Sweeps any remaining absolute local host filesystem paths (Unix `/a/b...` or `//a/b...`,
/// Windows `C:\...`, `C:/...`, `/C:\...`, `/C:/...`, UNC `\\host\share\...`, and extended
/// `\\?\C:\...`, including space-containing paths) out of an error string, preserving only
/// the leaf filename.
fn sweep_absolute_local_paths(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut i = 0usize;
    let bytes = text.as_bytes();
    let len = bytes.len();

    while i < len {
        let prev_char = text[..i].chars().next_back();
        let rest = &text[i..];

        let is_url_scheme_slash = rest.starts_with('/')
            && (text[..i].ends_with(":/") || text[..i].ends_with(':'));

        let leading_slash_win =
            !is_url_scheme_slash && is_abs_path_boundary(prev_char) && starts_with_leading_slash_win_path(rest);
        let unix_abs_start = !is_url_scheme_slash
            && !leading_slash_win
            && rest.starts_with('/')
            && is_abs_path_boundary(prev_char);
        let win_drive_start =
            leading_slash_win || (is_abs_path_boundary(prev_char) && starts_with_windows_drive(rest));
        let unc_start = is_abs_path_boundary(prev_char) && rest.starts_with(r"\\");

        if unix_abs_start || win_drive_start || unc_start {
            let quote_delim = match prev_char {
                Some(d @ ('`' | '\'' | '"')) => Some(d),
                _ => None,
            };
            let mut end = i;
            let mut matched_quoted = false;
            if let Some(delim) = quote_delim {
                // When enclosed in quotes/backticks, scan up to the matching closing delimiter on
                // the same line so paths with arbitrary spaces are redacted cleanly as one unit.
                for (rel_idx, ch) in rest.char_indices() {
                    if ch == '\r' || ch == '\n' {
                        break;
                    }
                    if ch == delim {
                        end = i + rel_idx;
                        matched_quoted = true;
                        break;
                    }
                }
            }
            if !matched_quoted {
                for (rel_idx, ch) in rest.char_indices() {
                    if is_path_token_stop(ch) {
                        break;
                    }
                    end = i + rel_idx + ch.len_utf8();
                }
                // For unquoted space-containing paths (e.g. `/Users/alice/My Secret Lab Drive/exp/fid`
                // or `/C:\Users\RUNNER~1\My Secret Lab Drive\exp\fid`), look ahead across up to 6
                // space-separated words to absorb multi-word directory names containing a path
                // separator without swallowing unrelated trailing prose.
                loop {
                    let mut scan = end;
                    let mut found_continuation: Option<usize> = None;
                    for _ in 0..6 {
                        let after = &text[scan..];
                        if !after.starts_with(' ') {
                            break;
                        }
                        let next_rest = &after[1..];
                        if next_rest.is_empty() || looks_like_abs_path_prefix(next_rest) {
                            break;
                        }
                        let mut next_end_rel = 0usize;
                        for (rel_idx, ch) in next_rest.char_indices() {
                            if is_path_token_stop(ch) {
                                break;
                            }
                            next_end_rel = rel_idx + ch.len_utf8();
                        }
                        if next_end_rel == 0 {
                            break;
                        }
                        let next_tok = &next_rest[..next_end_rel];
                        if next_tok.starts_with(['/', '\\']) {
                            break;
                        }
                        let has_internal_sep = if unix_abs_start {
                            next_tok.contains('/')
                        } else {
                            next_tok.contains('\\') || next_tok.contains('/')
                        };
                        scan += 1 + next_end_rel;
                        if has_internal_sep {
                            found_continuation = Some(scan);
                            break;
                        }
                        // Stop lookahead on sentence punctuation or English clause stopwords
                        // so prose after an unquoted path is never swallowed.
                        let ends_clause = next_tok.ends_with([':', '.', '!', '?']);
                        if ends_clause || is_prose_stopword(next_tok) {
                            break;
                        }
                    }
                    if let Some(new_end) = found_continuation {
                        end = new_end;
                    } else {
                        break;
                    }
                }
            }

            // Strip trailing punctuation like `:` or `.` belonging to the enclosing error sentence
            // (only for unquoted tokens; quoted paths end right at the closing quote).
            let mut trimmed_end = end;
            if !matched_quoted {
                while trimmed_end > i {
                    let last = text[i..trimmed_end].chars().next_back().unwrap();
                    if matches!(last, ':' | '.' | '!' | '?') {
                        trimmed_end -= last.len_utf8();
                    } else {
                        break;
                    }
                }
            }
            let candidate = &text[i..trimmed_end];
            let qualifies = if unix_abs_start {
                // Require at least two path segments (`/dir/file` or `//dir/file`) so isolated
                // `/` or `//` tokens remain untouched while `//Users/...` redacts cleanly.
                let stripped = candidate.trim_start_matches('/');
                candidate.len() >= 3 && stripped.contains('/')
            } else {
                candidate.len() >= 4
            };
            if qualifies {
                let leaf = candidate
                    .rsplit(['/', '\\'])
                    .find(|seg| !seg.is_empty())
                    .unwrap_or("");
                if leaf.is_empty() {
                    out.push_str("<redacted>");
                } else {
                    out.push_str("<redacted>/");
                    out.push_str(leaf);
                }
                i = trimmed_end;
                continue;
            }
        }

        let ch = rest.chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

/// Under [`PrivacyTier::SummaryOnly`], redacts absolute local host paths from inner error strings
/// (e.g. `SpectraIoError::Io` / `TooLarge` / `chem-io` messages), replacing workspace-rooted paths
/// with workspace-relative paths and any other absolute paths with `<redacted>/<basename>`.
fn redact_error_message_for_privacy(msg: &str, ctx: &ToolContext, extra_paths: &[&Path]) -> String {
    if !ctx.privacy_tier.redacts_paths() {
        return msg.to_owned();
    }
    let mut out = msg.to_owned();

    // 1. Replace workspace root prefixes first so in-workspace paths become clean relative paths.
    if let Some(ref root) = ctx.allowed_workspace_root {
        let mut prefixes: Vec<String> = Vec::new();
        if let Ok(canon) = std::fs::canonicalize(root) {
            let s = canon.display().to_string();
            if !s.is_empty() {
                prefixes.push(s);
            }
        }
        let raw = root.display().to_string();
        if !raw.is_empty() && !prefixes.contains(&raw) {
            prefixes.push(raw);
        }
        prefixes.sort_by_key(|s| std::cmp::Reverse(s.len()));
        for p in prefixes {
            let p_trim = p.trim_end_matches(['/', '\\']);
            if p_trim.is_empty() {
                continue;
            }
            let with_slash = format!("{p_trim}/");
            let with_bslash = format!("{p_trim}\\");
            out = out.replace(&with_slash, "");
            out = out.replace(&with_bslash, "");
            out = out.replace(p_trim, "<workspace_root>");
        }
    }

    // 2. Replace explicit extra paths (and their canonical forms) with their privacy-safe handles.
    let mut extra_pairs: Vec<(String, String)> = Vec::new();
    for &p in extra_paths {
        let redacted = redact_path_for_privacy(p, ctx);
        for cand in [
            std::fs::canonicalize(p).ok(),
            Some(p.to_path_buf()),
        ]
        .into_iter()
        .flatten()
        {
            if !cand.is_absolute() && !looks_like_abs_path_prefix(&cand.to_string_lossy()) {
                continue;
            }
            let s = cand.display().to_string();
            let s_trim = s.trim_end_matches(['/', '\\']).to_owned();
            if !s_trim.is_empty()
                && s_trim != redacted
                && !extra_pairs.iter().any(|(k, _)| k == &s_trim)
            {
                extra_pairs.push((s_trim, redacted.clone()));
            }
        }
    }
    extra_pairs.sort_by_key(|(k, _)| std::cmp::Reverse(k.len()));
    for (abs, redacted) in extra_pairs {
        let with_slash = format!("{abs}/");
        let with_bslash = format!("{abs}\\");
        let rep_slash = format!("{redacted}/");
        out = out.replace(&with_slash, &rep_slash);
        out = out.replace(&with_bslash, &rep_slash);
        out = out.replace(&abs, &redacted);
    }

    // 3. Sweep any remaining absolute local paths (e.g. when no workspace root was configured).
    sweep_absolute_local_paths(&out)
}

fn redact_ai_error_for_privacy(err: AiError, ctx: &ToolContext, extra_paths: &[&Path]) -> AiError {
    if !ctx.privacy_tier.redacts_paths() {
        return err;
    }
    match err {
        AiError::Nmr(m) => AiError::Nmr(redact_error_message_for_privacy(&m, ctx, extra_paths)),
        AiError::Scene(m) => AiError::Scene(redact_error_message_for_privacy(&m, ctx, extra_paths)),
        AiError::Config(m) => {
            AiError::Config(redact_error_message_for_privacy(&m, ctx, extra_paths))
        }
        AiError::Chemistry(m) => {
            AiError::Chemistry(redact_error_message_for_privacy(&m, ctx, extra_paths))
        }
        AiError::InvalidArgs { tool, message } => AiError::InvalidArgs {
            tool,
            message: redact_error_message_for_privacy(&message, ctx, extra_paths),
        },
        AiError::NoRenderer(m) => {
            AiError::NoRenderer(redact_error_message_for_privacy(&m, ctx, extra_paths))
        }
        other => other,
    }
}

/// Standard MCP tool annotations (`2025-03-26`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ToolAnnotations {
    pub read_only_hint: bool,
    pub destructive_hint: bool,
    pub idempotent_hint: bool,
    pub open_world_hint: bool,
}

impl ToolAnnotations {
    #[must_use]
    pub const fn read_only_local() -> Self {
        Self {
            read_only_hint: true,
            destructive_hint: false,
            idempotent_hint: true,
            open_world_hint: false,
        }
    }

    #[must_use]
    pub const fn mutating_local(destructive_hint: bool, idempotent_hint: bool) -> Self {
        Self {
            read_only_hint: false,
            destructive_hint,
            idempotent_hint,
            open_world_hint: false,
        }
    }
}

/// JSON-Schema tool descriptor shared by Anthropic, OpenAI, Gemini, Ollama, and MCP `tools/list`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToolSpec {
    pub name: String,
    pub description: String,
    pub input_schema: Value,
    pub output_schema: Value,
    pub annotations: ToolAnnotations,
}

/// Structured result of executing a BondSmith tool.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToolExecutionOutput {
    pub result: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mutated_scene: Option<SceneGraph>,
    pub summary: String,
}

/// Mutable session context passed to [`ToolEngine::execute`].
pub struct ToolContext {
    pub active_scene: Option<SceneGraph>,
    pub active_study_summary: Option<Value>,
    pub styles: BTreeMap<String, JournalStyle>,
    pub exporter: Option<Arc<dyn FigureExporter>>,
    pub live_bridge: Option<LiveBridgeInfo>,
    /// Optional dynamic discovery settings for re-reading `live-bridge.json` on demand.
    pub live_bridge_discovery: Option<LiveBridgeDiscovery>,
    /// Optional directory sandbox for `export_publication_figure` (`None` = unrestricted for MCP CLI).
    pub allowed_export_dir: Option<PathBuf>,
    /// Mandatory workspace/vault root confinement applied to ALL filesystem reads & writes when set.
    pub allowed_workspace_root: Option<PathBuf>,
    /// Privacy posture controlling metadata redaction (`SummaryOnly` default).
    pub privacy_tier: PrivacyTier,
    /// Optional live open-canvas `SceneGraph` JSON (in-app or fetched from the live bridge).
    pub live_scene_json: Option<String>,
    /// Currently selected atom/bond/arrow/shape IDs in the desktop canvas.
    pub live_selection_ids: Vec<String>,
    /// Compact atom-ID -> element/neighbors/(x, y) table grounding AI edits to exact real atoms.
    pub live_atom_topology: Option<String>,
    /// Live processed 1D NMR spectrum snapshot currently displayed on screen.
    pub live_nmr_snapshot: Option<LiveNmrSnapshot>,
    /// Active scientific structure validation warnings on the live canvas (including RDKit
    /// sanitization diagnostics hydrated from the desktop app or Live Bridge `GET /api/study`).
    pub live_warnings: Vec<StructureWarning>,
    /// Optional validated image attachments applied to the latest user turn in `AiClient::chat*`.
    pub attached_images: Vec<ImageAttachment>,
}

impl std::fmt::Debug for ToolContext {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ToolContext")
            .field("has_active_scene", &self.active_scene.is_some())
            .field("styles", &self.styles.keys().collect::<Vec<_>>())
            .field("has_exporter", &self.exporter.is_some())
            .field("live_bridge", &self.live_bridge)
            .field("live_bridge_discovery", &self.live_bridge_discovery)
            .field("allowed_export_dir", &self.allowed_export_dir)
            .field("allowed_workspace_root", &self.allowed_workspace_root)
            .field("privacy_tier", &self.privacy_tier)
            .field("has_live_scene_json", &self.live_scene_json.is_some())
            .field("live_selection_count", &self.live_selection_ids.len())
            .field("has_live_atom_topology", &self.live_atom_topology.is_some())
            .field("has_live_nmr_snapshot", &self.live_nmr_snapshot.is_some())
            .field("live_warning_count", &self.live_warnings.len())
            .field("attached_image_count", &self.attached_images.len())
            .finish()
    }
}

impl Default for ToolContext {
    fn default() -> Self {
        Self::new()
    }
}

impl ToolContext {
    /// Creates a new context preloaded with BondSmith's 5 canonical publisher styles.
    #[must_use]
    pub fn new() -> Self {
        Self {
            active_scene: None,
            active_study_summary: None,
            styles: load_embedded_canonical_styles(),
            exporter: None,
            live_bridge: None,
            live_bridge_discovery: None,
            allowed_export_dir: None,
            allowed_workspace_root: None,
            privacy_tier: PrivacyTier::SummaryOnly,
            live_scene_json: None,
            live_selection_ids: Vec::new(),
            live_atom_topology: None,
            live_nmr_snapshot: None,
            live_warnings: Vec::new(),
            attached_images: Vec::new(),
        }
    }

    #[must_use]
    pub fn with_scene(mut self, scene: SceneGraph) -> Self {
        self.active_scene = Some(scene);
        self
    }

    #[must_use]
    pub fn with_exporter(mut self, exporter: Arc<dyn FigureExporter>) -> Self {
        self.exporter = Some(exporter);
        self
    }

    #[must_use]
    pub fn with_live_bridge(mut self, bridge: LiveBridgeInfo) -> Self {
        self.live_bridge = Some(bridge);
        self
    }

    #[must_use]
    pub fn with_live_bridge_discovery(mut self, discovery: LiveBridgeDiscovery) -> Self {
        self.live_bridge_discovery = Some(discovery);
        self
    }

    #[must_use]
    pub fn with_allowed_export_dir(mut self, dir: PathBuf) -> Self {
        self.allowed_export_dir = Some(dir);
        self
    }

    #[must_use]
    pub fn with_workspace_root(mut self, path: PathBuf) -> Self {
        self.allowed_workspace_root = Some(path);
        self
    }

    #[must_use]
    pub fn with_privacy_tier(mut self, tier: PrivacyTier) -> Self {
        self.privacy_tier = tier;
        self
    }

    #[must_use]
    pub fn with_live_scene_json(mut self, scene_json: impl Into<String>) -> Self {
        self.live_scene_json = Some(scene_json.into());
        self
    }

    #[must_use]
    pub fn with_live_selection_ids(mut self, ids: Vec<String>) -> Self {
        self.live_selection_ids = ids;
        self
    }

    #[must_use]
    pub fn with_live_atom_topology(mut self, topology: impl Into<String>) -> Self {
        self.live_atom_topology = Some(topology.into());
        self
    }

    #[must_use]
    pub fn with_live_nmr_snapshot(mut self, snapshot: LiveNmrSnapshot) -> Self {
        self.live_nmr_snapshot = Some(snapshot);
        self
    }

    #[must_use]
    pub fn with_live_warnings(mut self, warnings: Vec<StructureWarning>) -> Self {
        self.live_warnings = warnings;
        self
    }

    #[must_use]
    pub fn with_attached_images(mut self, images: Vec<ImageAttachment>) -> Self {
        self.attached_images = images;
        self
    }

    /// Returns a compact atom-ID -> element/neighbors/(x, y) topology table from
    /// `live_atom_topology`, `active_scene`, or `live_scene_json`.
    #[must_use]
    pub fn resolved_atom_topology(&self) -> Option<String> {
        if let Some(ref topo) = self.live_atom_topology
            && !topo.trim().is_empty()
        {
            return Some(topo.clone());
        }
        if let Some(ref scene) = self.active_scene
            && !scene.atoms.is_empty()
        {
            return Some(format_atom_topology_table(scene));
        }
        if let Some(ref raw) = self.live_scene_json
            && let Ok(scene) = serde_json::from_str::<SceneGraph>(raw)
            && !scene.atoms.is_empty()
        {
            return Some(format_atom_topology_table(&scene));
        }
        None
    }

    /// Resolves a style ID, failing on an unknown explicit `style_id` and defaulting to
    /// `acs_journal_14_4pt` when `style_id` is `None`.
    pub fn resolve_style(&self, style_id: Option<&str>) -> Result<JournalStyle, AiError> {
        if let Some(explicit) = style_id.map(str::trim).filter(|s| !s.is_empty()) {
            return self.styles.get(explicit).cloned().ok_or_else(|| {
                let known: Vec<&str> = self.styles.keys().map(String::as_str).collect();
                AiError::InvalidArgs {
                    tool: "style_id".to_owned(),
                    message: format!(
                        "unknown style_id `{explicit}` (available: {})",
                        known.join(", ")
                    ),
                }
            });
        }
        self.styles
            .get(DEFAULT_STYLE_ID)
            .or_else(|| self.styles.values().next())
            .cloned()
            .ok_or_else(|| AiError::Config(format!("style `{DEFAULT_STYLE_ID}` not available")))
    }
}

/// Loads all 5 canonical publisher styles from disk if found, falling back to compile-time TOMLs.
#[must_use]
pub fn load_embedded_canonical_styles() -> BTreeMap<String, JournalStyle> {
    if let Ok(raw_exe) = std::env::current_exe() {
        let exe = std::fs::canonicalize(&raw_exe).unwrap_or(raw_exe);
        if let Some(dir) = exe.parent() {
            for rel in [
                "../Resources/styles",
                "styles",
                "../lib/BondSmith/styles",
                "../share/bondsmith/styles",
            ] {
                if let Ok(styles) = load_styles_dir(&dir.join(rel))
                    && !styles.is_empty()
                {
                    return styles;
                }
            }
        }
    }
    if let Some(appdir) = std::env::var_os("APPDIR") {
        let base = PathBuf::from(appdir);
        for rel in ["usr/lib/BondSmith/styles", "usr/share/bondsmith/styles"] {
            if let Ok(styles) = load_styles_dir(&base.join(rel))
                && !styles.is_empty()
            {
                return styles;
            }
        }
    }
    let embedded: [(&str, &str); 5] = [
        (
            "acs_journal_14_4pt.toml",
            include_str!("../../../config/styles/acs_journal_14_4pt.toml"),
        ),
        (
            "rsc_journal_12_2pt.toml",
            include_str!("../../../config/styles/rsc_journal_12_2pt.toml"),
        ),
        (
            "wiley_angewandte.toml",
            include_str!("../../../config/styles/wiley_angewandte.toml"),
        ),
        (
            "nature_research.toml",
            include_str!("../../../config/styles/nature_research.toml"),
        ),
        (
            "slide_16_9_hd.toml",
            include_str!("../../../config/styles/slide_16_9_hd.toml"),
        ),
    ];
    let mut map = BTreeMap::new();
    for (name, src) in embedded {
        if let Ok(s) = JournalStyle::from_toml_str(name, src) {
            map.insert(s.id.clone(), s);
        }
    }
    map
}

/// Shared tool execution engine holding persistent [`Pipeline1D`] and [`Pipeline2D`] DSP caches.
#[derive(Clone, Debug)]
pub struct ToolEngine {
    nmr_pipeline: Arc<Mutex<Pipeline1D>>,
    nmr_pipeline_2d: Arc<Mutex<Pipeline2D>>,
}

impl Default for ToolEngine {
    fn default() -> Self {
        Self::new()
    }
}

impl ToolEngine {
    #[must_use]
    pub fn new() -> Self {
        Self {
            nmr_pipeline: Arc::new(Mutex::new(Pipeline1D::new())),
            nmr_pipeline_2d: Arc::new(Mutex::new(Pipeline2D::new())),
        }
    }

    /// Returns a clone of the shared persistent 1D NMR DSP pipeline cache.
    #[must_use]
    pub fn nmr_pipeline(&self) -> Arc<Mutex<Pipeline1D>> {
        Arc::clone(&self.nmr_pipeline)
    }

    /// Returns a clone of the shared persistent 2D NMR DSP pipeline cache.
    #[must_use]
    pub fn nmr_pipeline_2d(&self) -> Arc<Mutex<Pipeline2D>> {
        Arc::clone(&self.nmr_pipeline_2d)
    }

    /// Returns the canonical JSON-Schema registry of all 28 BondSmith chemistry & NMR tools.
    #[must_use]
    pub fn tool_specs(&self) -> Vec<ToolSpec> {
        vec![
            ToolSpec {
                name: "analyze_molecule".to_owned(),
                description: "Parse a SMILES string or V2000/V3000 Molblock with RDKit + InChI 1.07 and return canonical SMILES, InChI, InChIKey, Hill formula, monoisotopic & average mass, calculated ESI HRMS adducts ([M+H]+, [M+Na]+, [M-H]-), and stereocenter/ring/heavy-atom counts.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "smiles": { "type": "string", "description": "SMILES string to analyze" },
                        "molblock": { "type": "string", "description": "Optional V2000/V3000 molblock (used if smiles omitted)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "canonical_smiles": { "type": "string" },
                        "inchi": { "type": ["string", "null"] },
                        "inchikey": { "type": ["string", "null"] },
                        "hill_formula": { "type": "string" },
                        "monoisotopic_mass": { "type": "number" },
                        "average_mw": { "type": "number" },
                        "net_charge": { "type": "integer" },
                        "hrms_adducts": { "type": ["object", "null"] },
                        "heavy_atom_count": { "type": "integer" },
                        "bond_count": { "type": "integer" },
                        "ring_count_cyclomatic": { "type": "integer" },
                        "stereocenter_count": { "type": "integer" },
                        "num_fragments": { "type": "integer" },
                        "cip_labels": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "add_molecule_to_canvas".to_owned(),
                description: "Generate a clean 2D layout from SMILES (RDKit CoordGen with automatic pure-Rust fallback) and place it into the active BondSmith SceneGraph without overlapping existing molecules.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["smiles"],
                    "properties": {
                        "smiles": { "type": "string", "description": "SMILES string of the molecule to add" },
                        "x": { "type": "number", "description": "Optional X placement coordinate in pt" },
                        "y": { "type": "number", "description": "Optional Y placement coordinate in pt" },
                        "label": { "type": "string", "description": "Optional caption/compound label (supports **bold**, _2, ^+, {#hex|text})" },
                        "color": { "type": "string", "description": "Optional hex highlight color (e.g. #c81e32)" },
                        "style_id": { "type": "string", "description": "Optional canonical style id (acs_journal_14_4pt, rsc_journal_12_2pt, wiley_angewandte, nature_research, slide_16_9_hd)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "added_atom_ids": { "type": "array", "items": { "type": "integer" } },
                        "placed_center_pt": { "type": "object" },
                        "formula": { "type": "string" },
                        "canonical_smiles": { "type": "string" },
                        "inchikey": { "type": ["string", "null"] },
                        "total_scene_atoms": { "type": "integer" },
                        "total_scene_bonds": { "type": "integer" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(false, false),
            },
            ToolSpec {
                name: "build_reaction_scheme".to_owned(),
                description: "Compile a declarative multi-panel reaction scheme JSON specification (molecules from SMILES, straight/equilibrium/resonance/retrosynthetic/block/curved arrows with rich-text conditions above/below, photoredox/hν/radical/Δ stamps, circular PG/R badges, ring fills, callout boxes, header bars) into an auto-spaced, zero-overlap BondSmith v0.2 SceneGraph.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "style_id": { "type": "string" },
                        "title": { "type": "string" },
                        "title_bar_fill_hex": { "type": "string" },
                        "panels": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "header": { "type": "string" },
                                    "header_fill_hex": { "type": "string" },
                                    "caption": { "type": "string" },
                                    "callout_box": {
                                        "type": "object",
                                        "additionalProperties": false,
                                        "properties": {
                                            "stroke_hex": { "type": "string" },
                                            "fill_hex": { "type": "string" },
                                            "stroke_width_pt": { "type": "number" },
                                            "corner_radius_pt": { "type": "number" },
                                            "top_badge": { "type": "string" }
                                        }
                                    },
                                    "rows": {
                                        "type": "array",
                                        "items": scheme_row_schema()
                                    }
                                }
                            }
                        },
                        "rows": {
                            "type": "array",
                            "items": scheme_row_schema()
                        },
                        "caption": { "type": "string" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "summary": { "type": "object" },
                        "scene": { "type": "object" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(true, true),
            },
            ToolSpec {
                name: "style_and_annotate_scene".to_owned(),
                description: "Mutate the active BondSmith SceneGraph: highlight atoms/bonds by index or element, attach circular badges, add translucent ring fills, add rich-text boxes/arrows/stamps/callout boxes, switch journal style, or horizontally align connected components.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "style_id": { "type": "string" },
                        "highlight_atom_indices": { "type": "array", "items": { "type": "integer" } },
                        "highlight_elements": { "type": "array", "items": { "type": "string" } },
                        "highlight_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "highlight_color": { "type": "string" },
                        "bold_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "dashed_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "badges": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "atom_index": { "type": "integer" },
                                    "radius_pt": { "type": "number" },
                                    "fill_hex": { "type": "string" },
                                    "stroke_hex": { "type": "string" },
                                    "label": { "type": "string" },
                                    "label_color_hex": { "type": "string" }
                                },
                                "required": ["atom_index", "fill_hex"]
                            }
                        },
                        "ring_fills": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "atom_indices": { "type": "array", "items": { "type": "integer" } },
                                    "fill_hex": { "type": "string" },
                                    "opacity": { "type": "number" }
                                },
                                "required": ["atom_indices", "fill_hex"]
                            }
                        },
                        "add_text_boxes": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "x": { "type": "number" },
                                    "y": { "type": "number" },
                                    "markup": { "type": "string" },
                                    "font_size_pt": { "type": "number" },
                                    "align": { "type": "string" },
                                    "bg_fill_hex": { "type": "string" },
                                    "padding_pt": { "type": "number" }
                                },
                                "required": ["x", "y", "markup"]
                            }
                        },
                        "add_arrows": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "kind": { "type": "string" },
                                    "start": { "type": "object", "additionalProperties": false, "properties": { "x": { "type": "number" }, "y": { "type": "number" } }, "required": ["x", "y"] },
                                    "end": { "type": "object", "additionalProperties": false, "properties": { "x": { "type": "number" }, "y": { "type": "number" } }, "required": ["x", "y"] },
                                    "control": { "type": "object", "additionalProperties": false, "properties": { "x": { "type": "number" }, "y": { "type": "number" } }, "required": ["x", "y"] },
                                    "above": { "type": "string" },
                                    "below": { "type": "string" },
                                    "color": { "type": "string" }
                                },
                                "required": ["start", "end"]
                            }
                        },
                        "add_stamps": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "kind": { "type": "string" },
                                    "x": { "type": "number" },
                                    "y": { "type": "number" },
                                    "scale": { "type": "number" },
                                    "color": { "type": "string" },
                                    "fill_hex": { "type": "string" },
                                    "label": { "type": "string" }
                                },
                                "required": ["kind", "x", "y"]
                            }
                        },
                        "add_callout_box": {
                            "type": "object",
                            "additionalProperties": false,
                            "properties": {
                                "stroke_hex": { "type": "string" },
                                "fill_hex": { "type": "string" },
                                "stroke_width_pt": { "type": "number" },
                                "corner_radius_pt": { "type": "number" },
                                "top_badge": { "type": "string" }
                            }
                        },
                        "align_components_horizontal_gap_pt": { "type": "number" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "changes_applied": { "type": "integer" },
                        "style_id": { "type": "string" },
                        "atoms": { "type": "integer" },
                        "bonds": { "type": "integer" },
                        "arrows": { "type": "integer" },
                        "text_boxes": { "type": "integer" },
                        "stamps": { "type": "integer" },
                        "shapes": { "type": "integer" },
                        "ring_fills": { "type": "integer" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(false, false),
            },
            ToolSpec {
                name: "export_publication_figure".to_owned(),
                description: "Export the active SceneGraph (or a supplied SceneGraph / .chem / .chemz path) to publication-grade SVG, PDF 1.4, or 600-DPI PNG (using the attached renderer), to LaTeX chemfig or standalone TikZ, or to chemical/FAIR interchange formats CDX, CDXML, MOL V2000, MOL V3000, SDF, NMReData v2.0 SDF, or 3D conformer XYZ.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["format"],
                    "properties": {
                        "format": { "type": "string", "enum": ["svg", "pdf", "png_600dpi", "cdx", "cdxml", "mol_v2000", "mol_v3000", "sdf", "xyz", "chemfig", "tikz", "nmredata_sdf"] },
                        "style_id": { "type": "string" },
                        "study_path": { "type": "string", "description": "Optional path to .chem or .chemz file" },
                        "compound_id": { "type": "string", "description": "Explicit compound ID to export when study_path contains multiple compounds" },
                        "output_path": { "type": "string", "description": "Optional destination path (extension must match format: .svg, .pdf, .png, .cdx, .cdxml, .mol, .sdf, .xyz, or .tex)" },
                        "overwrite": { "type": "boolean", "description": "Explicitly allow overwriting an existing file at output_path (default false)" },
                        "emit_osi_sidecar": { "type": "boolean", "description": "When exporting SVG to output_path, also write a <stem>.osi-molecule.json OSI v2 sidecar (default false)" },
                        "title": { "type": "string", "description": "Optional record title for SDF, NMReData SDF, or XYZ chemical exports" },
                        "include_hydrogens": { "type": "boolean", "description": "For XYZ 3D conformer export: sprout explicit 3D implicit hydrogens (default true)" },
                        "chemfig_standalone": { "type": "boolean", "description": "For chemfig LaTeX export: emit a complete compilable standalone document (default false)" },
                        "scene": {
                            "type": "object",
                            "description": "Optional explicit SceneGraph JSON",
                            "properties": {
                                "style_id": { "type": "string" },
                                "atoms": { "type": "array", "items": { "type": "object", "properties": { "element": { "type": "string" } } } },
                                "bonds": { "type": "array", "items": { "type": "object", "properties": { "order": { "type": "string" } } } }
                            }
                        },
                        "scene_json": scene_graph_schema("Optional alias for explicit SceneGraph JSON")
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "format": { "type": "string" },
                        "mime_type": { "type": "string" },
                        "extension": { "type": "string" },
                        "byte_length": { "type": "integer" },
                        "width_pt": { "type": "number" },
                        "height_pt": { "type": "number" },
                        "output_path": { "type": ["string", "null"] },
                        "osi_sidecar_path": { "type": ["string", "null"] },
                        "raw_sha256": { "type": "string" },
                        "app_version": { "type": "string" },
                        "palette": { "type": "string" },
                        "svg_text": { "type": ["string", "null"] },
                        "content_text": { "type": ["string", "null"] }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(true, false),
            },
            ToolSpec {
                name: "process_bruker_1d_nmr".to_owned(),
                description: "Read and process a Bruker 1D experiment folder (fid + acqus) using pure-Rust spectra-io and nmr-dsp (digital filter correction, FFT, auto-phase, arPLS baseline, Fulmer solvent referencing) OR analyze the live on-screen NMR spectrum when `bruker_path` is omitted or `\"live\"`, returning metadata, diagnostics, SNR, unrounded parabolic peaks, and clustered first-order multiplets.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "bruker_path": { "type": "string", "description": "Optional filesystem path to Bruker 1D experiment folder containing fid and acqus (omit or pass \"live\" to analyze the live desktop NMR spectrum)" },
                        "max_peaks": { "type": "integer", "description": "Maximum peaks to return (default 50)" },
                        "compound_id": { "type": "string", "description": "Optional OSI v2 compound identifier echoed for cross-app SigCurve joins" },
                        "batch_id": { "type": "string", "description": "Optional OSI v2 synthesis batch identifier echoed for cross-app joins" },
                        "assay_id": { "type": "string", "description": "Optional OSI v2 assay identifier echoed for cross-app SigCurve joins" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "folder": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "spectrometer_mhz": { "type": "number" },
                        "pulse_program": { "type": "string" },
                        "is_dept_or_phase_edited": { "type": "boolean" },
                        "solvent": { "type": "string" },
                        "num_points": { "type": "integer" },
                        "snr": { "type": "number" },
                        "fid_sha256": { "type": ["string", "null"] },
                        "acqus_sha256": { "type": ["string", "null"] },
                        "tree_manifest_sha256": { "type": ["string", "null"] },
                        "peaks": { "type": "array", "items": { "type": "object" } },
                        "multiplets": { "type": "array", "items": { "type": "object" } },
                        "excluded_peaks": { "type": "array", "items": { "type": "object" } },
                        "source": { "type": ["string", "null"] },
                        "compound_id": { "type": ["string", "null"] },
                        "batch_id": { "type": ["string", "null"] },
                        "assay_id": { "type": ["string", "null"] }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "check_nmr_structure_consistency".to_owned(),
                description: "Perform a heuristic literature shift-window consistency check between a SMILES structure and observed 1H or 13C NMR peaks (or a Bruker 1D folder), cross-checking Fulmer (2010) residual solvent/water peaks. Explicitly heuristic — NOT DFT shift prediction.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["smiles"],
                    "properties": {
                        "smiles": { "type": "string" },
                        "nucleus": { "type": "string", "description": "1H or 13C (inferred from Bruker folder if omitted)" },
                        "solvent": { "type": "string", "description": "Solvent name (e.g. CDCl3, DMSO-d6, D2O, CD3OD)" },
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D folder to process & pick peaks from" },
                        "peaks": {
                            "type": "array",
                            "description": "Peak list (NmrPeak objects with {ppm, rel_intensity, polarity, multiplicity, integral, j_hz, ppm_range}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "rel_intensity": { "type": "number" },
                                    "polarity": { "type": "string" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } },
                                    "ppm_range": { "type": "array", "items": { "type": "number" } }
                                }
                            }
                        }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "analysis_type": { "type": "string" },
                        "consistency_status": { "type": "string", "enum": ["consistent", "inconsistent", "requires_review"] },
                        "disclaimer": { "type": "string" },
                        "canonical_smiles": { "type": "string" },
                        "formula": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "observed_peak_count": { "type": "integer" },
                        "non_solvent_peak_count": { "type": "integer" },
                        "solvent_matches": { "type": "array", "items": { "type": "object" } },
                        "tentative_matches": { "type": "array", "items": { "type": "object" } },
                        "findings": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "draft_experimental_section".to_owned(),
                description: "Draft a copy-ready publication Experimental Section NMR + calculated HRMS paragraph in ACS, RSC, or Nature house style from SMILES, compound name, and NMR peak metadata (or directly from a Bruker folder / live on-screen NMR spectrum).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["smiles", "compound_name"],
                    "properties": {
                        "smiles": { "type": "string" },
                        "compound_name": { "type": "string" },
                        "journal": { "type": "string", "enum": ["acs", "rsc", "nature"] },
                        "nucleus": { "type": "string" },
                        "spectrometer_mhz": { "type": "number" },
                        "solvent": { "type": "string" },
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D folder to extract clustered multiplets from when `peaks` is omitted" },
                        "peaks": {
                            "type": "array",
                            "description": "Peak list (NmrPeak objects with {ppm, rel_intensity, polarity, multiplicity, integral, j_hz, ppm_range}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "rel_intensity": { "type": "number" },
                                    "polarity": { "type": "string" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } },
                                    "ppm_range": { "type": "array", "items": { "type": "number" } }
                                }
                            }
                        },
                        "yield_text": { "type": "string" },
                        "appearance": { "type": "string" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "journal": { "type": "string" },
                        "compound_name": { "type": "string" },
                        "formula": { "type": "string" },
                        "inchikey": { "type": ["string", "null"] },
                        "hrms_m_plus_h": { "type": ["number", "null"] },
                        "plain_text": { "type": "string" },
                        "markdown": { "type": "string" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "inspect_study".to_owned(),
                description: "Inspect a .chemz archive, .chem package directory, or the active study session (including live desktop scene, selection IDs, atom topology, optional study compounds/multi-spectrum summary, and live NMR snapshot over the Live Bridge).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "path": { "type": "string", "description": "Optional path to .chemz archive or .chem directory" },
                        "include_compounds": { "type": "boolean", "description": "When connected to the live desktop bridge, also fetch the study-level compound list (default false)" },
                        "include_spectra_summary": { "type": "boolean", "description": "When connected to the live desktop bridge, also fetch the study-level multi-spectrum summary (default false)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "source": { "type": "string" },
                        "study_id": { "type": ["string", "null"] },
                        "title": { "type": ["string", "null"] },
                        "compound_count": { "type": ["integer", "null"] },
                        "compounds": { "type": ["array", "null"] }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "lookup_reagent".to_owned(),
                description: "Fuzzy, case-insensitive offline lookup in BondSmith's curated synthetic, medicinal, and photoredox reagent/catalyst/ligand/solvent library (317 entries), returning canonical name, aliases, formula, MW, role, RDKit-parseable SMILES, and journal condition markup.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["query"],
                    "properties": {
                        "query": { "type": "string", "description": "Reagent name, abbreviation, alias, formula, or role (e.g. HATU, Pd(PPh3)4, 4CzIPN, Dess-Martin, K2CO3, photocatalyst)" },
                        "limit": { "type": "integer", "description": "Maximum matches to return (default 8, max 25)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "query": { "type": "string" },
                        "total_matches": { "type": "integer" },
                        "matches": { "type": "array", "items": { "type": "object" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "validate_structure".to_owned(),
                description: "Run deterministic scientific chemical structure validation (valence, formal charge, stereochemistry/wedge orientation, aromaticity, 2D drawing geometry, plus RDKit sanitization when loaded) on a SMILES string, a serialized BondSmith SceneGraph JSON, or the live open canvas when both are omitted.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string to validate" },
                        "scene_json": { "type": "string", "description": "Optional serialized BondSmith SceneGraph JSON string to validate (omit both `smiles` and `scene_json` to validate the live open canvas)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "valid": { "type": "boolean" },
                        "error_count": { "type": "integer" },
                        "warning_count": { "type": "integer" },
                        "info_count": { "type": "integer" },
                        "warnings": { "type": "array", "items": { "type": "object" } },
                        "atom_count": { "type": "integer" },
                        "bond_count": { "type": "integer" },
                        "summary": { "type": "string" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "resolve_name_or_cas".to_owned(),
                description: "Offline chemical name/CAS resolver and structure-to-name engine (pure Rust, zero network). Resolves CAS numbers, drug/trivial names, abbreviations, and systematic IUPAC names to SMILES with ranked curated alternatives, OR names a provided `smiles`, `scene_json`, or the active live canvas structure.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "query": { "type": "string", "description": "Chemical name, synonym, abbreviation, systematic IUPAC name, or CAS Registry Number (e.g. \"50-78-2\", \"aspirin\", \"4-bromophenol\")" },
                        "limit": { "type": "integer", "description": "Maximum ranked curated alternatives to return (default 8, max 25)" },
                        "smiles": { "type": "string", "description": "Optional SMILES string for structure-to-name lookup when `query` is omitted" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object for structure-to-name lookup when `query` is omitted")
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "mode": { "type": "string" },
                        "found": { "type": "boolean" },
                        "canonical_name": { "type": ["string", "null"] },
                        "cas": { "type": ["string", "null"] },
                        "smiles": { "type": ["string", "null"] },
                        "source": { "type": "string" },
                        "alternatives": { "type": "array", "items": { "type": "object" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "predict_nmr_shifts".to_owned(),
                description: "Predict 1D 1H and 13C NMR chemical shifts offline from a SMILES string, a BondSmith SceneGraph (`scene_json`), or the active live canvas using deterministic empirical additive increment tables (Pretsch/Shoolery/Grant-Paul/Lindeman-Adams) and topological symmetry perception, returning per-atom shifts, grouped proton signals, multiplicities, and uncertainty/confidence estimates.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string to predict NMR shifts for" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object; falls back to the active live canvas when both `smiles` and `scene_json` are omitted"),
                        "nucleus": { "type": "string", "enum": ["1H", "13C", "both"], "description": "Nucleus to predict: \"1H\", \"13C\", or \"both\" (default \"both\")" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "method": { "type": "string" },
                        "disclaimer": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "proton_shifts": { "type": "array", "items": { "type": "object" } },
                        "grouped_proton_signals": { "type": "array", "items": { "type": "object" } },
                        "carbon_shifts": { "type": "array", "items": { "type": "object" } },
                        "confidence_summary": { "type": "object" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "auto_assign_nmr".to_owned(),
                description: "Optimally assign experimental 1D 1H or 13C/DEPT-135 NMR multiplets (from a Bruker folder, the live on-screen NMR spectrum, or a supplied `multiplets` array) to atoms of a SMILES, `scene_json`, or active canvas structure using offline shift prediction paired with exact O(N^3) Hungarian optimal matching.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string of the target structure" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object; falls back to active live canvas if omitted"),
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D experiment folder path containing fid and acqus" },
                        "multiplets": {
                            "type": "array",
                            "description": "Optional experimental multiplets (objects with {ppm or ppm_center, ppm_high, ppm_low, rel_intensity, multiplicity, integral or normalized_h, polarity, j_hz, ppm_range}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "id": { "type": "string" },
                                    "ppm": { "type": "number" },
                                    "ppm_center": { "type": "number" },
                                    "ppm_high": { "type": "number", "description": "Optional downfield multiplet boundary in ppm" },
                                    "ppm_low": { "type": "number", "description": "Optional upfield multiplet boundary in ppm" },
                                    "rel_intensity": { "type": "number" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "normalized_h": { "type": "number" },
                                    "raw_area": { "type": "number" },
                                    "polarity": { "type": "string" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } },
                                    "ppm_range": { "type": "array", "items": { "type": "number" } }
                                }
                            }
                        },
                        "nucleus": { "type": "string", "enum": ["1H", "13C"], "description": "Observed nucleus: \"1H\" or \"13C\" (inferred from Bruker/live spectrum if omitted, else \"1H\")" },
                        "is_dept135": { "type": "boolean", "description": "Optional flag indicating DEPT-135 phase-edited 13C multiplets (inferred from Bruker/live spectrum if omitted)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "method": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "is_dept135": { "type": "boolean" },
                        "matched_count": { "type": "integer" },
                        "assignments": { "type": "array", "items": { "type": "object" } },
                        "unmatched_multiplet_indices": { "type": "array", "items": { "type": "integer" } },
                        "unmatched_atom_ids": { "type": "array", "items": { "type": "integer" } },
                        "unmatched_warnings": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "compute_medchem_descriptors".to_owned(),
                description: "Compute offline medicinal chemistry physicochemical descriptors (Wildman-Crippen cLogP, Ertl TPSA, Bickerton QED, Lipinski/Veber compliance, Fsp3, molar refractivity, aqueous pKa estimates, clean-room structural alerts) AND a high-resolution CIAAW/AME2020 ESI isotope pattern envelope from SMILES, `scene_json`, or the active live canvas.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string to analyze" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object; falls back to active live canvas when omitted"),
                        "adduct": { "type": "string", "enum": ["M+H", "M+Na", "M-H", "M+Cl", "M+K", "M+2H", "Neutral"], "description": "ESI ionization adduct for isotope envelope simulation (default \"M+H\")" },
                        "resolution": { "type": "number", "minimum": 100.0, "maximum": 1000000.0, "description": "Mass spectrometer resolving power R = m/Δm for Gaussian envelope broadening (default 10000, clamped to 100..=1000000)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "formula": { "type": "string" },
                        "molecular_weight": { "type": "number" },
                        "exact_mass": { "type": "number" },
                        "clogp": { "type": "number" },
                        "tpsa": { "type": "number" },
                        "qed": { "type": "number" },
                        "lipinski_pass": { "type": "boolean" },
                        "veber_pass": { "type": "boolean" },
                        "structural_alerts": { "type": "array", "items": { "type": "object" } },
                        "isotope_pattern": { "type": "object" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "calculate_stoichiometry".to_owned(),
                description: "Extract reaction components (reactants, reagents, products) from a BondSmith reaction SceneGraph (supplied `scene_json` or active live canvas) or use explicit `rows` to compute a complete lab-notebook stoichiometry table (MW, Hill formula, equivalents, mmol, mass mg, volume uL, limiting reagent, theoretical & isolated % yield, plus Markdown/CSV/TSV exports).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "scene_json": scene_graph_schema("Optional BondSmith reaction SceneGraph JSON object; falls back to active live canvas when both `rows` and `scene_json` are omitted"),
                        "scale_mmol": { "type": "number", "description": "Limiting reagent reaction scale in mmol (default 1.0)" },
                        "isolated_mg": { "type": "number", "description": "Optional isolated mass of primary product in mg to compute % yield" },
                        "compound_id": { "type": "string", "description": "Optional OSI v2 compound identifier echoed for cross-app SigCurve joins" },
                        "batch_id": { "type": "string", "description": "Optional OSI v2 synthesis batch identifier echoed for cross-app joins" },
                        "assay_id": { "type": "string", "description": "Optional OSI v2 assay identifier echoed for cross-app SigCurve joins" },
                        "rows": {
                            "type": "array",
                            "description": "Optional explicit stoichiometry rows (overrides automatic SceneGraph extraction)",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "component_id": { "type": "string" },
                                    "name": { "type": "string" },
                                    "role": { "type": "string", "enum": ["reactant", "reagent", "catalyst", "base", "solvent", "product"] },
                                    "smiles": { "type": "string" },
                                    "formula": { "type": "string" },
                                    "mw": { "type": "number" },
                                    "equivalents": { "type": "number" },
                                    "density_g_ml": { "type": "number" },
                                    "molarity_m": { "type": "number" },
                                    "purity_pct": { "type": "number" },
                                    "is_limiting": { "type": "boolean" }
                                }
                            }
                        }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "scale_mmol": { "type": "number" },
                        "limiting_id": { "type": "string" },
                        "rows": { "type": "array", "items": { "type": "object" } },
                        "input_source": { "type": "string" },
                        "arrow_conditions": { "type": "array", "items": { "type": "string" } },
                        "compound_id": { "type": ["string", "null"] },
                        "batch_id": { "type": ["string", "null"] },
                        "assay_id": { "type": ["string", "null"] }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "process_2d_nmr".to_owned(),
                description: "Load a Bruker 2D (ser/2rr), Varian/Agilent 2D (fid+procpar), or NMRPipe 2D (.ft2/.ft1) dataset from a confined workspace path, run nmr-dsp Pipeline2D (or read a pre-processed 2rr / NMRPipe matrix), pick cross-peaks via pick_cross_peaks_2d, and return experiment type, chemical-shift axes, SNR/noise sigma, and top cross-peaks (f2_ppm, f1_ppm, intensity, polarity).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["path"],
                    "properties": {
                        "path": { "type": "string", "description": "Workspace-confined path to a Bruker 2D experiment directory, Varian 2D .fid directory, or NMRPipe 2D file" },
                        "format": { "type": "string", "enum": ["auto", "bruker_2d", "varian_2d", "nmrpipe_2d"], "description": "Optional vendor format hint (default \"auto\")" },
                        "prefer_processed": { "type": "boolean", "description": "For Bruker 2D folders containing pdata/<n>/2rr, read the processed matrix directly instead of re-transforming raw ser (default true)" },
                        "magnitude_mode": { "type": "boolean", "description": "Force magnitude-mode display when transforming raw time-domain 2D data" },
                        "include_negative": { "type": "boolean", "description": "Include negative cross-peaks (defaults to true for multiplicity-edited HSQC/HMQC, false otherwise)" },
                        "min_snr": { "type": "number", "minimum": 1.0, "description": "Minimum cross-peak SNR threshold above noise sigma (default 5.0)" },
                        "exclude_diagonal_ppm": { "type": "number", "minimum": 0.0, "description": "Optional half-width in ppm around the homonuclear diagonal |f2_ppm - f1_ppm| to exclude" },
                        "max_peaks": { "type": "integer", "minimum": 1, "maximum": 500, "description": "Maximum cross-peaks to return sorted by |intensity| (default 50, max 500)" },
                        "f2_zf_size": { "type": "integer", "minimum": 2, "maximum": 8192, "description": "Optional F2 FFT zero-fill size when running Pipeline2D" },
                        "f1_zf_size": { "type": "integer", "minimum": 2, "maximum": 4096, "description": "Optional F1 FFT zero-fill size when running Pipeline2D" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "source_path": { "type": "string" },
                        "vendor_format": { "type": "string" },
                        "processing_source": { "type": "string" },
                        "experiment_type": { "type": "string" },
                        "is_phase_edited": { "type": "boolean" },
                        "rows_f1": { "type": "integer" },
                        "cols_f2": { "type": "integer" },
                        "axes": { "type": "object" },
                        "noise_sigma": { "type": "number" },
                        "max_abs_intensity": { "type": "number" },
                        "snr": { "type": "number" },
                        "cross_peak_count": { "type": "integer" },
                        "cross_peaks": { "type": "array", "items": { "type": "object" } },
                        "warnings": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "rank_regioisomers_case".to_owned(),
                description: "Deterministically rank candidate regioisomers, constitutional isomers, or diastereomers against HRMS [M+H]+ exact mass, 1D 1H/13C chemical shifts, multiplicity-edited HSQC, long-range HMBC, and 3D NOESY/ROESY evidence via BondSmith's offline CASE referee, returning ranked isomers, confidence margin/score, and per-correlation supporting/contradicting citations.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["candidates"],
                    "properties": {
                        "candidates": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 64,
                            "description": "Candidate chemical structures to rank (up to 64)",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["smiles"],
                                "properties": {
                                    "id": { "type": "string", "description": "Stable candidate identifier (auto-generated if omitted)" },
                                    "label": { "type": "string", "description": "Human-readable isomer label" },
                                    "smiles": { "type": "string", "description": "Candidate SMILES string" },
                                    "noe_distances_3d": {
                                        "type": "array",
                                        "maxItems": 256,
                                        "description": "Optional 3D through-space heavy-atom interatomic distances for diastereomer NOESY scoring",
                                        "items": {
                                            "type": "object",
                                            "additionalProperties": false,
                                            "required": ["atom_a", "atom_b", "distance_angstrom"],
                                            "properties": {
                                                "atom_a": { "type": "integer", "minimum": 1 },
                                                "atom_b": { "type": "integer", "minimum": 1 },
                                                "distance_angstrom": { "type": "number", "minimum": 0.0 }
                                            }
                                        }
                                    }
                                }
                            }
                        },
                        "observed_1h_ppm": { "type": "array", "maxItems": 512, "items": { "type": "number" } },
                        "observed_13c_ppm": { "type": "array", "maxItems": 512, "items": { "type": "number" } },
                        "observed_hsqc": {
                            "type": "array",
                            "maxItems": 512,
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["h_ppm", "c_ppm"],
                                "properties": {
                                    "h_ppm": { "type": "number" },
                                    "c_ppm": { "type": "number" },
                                    "is_ch2": { "type": "boolean" }
                                }
                            }
                        },
                        "observed_hmbc": {
                            "type": "array",
                            "maxItems": 512,
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["h_ppm", "c_ppm"],
                                "properties": {
                                    "h_ppm": { "type": "number" },
                                    "c_ppm": { "type": "number" }
                                }
                            }
                        },
                        "observed_noesy": {
                            "type": "array",
                            "maxItems": 512,
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["h1_ppm", "h2_ppm"],
                                "properties": {
                                    "h1_ppm": { "type": "number" },
                                    "h2_ppm": { "type": "number" },
                                    "intensity": { "type": "string", "enum": ["strong", "medium", "weak", "absent"] }
                                }
                            }
                        },
                        "observed_hrms_mh": { "type": "number", "description": "Observed [M+H]+ exact mass (m/z in Da)" },
                        "hrms_tol_ppm": { "type": "number", "description": "HRMS mass tolerance in ppm (default 5.0)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "winner_id": { "type": "string" },
                        "winner_label": { "type": "string" },
                        "confidence_score": { "type": "number" },
                        "winner_posterior_probability": { "type": "number" },
                        "confidence_margin": { "type": "number" },
                        "active_modalities": { "type": "array", "items": { "type": "string" } },
                        "ranked_candidates": { "type": "array", "items": { "type": "object" } },
                        "citations": { "type": "array", "items": { "type": "object" } },
                        "markdown_summary": { "type": "string" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "deconvolve_nmr_region".to_owned(),
                description: "Resolve overlapping 1D NMR peaks in a chemical-shift region [lo_ppm, hi_ppm] into analytical pseudo-Voigt, Lorentzian, or Gaussian line-shape components using bounded Levenberg-Marquardt nonlinear least squares on supplied (ppm_axis, intensity) arrays, a workspace-confined Bruker 1D folder, or the live desktop 1D spectrum, returning fitted components, analytical integrals, and R^2.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["lo_ppm", "hi_ppm"],
                    "properties": {
                        "lo_ppm": { "type": "number", "description": "Region chemical shift bound in ppm (order-insensitive with hi_ppm)" },
                        "hi_ppm": { "type": "number", "description": "Region chemical shift bound in ppm (order-insensitive with lo_ppm)" },
                        "ppm_axis": { "type": "array", "maxItems": 262144, "items": { "type": "number" }, "description": "Chemical shift axis in ppm (must match intensity length)" },
                        "intensity": { "type": "array", "maxItems": 262144, "items": { "type": "number" }, "description": "Phased, baseline-corrected 1D spectrum intensities" },
                        "bruker_path": { "type": "string", "description": "Optional workspace-confined Bruker 1D folder path or \"live\" when ppm_axis/intensity are omitted" },
                        "model": { "type": "string", "enum": ["pseudo_voigt", "lorentzian", "gaussian"], "description": "Analytical line-shape model (default \"pseudo_voigt\")" },
                        "max_peaks": { "type": "integer", "minimum": 1, "maximum": 32, "description": "Maximum components to fit (default 16, max 32)" },
                        "min_snr": { "type": "number", "minimum": 1.0, "description": "Minimum component height in noise sigma units (default 5.0)" },
                        "max_iterations": { "type": "integer", "minimum": 1, "maximum": 200, "description": "Maximum Levenberg-Marquardt iterations (default 60)" },
                        "sfo1_mhz": { "type": "number", "minimum": 0.0, "description": "Optional observe frequency in MHz for reporting fwhm_hz" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "source": { "type": "string" },
                        "source_path": { "type": ["string", "null"] },
                        "region_ppm": { "type": "array", "items": { "type": "number" } },
                        "model": { "type": "string" },
                        "sfo1_mhz": { "type": "number" },
                        "points_in_region": { "type": "integer" },
                        "component_count": { "type": "integer" },
                        "components": { "type": "array", "items": { "type": "object" } },
                        "total_analytical_area": { "type": "number" },
                        "r_squared": { "type": "number" },
                        "residual_rms": { "type": "number" },
                        "iterations": { "type": "integer" },
                        "converged": { "type": "boolean" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "detect_nmr_impurities".to_owned(),
                description: "Detect ubiquitous trace laboratory solvents, water, and greases in 1H or 13C NMR peak lists (or a workspace Bruker 1D folder / live spectrum) against the embedded Fulmer et al. (2010) library (22 impurities x 10 deuterated solvents), returning multi-signal confidence scores and merged exclusion windows.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["solvent"],
                    "properties": {
                        "solvent": { "type": "string", "description": "Deuterated NMR solvent (e.g. CDCl3, DMSO-d6, CD3OD, D2O, Acetone-d6, CD3CN, C6D6, CD2Cl2, THF-d8, Toluene-d8)" },
                        "nucleus": { "type": "string", "enum": ["1H", "13C"], "description": "Observed nucleus: \"1H\" or \"13C\" (inferred from Bruker/live spectrum if omitted, else \"1H\")" },
                        "peaks": {
                            "type": "array",
                            "maxItems": 2048,
                            "description": "Observed peak list (NmrPeak objects with {ppm, intensity, rel_intensity, polarity, multiplicity, integral, j_hz, ppm_range}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "intensity": { "type": "number" },
                                    "rel_intensity": { "type": "number" },
                                    "polarity": { "type": "string" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } },
                                    "ppm_range": { "type": "array", "items": { "type": "number" } }
                                }
                            }
                        },
                        "bruker_path": { "type": "string", "description": "Optional workspace-confined Bruker 1D folder path or \"live\" when peaks are omitted" },
                        "tolerance_ppm": { "type": "number", "minimum": 0.001, "maximum": 5.0, "description": "Chemical-shift matching tolerance in ppm (default 0.05 for 1H, 0.50 for 13C)" },
                        "min_exclusion_confidence": { "type": "number", "minimum": 0.0, "maximum": 1.0, "description": "Minimum confidence cutoff for generated exclusion windows (default 0.45)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "library": { "type": "string" },
                        "solvent": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "tolerance_ppm": { "type": "number" },
                        "input_peak_count": { "type": "integer" },
                        "match_count": { "type": "integer" },
                        "matches": { "type": "array", "items": { "type": "object" } },
                        "exclusion_windows": { "type": "array", "items": { "type": "object" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "compute_qnmr_purity".to_owned(),
                description: "Compute quantitative 1H NMR (qNMR) purity (% w/w), analyte amount (mmol), external-calibration concentration (mmol/L), signal-to-signal RSD (%), and quality warnings using internal-standard or external-calibration mode.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["mode", "analyte_name", "analyte_mass_mg", "signals"],
                    "properties": {
                        "mode": { "type": "string", "enum": ["internal_standard", "external_calibration"], "description": "Quantitation mode" },
                        "analyte_name": { "type": "string", "description": "Analyte name or sample code" },
                        "analyte_mass_mg": { "type": "number", "description": "Weighed analyte mass in mg (> 0)" },
                        "analyte_mw": { "type": "number", "description": "Analyte average molecular weight in g/mol (optional if analyte_smiles is supplied)" },
                        "analyte_smiles": { "type": "string", "description": "Optional analyte SMILES used to compute average MW when analyte_mw is omitted" },
                        "signals": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 128,
                            "description": "Integrated analyte 1H multiplets",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["label", "ppm", "num_protons", "integral"],
                                "properties": {
                                    "label": { "type": "string" },
                                    "ppm": { "type": "number" },
                                    "num_protons": { "type": "number" },
                                    "integral": { "type": "number" }
                                }
                            }
                        },
                        "std_name": { "type": "string", "description": "Internal standard name (internal_standard mode)" },
                        "std_mass_mg": { "type": "number", "description": "Weighed internal standard mass in mg (internal_standard mode)" },
                        "std_mw": { "type": "number", "description": "Internal standard average MW in g/mol (internal_standard mode)" },
                        "std_purity_pct": { "type": "number", "description": "Certified internal standard purity in % w/w, (0, 100] (internal_standard mode)" },
                        "std_protons": { "type": "number", "description": "Number of protons in the integrated internal standard signal (internal_standard mode)" },
                        "std_integral": { "type": "number", "description": "Integral of the internal standard signal (internal_standard mode)" },
                        "calibration_factor_mmol_per_area": { "type": "number", "description": "External calibration factor in mmol per unit proton-normalized area (external_calibration mode)" },
                        "sample_volume_ml": { "type": "number", "description": "Total NMR sample volume in mL (external_calibration mode)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "mode": { "type": "string" },
                        "analyte_name": { "type": "string" },
                        "analyte_mw": { "type": "number" },
                        "analyte_mass_mg": { "type": "number" },
                        "mean_purity_pct": { "type": "number" },
                        "sd_purity_pct": { "type": ["number", "null"] },
                        "rsd_pct": { "type": ["number", "null"] },
                        "analyte_mmol": { "type": "number" },
                        "concentration_mmol_per_l": { "type": ["number", "null"] },
                        "signals": { "type": "array", "items": { "type": "object" } },
                        "warnings": { "type": "array", "items": { "type": "object" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "compile_supporting_info".to_owned(),
                description: "Compile and atomically export a multi-compound Supporting Information PDF 1.4 (.pdf), Experimental Section Word document (.docx), or FAIR NMReData v2.0 archive (.sdf) to a workspace-confined output path with strict symlink and overwrite guards.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["format", "output_path"],
                    "properties": {
                        "format": { "type": "string", "enum": ["pdf", "docx", "nmredata_sdf"], "description": "Target Supporting Information format" },
                        "output_path": { "type": "string", "description": "Workspace-confined output path ending in .pdf, .docx, or .sdf" },
                        "overwrite": { "type": "boolean", "description": "Explicitly allow overwriting an existing file at output_path (default false)" },
                        "manuscript_title": { "type": "string", "description": "Manuscript or SI title (default \"Supporting Information\")" },
                        "subtitle": { "type": "string", "description": "Optional subtitle or manuscript identifier (used in DOCX)" },
                        "authors": { "type": "array", "maxItems": 100, "items": { "type": "string" }, "description": "Author list" },
                        "general_methods": { "type": "string", "description": "Optional General Methods paragraph (used in DOCX)" },
                        "journal": { "type": "string", "enum": ["jacs_acs", "org_lett", "angew_wiley", "rsc", "nature_chem"], "description": "Journal house preset (default \"jacs_acs\")" },
                        "include_toc": { "type": "boolean", "description": "Include Table of Contents in SI PDF (default true)" },
                        "include_hrms_summary_table": { "type": "boolean", "description": "Include HRMS Summary Table in SI PDF/DOCX (default true)" },
                        "study_path": { "type": "string", "description": "Optional workspace-confined .chem or .chemz study to export when compounds is omitted" },
                        "compounds": {
                            "type": "array",
                            "maxItems": 128,
                            "description": "Ordered list of compounds to compile",
                            "items": si_compound_item_schema()
                        }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "format": { "type": "string" },
                        "mime_type": { "type": "string" },
                        "extension": { "type": "string" },
                        "output_path": { "type": "string" },
                        "byte_length": { "type": "integer" },
                        "raw_sha256": { "type": "string" },
                        "compound_count": { "type": "integer" },
                        "journal": { "type": "string" },
                        "manuscript_title": { "type": "string" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(true, false),
            },
            ToolSpec {
                name: "build_biopolymer_helm".to_owned(),
                description: "Build a peptide, DNA, RNA, modified oligonucleotide (2'-OMe, 2'-F, LNA, phosphorothioate), or HELM 1.0 biopolymer offline, returning Hill formula, exact neutral monoisotopic mass, IUPAC average MW, multi-charge positive/negative ESI m/z envelope, canonical SMILES, monomer bead descriptors, 2D SceneGraph summary, and optional canvas insertion.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["sequence"],
                    "properties": {
                        "sequence": { "type": "string", "description": "1-letter (e.g. Ac-GGRGDS-NH2), 3-letter (Ala-Gly-Ser), modified oligo (5'-mA*mG*C*U-3'), or HELM 1.0 string (PEPTIDE1{A.G.S.K}$$$$, RNA1{R(A)P.R(G)P.R(U)}$$$$)" },
                        "kind": { "type": "string", "enum": ["peptide", "dna", "rna", "modified_oligo"], "description": "Optional biopolymer class (inferred from sequence/HELM prefix when omitted)" },
                        "cyclic": { "type": "boolean", "description": "Build a head-to-tail cyclic biopolymer (default false)" },
                        "insert_to_canvas": { "type": "boolean", "description": "Insert the generated 2D SceneGraph onto the active canvas (default false)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "kind": { "type": "string" },
                        "normalized_sequence": { "type": "string" },
                        "helm": { "type": "string" },
                        "cyclic": { "type": "boolean" },
                        "monomer_count": { "type": "integer" },
                        "formula": { "type": "string" },
                        "element_counts": { "type": "object" },
                        "monoisotopic_mass": { "type": "number" },
                        "average_mw": { "type": "number" },
                        "esi_envelope": { "type": "array", "items": { "type": "object" } },
                        "disulfide_bridges": { "type": "array", "items": { "type": "array" } },
                        "smiles": { "type": "string" },
                        "beads": { "type": "array", "items": { "type": "object" } },
                        "scene_summary": { "type": "object" },
                        "inserted_to_canvas": { "type": "boolean" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(false, true),
            },
            ToolSpec {
                name: "generate_dft_giao_deck".to_owned(),
                description: "Generate local ORCA 5/6, Gaussian 16, or xTB/CREST DFT-GIAO NMR input deck(s) from a SMILES string (via ETKDGv3/MMFF94s 3D conformers) or explicit 3D XYZ atoms, returning deck text, 1-based atom mapping, run commands, and optional workspace-confined file write.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["engine"],
                    "properties": {
                        "engine": {
                            "type": "string",
                            "enum": ["orca", "orca5", "orca6", "gaussian", "gaussian16", "xtb_crest"],
                            "description": "Target quantum-chemistry program family"
                        },
                        "smiles": { "type": "string", "description": "SMILES used to generate ETKDGv3/MMFF94s 3D conformer geometry when explicit atoms are omitted" },
                        "atoms": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 512,
                            "description": "Explicit 3D Cartesian atoms in Angstrom (alternative to smiles)",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["element", "x", "y", "z"],
                                "properties": {
                                    "element": { "type": "string" },
                                    "x": { "type": "number" },
                                    "y": { "type": "number" },
                                    "z": { "type": "number" },
                                    "scene_atom_id": { "type": "string" }
                                }
                            }
                        },
                        "conformers": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 64,
                            "description": "Optional multi-conformer 3D coordinate frames matching atoms order",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["coordinates_angstrom"],
                                "properties": {
                                    "label": { "type": "string" },
                                    "coordinates_angstrom": {
                                        "type": "array",
                                        "minItems": 1,
                                        "maxItems": 512,
                                        "items": {
                                            "type": "array",
                                            "minItems": 3,
                                            "maxItems": 3,
                                            "items": { "type": "number" }
                                        }
                                    }
                                }
                            }
                        },
                        "max_conformers": { "type": "integer", "minimum": 1, "maximum": 64, "description": "Maximum ETKDGv3 conformers to embed from smiles (default 1)" },
                        "seed": { "type": "integer", "minimum": 0, "maximum": 4294967295u64, "description": "Deterministic ETKDGv3 RNG seed (default 42)" },
                        "title": { "type": "string", "description": "Job title and suggested file name stem (default \"bondsmith_nmr\")" },
                        "preset": {
                            "type": "string",
                            "enum": [
                                "mpw1pw91_6311g2dp_chcl3",
                                "mpw1pw91_6311g2dp_dmso",
                                "mpw1pw91_6311g2dp_gas",
                                "wb97xd_def2tzvp_chcl3",
                                "wb97xd_def2tzvp_dmso",
                                "b3lyp_6311g2dp_chcl3",
                                "pbe0_pcsseg2_chcl3",
                                "custom"
                            ],
                            "description": "CHESHIRE DFT functional/basis/solvent preset (default \"mpw1pw91_6311g2dp_chcl3\")"
                        },
                        "custom_level": {
                            "type": "object",
                            "additionalProperties": false,
                            "required": ["functional", "basis"],
                            "description": "Required when preset is \"custom\"",
                            "properties": {
                                "functional": { "type": "string" },
                                "basis": { "type": "string" },
                                "solvent": { "type": "string" },
                                "solvent_model": { "type": "string", "enum": ["smd", "pcm"] }
                            }
                        },
                        "charge": { "type": "integer", "minimum": -16, "maximum": 16, "description": "Total molecular formal charge (inferred from smiles when omitted, otherwise 0)" },
                        "multiplicity": { "type": "integer", "minimum": 1, "maximum": 16, "description": "Spin multiplicity 2S+1 (default 1)" },
                        "nprocs": { "type": "integer", "minimum": 1, "maximum": 256, "description": "CPU cores requested in the deck (default 4)" },
                        "maxcore_mb": { "type": "integer", "minimum": 128, "maximum": 1048576, "description": "Memory per core in MB (default 2000)" },
                        "compute_j_couplings": { "type": "boolean", "description": "Request DFT spin-spin J couplings alongside GIAO shieldings (default false)" },
                        "nuclei": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 7,
                            "items": { "type": "string", "enum": ["1H", "13C", "15N", "19F", "31P", "11B", "29Si"] },
                            "description": "Nuclei of interest (default [\"1H\", \"13C\"])"
                        },
                        "extra_keywords": {
                            "type": "array",
                            "maxItems": 16,
                            "items": { "type": "string" },
                            "description": "Additional single-token engine keywords"
                        },
                        "output_path": { "type": "string", "description": "Optional workspace-confined file path to write the generated single-conformer deck" },
                        "overwrite": { "type": "boolean", "description": "Allow overwriting an existing file at output_path (default false)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "engine": { "type": "string" },
                        "preset": { "type": "string" },
                        "title": { "type": "string" },
                        "conformer_count": { "type": "integer" },
                        "conformer_method": { "type": ["string", "null"] },
                        "file_name": { "type": "string" },
                        "deck": { "type": "string" },
                        "atom_map": { "type": "array", "items": { "type": "object" } },
                        "commands": { "type": "array", "items": { "type": "object" } },
                        "warnings": { "type": "array", "items": { "type": "string" } },
                        "decks": { "type": "array", "items": { "type": "object" } },
                        "written_path": { "type": ["string", "null"] },
                        "raw_sha256": { "type": ["string", "null"] }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(true, false),
            },
            ToolSpec {
                name: "analyze_dft_giao_nmr".to_owned(),
                description: "Parse ORCA 5/6, Gaussian 16, or xTB/CREST NMR output text or workspace-confined files, compute CHESHIRE Boltzmann-averaged chemical shifts at temp_k (default 298.15 K), and optionally compute DP4+ (uDP4+/sDP4+/DP4+) probabilities across candidate diastereomers.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "engine": {
                            "type": "string",
                            "enum": ["auto", "orca", "gaussian", "xtb_crest"],
                            "description": "QM output format parser (default \"auto\")"
                        },
                        "output_texts": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 64,
                            "items": { "type": "string" },
                            "description": "Raw ORCA, Gaussian, or xTB/CREST output text strings (one per conformer or multi-frame xTB XYZ)"
                        },
                        "output_paths": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 64,
                            "items": { "type": "string" },
                            "description": "Workspace-confined file paths to finished ORCA, Gaussian, or xTB/CREST outputs"
                        },
                        "preset": {
                            "type": "string",
                            "enum": [
                                "mpw1pw91_6311g2dp_chcl3",
                                "mpw1pw91_6311g2dp_dmso",
                                "mpw1pw91_6311g2dp_gas",
                                "wb97xd_def2tzvp_chcl3",
                                "wb97xd_def2tzvp_dmso",
                                "b3lyp_6311g2dp_chcl3",
                                "pbe0_pcsseg2_chcl3",
                                "custom"
                            ],
                            "description": "CHESHIRE linear scaling preset matching the DFT calculation level (default \"mpw1pw91_6311g2dp_chcl3\")"
                        },
                        "temp_k": { "type": "number", "minimum": 50.0, "maximum": 1000.0, "description": "Boltzmann averaging temperature in Kelvin (default 298.15)" },
                        "max_rel_energy_kcal_mol": { "type": "number", "minimum": 0.0, "description": "Optional relative energy cutoff in kcal/mol for pruning high-energy conformers" },
                        "energy_source": { "type": "string", "enum": ["auto", "gibbs", "electronic"], "description": "Conformer energy type used for Boltzmann weights (default \"auto\")" },
                        "symmetry_groups": {
                            "type": "array",
                            "maxItems": 256,
                            "description": "Groups of 1-based atom indices sharing equivalent chemical shifts",
                            "items": {
                                "type": "array",
                                "minItems": 2,
                                "maxItems": 64,
                                "items": { "type": "integer", "minimum": 1 }
                            }
                        },
                        "nuclei": {
                            "type": "array",
                            "maxItems": 7,
                            "items": { "type": "string", "enum": ["1H", "13C", "15N", "19F", "31P", "11B", "29Si"] },
                            "description": "Nuclei to include in the Boltzmann shift report (empty = all available)"
                        },
                        "scaling_overrides": {
                            "type": "array",
                            "maxItems": 7,
                            "description": "Optional user-supplied linear scaling overrides (delta = (intercept - sigma) / (-slope))",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["nucleus", "slope", "intercept"],
                                "properties": {
                                    "nucleus": { "type": "string", "enum": ["1H", "13C", "15N", "19F", "31P", "11B", "29Si"] },
                                    "slope": { "type": "number" },
                                    "intercept": { "type": "number" },
                                    "reference_compound": { "type": "string" }
                                }
                            }
                        },
                        "experimental_shifts": {
                            "type": "array",
                            "maxItems": 512,
                            "description": "Optional experimental shift assignments for MAE/RMSD/linear-corrected error stats",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["atom_index", "shift_ppm"],
                                "properties": {
                                    "atom_index": { "type": "integer", "minimum": 1 },
                                    "shift_ppm": { "type": "number" }
                                }
                            }
                        },
                        "dp4_candidates": {
                            "type": "array",
                            "minItems": 2,
                            "maxItems": 64,
                            "description": "Optional candidate diastereomers to rank with DP4+ (Grimblat-Zanardi-Sarotti 2015)",
                            "items": dp4_candidate_item_schema()
                        },
                        "dp4_level": {
                            "type": "string",
                            "enum": [
                                "b3lyp631_gas",
                                "b3lyp6311_gas",
                                "b3lyp631_pcm",
                                "b3lyp6311_pcm",
                                "mpw1pw91631_gas",
                                "mpw1pw916311_gas",
                                "mpw1pw91631_pcm",
                                "mpw1pw916311_pcm"
                            ],
                            "description": "Built-in DP4+ parameter level (default \"mpw1pw91631_pcm\")"
                        },
                        "shielding_level": {
                            "type": "string",
                            "enum": [
                                "b3lyp631_gas",
                                "b3lyp6311_gas",
                                "b3lyp631_pcm",
                                "b3lyp6311_pcm",
                                "mpw1pw91631_gas",
                                "mpw1pw916311_gas",
                                "mpw1pw91631_pcm",
                                "mpw1pw916311_pcm"
                            ],
                            "description": "Optional level at which the `dp4_candidates` shieldings were actually computed. Omit it if unknown: DP4+ then warns that the level was not stated, and it also warns if this differs from `dp4_level`. When shieldings are parsed from `output_texts` or `output_paths`, a `preset` other than \"custom\" takes precedence"
                        },
                        "dp4_tms": {
                            "type": "object",
                            "additionalProperties": false,
                            "required": ["h_ppm", "c_ppm"],
                            "description": "Optional custom TMS isotropic shieldings (ppm) for DP4+",
                            "properties": {
                                "h_ppm": { "type": "number" },
                                "c_ppm": { "type": "number" }
                            }
                        }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "parsed_conformer_count": { "type": "integer" },
                        "boltzmann_report": { "type": ["object", "null"] },
                        "xtb_populations": { "type": ["array", "null"], "items": { "type": "object" } },
                        "dp4_report": { "type": ["object", "null"] },
                        "warnings": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "predict_nmr_3d_forward".to_owned(),
                description: "Generate ETKDGv3/MMFF94s 3D conformers for a SMILES structure and run geometry-aware 3D forward NMR shift and vicinal Karplus 3J coupling prediction across 1H, 13C, 19F, 31P, and 15N with ring-current, McConnell anisotropy, and gamma-gauche decomposition.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["smiles"],
                    "properties": {
                        "smiles": { "type": "string", "description": "Input SMILES string" },
                        "max_conformers": { "type": "integer", "minimum": 1, "maximum": 128, "description": "Maximum 3D conformers in the Boltzmann ensemble (default 16)" },
                        "seed": { "type": "integer", "minimum": 0, "maximum": 4294967295u64, "description": "Deterministic ETKDGv3 seed (default 42)" },
                        "solvent": { "type": "string", "description": "NMR solvent for exchangeable-proton baselines (default \"CDCl3\")" },
                        "temp_k": { "type": "number", "minimum": 50.0, "maximum": 1000.0, "description": "Boltzmann temperature in Kelvin (default 298.15)" },
                        "nuclei": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 5,
                            "items": { "type": "string", "enum": ["1H", "13C", "19F", "31P", "15N"] },
                            "description": "Nuclei to predict (default all five: 1H, 13C, 19F, 31P, 15N)"
                        },
                        "include_couplings": { "type": "boolean", "description": "Predict generalized Karplus 3J(H,H) and 3J(C,H) couplings (default true)" },
                        "include_per_conformer": { "type": "boolean", "description": "Include per-conformer shift/coupling decomposition vectors (default false)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string" },
                        "conformer_method": { "type": "string" },
                        "conformer_count": { "type": "integer" },
                        "solvent": { "type": "string" },
                        "temperature_k": { "type": "number" },
                        "conformer_weights": { "type": "array", "items": { "type": "number" } },
                        "shifts": { "type": "array", "items": { "type": "object" } },
                        "couplings": { "type": "array", "items": { "type": "object" } },
                        "aromatic_rings": { "type": "array", "items": { "type": "object" } },
                        "warnings": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "build_or_screen_adductome".to_owned(),
                description: "Build exact covalent biological, xenobiotic, or microplastic adducts (Hill formula, exact delta mass, multi-charge ESI m/z, M+8 isotope envelope, and MS/MS diagnostic neutral-loss/product-ion rules) or batch-screen a workspace-confined .mzML LC-HRMS/MS run against a curated panel or custom adduct list.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["mode"],
                    "properties": {
                        "mode": {
                            "type": "string",
                            "enum": ["build", "screen", "list_presets"],
                            "description": "Operation mode: \"build\" constructs adduct spec(s)/panel, \"screen\" searches an .mzML run, \"list_presets\" lists built-in nucleophiles and electrophiles"
                        },
                        "nucleophile": { "type": "string", "description": "Built-in biological nucleophile site slug or alias (e.g. \"dG_N2\", \"dG_N7\", \"Glutathione\", \"CysSh\", \"LysNh2\")" },
                        "custom_nucleophile": adduct_custom_nucleophile_schema(),
                        "electrophile": { "type": "string", "description": "Built-in reactive electrophile slug or alias (e.g. \"acrolein\", \"4-hne\", \"styrene-oxide\", \"badge\", \"bpde\")" },
                        "custom_electrophile": adduct_custom_electrophile_schema(),
                        "mechanism": adduct_mechanism_schema(),
                        "stoichiometry": { "type": "integer", "minimum": 1, "maximum": 6, "description": "Electrophile equivalents added (1..=6, default 1)" },
                        "max_isotope_offset": { "type": "integer", "minimum": 0, "maximum": 8, "description": "Maximum nominal isotopologue offset simulated (0..=8, default 8)" },
                        "charge_states": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 9,
                            "items": {
                                "type": "string",
                                "enum": ["neutral", "[M+H]+", "[M+2H]2+", "[M+3H]3+", "[M+4H]4+", "[M+5H]5+", "[M+6H]6+", "[M+Na]+", "[M-H]-"]
                            },
                            "description": "ESI charge states to compute or screen"
                        },
                        "panel": {
                            "type": "string",
                            "enum": [
                                "dna_adductome",
                                "microplastic_polymer_additives",
                                "oxidative_lipid_stress",
                                "protein_cysteine_probes"
                            ],
                            "description": "Curated multi-adduct screening panel"
                        },
                        "adducts": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 256,
                            "description": "Custom list of adduct builder entries to construct or screen against .mzML",
                            "items": adduct_item_schema()
                        },
                        "mzml_path": { "type": "string", "description": "Workspace-confined .mzML LC-HRMS/MS run file path (required when mode is \"screen\")" },
                        "ms1_ppm_tol": { "type": "number", "minimum": 0.1, "maximum": 1000.0, "description": "MS1 exact-mass matching tolerance in ppm (default 5.0)" },
                        "ms2_ppm_tol": { "type": "number", "minimum": 0.1, "maximum": 1000.0, "description": "MS2 diagnostic fragment/neutral-loss tolerance in ppm (default 10.0)" },
                        "precursor_isolation_da": { "type": "number", "minimum": 0.05, "maximum": 50.0, "description": "Precursor isolation half-window in Da (default 1.0)" },
                        "rt_window_min": { "type": "number", "minimum": 0.01, "maximum": 60.0, "description": "Chromatographic RT half-window in minutes for MS2 lookup (default 0.5)" },
                        "min_ms1_intensity": { "type": "number", "minimum": 0.0, "description": "Minimum MS1 apex intensity (default 100.0)" },
                        "min_ms2_intensity": { "type": "number", "minimum": 0.0, "description": "Minimum MS2 fragment intensity (default 0.0)" },
                        "min_isotope_cosine": { "type": "number", "minimum": 0.0, "maximum": 1.0, "description": "Minimum HRMS isotope cosine for Tier 1/2 confirmation (default 0.90)" },
                        "polarity": { "type": "string", "enum": ["auto", "positive", "negative"], "description": "Scan polarity filter (default \"auto\")" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "mode": { "type": "string" },
                        "adduct": { "type": ["object", "null"] },
                        "adducts": { "type": ["array", "null"], "items": { "type": "object" } },
                        "screen_report": { "type": ["object", "null"] },
                        "source_path": { "type": ["string", "null"] },
                        "nucleophiles": { "type": ["array", "null"], "items": { "type": "object" } },
                        "electrophiles": { "type": ["array", "null"], "items": { "type": "object" } },
                        "panels": { "type": ["array", "null"], "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "verify_structure_25_gates".to_owned(),
                description: "Run all 25 deterministic RDKit chemistry and spectroscopy verification gates (G01-G25) plus the multimodal CASE referee and optional 3D conformer forward NMR Karplus scorer on 1 to 64 candidate structures, returning ranked gate reports, structured CriticDefects, RepairDirectives, and a Markdown evidence trail.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["candidates"],
                    "properties": {
                        "candidates": {
                            "type": "array",
                            "minItems": 1,
                            "maxItems": 64,
                            "description": "Candidate structures to audit across all 25 deterministic gates",
                            "items": verify_25_candidate_item_schema()
                        },
                        "target_formula": { "type": "string", "description": "Target molecular formula (supports charges and isotopes, e.g. \"C9H8O4\", \"C2H3O2-\", \"C8[13C]H8O4\")" },
                        "target_exact_mass_da": { "type": "number", "description": "Target neutral (or ionic) monoisotopic exact mass in Da" },
                        "observed_hrms_mh": { "type": "number", "description": "Observed HRMS [M+H]+ m/z in Da" },
                        "hrms_ppm_tol": { "type": "number", "minimum": 0.01, "maximum": 1000.0, "description": "HRMS mass tolerance in ppm (default 5.0)" },
                        "solvent": { "type": "string", "description": "Deuterated NMR solvent for solvent peak exclusion (e.g. \"CDCl3\", \"DMSO-d6\")" },
                        "observed_1h_ppm": { "type": "array", "maxItems": 512, "items": { "type": "number" } },
                        "observed_13c_ppm": { "type": "array", "maxItems": 512, "items": { "type": "number" } },
                        "observed_hsqc": {
                            "type": "array",
                            "maxItems": 512,
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["h_ppm", "c_ppm"],
                                "properties": {
                                    "h_ppm": { "type": "number" },
                                    "c_ppm": { "type": "number" },
                                    "is_ch2": { "type": "boolean" }
                                }
                            }
                        },
                        "observed_hmbc": {
                            "type": "array",
                            "maxItems": 512,
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["h_ppm", "c_ppm"],
                                "properties": {
                                    "h_ppm": { "type": "number" },
                                    "c_ppm": { "type": "number" }
                                }
                            }
                        },
                        "observed_noesy": {
                            "type": "array",
                            "maxItems": 512,
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "required": ["h1_ppm", "h2_ppm"],
                                "properties": {
                                    "h1_ppm": { "type": "number" },
                                    "h2_ppm": { "type": "number" },
                                    "intensity": { "type": "string", "enum": ["strong", "medium", "weak"] }
                                }
                            }
                        },
                        "observed_carbon_multiplicities": {
                            "type": "object",
                            "additionalProperties": false,
                            "description": "Explicit DEPT-135 / HSQC carbon-type signal counts for gate G20",
                            "properties": {
                                "ch": { "type": "integer", "minimum": 0 },
                                "ch2": { "type": "integer", "minimum": 0 },
                                "ch3": { "type": "integer", "minimum": 0 },
                                "cq": { "type": "integer", "minimum": 0 },
                                "ch_or_ch3": { "type": "integer", "minimum": 0 }
                            }
                        },
                        "observed_1h_integral_total": { "type": "number", "minimum": 0.0, "description": "Total non-exchangeable 1H integral in protons for gate G19" },
                        "h1_integral_tolerance": { "type": "number", "minimum": 0.0, "description": "Allowed 1H integral tolerance in protons for gate G19 (default 1.0)" },
                        "observed_3j_hz": { "type": "array", "maxItems": 256, "items": { "type": "number" }, "description": "Observed vicinal 3J(H,H) couplings in Hz for 3D Karplus scoring" },
                        "use_forward_nmr_3d": { "type": "boolean", "description": "Enable ETKDGv3 3D conformer forward NMR ring-current and Karplus scoring (default false)" },
                        "sidecar_url": { "type": "string", "description": "Optional loopback-only 3D ML sidecar URL (validated strictly against SSRF)" },
                        "expected_net_charge": { "type": "integer", "minimum": -16, "maximum": 16, "description": "Expected net formal charge for gate G03/G09 (default 0)" },
                        "allow_radicals": { "type": "boolean", "description": "Permit unpaired radical electrons in gate G04 (default false)" },
                        "allow_multi_component": { "type": "boolean", "description": "Permit disconnected salt/solvate fragments in gate G10 (default false)" },
                        "require_defined_stereo": { "type": "boolean", "description": "Require all stereogenic centers and double bonds to be explicitly defined in gate G16 (default false)" },
                        "target_score": { "type": "number", "minimum": 0.0, "maximum": 1.0, "description": "Composite spectral score threshold for convergence (default 0.85)" },
                        "min_confidence_margin": { "type": "number", "minimum": 0.0, "maximum": 1.0, "description": "Minimum score margin over runner-up (default 0.0)" },
                        "max_rounds": { "type": "integer", "minimum": 1, "maximum": 4, "description": "Maximum closed-loop rounds (default 1 for single-turn deterministic MCP audit)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "top_candidate_id": { "type": ["string", "null"] },
                        "zero_failure_count": { "type": "integer" },
                        "stop_reason": { "type": ["string", "null"] },
                        "ranked_candidates": { "type": "array", "items": { "type": "object" } },
                        "defects": { "type": "array", "items": { "type": "object" } },
                        "directives": { "type": "array", "items": { "type": "object" } },
                        "rounds": { "type": "array", "items": { "type": "object" } },
                        "evidence_trail": { "type": "object" },
                        "markdown_summary": { "type": "string" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
        ]
    }

    /// Executes a named tool against `ctx`, enforcing strict closed-schema validation
    /// before execution and returning structured JSON plus any mutated [`SceneGraph`].
    pub fn execute(
        &self,
        name: &str,
        args: Value,
        ctx: &mut ToolContext,
    ) -> Result<ToolExecutionOutput, AiError> {
        let specs = self.tool_specs();
        let Some(spec) = specs.iter().find(|s| s.name == name) else {
            return Err(AiError::UnknownTool(name.to_owned()));
        };
        let args = validate_closed_tool_args(name, &spec.input_schema, args)?;

        let res = match name {
            "analyze_molecule" => exec_analyze_molecule(args),
            "add_molecule_to_canvas" => exec_add_molecule(args, ctx),
            "build_reaction_scheme" => exec_build_reaction_scheme(args, ctx),
            "style_and_annotate_scene" => exec_style_and_annotate(args, ctx),
            "export_publication_figure" => exec_export_figure(args, ctx),
            "process_bruker_1d_nmr" => exec_process_bruker(args, ctx, &self.nmr_pipeline),
            "check_nmr_structure_consistency" => {
                exec_check_consistency(args, ctx, &self.nmr_pipeline)
            }
            "draft_experimental_section" => exec_draft_experimental(args, ctx, &self.nmr_pipeline),
            "inspect_study" => exec_inspect_study(args, ctx),
            "lookup_reagent" => exec_lookup_reagent(args),
            "validate_structure" => exec_validate_structure(args, ctx),
            "resolve_name_or_cas" => exec_resolve_name_or_cas(args, ctx),
            "predict_nmr_shifts" => exec_predict_nmr_shifts(args, ctx),
            "auto_assign_nmr" => exec_auto_assign_nmr(args, ctx, &self.nmr_pipeline),
            "compute_medchem_descriptors" => exec_compute_medchem_descriptors(args, ctx),
            "calculate_stoichiometry" => exec_calculate_stoichiometry(args, ctx),
            "process_2d_nmr" => exec_process_2d_nmr(args, ctx, &self.nmr_pipeline_2d),
            "rank_regioisomers_case" => exec_rank_regioisomers_case(args),
            "deconvolve_nmr_region" => exec_deconvolve_nmr_region(args, ctx, &self.nmr_pipeline),
            "detect_nmr_impurities" => exec_detect_nmr_impurities(args, ctx, &self.nmr_pipeline),
            "compute_qnmr_purity" => exec_compute_qnmr_purity(args),
            "compile_supporting_info" => exec_compile_supporting_info(args, ctx),
            "build_biopolymer_helm" => exec_build_biopolymer_helm(args, ctx),
            "generate_dft_giao_deck" => exec_generate_dft_giao_deck(args, ctx),
            "analyze_dft_giao_nmr" => exec_analyze_dft_giao_nmr(args, ctx),
            "predict_nmr_3d_forward" => exec_predict_nmr_3d_forward(args),
            "build_or_screen_adductome" => exec_build_or_screen_adductome(args, ctx),
            "verify_structure_25_gates" => exec_verify_structure_25_gates(args),
            other => Err(AiError::UnknownTool(other.to_owned())),
        };
        res.map_err(|e| redact_ai_error_for_privacy(e, ctx, &[]))
    }
}

fn damerau_levenshtein(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let m = a.len();
    let n = b.len();
    if m == 0 {
        return n;
    }
    if n == 0 {
        return m;
    }
    let mut d = vec![vec![0usize; n + 1]; m + 1];
    for (i, row) in d.iter_mut().enumerate().take(m + 1) {
        row[0] = i;
    }
    for (j, cell) in d[0].iter_mut().enumerate().take(n + 1) {
        *cell = j;
    }
    for i in 1..=m {
        for j in 1..=n {
            let cost = usize::from(a[i - 1] != b[j - 1]);
            let mut best = (d[i - 1][j] + 1)
                .min(d[i][j - 1] + 1)
                .min(d[i - 1][j - 1] + cost);
            if i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] {
                best = best.min(d[i - 2][j - 2] + 1);
            }
            d[i][j] = best;
        }
    }
    d[m][n]
}

fn validate_closed_tool_args(
    tool_name: &str,
    input_schema: &Value,
    args: Value,
) -> Result<Value, AiError> {
    let normalized = match args {
        Value::Null => json!({}),
        Value::Object(map) => Value::Object(map),
        _ => {
            return Err(AiError::InvalidArgs {
                tool: tool_name.to_owned(),
                message: "tool arguments must be a JSON object or null".to_owned(),
            });
        }
    };

    let valid_keys: BTreeSet<&str> = input_schema
        .get("properties")
        .and_then(Value::as_object)
        .map(|props| props.keys().map(String::as_str).collect())
        .unwrap_or_default();

    let mut unknown_arguments: Vec<String> = normalized
        .as_object()
        .expect("object")
        .keys()
        .filter(|k| !valid_keys.contains(k.as_str()))
        .cloned()
        .collect();

    if unknown_arguments.is_empty() {
        validate_nested_additional_properties(tool_name, "$", input_schema, &normalized)?;
        return Ok(normalized);
    }

    unknown_arguments.sort();
    let mut did_you_mean: BTreeMap<String, String> = BTreeMap::new();
    for bad in &unknown_arguments {
        let bad_lower = bad.to_ascii_lowercase();
        let mut best: Option<(usize, &str)> = None;
        for &valid in &valid_keys {
            let dist = damerau_levenshtein(&bad_lower, &valid.to_ascii_lowercase());
            if dist <= 3 {
                match best {
                    None => best = Some((dist, valid)),
                    Some((best_dist, best_key))
                        if dist < best_dist || (dist == best_dist && valid < best_key) =>
                    {
                        best = Some((dist, valid));
                    }
                    _ => {}
                }
            }
        }
        if let Some((_, suggestion)) = best {
            did_you_mean.insert(bad.clone(), suggestion.to_owned());
        }
    }

    Err(build_unknown_argument_error(
        tool_name,
        unknown_arguments,
        did_you_mean,
    ))
}

fn build_unknown_argument_error(
    tool_name: &str,
    unknown_arguments: Vec<String>,
    did_you_mean: BTreeMap<String, String>,
) -> AiError {
    let err_msg = format!("unexpected argument key(s): {}", unknown_arguments.join(", "));
    let payload = json!({
        "code": "UNKNOWN_ARGUMENT",
        "error": err_msg,
        "tool": tool_name,
        "executed": false,
        "unknown_arguments": unknown_arguments,
        "did_you_mean": did_you_mean,
    });
    AiError::InvalidArgs {
        tool: tool_name.to_owned(),
        message: payload.to_string(),
    }
}

fn suggest_closest_schema_key<'a>(bad_key: &str, valid_keys: &BTreeSet<&'a str>) -> Option<&'a str> {
    let bad_lower = bad_key.to_ascii_lowercase();
    let mut best: Option<(usize, &'a str)> = None;
    for &valid in valid_keys {
        let dist = damerau_levenshtein(&bad_lower, &valid.to_ascii_lowercase());
        if dist <= 3 {
            match best {
                None => best = Some((dist, valid)),
                Some((best_dist, best_key))
                    if dist < best_dist || (dist == best_dist && valid < best_key) =>
                {
                    best = Some((dist, valid));
                }
                _ => {}
            }
        }
    }
    best.map(|(_, s)| s)
}

fn collect_allowed_object_properties<'a>(
    schema_obj: &'a serde_json::Map<String, Value>,
    out_props: &mut BTreeMap<&'a str, &'a Value>,
) {
    if let Some(props) = schema_obj.get("properties").and_then(Value::as_object) {
        for (k, v) in props {
            out_props.entry(k.as_str()).or_insert(v);
        }
    }
    for kw in ["allOf", "anyOf", "oneOf"] {
        if let Some(branches) = schema_obj.get(kw).and_then(Value::as_array) {
            for br in branches {
                if let Some(br_obj) = br.as_object() {
                    collect_allowed_object_properties(br_obj, out_props);
                }
            }
        }
    }
}

fn json_schema_branch_matches_value_type(branch: &Value, value: &Value) -> bool {
    let Some(br_obj) = branch.as_object() else {
        return true;
    };
    let val_type = match value {
        Value::Null => "null",
        Value::Bool(_) => "boolean",
        Value::Number(n) => {
            if n.is_i64() || n.is_u64() {
                "integer"
            } else {
                "number"
            }
        }
        Value::String(_) => "string",
        Value::Array(_) => "array",
        Value::Object(_) => "object",
    };
    let matches_type_name = |t: &str| t == val_type || (t == "number" && val_type == "integer");
    match br_obj.get("type") {
        Some(Value::String(t)) => matches_type_name(t),
        Some(Value::Array(arr)) => arr
            .iter()
            .filter_map(Value::as_str)
            .any(matches_type_name),
        None => {
            // Untyped branch with object/array keywords only matches the corresponding container.
            if (br_obj.contains_key("properties") || br_obj.contains_key("additionalProperties"))
                && !value.is_object()
            {
                return false;
            }
            if br_obj.contains_key("items") && !value.is_array() {
                return false;
            }
            true
        }
        _ => true,
    }
}

fn validate_nested_additional_properties(
    tool_name: &str,
    path: &str,
    schema: &Value,
    value: &Value,
) -> Result<(), AiError> {
    let Some(schema_obj) = schema.as_object() else {
        return Ok(());
    };
    match value {
        Value::Object(map) => {
            // If `anyOf` or `oneOf` has object alternatives and no top-level `properties`,
            // only consider branches whose declared JSON Schema `type` matches `Value::Object`
            // (so `{ "type": "null" }` never short-circuits closed object validation!).
            for union_kw in ["oneOf", "anyOf"] {
                if schema_obj.get("properties").is_none()
                    && let Some(branches) = schema_obj.get(union_kw).and_then(Value::as_array)
                    && !branches.is_empty()
                {
                    let matching_branches: Vec<&Value> = branches
                        .iter()
                        .filter(|br| json_schema_branch_matches_value_type(br, value))
                        .collect();
                    let mut first_err: Option<AiError> = None;
                    for br in matching_branches {
                        match validate_nested_additional_properties(tool_name, path, br, value) {
                            Ok(()) => return Ok(()),
                            Err(e) => {
                                if first_err.is_none() {
                                    first_err = Some(e);
                                }
                            }
                        }
                    }
                    if let Some(err) = first_err {
                        return Err(err);
                    }
                }
            }

            let mut merged_props: BTreeMap<&str, &Value> = BTreeMap::new();
            collect_allowed_object_properties(schema_obj, &mut merged_props);
            let valid_set: BTreeSet<&str> = merged_props.keys().copied().collect();

            let closed = schema_obj
                .get("additionalProperties")
                .and_then(Value::as_bool)
                == Some(false);
            if closed {
                let mut unknown_arguments: Vec<String> = Vec::new();
                let mut did_you_mean: BTreeMap<String, String> = BTreeMap::new();
                for k in map.keys() {
                    if !valid_set.contains(k.as_str()) {
                        let full_key = if path == "$" {
                            k.clone()
                        } else {
                            format!("{}.{k}", path.trim_start_matches("$."))
                        };
                        if let Some(sugg) = suggest_closest_schema_key(k, &valid_set) {
                            did_you_mean.insert(full_key.clone(), sugg.to_owned());
                        }
                        unknown_arguments.push(full_key);
                    }
                }
                if !unknown_arguments.is_empty() {
                    unknown_arguments.sort();
                    return Err(build_unknown_argument_error(
                        tool_name,
                        unknown_arguments,
                        did_you_mean,
                    ));
                }
            }

            if let Some(addl_schema) = schema_obj
                .get("additionalProperties")
                .filter(|v| v.is_object())
            {
                for (k, child_val) in map {
                    if !merged_props.contains_key(k.as_str()) {
                        validate_nested_additional_properties(
                            tool_name,
                            &format!("{path}.{k}"),
                            addl_schema,
                            child_val,
                        )?;
                    }
                }
            }

            for (k, child_val) in map {
                if let Some(&child_schema) = merged_props.get(k.as_str()) {
                    validate_nested_additional_properties(
                        tool_name,
                        &format!("{path}.{k}"),
                        child_schema,
                        child_val,
                    )?;
                }
            }
        }
        Value::Array(items) => {
            if let Some(item_schema) = schema_obj.get("items") {
                for (idx, item) in items.iter().enumerate() {
                    validate_nested_additional_properties(
                        tool_name,
                        &format!("{path}[{idx}]"),
                        item_schema,
                        item,
                    )?;
                }
            }
        }
        _ => {}
    }
    Ok(())
}

fn extract_design_join_metadata(args: &Value) -> BTreeMap<&'static str, String> {
    let mut out = BTreeMap::new();
    for key in ["compound_id", "batch_id", "assay_id"] {
        if let Some(val) = args
            .get(key)
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            out.insert(key, val.to_owned());
        }
    }
    out
}

/// Formats a compact, deterministic atom topology table for grounding AI atom-targeted edits
/// (`"Highlight Reactive Site"`, circular badges, ring fills) to exact real atom indices & IDs.
#[must_use]
pub fn format_atom_topology_table(scene: &SceneGraph) -> String {
    let mut id_to_idx: BTreeMap<u64, usize> = BTreeMap::new();
    let mut id_to_elem: BTreeMap<u64, &str> = BTreeMap::new();
    for (idx, a) in scene.atoms.iter().enumerate() {
        id_to_idx.insert(a.id.0, idx);
        id_to_elem.insert(a.id.0, a.element.as_str());
    }
    let mut adj: BTreeMap<u64, Vec<String>> = BTreeMap::new();
    for b in &scene.bonds {
        let ord = format!("{:?}", b.order).to_ascii_lowercase();
        let e_end = id_to_elem.get(&b.end.0).copied().unwrap_or("?");
        let i_end = id_to_idx.get(&b.end.0).copied().unwrap_or(0);
        adj.entry(b.begin.0)
            .or_default()
            .push(format!("idx={i_end}(id={},{}[{ord}])", b.end.0, e_end));

        let e_beg = id_to_elem.get(&b.begin.0).copied().unwrap_or("?");
        let i_beg = id_to_idx.get(&b.begin.0).copied().unwrap_or(0);
        adj.entry(b.end.0)
            .or_default()
            .push(format!("idx={i_beg}(id={},{}[{ord}])", b.begin.0, e_beg));
    }

    let mut lines = Vec::with_capacity(scene.atoms.len() + 1);
    lines.push(format!(
        "Atom Topology ({} atoms, {} bonds; style={}):",
        scene.atoms.len(),
        scene.bonds.len(),
        scene.style_id
    ));
    for (idx, a) in scene.atoms.iter().enumerate() {
        let chg = if a.formal_charge > 0 {
            format!("+{}", a.formal_charge)
        } else if a.formal_charge < 0 {
            format!("{}", a.formal_charge)
        } else {
            "0".to_owned()
        };
        let nbs = adj
            .get(&a.id.0)
            .map(|v| v.join(", "))
            .unwrap_or_default();
        lines.push(format!(
            "idx={idx} id={} {} q={chg} H={} ({:.1}, {:.1}) -> [{nbs}]",
            a.id.0, a.element, a.implicit_h, a.position.x, a.position.y
        ));
    }
    lines.join("\n")
}

// ============================================================================
// Bidirectional Live Bridge GET Client Helpers (1.5s timeout, PID & loopback verified)
// ============================================================================

/// Maximum HTTP response payload accepted from the local desktop Live Bridge (32 MiB).
const MAX_BRIDGE_RESPONSE_BYTES: u64 = 32 * 1024 * 1024;

fn live_bridge_http_client() -> Option<&'static reqwest::blocking::Client> {
    static CLIENT: OnceLock<Option<reqwest::blocking::Client>> = OnceLock::new();
    CLIENT
        .get_or_init(|| {
            reqwest::blocking::Client::builder()
                .timeout(Duration::from_millis(1500))
                .redirect(Policy::none())
                .no_proxy()
                .build()
                .ok()
        })
        .as_ref()
}

pub(crate) fn resolve_live_bridge_info(ctx: &mut ToolContext) -> Option<LiveBridgeInfo> {
    let stale_or_invalid = ctx.live_bridge.as_ref().is_some_and(|b| {
        b.pid.is_some_and(|pid| !is_process_alive(pid))
            || validate_loopback_bridge_url(&b.url).is_err()
    });
    if stale_or_invalid {
        ctx.live_bridge = None;
    }
    if ctx.live_bridge.is_none()
        && let Some(ref cfg) = ctx.live_bridge_discovery
    {
        ctx.live_bridge = discover_live_bridge(
            cfg.url_override.as_deref(),
            cfg.token_override.as_deref(),
            cfg.discovery_file.as_deref(),
        );
    }
    ctx.live_bridge.clone()
}

fn live_bridge_get_json<T: serde::de::DeserializeOwned>(
    bridge: &LiveBridgeInfo,
    path: &str,
) -> Option<T> {
    if let Some(pid) = bridge.pid
        && !is_process_alive(pid)
    {
        return None;
    }
    let base_url = validate_loopback_bridge_url(&bridge.url).ok()?;
    let client = live_bridge_http_client()?;
    let url = format!("{}{path}", base_url.as_str().trim_end_matches('/'));
    let mut req = client.get(&url);
    if !bridge.token.is_empty() {
        req = req
            .header("X-BondSmith-Token", bridge.token.expose())
            .bearer_auth(bridge.token.expose());
    }
    let resp = req.send().ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let mut buf = Vec::new();
    resp.take(MAX_BRIDGE_RESPONSE_BYTES + 1)
        .read_to_end(&mut buf)
        .ok()?;
    if (buf.len() as u64) > MAX_BRIDGE_RESPONSE_BYTES {
        return None;
    }
    serde_json::from_slice::<T>(&buf).ok()
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveScenePayload {
    Wrapped { scene: SceneGraph },
    Direct(SceneGraph),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum SelectionIdItem {
    Str(String),
    Num(u64),
}

impl SelectionIdItem {
    fn into_string(self) -> String {
        match self {
            Self::Str(s) => s,
            Self::Num(n) => n.to_string(),
        }
    }
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveSelectionPayload {
    Selection { selection: Vec<SelectionIdItem> },
    SelectionIds { selection_ids: Vec<SelectionIdItem> },
    Ids { ids: Vec<SelectionIdItem> },
    Direct(Vec<SelectionIdItem>),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveNmrPayload {
    Nmr { nmr: LiveNmrSnapshot },
    Snapshot { snapshot: LiveNmrSnapshot },
    Direct(LiveNmrSnapshot),
}

/// Fetches `GET /api/study` from a live BondSmith desktop instance (gracefully returning `None`
/// if unavailable, dead PID, non-loopback URL, 404, oversized > 32 MiB, or timeout > 1.5s).
#[must_use]
pub fn fetch_live_study(bridge: &LiveBridgeInfo) -> Option<Value> {
    live_bridge_get_json::<Value>(bridge, "/api/study")
}

/// Fetches `GET /api/scene` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_scene(bridge: &LiveBridgeInfo) -> Option<SceneGraph> {
    match live_bridge_get_json::<LiveScenePayload>(bridge, "/api/scene")? {
        LiveScenePayload::Wrapped { scene } | LiveScenePayload::Direct(scene) => Some(scene),
    }
}

/// Fetches `GET /api/selection` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_selection(bridge: &LiveBridgeInfo) -> Option<Vec<String>> {
    let items = match live_bridge_get_json::<LiveSelectionPayload>(bridge, "/api/selection")? {
        LiveSelectionPayload::Selection { selection } => selection,
        LiveSelectionPayload::SelectionIds { selection_ids } => selection_ids,
        LiveSelectionPayload::Ids { ids } => ids,
        LiveSelectionPayload::Direct(v) => v,
    };
    Some(items.into_iter().map(SelectionIdItem::into_string).collect())
}

/// Fetches `GET /api/nmr` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_nmr(bridge: &LiveBridgeInfo) -> Option<LiveNmrSnapshot> {
    match live_bridge_get_json::<LiveNmrPayload>(bridge, "/api/nmr")? {
        LiveNmrPayload::Nmr { nmr }
        | LiveNmrPayload::Snapshot { snapshot: nmr }
        | LiveNmrPayload::Direct(nmr) => Some(nmr),
    }
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveCompoundsPayload {
    Wrapped { compounds: Vec<Value> },
    Direct(Vec<Value>),
}

/// Sends an authenticated loopback POST request to the live BondSmith desktop bridge,
/// enforcing PID liveness, strict loopback URL validation, bearer token auth, and a 32 MiB cap.
fn live_bridge_post_json<T: serde::de::DeserializeOwned>(
    bridge: &LiveBridgeInfo,
    path: &str,
    body: &Value,
) -> Result<T, AiError> {
    if let Some(pid) = bridge.pid
        && !is_process_alive(pid)
    {
        return Err(AiError::Config(format!(
            "live bridge process PID {pid} is no longer running"
        )));
    }
    let base_url = validate_loopback_bridge_url(&bridge.url)?;
    let client = live_bridge_http_client()
        .ok_or_else(|| AiError::Http("failed to initialize live bridge HTTP client".to_owned()))?;
    let url = format!("{}{path}", base_url.as_str().trim_end_matches('/'));
    let mut req = client.post(&url).json(body);
    if !bridge.token.is_empty() {
        req = req
            .header("X-BondSmith-Token", bridge.token.expose())
            .bearer_auth(bridge.token.expose());
    }
    let resp = req.send().map_err(|e| {
        AiError::Http(format!(
            "live bridge POST `{path}` failed: {}",
            e.without_url()
        ))
    })?;
    let status = resp.status();
    if !status.is_success() {
        return Err(AiError::Http(format!(
            "live bridge POST `{path}` returned HTTP {status}"
        )));
    }
    let mut buf = Vec::new();
    resp.take(MAX_BRIDGE_RESPONSE_BYTES + 1)
        .read_to_end(&mut buf)?;
    if (buf.len() as u64) > MAX_BRIDGE_RESPONSE_BYTES {
        return Err(AiError::Http(format!(
            "live bridge POST `{path}` response exceeded {MAX_BRIDGE_RESPONSE_BYTES} bytes"
        )));
    }
    serde_json::from_slice::<T>(&buf)
        .map_err(|e| AiError::Http(format!("live bridge POST `{path}` invalid JSON: {e}")))
}

/// Study-level Live Bridge helper: fetches the compound list from `GET /api/study/compounds`,
/// gracefully falling back to the `"compounds"` array inside `GET /api/study` when the desktop
/// build only exposes the base study endpoint.
#[must_use]
pub fn fetch_live_compounds(bridge: &LiveBridgeInfo) -> Option<Vec<Value>> {
    if let Some(payload) =
        live_bridge_get_json::<LiveCompoundsPayload>(bridge, "/api/study/compounds")
    {
        return Some(match payload {
            LiveCompoundsPayload::Wrapped { compounds }
            | LiveCompoundsPayload::Direct(compounds) => compounds,
        });
    }
    let study = fetch_live_study(bridge)?;
    study.get("compounds").and_then(Value::as_array).cloned()
}

/// Study-level Live Bridge helper: switches the active compound in the running desktop study
/// via `POST /api/study/active-compound` with `{"compound_id": ...}`, enforcing PID liveness,
/// loopback URL validation, and bearer-token auth.
pub fn switch_live_compound(bridge: &LiveBridgeInfo, compound_id: &str) -> Result<Value, AiError> {
    let id = compound_id.trim();
    if id.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "live_bridge".to_owned(),
            message: "`compound_id` must not be empty".to_owned(),
        });
    }
    live_bridge_post_json::<Value>(
        bridge,
        "/api/study/active-compound",
        &json!({ "compound_id": id }),
    )
}

/// Study-level Live Bridge helper: fetches a multi-spectrum summary across 1D/2D/MS datasets
/// from `GET /api/study/spectra`, gracefully falling back to summarizing `GET /api/study`
/// when the desktop build only exposes the base study endpoint.
#[must_use]
pub fn fetch_live_spectra_summary(bridge: &LiveBridgeInfo) -> Option<Value> {
    if let Some(val) = live_bridge_get_json::<Value>(bridge, "/api/study/spectra") {
        return Some(val);
    }
    let study = fetch_live_study(bridge)?;
    Some(json!({
        "source": "api_study_fallback",
        "active_compound_id": study.get("compound_id").cloned().unwrap_or(Value::Null),
        "compound_count": study.get("compound_count").cloned().unwrap_or(Value::Null),
        "multiplets_count": study.get("multiplets_count").cloned().unwrap_or(Value::Null),
        "assignments_count": study.get("assignments_count").cloned().unwrap_or(Value::Null),
        "nmr_experiment": study.get("nmr_experiment").cloned().unwrap_or(Value::Null),
    }))
}

fn resolve_live_nmr_snapshot(ctx: &mut ToolContext) -> Option<LiveNmrSnapshot> {
    if let Some(bridge) = resolve_live_bridge_info(ctx) {
        if let Some(fetched) = fetch_live_nmr(&bridge) {
            ctx.live_nmr_snapshot = Some(fetched.clone());
            return Some(fetched);
        }
        return None;
    }
    ctx.live_nmr_snapshot.clone()
}

fn exec_lookup_reagent(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let query = args
        .get("query")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "lookup_reagent".to_owned(),
            message: "`query` is required and must be non-empty".to_owned(),
        })?;
    let limit = args
        .get("limit")
        .and_then(Value::as_u64)
        .unwrap_or(8)
        .clamp(1, 25) as usize;
    let all_matches = lookup_reagent(query);
    let total_matches = all_matches.len();
    let shown: Vec<Value> = all_matches
        .into_iter()
        .take(limit)
        .map(|entry| serde_json::to_value(entry).unwrap_or_else(|_| json!({})))
        .collect();

    let summary = if let Some(first) = shown.first() {
        format!(
            "Found {total_matches} reagent match(es) for `{query}` (top: {}, MW {})",
            first
                .get("canonical_name")
                .and_then(Value::as_str)
                .unwrap_or("?"),
            first
                .get("mw")
                .and_then(Value::as_f64)
                .map(|m| format!("{m:.2}"))
                .unwrap_or_else(|| "?".to_owned())
        )
    } else {
        format!("No offline reagent catalog matches for `{query}`")
    };

    Ok(ToolExecutionOutput {
        result: json!({
            "query": query,
            "total_matches": total_matches,
            "matches": shown,
        }),
        mutated_scene: None,
        summary,
    })
}

fn exec_analyze_molecule(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let mol = if let Some(smiles) = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        smiles_to_molecule2d(smiles)?
    } else if let Some(mb) = args
        .get("molblock")
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
    {
        molblock_to_molecule2d(mb)?
    } else {
        return Err(AiError::InvalidArgs {
            tool: "analyze_molecule".to_owned(),
            message: "expected non-empty `smiles` or `molblock`".to_owned(),
        });
    };

    let props = mol
        .properties()
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let heavy_atoms = mol.atoms.iter().filter(|a| a.atomic_num > 1).count();
    let ring_count = mol
        .bonds
        .len()
        .saturating_add(mol.num_fragments as usize)
        .saturating_sub(mol.atoms.len());
    let stereocenters = mol
        .stereo
        .iter()
        .filter(|s| s.kind == chem_rdkit_bridge::StereoKind::Atom)
        .count();

    let adducts = props.adducts.as_ref().map(|a| {
        json!({
            "m_plus_h": round4(a.m_plus_h),
            "m_plus_na": round4(a.m_plus_na),
            "m_plus_k": round4(a.m_plus_k),
            "m_minus_h": round4(a.m_minus_h),
            "m_plus_cl": round4(a.m_plus_cl),
        })
    });

    let result = json!({
        "canonical_smiles": props.canonical_smiles,
        "inchi": props.inchi,
        "inchikey": props.inchikey,
        "hill_formula": props.hill_formula,
        "monoisotopic_mass": props.monoisotopic_mass,
        "average_mw": props.average_mw,
        "net_charge": props.net_charge,
        "hrms_adducts": adducts,
        "heavy_atom_count": heavy_atoms,
        "bond_count": mol.bonds.len(),
        "ring_count_cyclomatic": ring_count,
        "stereocenter_count": stereocenters,
        "num_fragments": mol.num_fragments,
        "cip_labels": props.cip.iter().map(|c| format!("{:?}#{}={}", c.kind, c.index, String::from(c.label.clone()))).collect::<Vec<_>>(),
    });

    let summary = format!(
        "Analyzed {} ({}, exact mass {:.4} Da, InChIKey {})",
        props.hill_formula,
        props.canonical_smiles,
        props.monoisotopic_mass,
        props.inchikey.as_deref().unwrap_or("N/A")
    );
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn exec_add_molecule(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    let smiles = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "add_molecule_to_canvas".to_owned(),
            message: "`smiles` is required".to_owned(),
        })?;
    let style_id = args.get("style_id").and_then(Value::as_str);
    let style = ctx.resolve_style(style_id)?;
    let mol = smiles_to_molecule2d(smiles)?;

    let mut scene = if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        live_scene
    } else if let Some(ref active) = ctx.active_scene {
        active.clone()
    } else {
        SceneGraph::new(&style.id)
    };

    let x_val = args.get("x").filter(|v| !v.is_null());
    let y_val = args.get("y").filter(|v| !v.is_null());
    let pos = match (x_val, y_val) {
        (Some(xv), Some(yv)) => {
            let x = xv.as_f64().filter(|v| v.is_finite()).ok_or_else(|| AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "`x` must be a finite number".to_owned(),
            })?;
            let y = yv.as_f64().filter(|v| v.is_finite()).ok_or_else(|| AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "`y` must be a finite number".to_owned(),
            })?;
            Some((x, y))
        }
        (None, None) => None,
        _ => {
            return Err(AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "provide both `x` and `y`, or omit both for automatic placement".to_owned(),
            });
        }
    };
    let label = args.get("label").and_then(Value::as_str);
    let color = args.get("color").and_then(Value::as_str);

    let (added_ids, center) = add_molecule_to_scene(&mut scene, &mol, pos, label, color, &style)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let (formula, canonical_smiles, inchikey) = match mol.properties() {
        Ok(props) => (props.hill_formula, props.canonical_smiles, props.inchikey),
        Err(_) => {
            let hill = mol.composition().hill_formula();
            let fallback_formula = if !hill.is_empty() {
                hill
            } else if !mol.rdkit_formula.is_empty() {
                mol.rdkit_formula.clone()
            } else {
                mol.canonical_smiles.clone()
            };
            (
                fallback_formula,
                mol.canonical_smiles.clone(),
                mol.inchikey.clone(),
            )
        }
    };
    let result = json!({
        "added_atom_ids": added_ids,
        "placed_center_pt": { "x": center.x, "y": center.y },
        "formula": formula,
        "canonical_smiles": canonical_smiles,
        "inchikey": inchikey,
        "total_scene_atoms": scene.atoms.len(),
        "total_scene_bonds": scene.bonds.len(),
    });
    let summary = format!(
        "Added {} ({} atoms) at ({:.1}, {:.1}) pt",
        formula,
        added_ids.len(),
        center.x,
        center.y
    );
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary,
    })
}

fn exec_build_reaction_scheme(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let spec: ReactionSchemeSpec = serde_json::from_value(args).map_err(|e| {
        AiError::InvalidArgs {
            tool: "build_reaction_scheme".to_owned(),
            message: e.to_string(),
        }
    })?;
    let style = ctx.resolve_style(spec.style_id.as_deref())?;
    let (scene, summary_dto) = build_reaction_scheme(&spec, &style)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let summary = format!(
        "Built {}-panel reaction scheme in {} ({} atoms, {} bonds, {} arrows, {} shapes, {:.1}x{:.1} pt)",
        summary_dto.panels,
        summary_dto.style_id,
        summary_dto.atoms,
        summary_dto.bonds,
        summary_dto.arrows,
        summary_dto.shapes,
        summary_dto.width_pt,
        summary_dto.height_pt
    );
    let result = json!({
        "summary": summary_dto,
        "scene": scene,
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary,
    })
}

fn exec_style_and_annotate(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let spec: StyleAnnotateSpec = serde_json::from_value(args).map_err(|e| {
        AiError::InvalidArgs {
            tool: "style_and_annotate_scene".to_owned(),
            message: e.to_string(),
        }
    })?;
    if let Some(ref sid) = spec.style_id {
        let _ = ctx.resolve_style(Some(sid))?;
    }
    let mut scene = if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        live_scene
    } else if let Some(ref active) = ctx.active_scene {
        active.clone()
    } else if let Some(ref raw_json) = ctx.live_scene_json
        && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw_json)
    {
        parsed
    } else {
        SceneGraph::new(DEFAULT_STYLE_ID)
    };

    let changes = style_and_annotate_scene(&mut scene, &spec)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let result = json!({
        "changes_applied": changes,
        "style_id": scene.style_id,
        "atoms": scene.atoms.len(),
        "bonds": scene.bonds.len(),
        "arrows": scene.arrows.len(),
        "text_boxes": scene.text_boxes.len(),
        "stamps": scene.stamps.len(),
        "shapes": scene.shapes.len(),
        "ring_fills": scene.ring_fills.len(),
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary: format!("Applied {changes} style/annotation mutation(s) to SceneGraph"),
    })
}

fn export_chemical_interchange(
    scene: &SceneGraph,
    format: ExportFormat,
    title: Option<&str>,
    include_hydrogens: bool,
    chemfig_standalone: bool,
    compound: Option<&Compound>,
) -> Result<ExportedFigure, AiError> {
    let (width_pt, height_pt) = scene
        .bounding_box()
        .map(|(min, max)| ((max.x - min.x).max(0.0), (max.y - min.y).max(0.0)))
        .unwrap_or((0.0, 0.0));
    let clean_title = title
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("BondSmith");

    let bytes = match format {
        ExportFormat::Cdx => export_cdx(scene)
            .map_err(|e| AiError::Scene(format!("CDX export failed: {e}")))?,
        ExportFormat::Cdxml => export_cdxml(scene)
            .map_err(|e| AiError::Scene(format!("CDXML export failed: {e}")))?
            .into_bytes(),
        ExportFormat::MolV2000 => export_mol_v2000(scene)
            .map_err(|e| AiError::Scene(format!("MOL V2000 export failed: {e}")))?
            .into_bytes(),
        ExportFormat::MolV3000 => export_mol_v3000(scene)
            .map_err(|e| AiError::Scene(format!("MOL V3000 export failed: {e}")))?
            .into_bytes(),
        ExportFormat::Sdf => export_sdf(&[(scene, clean_title, &[])])
            .map_err(|e| AiError::Scene(format!("SDF export failed: {e}")))?
            .into_bytes(),
        ExportFormat::Xyz => {
            scene
                .validate()
                .map_err(|e| AiError::Scene(format!("scene validation failed: {e}")))?;
            let conf = generate_conformer_3d(scene, include_hydrogens);
            export_xyz(&conf, clean_title).into_bytes()
        }
        ExportFormat::Chemfig => {
            scene
                .validate()
                .map_err(|e| AiError::Scene(format!("scene validation failed: {e}")))?;
            let opts = ChemfigOptions {
                standalone: chemfig_standalone,
                ..ChemfigOptions::default()
            };
            export_chemfig(scene, &opts).into_bytes()
        }
        ExportFormat::Tikz => {
            scene
                .validate()
                .map_err(|e| AiError::Scene(format!("scene validation failed: {e}")))?;
            export_tikz_standalone(scene).into_bytes()
        }
        ExportFormat::NmreDataSdf => {
            scene
                .validate()
                .map_err(|e| AiError::Scene(format!("scene validation failed: {e}")))?;
            let record = if let Some(cmpd) = compound {
                let mut rec = NmreDataRecord::from_compound(cmpd)
                    .map_err(|e| AiError::Scene(format!("NMReData conversion failed: {e}")))?;
                if let Some(explicit_title) = title.map(str::trim).filter(|s| !s.is_empty()) {
                    rec.title = explicit_title.to_owned();
                }
                rec
            } else {
                NmreDataRecord::new(clean_title, scene.clone())
            };
            export_nmredata_sdf(&record)
                .map_err(|e| AiError::Scene(format!("NMReData SDF export failed: {e}")))?
                .into_bytes()
        }
        ExportFormat::Svg | ExportFormat::Pdf | ExportFormat::Png600Dpi => {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: "internal error: figure format routed to chemical exporter".to_owned(),
            });
        }
    };

    Ok(ExportedFigure {
        format,
        bytes,
        width_pt,
        height_pt,
    })
}

fn exec_export_figure(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    let fmt_str = args
        .get("format")
        .and_then(Value::as_str)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: "`format` is required (svg, pdf, png_600dpi, cdx, cdxml, mol_v2000, mol_v3000, sdf, xyz, chemfig, tikz, or nmredata_sdf)".to_owned(),
        })?;
    let format = ExportFormat::parse(fmt_str)?;
    let exporter = if format.is_chemical_interchange() {
        None
    } else {
        Some(ctx.exporter.clone().ok_or_else(|| {
            AiError::NoRenderer(
                "no FigureExporter is attached in this host context; connect chem-render to export vector/raster figures"
                    .to_owned(),
            )
        })?)
    };

    let mut source_compound: Option<Compound> = None;
    let scene = if let Some(scene_val) = args
        .get("scene")
        .filter(|v| !v.is_null())
        .or_else(|| args.get("scene_json").filter(|v| !v.is_null()))
    {
        parse_scene_value(scene_val, "export_publication_figure", "scene")?
    } else if let Some(path_str) = args
        .get("study_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let resolved_study = resolve_workspace_path(ctx, Path::new(path_str), true)?;
        let study = load_study_path(&resolved_study)
            .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved_study]))?;
        if study.compounds.is_empty() {
            return Err(AiError::Scene("study contains no compounds".to_owned()));
        }
        let available_ids: Vec<String> = study.compounds.keys().cloned().collect();
        let requested_compound_id = args
            .get("compound_id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty());
        let chosen = if let Some(cid) = requested_compound_id {
            study
                .compounds
                .get(cid)
                .or_else(|| study.compounds.values().find(|c| c.meta.id == cid))
                .cloned()
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "export_publication_figure".to_owned(),
                    message: format!(
                        "unknown `compound_id` `{cid}` in study (available: {})",
                        available_ids.join(", ")
                    ),
                })?
        } else if study.compounds.len() > 1 {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "study contains {} compounds; specify `compound_id` explicitly (available: {})",
                    study.compounds.len(),
                    available_ids.join(", ")
                ),
            });
        } else {
            study
                .compounds
                .into_values()
                .next()
                .ok_or_else(|| AiError::Scene("study contains no compounds".to_owned()))?
        };
        let sc = chosen.structure.clone();
        source_compound = Some(chosen);
        sc
    } else if let Some(live_or_active) = resolve_active_or_live_scene(ctx) {
        live_or_active
    } else {
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: "no active SceneGraph, `scene`, or `study_path` supplied".to_owned(),
        });
    };

    let exported = if let Some(exporter) = exporter {
        // An explicit `style_id` argument is validated strictly; a scene's own (possibly custom,
        // user-loaded) `style_id` falls back to the default style instead of failing the export.
        let style = match args
            .get("style_id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(explicit) => ctx.resolve_style(Some(explicit))?,
            None => match ctx.styles.get(scene.style_id.as_str()) {
                Some(s) => s.clone(),
                None => ctx.resolve_style(None)?,
            },
        };
        exporter.export(&scene, &style, format)?
    } else {
        let title = args.get("title").and_then(Value::as_str);
        let include_h = args
            .get("include_hydrogens")
            .and_then(Value::as_bool)
            .unwrap_or(true);
        let chemfig_standalone = args
            .get("chemfig_standalone")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        export_chemical_interchange(
            &scene,
            format,
            title,
            include_h,
            chemfig_standalone,
            source_compound.as_ref(),
        )?
    };

    let raw_sha256 = sha256_hex(&exported.bytes);
    let app_version = env!("CARGO_PKG_VERSION");

    let overwrite = args
        .get("overwrite")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let emit_osi_sidecar = args
        .get("emit_osi_sidecar")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let mut written_path: Option<String> = None;
    let mut osi_sidecar_path: Option<String> = None;
    if let Some(out) = args
        .get("output_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let export_tool = "export_publication_figure";
        let p = Path::new(out);
        let expected_ext = format.extension();
        let actual_ext = p.extension().and_then(|e| e.to_str()).unwrap_or("");
        if !actual_ext.eq_ignore_ascii_case(expected_ext) {
            return Err(AiError::InvalidArgs {
                tool: export_tool.to_owned(),
                message: format!(
                    "output_path `{out}` must end with `.{expected_ext}` for format `{}`",
                    fmt_str
                ),
            });
        }
        let resolved_out = resolve_workspace_path(ctx, p, false)?;
        validate_export_path_no_symlinks(export_tool, &resolved_out, out)?;
        if let Some(ref allowed_dir) = ctx.allowed_export_dir {
            ensure_path_within_dir(export_tool, &resolved_out, allowed_dir)?;
        }

        // Pre-validate and serialize the optional OSI v2 sidecar BEFORE writing the primary SVG
        // so symlink, export-dir, or `!overwrite` sidecar failures never leave a partial export.
        let prepared_sidecar = if exported.format == ExportFormat::Svg && emit_osi_sidecar {
            let stem = resolved_out
                .file_stem()
                .and_then(|s| s.to_str())
                .filter(|s| !s.is_empty())
                .unwrap_or("figure");
            let sidecar_file = resolved_out.with_file_name(format!("{stem}.osi-molecule.json"));
            let resolved_sidecar = resolve_workspace_path(ctx, &sidecar_file, false)?;
            let sidecar_display = redact_path_for_privacy(&resolved_sidecar, ctx);
            validate_export_path_no_symlinks(export_tool, &resolved_sidecar, &sidecar_display)?;
            if let Some(ref allowed_dir) = ctx.allowed_export_dir {
                ensure_path_within_dir(export_tool, &resolved_sidecar, allowed_dir)?;
            }
            if !overwrite {
                match std::fs::symlink_metadata(&resolved_sidecar) {
                    Ok(_) => {
                        return Err(AiError::InvalidArgs {
                            tool: export_tool.to_owned(),
                            message: format!(
                                "refusing to overwrite existing file `{sidecar_display}` without explicit `overwrite: true`"
                            ),
                        });
                    }
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                    Err(e) => return Err(AiError::Io(e)),
                }
            }
            let mut sidecar =
                chem_model::OsiMoleculeV1::new(raw_sha256.clone(), app_version, scene.clone());
            let sidecar_style = args
                .get("style_id")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .and_then(|s| ctx.styles.get(s))
                .or_else(|| ctx.styles.get(scene.style_id.as_str()));
            if let Some(st) = sidecar_style {
                sidecar.bond_length_pt = Some(st.geometry.fixed_bond_length_pt);
                sidecar.style_id = Some(st.id.clone());
            }
            if let Some(smiles) = chem_model::naming::scene_to_smiles(&scene) {
                sidecar.smiles = Some(smiles);
            }
            let comps = chem_model::stoich::extract_reaction_components(&scene);
            if let Some(first) = comps.first() {
                if !first.formula.is_empty() {
                    sidecar.formula = Some(first.formula.clone());
                }
                if first.mw.is_finite() && first.mw > 0.0 {
                    sidecar.molecular_weight = Some(first.mw);
                }
                if !first.name.is_empty() {
                    sidecar.label = Some(first.name.clone());
                }
            }
            if comps.len() >= 2 {
                let table = chem_model::stoich::compute_stoichiometry(&comps, 1.0, None);
                sidecar.stoichiometry_summary = Some(chem_model::OsiStoichiometrySummary {
                    scale_mmol: table.scale_mmol,
                    limiting_reagent: table
                        .rows
                        .iter()
                        .find(|r| r.is_limiting)
                        .map(|r| r.name.clone()),
                    yield_pct: table.rows.iter().find_map(|r| r.yield_pct),
                    component_count: table.rows.len(),
                });
            }
            let sidecar_bytes = serde_json::to_vec_pretty(&sidecar)?;
            Some((resolved_sidecar, sidecar_display, sidecar_bytes))
        } else {
            None
        };

        write_export_file_safely(export_tool, &resolved_out, out, &exported.bytes, overwrite)?;
        written_path = Some(redact_path_for_privacy(&resolved_out, ctx));

        if let Some((resolved_sidecar, sidecar_display, sidecar_bytes)) = prepared_sidecar {
            write_export_file_safely(
                export_tool,
                &resolved_sidecar,
                &sidecar_display,
                &sidecar_bytes,
                overwrite,
            )?;
            osi_sidecar_path = Some(sidecar_display);
        }
    }

    let mut inline_omitted = false;
    let mut result = json!({
        "format": exported.format,
        "mime_type": exported.format.mime_type(),
        "extension": exported.format.extension(),
        "byte_length": exported.bytes.len(),
        "width_pt": exported.width_pt,
        "height_pt": exported.height_pt,
        "output_path": written_path,
        "osi_sidecar_path": osi_sidecar_path,
        "raw_sha256": raw_sha256,
        "app_version": app_version,
        "palette": "okabe-ito",
    });
    if let Some(obj) = result.as_object_mut() {
        if exported.format == ExportFormat::Svg {
            if exported.bytes.len() > MAX_INLINE_SVG_BYTES {
                inline_omitted = true;
                obj.insert("svg_omitted".to_owned(), Value::Bool(true));
                obj.insert(
                    "svg_omitted_reason".to_owned(),
                    Value::String("exceeds_inline_limit_512kib".to_owned()),
                );
                obj.insert("bytes".to_owned(), json!(exported.bytes.len()));
            } else {
                let svg_val = match String::from_utf8(exported.bytes.clone()) {
                    Ok(s) => Value::String(s),
                    Err(_) => Value::Null,
                };
                obj.insert("svg_text".to_owned(), svg_val);
            }
        } else if exported.format.is_text_interchange() {
            obj.insert("svg_text".to_owned(), Value::Null);
            if exported.bytes.len() > MAX_INLINE_SVG_BYTES {
                inline_omitted = true;
                obj.insert("content_omitted".to_owned(), Value::Bool(true));
                obj.insert(
                    "content_omitted_reason".to_owned(),
                    Value::String("exceeds_inline_limit_512kib".to_owned()),
                );
                obj.insert("bytes".to_owned(), json!(exported.bytes.len()));
            } else {
                let text_val = match String::from_utf8(exported.bytes.clone()) {
                    Ok(s) => Value::String(s),
                    Err(_) => Value::Null,
                };
                obj.insert("content_text".to_owned(), text_val);
            }
        } else {
            obj.insert("svg_text".to_owned(), Value::Null);
        }
    }
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary: if inline_omitted {
            format!(
                "Exported {} ({} bytes, {:.1}x{:.1} pt; inline content omitted > {} bytes)",
                exported.format.extension().to_uppercase(),
                exported.bytes.len(),
                exported.width_pt,
                exported.height_pt,
                MAX_INLINE_SVG_BYTES
            )
        } else {
            format!(
                "Exported {} ({} bytes, {:.1}x{:.1} pt)",
                exported.format.extension().to_uppercase(),
                exported.bytes.len(),
                exported.width_pt,
                exported.height_pt
            )
        },
    })
}

fn exec_process_bruker(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let max_peaks = args
        .get("max_peaks")
        .and_then(Value::as_u64)
        .map(|v| v as usize)
        .unwrap_or(DEFAULT_NMR_MAX_PEAKS);
    let design_meta = extract_design_join_metadata(&args);

    let mut summary_dto = match args.get("bruker_path") {
        Some(v) if !v.is_null() => {
            let p = v
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "process_bruker_1d_nmr".to_owned(),
                    message: "`bruker_path` must be a non-empty path string or \"live\"".to_owned(),
                })?;
            if p.eq_ignore_ascii_case("live") {
                if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                    process_live_nmr_snapshot(&snap, max_peaks)?
                } else {
                    return Err(AiError::InvalidArgs {
                        tool: "process_bruker_1d_nmr".to_owned(),
                        message: "no live NMR spectrum is attached for `bruker_path: \"live\"`"
                            .to_owned(),
                    });
                }
            } else {
                // Explicit filesystem path: enforce workspace root and NEVER silently fall back to live!
                let resolved = resolve_workspace_path(ctx, Path::new(p), true)?;
                let mut pipe = nmr_pipeline
                    .lock()
                    .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
                let mut processed = process_bruker_1d_with_pipeline(&resolved, max_peaks, &mut pipe)
                    .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved]))?;
                processed.folder = redact_path_for_privacy(&resolved, ctx);
                processed
            }
        }
        _ => {
            if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                process_live_nmr_snapshot(&snap, max_peaks)?
            } else {
                return Err(AiError::InvalidArgs {
                    tool: "process_bruker_1d_nmr".to_owned(),
                    message: "`bruker_path` is required when no live NMR spectrum is active"
                        .to_owned(),
                });
            }
        }
    };

    if summary_dto.source.as_deref() == Some("bruker_disk") {
        let p = Path::new(&summary_dto.folder);
        if p.is_absolute() {
            summary_dto.folder = redact_path_for_privacy(p, ctx);
        }
    }

    let summary = format!(
        "Processed {} {} ({:.1} MHz, {}): {} peaks, {} multiplets, SNR {:.1}, PH0 {:.1}°",
        summary_dto.nucleus,
        summary_dto.pulse_program,
        summary_dto.spectrometer_mhz,
        summary_dto.solvent,
        summary_dto.peaks.len(),
        summary_dto.multiplets.len(),
        summary_dto.snr,
        summary_dto.ph0_deg
    );
    let mut result = serde_json::to_value(&summary_dto)?;
    if let Some(obj) = result.as_object_mut() {
        for (k, v) in design_meta {
            obj.insert(k.to_owned(), Value::String(v));
        }
    }
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn exec_check_consistency(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let smiles = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "check_nmr_structure_consistency".to_owned(),
            message: "`smiles` is required".to_owned(),
        })?;

    let mol = smiles_to_molecule2d(smiles)?;

    let (peaks, inferred_nuc, inferred_solvent, temp_k, pre_excluded) = match args.get("bruker_path") {
        Some(v) if !v.is_null() => {
            let bpath = v
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "check_nmr_structure_consistency".to_owned(),
                    message: "`bruker_path` must be a non-empty path string or \"live\"".to_owned(),
                })?;
            if bpath.eq_ignore_ascii_case("live") {
                if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                    let proc = process_live_nmr_snapshot(&snap, DEFAULT_NMR_MAX_PEAKS)?;
                    (
                        proc.peaks,
                        Some(proc.nucleus),
                        Some(proc.solvent),
                        proc.temperature_k,
                        proc.excluded_peaks,
                    )
                } else {
                    return Err(AiError::InvalidArgs {
                        tool: "check_nmr_structure_consistency".to_owned(),
                        message: "no live NMR spectrum is attached for `bruker_path: \"live\"`"
                            .to_owned(),
                    });
                }
            } else {
                // Explicit `bruker_path`: enforce workspace root and NEVER silently fall back to live!
                let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
                let mut pipe = nmr_pipeline
                    .lock()
                    .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
                let proc =
                    process_bruker_1d_with_pipeline(&resolved, DEFAULT_NMR_MAX_PEAKS, &mut pipe)
                        .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved]))?;
                (
                    proc.peaks,
                    Some(proc.nucleus),
                    Some(proc.solvent),
                    proc.temperature_k,
                    proc.excluded_peaks,
                )
            }
        }
        _ if args.get("peaks").is_some_and(|v| !v.is_null()) => {
            let pks = parse_flexible_peaks(args.get("peaks"))?;
            (pks, None, None, None, Vec::new())
        }
        _ => {
            if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                let proc = process_live_nmr_snapshot(&snap, DEFAULT_NMR_MAX_PEAKS)?;
                (
                    proc.peaks,
                    Some(proc.nucleus),
                    Some(proc.solvent),
                    proc.temperature_k,
                    proc.excluded_peaks,
                )
            } else {
                return Err(AiError::InvalidArgs {
                    tool: "check_nmr_structure_consistency".to_owned(),
                    message: "supply `bruker_path`, `peaks`, or attach a live NMR spectrum"
                        .to_owned(),
                });
            }
        }
    };

    let nucleus = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(ToOwned::to_owned)
        .or(inferred_nuc)
        .unwrap_or_else(|| "1H".to_owned());
    let solvent = args
        .get("solvent")
        .and_then(Value::as_str)
        .map(ToOwned::to_owned)
        .or(inferred_solvent);

    let mut report = check_nmr_structure_consistency_with_temp(
        &mol,
        &peaks,
        &nucleus,
        solvent.as_deref(),
        temp_k,
    )?;
    if !pre_excluded.is_empty() {
        for m in pre_excluded {
            if !report
                .solvent_matches
                .iter()
                .any(|e| (e.ppm - m.ppm).abs() < 1e-4)
            {
                report.solvent_matches.push(m);
            }
        }
    }
    let summary = format!(
        "Heuristic {} consistency check for {}: {} non-solvent peaks, {} solvent matches, {} finding(s)",
        report.nucleus,
        report.formula,
        report.non_solvent_peak_count,
        report.solvent_matches.len(),
        report.findings.len()
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&report)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_draft_experimental(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    // Allow flexible `peaks` (bare ppm floats or full NmrPeak objects)
    let mut normalized = args.clone();
    let has_explicit_peaks = if let Some(obj) = normalized.as_object_mut()
        && let Some(pks_val) = obj.get("peaks").cloned()
    {
        let parsed = parse_flexible_peaks(Some(&pks_val))?;
        let non_empty = !parsed.is_empty();
        obj.insert("peaks".to_owned(), serde_json::to_value(parsed)?);
        non_empty
    } else {
        false
    };

    if !has_explicit_peaks {
        let maybe_proc = if let Some(bpath) = args
            .get("bruker_path")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("live"))
        {
            let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
            let mut pipe = nmr_pipeline
                .lock()
                .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
            Some(
                process_bruker_1d_with_pipeline(&resolved, DEFAULT_NMR_MAX_PEAKS, &mut pipe)
                    .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved]))?,
            )
        } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
            Some(process_live_nmr_snapshot(&snap, DEFAULT_NMR_MAX_PEAKS)?)
        } else {
            None
        };

        if let Some(proc) = maybe_proc
            && let Some(obj) = normalized.as_object_mut()
        {
            let chosen = if !proc.multiplets.is_empty() {
                proc.multiplets
            } else {
                proc.peaks
            };
            obj.insert("peaks".to_owned(), serde_json::to_value(chosen)?);
            if obj.get("nucleus").and_then(Value::as_str).is_none() {
                obj.insert("nucleus".to_owned(), json!(proc.nucleus));
            }
            if obj.get("spectrometer_mhz").and_then(Value::as_f64).is_none()
                && proc.spectrometer_mhz.is_finite()
                && proc.spectrometer_mhz > 0.0
            {
                obj.insert("spectrometer_mhz".to_owned(), json!(proc.spectrometer_mhz));
            }
            if obj.get("solvent").and_then(Value::as_str).is_none()
                && !proc.solvent.trim().is_empty()
            {
                obj.insert("solvent".to_owned(), json!(proc.solvent));
            }
        }
    }

    let req: ExperimentalDraftRequest =
        serde_json::from_value(normalized).map_err(|e| AiError::InvalidArgs {
            tool: "draft_experimental_section".to_owned(),
            message: e.to_string(),
        })?;
    let mol = smiles_to_molecule2d(req.smiles.trim())?;
    let draft = draft_experimental_section(&req, &mol)?;
    let summary = format!(
        "Drafted {:?} Experimental Section for {} ({})",
        draft.journal, draft.compound_name, draft.formula
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&draft)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_inspect_study(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    if let Some(path_str) = args
        .get("path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let resolved = resolve_workspace_path(ctx, Path::new(path_str), true)?;
        let study = load_study_path(&resolved)
            .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved]))?;
        let compounds: Vec<Value> = study
            .compounds
            .values()
            .map(|c| {
                json!({
                    "id": c.meta.id,
                    "label": c.meta.display_label,
                    "name": c.meta.name,
                    "smiles": c.meta.smiles,
                    "formula": c.meta.formula,
                    "inchikey": c.meta.inchi_key,
                    "atoms": c.structure.atoms.len(),
                    "bonds": c.structure.bonds.len(),
                    "spectra": c.spectra.values().map(|s| json!({
                        "id": s.meta.id,
                        "nucleus": s.meta.nucleus,
                        "mhz": s.meta.spectrometer_mhz,
                        "solvent": s.meta.solvent,
                        "vendor": s.meta.vendor,
                    })).collect::<Vec<_>>(),
                })
            })
            .collect();
        let redacted_source = redact_path_for_privacy(&resolved, ctx);
        let result = json!({
            "source": redacted_source,
            "study_id": study.manifest.study_id,
            "title": study.manifest.title,
            "active_style_id": study.style.active_style_id,
            "compound_count": compounds.len(),
            "compounds": compounds,
        });
        return Ok(ToolExecutionOutput {
            result,
            mutated_scene: None,
            summary: format!(
                "Inspected study `{}` ({} compound(s))",
                study.manifest.title,
                study.compounds.len()
            ),
        });
    }

    // Always re-fetch fresh live state when connected to a desktop Live Bridge (never serve
    // stale cached fields from an earlier tool call, and do NOT call GET /api/nmr here — use
    // `/api/study`'s existing `nmr_experiment` summary instead).
    let live_bridge = resolve_live_bridge_info(ctx);
    if live_bridge.is_none()
        && let Some(ref active_summary) = ctx.active_study_summary
    {
        let mut enriched = active_summary.clone();
        let effective_warnings: Vec<StructureWarning> = if !ctx.live_warnings.is_empty() {
            ctx.live_warnings.clone()
        } else {
            parse_live_study_warnings(active_summary)
        };
        if let Some(obj) = enriched.as_object_mut() {
            if !ctx.live_selection_ids.is_empty() && !obj.contains_key("selection_ids") {
                obj.insert("selection_ids".to_owned(), json!(ctx.live_selection_ids));
            }
            if let Some(topo) = ctx.resolved_atom_topology()
                && !obj.contains_key("atom_topology")
            {
                obj.insert("atom_topology".to_owned(), Value::String(topo));
            }
            if !effective_warnings.is_empty() {
                if !obj.contains_key("warnings") {
                    obj.insert("warnings".to_owned(), json!(effective_warnings));
                }
                if !obj.contains_key("warnings_summary") {
                    obj.insert(
                        "warnings_summary".to_owned(),
                        Value::String(format_structure_warnings_summary(&effective_warnings)),
                    );
                }
            }
            if let Some(ref nmr) = ctx.live_nmr_snapshot
                && !obj.contains_key("live_nmr")
            {
                obj.insert(
                    "live_nmr".to_owned(),
                    json!({
                        "nucleus": nmr.nucleus,
                        "spectrometer_mhz": nmr.spectrometer_mhz,
                        "solvent": nmr.solvent,
                        "points": nmr.intensity.len(),
                        "ph0_deg": nmr.ph0_deg,
                        "ph1_deg": nmr.ph1_deg,
                        "manual_shift_delta_ppm": nmr.manual_shift_delta_ppm,
                        "baseline_applied": nmr.baseline_applied,
                        "experiment_title": nmr.experiment_title,
                    }),
                );
            }
        }
        if ctx.privacy_tier.redacts_paths() {
            redact_active_study_host_paths(&mut enriched);
        }
        let summary = if effective_warnings.is_empty() {
            "Returned active study summary".to_owned()
        } else {
            format!(
                "Returned active study summary ({} active structure validation warning(s))",
                effective_warnings.len()
            )
        };
        return Ok(ToolExecutionOutput {
            result: enriched,
            mutated_scene: None,
            summary,
        });
    }

    let include_compounds = args
        .get("include_compounds")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let include_spectra_summary = args
        .get("include_spectra_summary")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let mut live_study: Option<Value> = None;
    let mut live_compounds: Option<Vec<Value>> = None;
    let mut live_spectra_summary: Option<Value> = None;
    if let Some(bridge) = live_bridge {
        live_study = fetch_live_study(&bridge);
        if let Some(ref st) = live_study {
            ctx.live_warnings = parse_live_study_warnings(st);
        }
        if let Some(sc) = fetch_live_scene(&bridge) {
            ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
            ctx.active_scene = Some(sc);
        }
        if let Some(sel) = fetch_live_selection(&bridge) {
            ctx.live_selection_ids = sel;
        }
        if include_compounds {
            live_compounds = fetch_live_compounds(&bridge);
        }
        if include_spectra_summary {
            live_spectra_summary = fetch_live_spectra_summary(&bridge);
        }
    }

    if ctx.active_scene.is_none()
        && let Some(ref raw) = ctx.live_scene_json
        && let Ok(sc) = serde_json::from_str::<SceneGraph>(raw)
    {
        ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
        ctx.active_scene = Some(sc);
    }

    if ctx.privacy_tier.redacts_paths()
        && let Some(ref mut study_val) = live_study
    {
        redact_active_study_host_paths(study_val);
    }

    let scene_summary = ctx.active_scene.as_ref().map(|s| {
        json!({
            "style_id": s.style_id,
            "atoms": s.atoms.len(),
            "bonds": s.bonds.len(),
            "arrows": s.arrows.len(),
            "text_boxes": s.text_boxes.len(),
            "shapes": s.shapes.len(),
            "stamps": s.stamps.len(),
        })
    });
    let mut nmr_summary = live_study
        .as_ref()
        .and_then(|v| v.get("nmr_experiment"))
        .filter(|v| !v.is_null())
        .cloned()
        .or_else(|| {
            ctx.live_nmr_snapshot.as_ref().map(|nmr| {
                json!({
                    "nucleus": nmr.nucleus,
                    "spectrometer_mhz": nmr.spectrometer_mhz,
                    "solvent": nmr.solvent,
                    "points": nmr.intensity.len(),
                    "ph0_deg": nmr.ph0_deg,
                    "ph1_deg": nmr.ph1_deg,
                    "manual_shift_delta_ppm": nmr.manual_shift_delta_ppm,
                    "baseline_applied": nmr.baseline_applied,
                    "experiment_title": nmr.experiment_title,
                })
            })
        });
    if ctx.privacy_tier.redacts_paths()
        && let Some(ref mut nmr_val) = nmr_summary
    {
        redact_active_study_host_paths(nmr_val);
    }
    let warnings_summary = (!ctx.live_warnings.is_empty())
        .then(|| format_structure_warnings_summary(&ctx.live_warnings));
    let base_summary = if live_study.is_some() {
        "Inspected live BondSmith desktop study via bidirectional bridge"
    } else {
        "Inspected active session"
    };
    let summary = if ctx.live_warnings.is_empty() {
        base_summary.to_owned()
    } else {
        format!(
            "{base_summary} ({} active structure validation warning(s))",
            ctx.live_warnings.len()
        )
    };
    let mut result = json!({
        "source": if live_study.is_some() { "live_desktop_bridge" } else { "active_session" },
        "live_study": live_study,
        "active_scene": scene_summary,
        "selection_ids": ctx.live_selection_ids,
        "atom_topology": ctx.resolved_atom_topology(),
        "live_nmr": nmr_summary,
        "warnings": ctx.live_warnings,
        "warnings_summary": warnings_summary,
    });
    if let Some(obj) = result.as_object_mut() {
        if let Some(compounds) = live_compounds {
            obj.insert("compounds".to_owned(), Value::Array(compounds));
        }
        if let Some(spectra) = live_spectra_summary {
            obj.insert("spectra_summary".to_owned(), spectra);
        }
    }
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

/// Extracts any optional `"warnings"` array from a Live Bridge `GET /api/study` JSON payload,
/// gracefully defaulting to an empty `Vec` when absent or non-array.
#[must_use]
pub fn parse_live_study_warnings(study: &Value) -> Vec<StructureWarning> {
    let Some(arr) = study.get("warnings").and_then(Value::as_array) else {
        return Vec::new();
    };
    arr.iter()
        .filter_map(|item| serde_json::from_value::<StructureWarning>(item.clone()).ok())
        .collect()
}

/// Formats a concise plain-text summary of active [`StructureWarning`] diagnostics for AI
/// system prompts and `inspect_study` outputs.
#[must_use]
pub fn format_structure_warnings_summary(warnings: &[StructureWarning]) -> String {
    if warnings.is_empty() {
        return "No active structure validation warnings.".to_owned();
    }
    let mut errors = 0usize;
    let mut warns = 0usize;
    let mut infos = 0usize;
    for w in warnings {
        match w.severity {
            WarningSeverity::Error => errors += 1,
            WarningSeverity::Warning => warns += 1,
            WarningSeverity::Info => infos += 1,
        }
    }
    const MAX_SHOWN: usize = 20;
    let mut lines = Vec::with_capacity(warnings.len().min(MAX_SHOWN) + 2);
    lines.push(format!(
        "Active structure validation diagnostics ({errors} error(s), {warns} warning(s), {infos} info):"
    ));
    for w in warnings.iter().take(MAX_SHOWN) {
        let sev = match w.severity {
            WarningSeverity::Error => "ERROR",
            WarningSeverity::Warning => "WARNING",
            WarningSeverity::Info => "INFO",
        };
        let cat = match w.category {
            WarningCategory::Valence => "valence",
            WarningCategory::Stereochemistry => "stereochemistry",
            WarningCategory::Geometry => "geometry",
            WarningCategory::Sanitization => "sanitization",
            WarningCategory::Aromaticity => "aromaticity",
            WarningCategory::Charge => "charge",
        };
        let mut target_parts = Vec::new();
        if !w.atom_ids.is_empty() {
            target_parts.push(format!("atoms: {}", w.atom_ids.join(", ")));
        }
        if !w.bond_ids.is_empty() {
            target_parts.push(format!("bonds: {}", w.bond_ids.join(", ")));
        }
        let target_suffix = if target_parts.is_empty() {
            String::new()
        } else {
            format!(" [{}]", target_parts.join("; "))
        };
        let fix_suffix = w
            .fix_hint
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|hint| format!(" (quick-fix: {hint})"))
            .unwrap_or_default();
        lines.push(format!(
            "- [{sev}] {cat}/{}: {} — {}{target_suffix}{fix_suffix}",
            w.code, w.title, w.message
        ));
    }
    if warnings.len() > MAX_SHOWN {
        lines.push(format!(
            "... (+{} additional diagnostic(s))",
            warnings.len() - MAX_SHOWN
        ));
    }
    lines.join("\n")
}

fn scene_centroid(scene: &SceneGraph) -> (f64, f64) {
    if scene.atoms.is_empty() {
        return (0.0, 0.0);
    }
    let mut sx = 0.0;
    let mut sy = 0.0;
    for a in &scene.atoms {
        sx += a.position.x;
        sy += a.position.y;
    }
    let n = scene.atoms.len() as f64;
    (sx / n, sy / n)
}

fn rdkit_sanitization_warning(err_msg: &str, x_pt: f64, y_pt: f64) -> StructureWarning {
    StructureWarning {
        id: "rdkit:sanitization".to_owned(),
        code: "RDKIT_SANITIZATION_ERROR".to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Sanitization,
        title: "RDKit structure sanitization failed".to_owned(),
        message: err_msg.trim().to_owned(),
        atom_ids: Vec::new(),
        bond_ids: Vec::new(),
        x_pt,
        y_pt,
        can_auto_fix: false,
        fix_hint: None,
    }
}

fn flatten_collapsed_superatoms(g: &SceneGraph) -> SceneGraph {
    let collapsed: BTreeMap<AtomId, &SuperatomGroup> = g
        .superatoms
        .iter()
        .filter(|s| s.collapsed)
        .map(|s| (s.attachment_atom, s))
        .collect();
    if collapsed.is_empty() {
        return g.clone();
    }
    let mut out = SceneGraph::new(&g.style_id);
    let mut next = g.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1;
    let mut remap: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut internal_bonds: Vec<(AtomId, AtomId, BondOrder)> = Vec::new();

    for a in &g.atoms {
        if let Some(sup) = collapsed.get(&a.id) {
            let mut local: BTreeMap<AtomId, AtomId> = BTreeMap::new();
            for ia in &sup.internal_subgraph.atoms {
                let mut na = ia.clone();
                na.id = AtomId(next);
                next += 1;
                na.position.x += a.position.x;
                na.position.y += a.position.y;
                local.insert(ia.id, na.id);
                out.atoms.push(na);
            }
            for ib in &sup.internal_subgraph.bonds {
                if let (Some(&u), Some(&v)) = (local.get(&ib.begin), local.get(&ib.end)) {
                    internal_bonds.push((u, v, ib.order));
                }
            }
            if let Some(&att) = local.get(&sup.internal_subgraph.internal_attachment_atom) {
                remap.insert(a.id, att);
            }
        } else {
            out.atoms.push(a.clone());
        }
    }
    let mut bid = 1u64;
    for b in &g.bonds {
        let mut nb = b.clone();
        nb.id = BondId(bid);
        bid += 1;
        nb.begin = remap.get(&b.begin).copied().unwrap_or(b.begin);
        nb.end = remap.get(&b.end).copied().unwrap_or(b.end);
        out.bonds.push(nb);
    }
    for (u, v, o) in internal_bonds {
        out.bonds.push(SceneBond::new(BondId(bid), u, v, o));
        bid += 1;
    }
    out
}

fn scene_to_v3000_molblock(scene: &SceneGraph) -> String {
    use std::fmt::Write as _;
    let g = flatten_collapsed_superatoms(scene);
    let index: BTreeMap<AtomId, usize> = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id, i + 1))
        .collect();
    let mut s = String::new();
    s.push_str("\n  BondSmith\n\n");
    s.push_str("  0  0  0     0  0            999 V3000\n");
    s.push_str("M  V30 BEGIN CTAB\n");
    let _ = writeln!(s, "M  V30 COUNTS {} {} 0 0 0", g.atoms.len(), g.bonds.len());
    s.push_str("M  V30 BEGIN ATOM\n");
    for (i, a) in g.atoms.iter().enumerate() {
        let (sym, iso) = match a.element.as_str() {
            "D" => ("H", Some(2u16)),
            "T" => ("H", Some(3u16)),
            other => (other, a.isotope),
        };
        let _ = write!(
            s,
            "M  V30 {} {} {:.4} {:.4} 0 0",
            i + 1,
            sym,
            a.position.x / 14.4,
            a.position.y / 14.4
        );
        if a.formal_charge != 0 {
            let _ = write!(s, " CHG={}", a.formal_charge);
        }
        if a.radical_electrons > 0 {
            let rad = if a.radical_electrons == 1 { 2 } else { 3 };
            let _ = write!(s, " RAD={rad}");
        }
        if let Some(m) = iso {
            let _ = write!(s, " MASS={m}");
        }
        s.push('\n');
    }
    s.push_str("M  V30 END ATOM\n");
    s.push_str("M  V30 BEGIN BOND\n");
    for (i, b) in g.bonds.iter().enumerate() {
        let ty = match b.order {
            BondOrder::Single | BondOrder::Quadruple => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
        };
        let (Some(u), Some(v)) = (index.get(&b.begin), index.get(&b.end)) else {
            continue;
        };
        let _ = write!(s, "M  V30 {} {ty} {u} {v}", i + 1);
        match b.stereo {
            BondStereo::SolidWedge if ty == 1 => s.push_str(" CFG=1"),
            BondStereo::HashedWedge if ty == 1 => s.push_str(" CFG=3"),
            BondStereo::Wavy if ty == 1 => s.push_str(" CFG=2"),
            _ => {}
        }
        s.push('\n');
    }
    s.push_str("M  V30 END BOND\n");
    s.push_str("M  V30 END CTAB\n");
    s.push_str("M  END\n");
    s
}

fn exec_validate_structure(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let smiles_opt = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());

    let scene_json_opt: Option<SceneGraph> = match args.get("scene_json") {
        None | Some(Value::Null) => None,
        Some(Value::String(raw)) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                None
            } else {
                let parsed: SceneGraph = serde_json::from_str(trimmed).map_err(|e| {
                    AiError::InvalidArgs {
                        tool: "validate_structure".to_owned(),
                        message: format!("invalid `scene_json`: {e}"),
                    }
                })?;
                Some(parsed)
            }
        }
        Some(obj) if obj.is_object() => {
            let parsed: SceneGraph = serde_json::from_value(obj.clone()).map_err(|e| {
                AiError::InvalidArgs {
                    tool: "validate_structure".to_owned(),
                    message: format!("invalid `scene_json` object: {e}"),
                }
            })?;
            Some(parsed)
        }
        Some(_) => {
            return Err(AiError::InvalidArgs {
                tool: "validate_structure".to_owned(),
                message: "`scene_json` must be a serialized SceneGraph JSON string".to_owned(),
            });
        }
    };

    let (warnings, atom_count, bond_count) = if let Some(smiles) = smiles_opt {
        match smiles_to_molecule2d(smiles) {
            Ok(mol) => {
                let style = ctx.resolve_style(None)?;
                let mut next_atom_id = 1u64;
                let mut next_bond_id = 1u64;
                let (atoms, bonds, _) =
                    molecule_to_fragment(&mol, &style, &mut next_atom_id, &mut next_bond_id, None);
                let mut scene = SceneGraph::new(&style.id);
                scene.atoms = atoms;
                scene.bonds = bonds;
                let lint = chem_model::lint::lint_scene(&scene);
                (lint.warnings, scene.atoms.len(), scene.bonds.len())
            }
            Err(err) => (
                vec![rdkit_sanitization_warning(&err.to_string(), 0.0, 0.0)],
                0,
                0,
            ),
        }
    } else if let Some(scene) = scene_json_opt {
        let mut warnings = chem_model::lint::lint_scene(&scene).warnings;
        if !scene.atoms.is_empty()
            && let Ok(rd) = chem_rdkit_bridge::bridge()
        {
            let molblock = scene_to_v3000_molblock(&scene);
            if let Err(err) = rd.properties_from_molblock(&molblock) {
                let (cx, cy) = scene_centroid(&scene);
                if !warnings
                    .iter()
                    .any(|w| w.id == "rdkit:sanitization" || w.code == "RDKIT_SANITIZATION_ERROR")
                {
                    warnings.push(rdkit_sanitization_warning(&err.to_string(), cx, cy));
                }
            }
        }
        (warnings, scene.atoms.len(), scene.bonds.len())
    } else {
        // Validate live open canvas: hydrate fresh scene + live desktop warnings when connected.
        let mut live_scene: Option<SceneGraph> = None;
        if let Some(bridge) = resolve_live_bridge_info(ctx) {
            if let Some(sc) = fetch_live_scene(&bridge) {
                ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
                ctx.active_scene = Some(sc.clone());
                live_scene = Some(sc);
            }
            if let Some(st) = fetch_live_study(&bridge) {
                ctx.live_warnings = parse_live_study_warnings(&st);
            }
        }
        let scene = if let Some(sc) = live_scene {
            sc
        } else if let Some(ref active) = ctx.active_scene {
            active.clone()
        } else if let Some(ref raw) = ctx.live_scene_json
            && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw)
        {
            ctx.live_atom_topology = Some(format_atom_topology_table(&parsed));
            ctx.active_scene = Some(parsed.clone());
            parsed
        } else {
            return Err(AiError::InvalidArgs {
                tool: "validate_structure".to_owned(),
                message: "no active SceneGraph on canvas; supply `smiles`, `scene_json`, or connect to a live BondSmith canvas".to_owned(),
            });
        };

        let mut warnings = chem_model::lint::lint_scene(&scene).warnings;
        for lw in &ctx.live_warnings {
            if !warnings.iter().any(|w| w.id == lw.id) {
                warnings.push(lw.clone());
            }
        }
        let has_sanitization_warning = warnings
            .iter()
            .any(|w| w.category == WarningCategory::Sanitization || w.code == "RDKIT_SANITIZATION_ERROR");
        if !has_sanitization_warning
            && !scene.atoms.is_empty()
            && let Ok(rd) = chem_rdkit_bridge::bridge()
        {
            let molblock = scene_to_v3000_molblock(&scene);
            if let Err(err) = rd.properties_from_molblock(&molblock) {
                let (cx, cy) = scene_centroid(&scene);
                warnings.push(rdkit_sanitization_warning(&err.to_string(), cx, cy));
            }
        }
        (warnings, scene.atoms.len(), scene.bonds.len())
    };

    let report = LintReport::from_warnings(warnings);
    let valid = report.error_count == 0;
    let summary = if report.warnings.is_empty() {
        format!(
            "Structure valid ({atom_count} atom(s), {bond_count} bond(s)): 0 errors, 0 warnings, 0 info."
        )
    } else {
        let status = if valid {
            "Structure valid with advisories"
        } else {
            "Structure invalid"
        };
        let headline: Vec<&str> = report
            .warnings
            .iter()
            .take(3)
            .map(|w| w.title.as_str())
            .collect();
        format!(
            "{status} ({atom_count} atom(s), {bond_count} bond(s)): {} error(s), {} warning(s), {} info — {}",
            report.error_count,
            report.warning_count,
            report.info_count,
            headline.join("; ")
        )
    };

    let result = json!({
        "valid": valid,
        "error_count": report.error_count,
        "warning_count": report.warning_count,
        "info_count": report.info_count,
        "warnings": report.warnings,
        "atom_count": atom_count,
        "bond_count": bond_count,
        "summary": summary,
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn load_study_path(path: &Path) -> Result<Study, AiError> {
    let is_zip = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("chemz"));
    if is_zip {
        load_chemz(path).map_err(|e| AiError::Scene(format!("load_chemz failed: {e}")))
    } else {
        load_chem_dir(path).map_err(|e| AiError::Scene(format!("load_chem_dir failed: {e}")))
    }
}

fn ensure_path_within_dir(tool: &str, target: &Path, allowed_dir: &Path) -> Result<(), AiError> {
    let canon_allowed = std::fs::canonicalize(allowed_dir).map_err(|e| AiError::InvalidArgs {
        tool: tool.to_owned(),
        message: format!(
            "allowed export directory `{}` is not accessible: {e}",
            allowed_dir.display()
        ),
    })?;

    // Resolve the deepest existing ancestor of `target` so symlinks and `..` cannot escape.
    let abs_target = if target.is_absolute() {
        target.to_path_buf()
    } else {
        std::env::current_dir()?.join(target)
    };

    // `symlink_metadata` (not `exists`) so a dangling symlink counts as existing: canonicalizing
    // it then fails (or resolves outside) instead of letting `overwrite: true` write through it.
    // Only walk upward on `ErrorKind::NotFound`; propagate permission and other I/O errors.
    let mut existing = abs_target.as_path();
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    loop {
        match existing.symlink_metadata() {
            Ok(_) => break,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                let Some(name) = existing.file_name() else {
                    break;
                };
                tail.push(name.to_os_string());
                let Some(parent) = existing.parent() else {
                    break;
                };
                existing = parent;
            }
            Err(e) => {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("cannot inspect export path `{}`: {e}", target.display()),
                });
            }
        }
    }

    let mut resolved = std::fs::canonicalize(existing).map_err(|e| AiError::InvalidArgs {
        tool: tool.to_owned(),
        message: format!("cannot resolve export path `{}`: {e}", target.display()),
    })?;
    for part in tail.into_iter().rev() {
        let p = Path::new(&part);
        if p.components().any(|c| matches!(c, Component::ParentDir)) {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "export path `{}` escapes allowed directory `{}`",
                    target.display(),
                    allowed_dir.display()
                ),
            });
        }
        resolved.push(part);
    }

    if !resolved.starts_with(&canon_allowed) {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "export path `{}` is outside allowed directory `{}`",
                target.display(),
                allowed_dir.display()
            ),
        });
    }
    if resolved == canon_allowed
        || !resolved
            .parent()
            .is_some_and(|p| p.starts_with(&canon_allowed))
    {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "export path `{}` must be a file inside allowed directory `{}`",
                target.display(),
                allowed_dir.display()
            ),
        });
    }
    Ok(())
}

/// Returns `true` only for root-owned OS-level directory symlinks (such as macOS `/tmp -> private/tmp`
/// and `/var -> private/var`) so temp-directory exports work cleanly while user-owned parent symlinks
/// are always rejected.
fn is_allowed_system_parent_symlink(path: &Path, meta: &std::fs::Metadata) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt as _;
        let is_known_system_link = matches!(
            path.to_str(),
            Some("/tmp" | "/var" | "/etc" | "/var/run" | "/var/tmp")
        );
        is_known_system_link && meta.uid() == 0
    }
    #[cfg(not(unix))]
    {
        let _ = (path, meta);
        false
    }
}

/// Rejects any leaf symlink (live or dangling) and any non-system parent directory symlink
/// along `target`, even when `allowed_export_dir` is `None`.
fn validate_export_path_no_symlinks(
    tool: &str,
    target: &Path,
    display_out: &str,
) -> Result<(), AiError> {
    if let Ok(meta) = std::fs::symlink_metadata(target)
        && meta.file_type().is_symlink()
    {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("refusing to export through symlink `{display_out}`"),
        });
    }

    let abs_target = if target.is_absolute() {
        target.to_path_buf()
    } else {
        std::env::current_dir()?.join(target)
    };

    if let Some(parent) = abs_target.parent() {
        let mut acc = PathBuf::new();
        for comp in parent.components() {
            acc.push(comp.as_os_str());
            if matches!(
                comp,
                Component::RootDir | Component::Prefix(_) | Component::CurDir
            ) {
                continue;
            }
            if let Ok(meta) = std::fs::symlink_metadata(&acc)
                && meta.file_type().is_symlink()
                && !is_allowed_system_parent_symlink(&acc, &meta)
            {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "refusing to export through symlinked parent directory `{}` for `{display_out}`",
                        acc.display()
                    ),
                });
            }
        }
    }

    Ok(())
}

/// Writes `bytes` to `target` using a symlink-safe sibling temp file (`create_new(true)` +
/// `sync_all()` + leaf symlink re-verification) on BOTH branches:
/// - `overwrite == true`: atomically replaces `canon_target` via `fs::rename`.
/// - `overwrite == false`: atomically publishes without overwriting via `fs::hard_link` +
///   `fs::remove_file`, refusing `AlreadyExists` without ever exposing a partial file.
fn write_export_file_safely(
    tool: &str,
    target: &Path,
    display_out: &str,
    bytes: &[u8],
    overwrite: bool,
) -> Result<(), AiError> {
    static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

    let file_name = target.file_name().ok_or_else(|| AiError::InvalidArgs {
        tool: tool.to_owned(),
        message: format!("output_path `{display_out}` must include a file name"),
    })?;

    let parent_dir = match target.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => {
            std::fs::create_dir_all(parent)?;
            parent.to_path_buf()
        }
        _ => PathBuf::from("."),
    };

    // Re-verify after `create_dir_all` and operate inside the canonical parent directory so
    // parent-directory symlink swaps cannot redirect temp-file creation or atomic publish.
    validate_export_path_no_symlinks(tool, target, display_out)?;
    let canon_parent = std::fs::canonicalize(&parent_dir)?;
    let canon_target = canon_parent.join(file_name);

    if let Ok(meta) = std::fs::symlink_metadata(&canon_target) {
        if meta.file_type().is_symlink() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("refusing to export through symlink `{display_out}`"),
            });
        }
        if meta.file_type().is_dir() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("refusing to export onto existing directory `{display_out}`"),
            });
        }
        if !overwrite {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "refusing to overwrite existing file `{display_out}` without explicit `overwrite: true`"
                ),
            });
        }
    }

    // Write to a fresh sibling temp file with `create_new(true)` and flush to disk before
    // publishing so readers never observe a half-written file on either branch.
    let pid = std::process::id();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let leaf_label = file_name.to_string_lossy();
    let mut created_tmp: Option<(PathBuf, std::fs::File)> = None;
    for _ in 0..32 {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let candidate = canon_parent.join(format!(".{leaf_label}.bondsmith-tmp-{pid}-{nanos}-{seq}"));
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&candidate)
        {
            Ok(f) => {
                created_tmp = Some((candidate, f));
                break;
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(AiError::Io(e)),
        }
    }
    let (tmp_path, mut tmp_file) = created_tmp.ok_or_else(|| {
        AiError::Io(std::io::Error::new(
            std::io::ErrorKind::AlreadyExists,
            "failed to allocate unique sibling temp file for atomic export",
        ))
    })?;

    if let Err(e) = tmp_file.write_all(bytes).and_then(|()| tmp_file.sync_all()) {
        drop(tmp_file);
        let _ = std::fs::remove_file(&tmp_path);
        return Err(AiError::Io(e));
    }
    drop(tmp_file);

    if let Ok(meta) = std::fs::symlink_metadata(&canon_target)
        && meta.file_type().is_symlink()
    {
        let _ = std::fs::remove_file(&tmp_path);
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("refusing to export through symlink `{display_out}`"),
        });
    }
    if let Err(e) = validate_export_path_no_symlinks(tool, target, display_out) {
        let _ = std::fs::remove_file(&tmp_path);
        return Err(e);
    }

    if overwrite {
        if let Err(e) = std::fs::rename(&tmp_path, &canon_target) {
            let _ = std::fs::remove_file(&tmp_path);
            return Err(AiError::Io(e));
        }
    } else {
        match std::fs::hard_link(&tmp_path, &canon_target) {
            Ok(()) => {
                let _ = std::fs::remove_file(&tmp_path);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                let _ = std::fs::remove_file(&tmp_path);
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "refusing to overwrite existing file `{display_out}` without explicit `overwrite: true`"
                    ),
                });
            }
            Err(e) if e.kind() == std::io::ErrorKind::Unsupported => {
                // Fallback for filesystems without hard-link support: clean up temp and use
                // exclusive `create_new(true)`.
                let _ = std::fs::remove_file(&tmp_path);
                match OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(&canon_target)
                {
                    Ok(mut f) => {
                        if let Err(io_err) = f.write_all(bytes).and_then(|()| f.sync_all()) {
                            drop(f);
                            let _ = std::fs::remove_file(&canon_target);
                            return Err(AiError::Io(io_err));
                        }
                    }
                    Err(io_err) if io_err.kind() == std::io::ErrorKind::AlreadyExists => {
                        return Err(AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "refusing to overwrite existing file `{display_out}` without explicit `overwrite: true`"
                            ),
                        });
                    }
                    Err(io_err) => return Err(AiError::Io(io_err)),
                }
            }
            Err(e) => {
                let _ = std::fs::remove_file(&tmp_path);
                return Err(AiError::Io(e));
            }
        }
    }
    Ok(())
}

const MAX_FLEXIBLE_PEAKS: usize = 2_048;

fn parse_flexible_peaks(val: Option<&Value>) -> Result<Vec<NmrPeak>, AiError> {
    let items = match val {
        None | Some(Value::Null) => return Ok(Vec::new()),
        Some(Value::Array(arr)) => arr,
        Some(other) => {
            return Err(AiError::InvalidArgs {
                tool: "nmr_peaks".to_owned(),
                message: format!("`peaks` must be an array, got {other}"),
            });
        }
    };
    if items.len() > MAX_FLEXIBLE_PEAKS {
        return Err(AiError::InvalidArgs {
            tool: "nmr_peaks".to_owned(),
            message: format!(
                "`peaks` count {} exceeds maximum allowed ({MAX_FLEXIBLE_PEAKS})",
                items.len()
            ),
        });
    }
    let mut out = Vec::with_capacity(items.len());
    for item in items {
        if let Some(ppm) = item.as_f64().filter(|v| v.is_finite()) {
            out.push(NmrPeak {
                ppm,
                rel_intensity: 1.0,
                polarity: "positive".to_owned(),
                multiplicity: None,
                integral: None,
                j_hz: None,
                ppm_range: None,
            });
        } else if item.is_object() {
            let ppm = item
                .get("ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "nmr_peaks".to_owned(),
                    message: "peak object missing finite numeric `ppm`".to_owned(),
                })?;
            let rel_intensity = item
                .get("rel_intensity")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .unwrap_or(1.0);
            let polarity = item
                .get("polarity")
                .and_then(Value::as_str)
                .unwrap_or("positive")
                .to_owned();
            let multiplicity = item
                .get("multiplicity")
                .and_then(Value::as_str)
                .map(ToOwned::to_owned);
            let integral = item
                .get("integral")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let j_hz = item.get("j_hz").and_then(Value::as_array).map(|arr| {
                arr.iter()
                    .filter_map(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .collect::<Vec<f64>>()
            });
            let ppm_range = item
                .get("ppm_range")
                .and_then(Value::as_array)
                .and_then(|arr| {
                    if arr.len() == 2 {
                        let a = arr[0].as_f64().filter(|v| v.is_finite())?;
                        let b = arr[1].as_f64().filter(|v| v.is_finite())?;
                        Some([a, b])
                    } else {
                        None
                    }
                });
            out.push(NmrPeak {
                ppm,
                rel_intensity,
                polarity,
                multiplicity,
                integral,
                j_hz,
                ppm_range,
            });
        } else {
            return Err(AiError::InvalidArgs {
                tool: "nmr_peaks".to_owned(),
                message: format!(
                    "invalid peak entry {item}: expected finite number (ppm) or peak object"
                ),
            });
        }
    }
    Ok(out)
}

fn refresh_context_after_scene_mutation(ctx: &mut ToolContext, scene: &SceneGraph) {
    ctx.active_scene = Some(scene.clone());
    if ctx.live_scene_json.is_some()
        && let Ok(serialized) = serde_json::to_string(scene)
    {
        ctx.live_scene_json = Some(serialized);
    }
    ctx.live_atom_topology = Some(format_atom_topology_table(scene));
    // Recompute deterministic warnings immediately and clear any stale pre-repair RDKit errors
    // so a follow-up `validate_structure` call in the same turn reflects the repaired structure.
    ctx.live_warnings = chem_model::lint::lint_scene(scene).warnings;
}

fn round3(v: f64) -> f64 {
    if !v.is_finite() {
        return 0.0;
    }
    if v.abs() >= 1.0e15 {
        return v;
    }
    let out = (v * 1_000.0).round() / 1_000.0;
    if out.is_finite() { out } else { v }
}

fn round4(v: f64) -> f64 {
    if !v.is_finite() {
        return 0.0;
    }
    if v.abs() >= 1.0e15 {
        return v;
    }
    let out = (v * 10_000.0).round() / 10_000.0;
    if out.is_finite() { out } else { v }
}

fn scheme_row_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "properties": {
            "item_gap_pt": { "type": "number" },
            "items": {
                "type": "array",
                "items": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "type": { "type": "string", "enum": ["molecule", "arrow", "stamp", "text"] },
                        "smiles": { "type": "string" },
                        "label": { "type": "string" },
                        "kind": { "type": "string" },
                        "above": { "type": "string" },
                        "below": { "type": "string" },
                        "markup": { "type": "string" },
                        "color": { "type": "string" },
                        "highlight_atoms": { "type": "array", "items": { "type": "integer" } },
                        "highlight_color": { "type": "string" },
                        "bold_bonds": { "type": "array", "items": { "type": "integer" } },
                        "badges": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "atom_index": { "type": "integer" },
                                    "radius_pt": { "type": "number" },
                                    "fill_hex": { "type": "string" },
                                    "stroke_hex": { "type": "string" },
                                    "label": { "type": "string" },
                                    "label_color_hex": { "type": "string" }
                                },
                                "required": ["atom_index", "fill_hex"]
                            }
                        },
                        "radicals": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "atom_index": { "type": "integer" },
                                    "angle_deg": { "type": "number" },
                                    "color_hex": { "type": "string" },
                                    "show_electron": { "type": "boolean" }
                                },
                                "required": ["atom_index"]
                            }
                        },
                        "ring_fills": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "atom_indices": { "type": "array", "items": { "type": "integer" } },
                                    "fill_hex": { "type": "string" },
                                    "opacity": { "type": "number" }
                                },
                                "required": ["atom_indices", "fill_hex"]
                            }
                        },
                        "length_pt": { "type": "number" },
                        "width_pt": { "type": "number" },
                        "fill_hex": { "type": "string" },
                        "control_dy_pt": { "type": "number" },
                        "scale": { "type": "number" },
                        "font_size_pt": { "type": "number" },
                        "bg_fill_hex": { "type": "string" },
                        "padding_pt": { "type": "number" }
                    },
                    "required": ["type"]
                }
            }
        }
    })
}

// ============================================================================
// v0.4.0 Deterministic Offline Chemistry & NMR Engines (Tools 12–16)
// ============================================================================

fn si_compound_item_schema() -> Value {
    let peak_1h_item = json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["ppm"],
        "properties": {
            "ppm": { "type": "number" },
            "multiplicity": { "type": "string" },
            "integral": { "type": "number" },
            "j_hz": { "type": "array", "items": { "type": "number" } }
        }
    });
    let peak_13c_item = json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["ppm"],
        "properties": {
            "ppm": { "type": "number" },
            "multiplicity": { "type": "string" }
        }
    });
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["code", "name"],
        "properties": {
            "code": { "type": "string" },
            "name": { "type": "string" },
            "smiles": { "type": "string" },
            "scene_json": scene_graph_schema("Optional explicit SceneGraph JSON for this compound"),
            "formula": { "type": "string" },
            "appearance_and_yield": { "type": "string" },
            "procedure": { "type": "string" },
            "experimental_paragraph": { "type": "string" },
            "hrms_method": { "type": "string" },
            "hrms_adduct": { "type": "string" },
            "hrms_calcd": { "type": "number" },
            "hrms_found": { "type": "number" },
            "mp_c": { "type": "string" },
            "rf": { "type": "string" },
            "ir_cm1": { "type": "string" },
            "solvent": { "type": "string" },
            "nmr_1h_mhz": { "type": "number" },
            "nmr_1h_text": { "type": "string" },
            "nmr_1h_peaks": { "type": "array", "maxItems": 256, "items": peak_1h_item },
            "nmr_13c_mhz": { "type": "number" },
            "nmr_13c_text": { "type": "string" },
            "nmr_13c_peaks": { "type": "array", "maxItems": 256, "items": peak_13c_item },
            "nmr_2d_summary": { "type": "string" }
        }
    })
}

fn scene_graph_schema(description: &str) -> Value {
    json!({
        "type": "object",
        "description": description,
        "properties": {
            "style_id": { "type": "string" },
            "atoms": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "id": { "type": "string" },
                        "element": { "type": "string" }
                    }
                }
            },
            "bonds": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "id": { "type": "string" },
                        "order": { "type": "string" }
                    }
                }
            },
            "arrows": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "id": { "type": "string" },
                        "kind": { "type": "string" }
                    }
                }
            }
        }
    })
}

fn parse_scene_value(val: &Value, tool: &str, field: &str) -> Result<SceneGraph, AiError> {
    let scene = match val {
        Value::String(raw) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`{field}` string must not be empty"),
                });
            }
            serde_json::from_str::<SceneGraph>(trimmed).map_err(|e| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("invalid `{field}` JSON string: {e}"),
            })?
        }
        obj if obj.is_object() => {
            if let Some(n_atoms) = obj.get("atoms").and_then(Value::as_array).map(Vec::len)
                && n_atoms > MAX_IMPORT_ATOMS
            {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "`{field}` atom count {n_atoms} exceeds maximum allowed ({MAX_IMPORT_ATOMS})"
                    ),
                });
            }
            if let Some(n_bonds) = obj.get("bonds").and_then(Value::as_array).map(Vec::len)
                && n_bonds > MAX_IMPORT_BONDS
            {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "`{field}` bond count {n_bonds} exceeds maximum allowed ({MAX_IMPORT_BONDS})"
                    ),
                });
            }
            serde_json::from_value::<SceneGraph>(obj.clone()).map_err(|e| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("invalid `{field}` object: {e}"),
            })?
        }
        _ => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "`{field}` must be a SceneGraph JSON object or serialized JSON string"
                ),
            });
        }
    };
    if scene.atoms.len() > MAX_IMPORT_ATOMS || scene.bonds.len() > MAX_IMPORT_BONDS {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "`{field}` exceeds scene size limits (atoms: {}/{MAX_IMPORT_ATOMS}, bonds: {}/{MAX_IMPORT_BONDS})",
                scene.atoms.len(),
                scene.bonds.len()
            ),
        });
    }
    Ok(scene)
}

fn parse_optional_scene_arg(args: &Value, tool: &str) -> Result<Option<SceneGraph>, AiError> {
    match args.get("scene_json") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(v) => Ok(Some(parse_scene_value(v, tool, "scene_json")?)),
    }
}

fn resolve_active_or_live_scene(ctx: &mut ToolContext) -> Option<SceneGraph> {
    if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        ctx.live_atom_topology = Some(format_atom_topology_table(&live_scene));
        ctx.active_scene = Some(live_scene.clone());
        return Some(live_scene);
    }
    if let Some(ref active) = ctx.active_scene {
        return Some(active.clone());
    }
    if let Some(ref raw) = ctx.live_scene_json
        && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw)
    {
        ctx.live_atom_topology = Some(format_atom_topology_table(&parsed));
        ctx.active_scene = Some(parsed.clone());
        return Some(parsed);
    }
    None
}

fn element_symbol_to_atomic_num(raw: &str) -> (u8, u16) {
    const SYMBOLS: [&str; 118] = [
        "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
        "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga",
        "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
        "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm",
        "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os",
        "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa",
        "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg",
        "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    let trimmed = raw.trim();
    if trimmed == "D" {
        return (1, 2);
    }
    if trimmed == "T" {
        return (1, 3);
    }
    if let Some(pos) = SYMBOLS.iter().position(|&s| s.eq_ignore_ascii_case(trimmed)) {
        ((pos + 1) as u8, 0)
    } else {
        (0, 0)
    }
}

fn molecule2d_to_predict_molecule(mol: &Molecule2D) -> PredictMolecule {
    let atoms = mol
        .atoms
        .iter()
        .map(|a| PredictAtom {
            id: u64::from(a.idx) + 1,
            element: a.symbol.clone(),
            formal_charge: a.formal_charge.clamp(i8::MIN as i32, i8::MAX as i32) as i8,
            implicit_h: a.num_hs.min(u8::MAX as u32) as u8,
            explicit_h_count: 0,
            is_aromatic: a.aromatic,
        })
        .collect();
    let bonds = mol
        .bonds
        .iter()
        .filter_map(|b| {
            if b.begin == b.end {
                return None;
            }
            let order = if b.aromatic || b.kind == BondKind::Aromatic {
                PredictBondOrder::Aromatic
            } else {
                match b.kind {
                    BondKind::Double => PredictBondOrder::Double,
                    BondKind::Triple | BondKind::Quadruple => PredictBondOrder::Triple,
                    _ => PredictBondOrder::Single,
                }
            };
            Some(PredictBond {
                begin: u64::from(b.begin) + 1,
                end: u64::from(b.end) + 1,
                order,
            })
        })
        .collect();
    PredictMolecule { atoms, bonds }
}

fn scene_to_predict_molecule(scene: &SceneGraph) -> PredictMolecule {
    let g = flatten_collapsed_superatoms(scene);
    let mut arom_atoms = std::collections::BTreeSet::new();
    for b in &g.bonds {
        if b.order == BondOrder::Aromatic {
            arom_atoms.insert(b.begin);
            arom_atoms.insert(b.end);
        }
    }
    let atoms = g
        .atoms
        .iter()
        .map(|a| PredictAtom {
            id: a.id.0,
            element: a.element.clone(),
            formal_charge: a.formal_charge,
            implicit_h: a.implicit_h,
            explicit_h_count: a.explicit_h,
            is_aromatic: arom_atoms.contains(&a.id),
        })
        .collect();
    let bonds = g
        .bonds
        .iter()
        .filter_map(|b| {
            if b.begin == b.end {
                return None;
            }
            let order = match b.order {
                BondOrder::Single => PredictBondOrder::Single,
                BondOrder::Double => PredictBondOrder::Double,
                BondOrder::Triple | BondOrder::Quadruple => PredictBondOrder::Triple,
                BondOrder::Aromatic => PredictBondOrder::Aromatic,
            };
            Some(PredictBond {
                begin: b.begin.0,
                end: b.end.0,
                order,
            })
        })
        .collect();
    PredictMolecule { atoms, bonds }
}

fn scene_to_descriptor_graph(scene: &SceneGraph) -> DescriptorGraph {
    let g = flatten_collapsed_superatoms(scene);
    let pred = scene_to_predict_molecule(&g);
    let has_any_h_spec = g
        .atoms
        .iter()
        .any(|a| a.implicit_h > 0 || a.explicit_h > 0 || a.element.trim().eq_ignore_ascii_case("H"));

    let mut id_to_idx: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut arom_atoms = std::collections::BTreeSet::new();
    for b in &g.bonds {
        if b.order == BondOrder::Aromatic {
            arom_atoms.insert(b.begin);
            arom_atoms.insert(b.end);
        }
    }

    let mut graph = DescriptorGraph::new();
    for a in &g.atoms {
        let (z, default_iso) = element_symbol_to_atomic_num(&a.element);
        let iso = a.isotope.unwrap_or(default_iso);
        let num_hs = if has_any_h_spec {
            u32::from(a.implicit_h) + u32::from(a.explicit_h)
        } else {
            u32::from(infer_implicit_h(&pred, a.id.0))
        };
        let idx = graph.add_atom(DescriptorAtom {
            atomic_num: z,
            isotope: iso,
            formal_charge: i32::from(a.formal_charge),
            num_hs,
            aromatic: arom_atoms.contains(&a.id),
        });
        id_to_idx.insert(a.id, idx);
    }

    for b in &g.bonds {
        if b.begin == b.end {
            continue;
        }
        let (Some(&u), Some(&v)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) else {
            continue;
        };
        let (kind, aromatic) = match b.order {
            BondOrder::Single => (BondKind::Single, false),
            BondOrder::Double => (BondKind::Double, false),
            BondOrder::Triple => (BondKind::Triple, false),
            BondOrder::Quadruple => (BondKind::Quadruple, false),
            BondOrder::Aromatic => (BondKind::Aromatic, true),
        };
        graph.bonds.push(DescriptorBond {
            begin: u,
            end: v,
            kind,
            aromatic,
        });
    }

    // Mark alternating Kekulé 6-membered rings as aromatic so pure-Rust descriptor
    // calculations match RDKit aromaticity even when RDKit is unavailable.
    // Guard against combinatorial DFS blowup on huge or dense synthetic graphs.
    const MAX_AROMATIC_PERCEPTION_ATOMS: usize = 2_000;
    const MAX_DFS_STEPS: usize = 50_000;
    let n = graph.atoms.len();
    if scene.atoms.len() <= MAX_AROMATIC_PERCEPTION_ATOMS && n <= MAX_AROMATIC_PERCEPTION_ATOMS {
        let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
        for (bi, b) in graph.bonds.iter().enumerate() {
            adj[b.begin].push((b.end, bi));
            adj[b.end].push((b.begin, bi));
        }
        let mut kekule_arom_atoms = vec![false; n];
        let mut kekule_arom_bonds = vec![false; graph.bonds.len()];
        let mut dfs_steps = 0usize;
        'outer: for start in 0..n {
            if !matches!(graph.atoms[start].atomic_num, 6 | 7) {
                continue;
            }
            let mut stack: Vec<(usize, Vec<usize>, Vec<usize>)> =
                vec![(start, vec![start], Vec::new())];
            while let Some((curr, path, bpath)) = stack.pop() {
                dfs_steps += 1;
                if dfs_steps > MAX_DFS_STEPS {
                    break 'outer;
                }
                if path.len() == 6 {
                    if let Some(&(_, close_bi)) = adj[curr].iter().find(|&&(nb, _)| nb == start) {
                        let mut all_bonds = bpath.clone();
                        all_bonds.push(close_bi);
                        let dbl = all_bonds
                            .iter()
                            .filter(|&&bi| graph.bonds[bi].kind == BondKind::Double)
                            .count();
                        let all_cn = path
                            .iter()
                            .all(|&u| matches!(graph.atoms[u].atomic_num, 6 | 7));
                        let all_have_dbl = path.iter().all(|&u| {
                            adj[u]
                                .iter()
                                .any(|&(_, bi)| graph.bonds[bi].kind == BondKind::Double)
                        });
                        if all_cn && dbl == 3 && all_have_dbl {
                            for &u in &path {
                                kekule_arom_atoms[u] = true;
                            }
                            for &bi in &all_bonds {
                                kekule_arom_bonds[bi] = true;
                            }
                        }
                    }
                    continue;
                }
                for &(nxt, bi) in &adj[curr] {
                    if nxt <= start || path.contains(&nxt) {
                        continue;
                    }
                    if !matches!(graph.atoms[nxt].atomic_num, 6 | 7) {
                        continue;
                    }
                    dfs_steps += 1;
                    if dfs_steps > MAX_DFS_STEPS {
                        break 'outer;
                    }
                    let mut np = path.clone();
                    np.push(nxt);
                    let mut nb = bpath.clone();
                    nb.push(bi);
                    stack.push((nxt, np, nb));
                }
            }
        }
        for (i, &flag) in kekule_arom_atoms.iter().enumerate() {
            if flag {
                graph.atoms[i].aromatic = true;
            }
        }
        for (bi, &flag) in kekule_arom_bonds.iter().enumerate() {
            if flag {
                graph.bonds[bi].aromatic = true;
            }
        }
    }

    graph
}

fn resolve_predict_molecule(
    args: &Value,
    ctx: &mut ToolContext,
    tool: &str,
) -> Result<(PredictMolecule, &'static str, Option<String>), AiError> {
    if let Some(scene) = parse_optional_scene_arg(args, tool)? {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`scene_json` contains no atoms".to_owned(),
            });
        }
        return Ok((scene_to_predict_molecule(&scene), "scene_json", None));
    }

    if let Some(smiles) = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let mol = smiles_to_molecule2d(smiles)?;
        let canonical = mol.canonical_smiles.clone();
        return Ok((
            molecule2d_to_predict_molecule(&mol),
            "smiles",
            Some(canonical),
        ));
    }

    if let Some(scene) = resolve_active_or_live_scene(ctx) {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "active canvas SceneGraph contains no atoms".to_owned(),
            });
        }
        return Ok((scene_to_predict_molecule(&scene), "active_scene", None));
    }

    Err(AiError::InvalidArgs {
        tool: tool.to_owned(),
        message: "supply `smiles`, `scene_json`, or open a structure on the active canvas"
            .to_owned(),
    })
}

fn exec_resolve_name_or_cas(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let limit = args
        .get("limit")
        .and_then(Value::as_u64)
        .unwrap_or(8)
        .clamp(1, 25) as usize;

    let query_opt = args
        .get("query")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let smiles_opt = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let scene_opt = parse_optional_scene_arg(&args, "resolve_name_or_cas")?;

    if let Some(query) = query_opt {
        let resolved = naming_resolve_name_or_cas(query).or_else(|| {
            parse_iupac_to_smiles(query).map(|smiles| chem_model::naming::NameResolution {
                canonical_name: query.split_whitespace().collect::<Vec<_>>().join(" "),
                cas: None,
                smiles,
                source: "systematic_iupac".to_owned(),
                category: None,
            })
        });
        let alternatives = search_chemicals(query, limit);
        let found = resolved.is_some();

        let (canonical_name, cas, smiles, source, category) = match resolved {
            Some(r) => (
                Some(r.canonical_name),
                r.cas,
                Some(r.smiles),
                r.source,
                r.category,
            ),
            None => (None, None, None, "not_found".to_owned(), None),
        };

        let summary = if let Some(ref cname) = canonical_name {
            let cas_part = cas
                .as_deref()
                .map(|c| format!(", CAS {c}"))
                .unwrap_or_default();
            format!(
                "Resolved `{query}` -> {cname}{cas_part} (SMILES: {}, source: {source})",
                smiles.as_deref().unwrap_or("N/A")
            )
        } else {
            format!(
                "Could not directly resolve `{query}` ({} ranked curated alternative(s) found)",
                alternatives.len()
            )
        };

        return Ok(ToolExecutionOutput {
            result: json!({
                "mode": "name_to_structure",
                "query": query,
                "found": found,
                "canonical_name": canonical_name,
                "cas": cas,
                "smiles": smiles,
                "source": source,
                "category": category,
                "alternatives": alternatives,
            }),
            mutated_scene: None,
            summary,
        });
    }

    // Structure-to-name path: explicit `scene_json`, explicit `smiles`, or active scene fallback.
    let (scene, input_smiles, mode_source) = if let Some(sc) = scene_opt {
        (sc, smiles_opt.map(ToOwned::to_owned), "scene_json")
    } else if let Some(smi) = smiles_opt {
        (SceneGraph::default(), Some(smi.to_owned()), "smiles")
    } else if let Some(sc) = resolve_active_or_live_scene(ctx) {
        (sc, None, "active_scene")
    } else {
        return Err(AiError::InvalidArgs {
            tool: "resolve_name_or_cas".to_owned(),
            message: "supply `query`, `smiles`, `scene_json`, or open a structure on the active canvas".to_owned(),
        });
    };

    if scene.atoms.is_empty() && input_smiles.is_none() {
        return Err(AiError::InvalidArgs {
            tool: "resolve_name_or_cas".to_owned(),
            message: "supplied SceneGraph contains no atoms".to_owned(),
        });
    }

    // Optionally enrich canonical SMILES and InChIKey via RDKit if loaded (pure-Rust fallback works without it).
    let (canonical_smiles_hint, inchikey_hint) = if let Some(ref smi) = input_smiles {
        if let Ok(rd) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = rd.from_smiles(smi)
        {
            (Some(mol.canonical_smiles), mol.inchikey)
        } else {
            (Some(smi.clone()), None)
        }
    } else if !scene.atoms.is_empty()
        && let Ok(rd) = chem_rdkit_bridge::bridge()
        && let Ok(mol) = rd.properties_from_molblock(&scene_to_v3000_molblock(&scene))
    {
        (Some(mol.canonical_smiles), mol.inchikey)
    } else {
        (None, None)
    };

    let named = structure_to_name(
        &scene,
        canonical_smiles_hint.as_deref(),
        inchikey_hint.as_deref(),
    );

    if let Some(name) = named {
        let lookup = naming_resolve_name_or_cas(&name);
        let alternatives = search_chemicals(&name, limit);
        let cas = lookup.as_ref().and_then(|r| r.cas.clone());
        let resolved_smiles = lookup
            .as_ref()
            .map(|r| r.smiles.clone())
            .or(canonical_smiles_hint)
            .or(input_smiles);
        let source = lookup
            .as_ref()
            .map(|r| r.source.clone())
            .unwrap_or_else(|| "structure_to_name".to_owned());
        let category = lookup.and_then(|r| r.category);

        let cas_part = cas
            .as_deref()
            .map(|c| format!(", CAS {c}"))
            .unwrap_or_default();
        let summary = format!("Named structure ({mode_source}) -> {name}{cas_part} ({source})");
        Ok(ToolExecutionOutput {
            result: json!({
                "mode": "structure_to_name",
                "input_source": mode_source,
                "found": true,
                "canonical_name": name,
                "cas": cas,
                "smiles": resolved_smiles,
                "source": source,
                "category": category,
                "alternatives": alternatives,
            }),
            mutated_scene: None,
            summary,
        })
    } else {
        Ok(ToolExecutionOutput {
            result: json!({
                "mode": "structure_to_name",
                "input_source": mode_source,
                "found": false,
                "canonical_name": Value::Null,
                "cas": Value::Null,
                "smiles": canonical_smiles_hint.or(input_smiles),
                "source": "not_found",
                "category": Value::Null,
                "alternatives": [],
            }),
            mutated_scene: None,
            summary: format!("Structure ({mode_source}) is outside offline naming coverage"),
        })
    }
}

fn shift_confidence(uncertainty_ppm: f64, is_c13: bool) -> f64 {
    let scale = if is_c13 { 15.0 } else { 1.5 };
    round3((1.0 - (uncertainty_ppm.max(0.0) / scale)).clamp(0.35, 0.98))
}

fn exec_predict_nmr_shifts(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let nucleus_raw = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("both");
    let nucleus = match nucleus_raw.to_ascii_lowercase().as_str() {
        "1h" | "h" | "h1" => "1H",
        "13c" | "c" | "c13" => "13C",
        "both" | "all" => "both",
        other => {
            return Err(AiError::InvalidArgs {
                tool: "predict_nmr_shifts".to_owned(),
                message: format!("unsupported `nucleus` `{other}` (expected \"1H\", \"13C\", or \"both\")"),
            });
        }
    };

    let (pred_mol, input_source, canonical_smiles) =
        resolve_predict_molecule(&args, ctx, "predict_nmr_shifts")?;
    let report = predict_nmr_1d(&pred_mol);

    let include_1h = nucleus == "1H" || nucleus == "both";
    let include_13c = nucleus == "13C" || nucleus == "both";

    let proton_shifts: Vec<Value> = if include_1h {
        report
            .proton_shifts
            .iter()
            .map(|s| {
                json!({
                    "atom_id": s.atom_id,
                    "nucleus": s.nucleus,
                    "shift_ppm": s.shift_ppm,
                    "uncertainty_ppm": s.uncertainty_ppm,
                    "confidence": shift_confidence(s.uncertainty_ppm, false),
                    "h_count": s.h_count,
                    "multiplicity_hint": s.multiplicity_hint,
                    "environment": s.environment,
                    "equivalent_group": s.equivalent_group,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    let grouped_proton_signals: Vec<Value> = if include_1h {
        report
            .grouped_proton_signals
            .iter()
            .map(|g| {
                json!({
                    "equivalent_group": g.equivalent_group,
                    "atom_ids": g.atom_ids,
                    "total_h": g.total_h,
                    "shift_ppm": g.shift_ppm,
                    "uncertainty_ppm": g.uncertainty_ppm,
                    "confidence": shift_confidence(g.uncertainty_ppm, false),
                    "multiplicity_hint": g.multiplicity_hint,
                    "environment": g.environment,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    let carbon_shifts: Vec<Value> = if include_13c {
        report
            .carbon_shifts
            .iter()
            .map(|s| {
                json!({
                    "atom_id": s.atom_id,
                    "nucleus": s.nucleus,
                    "shift_ppm": s.shift_ppm,
                    "uncertainty_ppm": s.uncertainty_ppm,
                    "confidence": shift_confidence(s.uncertainty_ppm, true),
                    "h_count": s.h_count,
                    "multiplicity_hint": s.multiplicity_hint,
                    "environment": s.environment,
                    "equivalent_group": s.equivalent_group,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    let mean_h_conf = if include_1h && !report.grouped_proton_signals.is_empty() {
        let sum: f64 = report
            .grouped_proton_signals
            .iter()
            .map(|g| shift_confidence(g.uncertainty_ppm, false))
            .sum();
        Some(round3(sum / report.grouped_proton_signals.len() as f64))
    } else {
        None
    };
    let mean_c_conf = if include_13c && !report.carbon_shifts.is_empty() {
        let sum: f64 = report
            .carbon_shifts
            .iter()
            .map(|s| shift_confidence(s.uncertainty_ppm, true))
            .sum();
        Some(round3(sum / report.carbon_shifts.len() as f64))
    } else {
        None
    };

    let summary = format!(
        "Predicted {nucleus} NMR shifts ({input_source}): {} grouped 1H signal(s), {} 13C site(s)",
        grouped_proton_signals.len(),
        carbon_shifts.len()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "method": "empirical_additive_increment",
            "disclaimer": "Offline empirical additive increment prediction (Pretsch/Shoolery/Grant-Paul/Lindeman-Adams) — NOT DFT quantum-chemical shift prediction.",
            "input_source": input_source,
            "canonical_smiles": canonical_smiles,
            "nucleus": nucleus,
            "proton_shifts": proton_shifts,
            "grouped_proton_signals": grouped_proton_signals,
            "carbon_shifts": carbon_shifts,
            "confidence_summary": {
                "mean_1h_confidence": mean_h_conf,
                "mean_13c_confidence": mean_c_conf,
            },
        }),
        mutated_scene: None,
        summary,
    })
}

const MAX_FLEXIBLE_MULTIPLETS: usize = 512;

fn parse_flexible_multiplets(val: &Value) -> Result<Vec<Multiplet1D>, AiError> {
    let Some(items) = val.as_array() else {
        return Err(AiError::InvalidArgs {
            tool: "auto_assign_nmr".to_owned(),
            message: "`multiplets` must be an array".to_owned(),
        });
    };
    if items.len() > MAX_FLEXIBLE_MULTIPLETS {
        return Err(AiError::InvalidArgs {
            tool: "auto_assign_nmr".to_owned(),
            message: format!(
                "`multiplets` count {} exceeds maximum allowed ({MAX_FLEXIBLE_MULTIPLETS})",
                items.len()
            ),
        });
    }
    let mut out = Vec::with_capacity(items.len());
    for (idx, item) in items.iter().enumerate() {
        let default_id = format!("M{}", idx + 1);
        if let Some(ppm) = item.as_f64().filter(|v| v.is_finite()) {
            out.push(Multiplet1D {
                id: default_id,
                k_start: 0,
                k_end: 0,
                ppm_center: ppm,
                ppm_high: ppm,
                ppm_low: ppm,
                raw_area: 1.0,
                normalized_h: None,
                lines_hz: Vec::new(),
                multiplicity: String::new(),
                j_hz: Vec::new(),
            });
        } else if item.is_object() {
            let ppm = item
                .get("ppm_center")
                .or_else(|| item.get("ppm"))
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "auto_assign_nmr".to_owned(),
                    message: format!("multiplet[{idx}] missing finite numeric `ppm` or `ppm_center`"),
                })?;
            let id = item
                .get("id")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .unwrap_or(default_id);
            let multiplicity = item
                .get("multiplicity")
                .and_then(Value::as_str)
                .unwrap_or("")
                .to_owned();
            let normalized_h = item
                .get("normalized_h")
                .or_else(|| item.get("integral"))
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite() && *v > 0.0);
            let is_neg = item
                .get("polarity")
                .and_then(Value::as_str)
                .is_some_and(|p| p.eq_ignore_ascii_case("negative") || p.eq_ignore_ascii_case("inverted"));
            let raw_area = item
                .get("raw_area")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .unwrap_or_else(|| {
                    let mag = normalized_h.unwrap_or(1.0);
                    if is_neg { -mag } else { mag }
                });
            let (ppm_high, ppm_low) = if let Some(arr) =
                item.get("ppm_range").and_then(Value::as_array)
                && arr.len() == 2
                && let (Some(a), Some(b)) = (arr[0].as_f64(), arr[1].as_f64())
                && a.is_finite()
                && b.is_finite()
            {
                (a.max(b), a.min(b))
            } else {
                let hi = item
                    .get("ppm_high")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .unwrap_or(ppm);
                let lo = item
                    .get("ppm_low")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .unwrap_or(ppm);
                (hi.max(lo), hi.min(lo))
            };
            let j_hz = item
                .get("j_hz")
                .and_then(Value::as_array)
                .map(|arr| {
                    arr.iter()
                        .filter_map(Value::as_f64)
                        .filter(|v| v.is_finite())
                        .collect::<Vec<f64>>()
                })
                .unwrap_or_default();
            out.push(Multiplet1D {
                id,
                k_start: 0,
                k_end: 0,
                ppm_center: ppm,
                ppm_high,
                ppm_low,
                raw_area,
                normalized_h,
                lines_hz: Vec::new(),
                multiplicity,
                j_hz,
            });
        } else {
            return Err(AiError::InvalidArgs {
                tool: "auto_assign_nmr".to_owned(),
                message: format!(
                    "multiplet[{idx}] must be a numeric ppm value or multiplet object"
                ),
            });
        }
    }
    Ok(out)
}

fn nmr_peaks_to_multiplets(peaks: &[NmrPeak]) -> Vec<Multiplet1D> {
    peaks
        .iter()
        .enumerate()
        .map(|(idx, p)| {
            let (ppm_high, ppm_low) = match p.ppm_range {
                Some([a, b]) => (a.max(b), a.min(b)),
                None => (p.ppm, p.ppm),
            };
            let is_neg = p.polarity.eq_ignore_ascii_case("negative");
            let mag = p.integral.unwrap_or_else(|| p.rel_intensity.abs().max(0.01));
            Multiplet1D {
                id: format!("M{}", idx + 1),
                k_start: 0,
                k_end: 0,
                ppm_center: p.ppm,
                ppm_high,
                ppm_low,
                raw_area: if is_neg { -mag } else { mag },
                normalized_h: p.integral,
                lines_hz: Vec::new(),
                multiplicity: p.multiplicity.clone().unwrap_or_default(),
                j_hz: p.j_hz.clone().unwrap_or_default(),
            }
        })
        .collect()
}

fn exec_auto_assign_nmr(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let (pred_mol, structure_source, canonical_smiles) =
        resolve_predict_molecule(&args, ctx, "auto_assign_nmr")?;

    let (exp_multiplets, exp_source, inferred_nucleus, inferred_dept) =
        if let Some(m_val) = args.get("multiplets").filter(|v| !v.is_null()) {
            let parsed = parse_flexible_multiplets(m_val)?;
            (parsed, "supplied_multiplets", None, None)
        } else if let Some(bpath) = args
            .get("bruker_path")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("live"))
        {
            let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
            let mut pipe = nmr_pipeline
                .lock()
                .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
            let proc = process_bruker_1d_with_pipeline(&resolved, 80, &mut pipe)
                .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved]))?;
            let src_peaks = if !proc.multiplets.is_empty() {
                &proc.multiplets
            } else {
                &proc.peaks
            };
            (
                nmr_peaks_to_multiplets(src_peaks),
                "bruker_path",
                Some(proc.nucleus),
                Some(proc.is_dept_or_phase_edited),
            )
        } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
            let proc = process_live_nmr_snapshot(&snap, 80)?;
            let src_peaks = if !proc.multiplets.is_empty() {
                &proc.multiplets
            } else {
                &proc.peaks
            };
            (
                nmr_peaks_to_multiplets(src_peaks),
                "live_nmr_snapshot",
                Some(proc.nucleus),
                Some(proc.is_dept_or_phase_edited),
            )
        } else {
            return Err(AiError::InvalidArgs {
                tool: "auto_assign_nmr".to_owned(),
                message: "supply `multiplets`, `bruker_path`, or connect to a live NMR spectrum"
                    .to_owned(),
            });
        };

    if exp_multiplets.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "auto_assign_nmr".to_owned(),
            message: "no experimental multiplets available for auto-assignment".to_owned(),
        });
    }

    let raw_nuc = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned)
        .or(inferred_nucleus)
        .unwrap_or_else(|| "1H".to_owned());
    let nucleus = match raw_nuc
        .trim()
        .trim_matches(['<', '>'])
        .to_ascii_lowercase()
        .as_str()
    {
        "1h" | "h" | "h1" => "1H",
        "13c" | "c" | "c13" => "13C",
        other => {
            return Err(AiError::InvalidArgs {
                tool: "auto_assign_nmr".to_owned(),
                message: format!("unsupported `nucleus` `{other}` (expected \"1H\" or \"13C\")"),
            });
        }
    };
    let is_dept135 = args
        .get("is_dept135")
        .and_then(Value::as_bool)
        .or(inferred_dept)
        .unwrap_or(false);

    let prediction = predict_nmr_1d(&pred_mol);
    let mut suggestions =
        auto_assign_multiplets(&prediction, &exp_multiplets, nucleus, is_dept135);

    // Rank best-confidence matches first (tie-broken by smallest |delta_ppm|, then index).
    suggestions.sort_by(|a, b| {
        b.confidence
            .total_cmp(&a.confidence)
            .then_with(|| a.delta_ppm.abs().total_cmp(&b.delta_ppm.abs()))
            .then_with(|| a.multiplet_index.cmp(&b.multiplet_index))
    });

    let matched_multiplet_indices: std::collections::BTreeSet<usize> =
        suggestions.iter().map(|s| s.multiplet_index).collect();
    let matched_atom_ids: std::collections::BTreeSet<u64> = suggestions
        .iter()
        .flat_map(|s| s.atom_ids.iter().copied())
        .collect();

    let mut unmatched_warnings: Vec<String> = Vec::new();
    let mut unmatched_multiplet_indices: Vec<usize> = Vec::new();
    for (idx, m) in exp_multiplets.iter().enumerate() {
        if !matched_multiplet_indices.contains(&idx) {
            unmatched_multiplet_indices.push(idx);
            unmatched_warnings.push(format!(
                "Experimental multiplet {} at {:.2} ppm could not be matched to any predicted {nucleus} signal",
                m.id, m.ppm_center
            ));
        }
    }

    let mut unmatched_atom_ids: Vec<u64> = Vec::new();
    let predicted_signal_count: usize;
    if nucleus == "13C" {
        let mut seen_groups = std::collections::BTreeSet::new();
        let mut count = 0usize;
        for c in &prediction.carbon_shifts {
            if is_dept135 && c.h_count == 0 {
                continue;
            }
            if c.equivalent_group != 0 && !seen_groups.insert(c.equivalent_group) {
                continue;
            }
            count += 1;
            if !matched_atom_ids.contains(&c.atom_id) {
                unmatched_atom_ids.push(c.atom_id);
                unmatched_warnings.push(format!(
                    "Predicted 13C signal at {:.1} ppm ({}, atom {}) has no matched experimental peak",
                    c.shift_ppm, c.environment, c.atom_id
                ));
            }
        }
        predicted_signal_count = count;
    } else {
        predicted_signal_count = prediction.grouped_proton_signals.len();
        for g in &prediction.grouped_proton_signals {
            if !g.atom_ids.iter().any(|id| matched_atom_ids.contains(id)) {
                unmatched_atom_ids.extend(g.atom_ids.iter().copied());
                unmatched_warnings.push(format!(
                    "Predicted 1H signal at {:.2} ppm ({}H, {}, atoms {:?}) has no matched experimental multiplet",
                    g.shift_ppm, g.total_h, g.environment, g.atom_ids
                ));
            }
        }
    }

    let assignments: Vec<Value> = suggestions
        .iter()
        .enumerate()
        .map(|(rank_idx, s)| {
            let mult_id = exp_multiplets
                .get(s.multiplet_index)
                .map(|m| m.id.as_str())
                .unwrap_or("?");
            json!({
                "rank": rank_idx + 1,
                "multiplet_index": s.multiplet_index,
                "multiplet_id": mult_id,
                "atom_ids": s.atom_ids,
                "predicted_ppm": s.predicted_ppm,
                "experimental_ppm": round3(s.multiplet_center_ppm),
                "delta_ppm": s.delta_ppm,
                "confidence": s.confidence,
                "score": s.confidence,
                "rationale": s.rationale,
            })
        })
        .collect();

    let summary = format!(
        "Auto-assigned {}/{} experimental {nucleus} multiplet(s) ({} predicted signal(s), {} unmatched warning(s))",
        assignments.len(),
        exp_multiplets.len(),
        predicted_signal_count,
        unmatched_warnings.len()
    );

    let multiplet_qc = nmr_dsp::audit_multiplet_qc(
        &[],
        0.0,
        0.0,
        0.0,
        &exp_multiplets,
        is_dept135,
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "method": "hungarian_optimal_matching",
            "structure_source": structure_source,
            "experimental_source": exp_source,
            "canonical_smiles": canonical_smiles,
            "nucleus": nucleus,
            "is_dept135": is_dept135,
            "matched_count": assignments.len(),
            "experimental_multiplet_count": exp_multiplets.len(),
            "predicted_signal_count": predicted_signal_count,
            "assignments": assignments,
            "unmatched_multiplet_indices": unmatched_multiplet_indices,
            "unmatched_atom_ids": unmatched_atom_ids,
            "unmatched_warnings": unmatched_warnings,
            "multiplet_qc": multiplet_qc,
        }),
        mutated_scene: None,
        summary,
    })
}

fn parse_isotope_adduct(raw: &str) -> Result<IsotopeAdduct, AiError> {
    let cleaned = raw
        .trim()
        .trim_matches(['[', ']'])
        .trim_end_matches(['+', '-'])
        .to_ascii_lowercase()
        .replace(' ', "");
    match raw.trim().to_ascii_lowercase().replace(' ', "").as_str() {
        "m+h" | "[m+h]+" | "m_plus_h" => Ok(IsotopeAdduct::MPlusH),
        "m+na" | "[m+na]+" | "m_plus_na" => Ok(IsotopeAdduct::MPlusNa),
        "m+k" | "[m+k]+" | "m_plus_k" => Ok(IsotopeAdduct::MPlusK),
        "m-h" | "[m-h]-" | "m_minus_h" => Ok(IsotopeAdduct::MMinusH),
        "m+cl" | "[m+cl]-" | "m_plus_cl" => Ok(IsotopeAdduct::MPlusCl),
        "m+2h" | "[m+2h]2+" | "m_plus_2h" => Ok(IsotopeAdduct::MPlus2H),
        "m" | "neutral" => Ok(IsotopeAdduct::Neutral),
        _ => match cleaned.as_str() {
            "m+h" => Ok(IsotopeAdduct::MPlusH),
            "m+na" => Ok(IsotopeAdduct::MPlusNa),
            "m+k" => Ok(IsotopeAdduct::MPlusK),
            "m-h" => Ok(IsotopeAdduct::MMinusH),
            "m+cl" => Ok(IsotopeAdduct::MPlusCl),
            _ => Err(AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: format!(
                    "unsupported `adduct` `{raw}` (expected M+H, M+Na, M-H, M+Cl, M+K, M+2H, or Neutral)"
                ),
            }),
        },
    }
}

fn exec_compute_medchem_descriptors(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let adduct_str = args
        .get("adduct")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("M+H");
    let adduct = parse_isotope_adduct(adduct_str)?;

    let resolution = match args.get("resolution").filter(|v| !v.is_null()) {
        None => 10_000.0,
        Some(v) => v
            .as_f64()
            .filter(|r| r.is_finite() && *r > 0.0)
            .map(|r| r.clamp(100.0, 1_000_000.0))
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: "`resolution` must be a positive finite number".to_owned(),
            })?,
    };

    let (descriptors, composition, input_source, canonical_smiles): (
        chem_rdkit_bridge::descriptors::PhyschemDescriptors,
        Composition,
        &'static str,
        Option<String>,
    ) = if let Some(scene) = parse_optional_scene_arg(&args, "compute_medchem_descriptors")? {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: "`scene_json` contains no atoms".to_owned(),
            });
        }
        if let Ok(rd) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = rd.properties_from_molblock(&scene_to_v3000_molblock(&scene))
        {
            let desc = compute_descriptors(&mol);
            let comp = mol.composition();
            (desc, comp, "scene_json", Some(mol.canonical_smiles))
        } else {
            let graph = scene_to_descriptor_graph(&scene);
            let desc = compute_descriptors_from_graph(&graph);
            let comp = graph.composition();
            (desc, comp, "scene_json", None)
        }
    } else if let Some(smiles) = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let mol = smiles_to_molecule2d(smiles)?;
        let desc = compute_descriptors(&mol);
        let comp = mol.composition();
        (desc, comp, "smiles", Some(mol.canonical_smiles))
    } else if let Some(scene) = resolve_active_or_live_scene(ctx) {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: "active canvas SceneGraph contains no atoms".to_owned(),
            });
        }
        if let Ok(rd) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = rd.properties_from_molblock(&scene_to_v3000_molblock(&scene))
        {
            let desc = compute_descriptors(&mol);
            let comp = mol.composition();
            (desc, comp, "active_scene", Some(mol.canonical_smiles))
        } else {
            let graph = scene_to_descriptor_graph(&scene);
            let desc = compute_descriptors_from_graph(&graph);
            let comp = graph.composition();
            (desc, comp, "active_scene", None)
        }
    } else {
        return Err(AiError::InvalidArgs {
            tool: "compute_medchem_descriptors".to_owned(),
            message: "supply `smiles`, `scene_json`, or open a structure on the active canvas"
                .to_owned(),
        });
    };

    let formula = composition.hill_formula();
    let isotope_pattern = simulate_isotope_pattern(&composition, adduct, resolution);

    let summary = format!(
        "MedChem descriptors for {formula} ({input_source}): MW {:.2}, cLogP {:.2}, TPSA {:.1} Å², QED {:.3}, Lipinski {}, Veber {}, {} alert(s); {} m/z {:.4}",
        descriptors.molecular_weight,
        descriptors.clogp,
        descriptors.tpsa,
        descriptors.qed,
        if descriptors.lipinski_pass { "pass" } else { "fail" },
        if descriptors.veber_pass { "pass" } else { "fail" },
        descriptors.structural_alerts.len(),
        isotope_pattern.adduct,
        isotope_pattern.monoisotopic_mz
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "input_source": input_source,
            "formula": formula,
            "canonical_smiles": canonical_smiles,
            "molecular_weight": round4(descriptors.molecular_weight),
            "exact_mass": round4(descriptors.exact_mass),
            "clogp": round3(descriptors.clogp),
            "tpsa": round3(descriptors.tpsa),
            "hbd": descriptors.hbd,
            "hba": descriptors.hba,
            "rotatable_bonds": descriptors.rotatable_bonds,
            "heavy_atom_count": descriptors.heavy_atom_count,
            "ring_count": descriptors.ring_count,
            "aromatic_ring_count": descriptors.aromatic_ring_count,
            "fsp3": round3(descriptors.fsp3),
            "molar_refractivity": round3(descriptors.molar_refractivity),
            "lipinski_violations": descriptors.lipinski_violations,
            "lipinski_pass": descriptors.lipinski_pass,
            "veber_pass": descriptors.veber_pass,
            "qed": round3(descriptors.qed),
            "pka_estimates": descriptors.pka_estimates,
            "structural_alerts": descriptors.structural_alerts,
            "resolution": resolution,
            "isotope_pattern": isotope_pattern,
        }),
        mutated_scene: None,
        summary,
    })
}

const MAX_FLEXIBLE_STOICH_ROWS: usize = 256;

fn parse_flexible_stoich_rows(val: &Value) -> Result<Vec<StoichRowInput>, AiError> {
    let Some(items) = val.as_array() else {
        return Err(AiError::InvalidArgs {
            tool: "calculate_stoichiometry".to_owned(),
            message: "`rows` must be an array of stoichiometry row objects".to_owned(),
        });
    };
    if items.len() > MAX_FLEXIBLE_STOICH_ROWS {
        return Err(AiError::InvalidArgs {
            tool: "calculate_stoichiometry".to_owned(),
            message: format!(
                "`rows` count {} exceeds maximum allowed ({MAX_FLEXIBLE_STOICH_ROWS})",
                items.len()
            ),
        });
    }
    let mut rows = Vec::with_capacity(items.len());
    for (idx, item) in items.iter().enumerate() {
        let Some(obj) = item.as_object() else {
            return Err(AiError::InvalidArgs {
                tool: "calculate_stoichiometry".to_owned(),
                message: format!("rows[{idx}] must be an object"),
            });
        };
        let role = match obj
            .get("role")
            .and_then(Value::as_str)
            .map(str::trim)
            .unwrap_or("reactant")
            .to_ascii_lowercase()
            .as_str()
        {
            "reactant" => StoichRole::Reactant,
            "reagent" | "catalyst" | "base" | "solvent" => StoichRole::Reagent,
            "product" => StoichRole::Product,
            other => {
                return Err(AiError::InvalidArgs {
                    tool: "calculate_stoichiometry".to_owned(),
                    message: format!(
                        "rows[{idx}] invalid `role` `{other}` (expected reactant, reagent, catalyst, base, solvent, or product)"
                    ),
                });
            }
        };
        let component_id = obj
            .get("component_id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| format!("{}_{}", role.as_str().to_ascii_lowercase(), idx + 1));
        let mut formula = obj
            .get("formula")
            .and_then(Value::as_str)
            .map(str::trim)
            .unwrap_or("")
            .to_owned();
        let mut mw = obj
            .get("mw")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v >= 0.0)
            .unwrap_or(0.0);

        // If `mw` was omitted or zero and a `smiles` is provided on the row, compute exact average MW
        // (using RDKit when available, with automatic pure-Rust fallback).
        if mw <= 0.0
            && let Some(smi) = obj
                .get("smiles")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
        {
            if let Ok(mol) = smiles_to_molecule2d(smi) {
                if let Ok(props) = mol.properties() {
                    if props.average_mw.is_finite() && props.average_mw > 0.0 {
                        mw = round4(props.average_mw);
                    }
                    if formula.is_empty() && !props.hill_formula.is_empty() {
                        formula = props.hill_formula;
                    }
                } else if formula.is_empty() {
                    let hill = mol.composition().hill_formula();
                    if !hill.is_empty() {
                        formula = hill;
                    }
                }
            }
            if mw <= 0.0
                && let Ok(fallback_mw) = average_mw_from_smiles(smi)
                && fallback_mw.is_finite()
                && fallback_mw > 0.0
            {
                mw = round4(fallback_mw);
            }
        }

        let name = obj
            .get("name")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| {
                if !formula.is_empty() {
                    formula.clone()
                } else {
                    component_id.clone()
                }
            });
        let equivalents = obj
            .get("equivalents")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v >= 0.0)
            .unwrap_or(1.0);
        let density_g_ml = obj
            .get("density_g_ml")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0);
        let molarity_m = obj
            .get("molarity_m")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0);
        let purity_pct = obj
            .get("purity_pct")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(100.0);
        let is_limiting = obj
            .get("is_limiting")
            .and_then(Value::as_bool)
            .unwrap_or(false);

        rows.push(StoichRowInput {
            component_id,
            name,
            role,
            formula,
            mw,
            equivalents,
            density_g_ml,
            molarity_m,
            purity_pct,
            is_limiting,
        });
    }
    Ok(rows)
}

fn exec_calculate_stoichiometry(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let scale_mmol = match args.get("scale_mmol").filter(|v| !v.is_null()) {
        None => 1.0,
        Some(v) => v
            .as_f64()
            .filter(|s| s.is_finite() && *s >= 0.0)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "calculate_stoichiometry".to_owned(),
                message: "`scale_mmol` must be a non-negative finite number".to_owned(),
            })?,
    };
    let isolated_mg = match args.get("isolated_mg").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(
            v.as_f64()
                .filter(|m| m.is_finite() && *m >= 0.0)
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "calculate_stoichiometry".to_owned(),
                    message: "`isolated_mg` must be a non-negative finite number".to_owned(),
                })?,
        ),
    };

    let (rows, input_source, arrow_conditions) =
        if let Some(rows_val) = args.get("rows").filter(|v| !v.is_null()) {
            let parsed = parse_flexible_stoich_rows(rows_val)?;
            (parsed, "rows", Vec::new())
        } else if let Some(scene) = parse_optional_scene_arg(&args, "calculate_stoichiometry")? {
            let extracted = extract_reaction_components(&scene);
            let conds = extract_arrow_conditions(&scene);
            (extracted, "scene_json", conds)
        } else if let Some(scene) = resolve_active_or_live_scene(ctx) {
            let extracted = extract_reaction_components(&scene);
            let conds = extract_arrow_conditions(&scene);
            (extracted, "active_scene", conds)
        } else {
            return Err(AiError::InvalidArgs {
                tool: "calculate_stoichiometry".to_owned(),
                message: "supply `rows`, `scene_json`, or open a reaction scheme on the active canvas"
                    .to_owned(),
            });
        };

    if rows.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "calculate_stoichiometry".to_owned(),
            message: "no reaction components or stoichiometry rows found".to_owned(),
        });
    }

    let design_meta = extract_design_join_metadata(&args);
    let table = compute_stoichiometry(&rows, scale_mmol, isolated_mg);
    let yield_note = table
        .rows
        .iter()
        .find_map(|r| r.yield_pct.map(|y| format!(", isolated yield {y:.1}%")))
        .unwrap_or_default();
    let summary = format!(
        "Computed stoichiometry ({input_source}, scale {:.3} mmol, limiting `{}`): {} component(s){yield_note}",
        table.scale_mmol,
        table.limiting_id,
        table.rows.len()
    );

    let mut result = serde_json::to_value(&table)?;
    if let Some(obj) = result.as_object_mut() {
        obj.insert("input_source".to_owned(), json!(input_source));
        obj.insert("arrow_conditions".to_owned(), json!(arrow_conditions));
        for (k, v) in design_meta {
            obj.insert(k.to_owned(), Value::String(v));
        }
    }

    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

// ============================================================================
// v0.5–v1.0 Deterministic Offline Chemistry & NMR Engines (Tools 17–23)
// ============================================================================

const MAX_CASE_CANDIDATES: usize = 64;
const MAX_CASE_NOE_DISTANCES: usize = 256;
const MAX_CASE_OBSERVATIONS: usize = 512;
const MAX_DECONV_ARRAY_POINTS: usize = 262_144;
const MAX_QNMR_SIGNALS: usize = 128;
const MAX_SI_COMPOUNDS: usize = 128;
const MAX_SI_AUTHORS: usize = 100;
const MAX_SI_PEAKS_PER_SPECTRUM: usize = 256;

fn experiment_2d_label(kind: Experiment2DType) -> &'static str {
    match kind {
        Experiment2DType::COSY => "COSY",
        Experiment2DType::HSQC => "HSQC",
        Experiment2DType::MultiplicityEditedHSQC => "MultiplicityEditedHSQC",
        Experiment2DType::HMBC => "HMBC",
        Experiment2DType::NOESY => "NOESY",
        Experiment2DType::ROESY => "ROESY",
        Experiment2DType::TOCSY => "TOCSY",
        Experiment2DType::DOSY => "DOSY",
        Experiment2DType::Pseudo2D => "Pseudo2D",
        Experiment2DType::Unknown2D => "Unknown2D",
    }
}

/// Robust `1.4826 * MAD` background noise estimate over evenly strided finite samples of a 2D matrix.
fn matrix_background_sigma(data: &[f64]) -> f64 {
    if data.is_empty() {
        return 0.0;
    }
    let step = (data.len() / 16_384).max(1);
    let mut sample: Vec<f64> = data
        .iter()
        .step_by(step)
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    if sample.is_empty() {
        return 0.0;
    }
    sample.sort_by(f64::total_cmp);
    let median = sample[sample.len() / 2];
    let mut devs: Vec<f64> = sample.iter().map(|v| (v - median).abs()).collect();
    devs.sort_by(f64::total_cmp);
    1.4826 * devs[devs.len() / 2]
}

fn axis_bounds_summary(nucleus: &str, axis: &[f64]) -> Value {
    let min_ppm = axis.iter().copied().fold(f64::INFINITY, f64::min);
    let max_ppm = axis.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    json!({
        "nucleus": nucleus,
        "points": axis.len(),
        "min_ppm": if min_ppm.is_finite() { round3(min_ppm) } else { 0.0 },
        "max_ppm": if max_ppm.is_finite() { round3(max_ppm) } else { 0.0 },
    })
}

fn exec_process_2d_nmr(
    args: Value,
    ctx: &mut ToolContext,
    pipeline_2d: &Arc<Mutex<Pipeline2D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let raw_path = args
        .get("path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "process_2d_nmr".to_owned(),
            message: "`path` is required and must be non-empty".to_owned(),
        })?;
    let resolved = resolve_workspace_path(ctx, Path::new(raw_path), true)?;

    let format_hint = args
        .get("format")
        .and_then(Value::as_str)
        .map(str::trim)
        .unwrap_or("auto")
        .to_ascii_lowercase();
    let prefer_processed = args
        .get("prefer_processed")
        .and_then(Value::as_bool)
        .unwrap_or(true);
    let explicit_magnitude = args.get("magnitude_mode").and_then(Value::as_bool);
    let explicit_include_neg = args.get("include_negative").and_then(Value::as_bool);
    let min_snr = args
        .get("min_snr")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v >= 1.0)
        .unwrap_or(5.0);
    let exclude_diagonal_ppm = match args.get("exclude_diagonal_ppm").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => {
            let w = v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "process_2d_nmr".to_owned(),
                    message: "`exclude_diagonal_ppm` must be a finite non-negative number"
                        .to_owned(),
                })?;
            Some(w)
        }
    };
    let max_peaks = args
        .get("max_peaks")
        .and_then(Value::as_u64)
        .unwrap_or(50)
        .clamp(1, 500) as usize;
    let f2_zf_size = args
        .get("f2_zf_size")
        .and_then(Value::as_u64)
        .map(|v| (v as usize).clamp(2, 8192));
    let f1_zf_size = args
        .get("f1_zf_size")
        .and_then(Value::as_u64)
        .map(|v| (v as usize).clamp(2, 4096));

    let vendor_format = match format_hint.as_str() {
        "bruker_2d" => "bruker_2d",
        "varian_2d" => "varian_2d",
        "nmrpipe_2d" => "nmrpipe_2d",
        "auto" => {
            if resolved.is_file() {
                "nmrpipe_2d"
            } else if resolved.is_dir() && is_2d_experiment_dir(&resolved) {
                "bruker_2d"
            } else if resolved.is_dir()
                && find_file_case_insensitive(&resolved, "procpar").is_some()
                && find_file_case_insensitive(&resolved, "fid").is_some()
            {
                "varian_2d"
            } else {
                return Err(AiError::Nmr(format!(
                    "could not detect 2D NMR dataset format at `{}` (expected Bruker 2D acqus+acqu2s+ser/2rr, Varian 2D procpar+fid, or NMRPipe 2D file)",
                    redact_path_for_privacy(&resolved, ctx)
                )));
            }
        }
        other => {
            return Err(AiError::InvalidArgs {
                tool: "process_2d_nmr".to_owned(),
                message: format!(
                    "unsupported `format` `{other}` (expected auto, bruker_2d, varian_2d, or nmrpipe_2d)"
                ),
            });
        }
    };

    struct Loaded2D {
        processing_source: &'static str,
        experiment_type: &'static str,
        is_phase_edited: bool,
        rows_f1: usize,
        cols_f2: usize,
        f2_ppm_axis: Vec<f64>,
        f1_ppm_axis: Vec<f64>,
        f2_nucleus: String,
        f1_nucleus: String,
        data: Vec<f64>,
        raw_noise_sigma: f64,
        warnings: Vec<String>,
    }

    let loaded: Loaded2D = match vendor_format {
        "bruker_2d" => {
            let b2d = Bruker2D::read(&resolved).map_err(|e| {
                let inner = redact_error_message_for_privacy(&e.to_string(), ctx, &[&resolved]);
                AiError::Nmr(format!(
                    "failed to read Bruker 2D dataset at `{}`: {inner}",
                    redact_path_for_privacy(&resolved, ctx)
                ))
            })?;
            let exp_label = experiment_2d_label(b2d.experiment_type);
            let mut warnings: Vec<String> = b2d
                .warnings
                .iter()
                .map(|w| redact_error_message_for_privacy(w, ctx, &[&resolved]))
                .collect();

            if prefer_processed && let Some(mat) = b2d.processed {
                let sigma = matrix_background_sigma(&mat.data);
                Loaded2D {
                    processing_source: "processed_2rr",
                    experiment_type: exp_label,
                    is_phase_edited: mat.is_phase_edited,
                    rows_f1: mat.rows_f1,
                    cols_f2: mat.cols_f2,
                    f2_ppm_axis: mat.f2_ppm_axis,
                    f1_ppm_axis: mat.f1_ppm_axis,
                    f2_nucleus: mat.f2_nucleus,
                    f1_nucleus: mat.f1_nucleus,
                    data: mat.data,
                    raw_noise_sigma: sigma,
                    warnings,
                }
            } else if let Some(ser) = b2d.ser.as_ref() {
                let scale = b2d.ser_scale();
                let scaled_data = ser.data.iter().map(|c| *c * scale).collect();
                let quad_f1 = match b2d.fn_mode {
                    FnMode2D::TPPI => QuadMode2D::Tppi,
                    FnMode2D::States => QuadMode2D::States,
                    FnMode2D::StatesTppi => QuadMode2D::StatesTppi,
                    FnMode2D::EchoAntiecho => QuadMode2D::EchoAntiecho,
                    FnMode2D::QF | FnMode2D::QSEQ | FnMode2D::Undefined => QuadMode2D::MagnitudeQF,
                };
                let (grpdly, _) = resolve_group_delay(&b2d.acqus);
                let default_mag = quad_f1 == QuadMode2D::MagnitudeQF
                    || (matches!(
                        b2d.experiment_type,
                        Experiment2DType::COSY | Experiment2DType::HMBC
                    ) && b2d.procs.is_none());
                let magnitude_mode = explicit_magnitude.unwrap_or(default_mag);
                let (f2_ph0, f2_ph1) = match b2d.procs.as_ref() {
                    Some(p) => (p.phc0, p.phc1),
                    None if grpdly > 0.0 => (-180.0 * grpdly, 0.0),
                    None => (0.0, 0.0),
                };
                let (f1_ph0, f1_ph1) = match b2d.proc2s.as_ref() {
                    Some(p) => (p.phc0, p.phc1),
                    None => (0.0, 0.0),
                };
                let pulprog = if b2d.acqus.pulprog.is_empty() {
                    b2d.acqu2s.pulprog.clone()
                } else {
                    b2d.acqus.pulprog.clone()
                };
                let raw = RawMatrix2D {
                    rows: ser.rows_f1,
                    cols: ser.cols_f2,
                    data: scaled_data,
                    quad_f1,
                    f2: AxisParams2D::new(b2d.acqus.sw_hz, b2d.acqus.bf1, b2d.acqus.o1p),
                    f1: AxisParams2D::new(
                        b2d.acqu2s.sw_hz,
                        b2d.acqu2s.bf1,
                        b2d.acqu2s.o1 / b2d.acqu2s.bf1,
                    ),
                    pulprog,
                };
                let recipe = DspRecipe2D {
                    f2_apod: Apodization2D::Qsine { shift_deg: 90.0 },
                    f1_apod: Apodization2D::Qsine { shift_deg: 90.0 },
                    f2_zf_size,
                    f1_zf_size,
                    f2_ph0_deg: f2_ph0,
                    f2_ph1_deg: f2_ph1,
                    f1_ph0_deg: f1_ph0,
                    f1_ph1_deg: f1_ph1,
                    magnitude_mode,
                    group_delay_f2: grpdly,
                    ..DspRecipe2D::default()
                };
                let mut pipe = pipeline_2d
                    .lock()
                    .map_err(|_| AiError::Nmr("2D NMR DSP pipeline lock poisoned".to_owned()))?;
                let proc = pipe
                    .process(&raw, &recipe)
                    .map_err(|e| AiError::Nmr(format!("Pipeline2D processing failed: {e}")))?;
                Loaded2D {
                    processing_source: "pipeline2d_fft",
                    experiment_type: exp_label,
                    is_phase_edited: proc.is_phase_edited,
                    rows_f1: proc.rows_f1,
                    cols_f2: proc.cols_f2,
                    f2_ppm_axis: proc.f2_ppm_axis.clone(),
                    f1_ppm_axis: proc.f1_ppm_axis.clone(),
                    f2_nucleus: b2d.acqus.nuc1.clone(),
                    f1_nucleus: b2d.acqu2s.nuc1.clone(),
                    data: proc.real.clone(),
                    raw_noise_sigma: proc.noise_sigma,
                    warnings,
                }
            } else if let Some(mat) = b2d.processed {
                warnings.push(
                    "raw `ser` file not present; fell back to processed `pdata/<n>/2rr` matrix"
                        .to_owned(),
                );
                let sigma = matrix_background_sigma(&mat.data);
                Loaded2D {
                    processing_source: "processed_2rr",
                    experiment_type: exp_label,
                    is_phase_edited: mat.is_phase_edited,
                    rows_f1: mat.rows_f1,
                    cols_f2: mat.cols_f2,
                    f2_ppm_axis: mat.f2_ppm_axis,
                    f1_ppm_axis: mat.f1_ppm_axis,
                    f2_nucleus: mat.f2_nucleus,
                    f1_nucleus: mat.f1_nucleus,
                    data: mat.data,
                    raw_noise_sigma: sigma,
                    warnings,
                }
            } else {
                return Err(AiError::Nmr(
                    "Bruker 2D folder contained neither raw `ser` nor processed `2rr`".to_owned(),
                ));
            }
        }
        "varian_2d" => {
            let v2d = Varian2D::read(&resolved).map_err(|e| {
                let inner = redact_error_message_for_privacy(&e.to_string(), ctx, &[&resolved]);
                AiError::Nmr(format!(
                    "failed to read Varian 2D dataset at `{}`: {inner}",
                    redact_path_for_privacy(&resolved, ctx)
                ))
            })?;
            let exp_type =
                classify_experiment_2d(&v2d.params.seqfil, &v2d.f2.nucleus, &v2d.f1.nucleus);
            let exp_label = experiment_2d_label(exp_type);
            let mut warnings = Vec::new();
            if v2d.is_partial() {
                warnings.push(format!(
                    "partial Varian 2D acquisition ({}/{} rows acquired)",
                    v2d.acquired_rows, v2d.rows_f1
                ));
            }

            let (raw, default_mag) = match v2d.quadrature {
                VarianQuadrature::States | VarianQuadrature::EchoAntiecho => {
                    let states = v2d.to_states().map_err(|e| {
                        AiError::Nmr(format!("Varian 2D hypercomplex recombination failed: {e}"))
                    })?;
                    (
                        RawMatrix2D {
                            rows: states.rows_f1,
                            cols: states.cols_f2,
                            data: states.data,
                            quad_f1: QuadMode2D::States,
                            f2: AxisParams2D::new(
                                states.f2.sw_hz,
                                states.f2.ref_mhz,
                                states.f2.carrier_ppm(),
                            ),
                            f1: AxisParams2D::new(
                                states.f1.sw_hz,
                                states.f1.ref_mhz,
                                states.f1.carrier_ppm(),
                            ),
                            pulprog: v2d.params.seqfil.clone(),
                        },
                        false,
                    )
                }
                VarianQuadrature::Tppi => (
                    RawMatrix2D {
                        rows: v2d.rows_f1,
                        cols: v2d.cols_f2,
                        data: v2d.bruker_sign_data(),
                        quad_f1: QuadMode2D::Tppi,
                        f2: AxisParams2D::new(
                            v2d.f2.sw_hz,
                            v2d.f2.ref_mhz,
                            v2d.f2.carrier_ppm(),
                        ),
                        f1: AxisParams2D::new(
                            v2d.f1.sw_hz,
                            v2d.f1.ref_mhz,
                            v2d.f1.carrier_ppm(),
                        ),
                        pulprog: v2d.params.seqfil.clone(),
                    },
                    false,
                ),
                VarianQuadrature::SinglePhase | VarianQuadrature::Other => {
                    // Pass unconjugated `v2d.data` and reverse F2 via `f2.reversed = true` so
                    // complex F1 `t1` modulation is not inverted by time-domain conjugation
                    // (matching `v05_commands.rs`).
                    let mut f2_axis = AxisParams2D::new(
                        v2d.f2.sw_hz,
                        v2d.f2.ref_mhz,
                        v2d.f2.carrier_ppm(),
                    );
                    f2_axis.reversed = true;
                    (
                        RawMatrix2D {
                            rows: v2d.rows_f1,
                            cols: v2d.cols_f2,
                            data: v2d.data,
                            quad_f1: QuadMode2D::MagnitudeQF,
                            f2: f2_axis,
                            f1: AxisParams2D::new(
                                v2d.f1.sw_hz,
                                v2d.f1.ref_mhz,
                                v2d.f1.carrier_ppm(),
                            ),
                            pulprog: v2d.params.seqfil.clone(),
                        },
                        true,
                    )
                }
            };
            let recipe = DspRecipe2D {
                f2_apod: Apodization2D::Qsine { shift_deg: 90.0 },
                f1_apod: Apodization2D::Qsine { shift_deg: 90.0 },
                f2_zf_size,
                f1_zf_size,
                f2_ph0_deg: v2d.params.rp,
                f2_ph1_deg: v2d.params.lp,
                magnitude_mode: explicit_magnitude.unwrap_or(default_mag),
                ..DspRecipe2D::default()
            };
            let mut pipe = pipeline_2d
                .lock()
                .map_err(|_| AiError::Nmr("2D NMR DSP pipeline lock poisoned".to_owned()))?;
            let proc = pipe
                .process(&raw, &recipe)
                .map_err(|e| AiError::Nmr(format!("Pipeline2D processing failed: {e}")))?;
            Loaded2D {
                processing_source: "pipeline2d_fft",
                experiment_type: exp_label,
                is_phase_edited: proc.is_phase_edited,
                rows_f1: proc.rows_f1,
                cols_f2: proc.cols_f2,
                f2_ppm_axis: proc.f2_ppm_axis.clone(),
                f1_ppm_axis: proc.f1_ppm_axis.clone(),
                f2_nucleus: v2d.f2.nucleus.clone(),
                f1_nucleus: v2d.f1.nucleus.clone(),
                data: proc.real.clone(),
                raw_noise_sigma: proc.noise_sigma,
                warnings,
            }
        }
        "nmrpipe_2d" => {
            let pipe2d = NmrPipe2D::read(&resolved).map_err(|e| {
                let inner = redact_error_message_for_privacy(&e.to_string(), ctx, &[&resolved]);
                AiError::Nmr(format!(
                    "failed to read NMRPipe 2D file at `{}`: {inner}",
                    redact_path_for_privacy(&resolved, ctx)
                ))
            })?;
            let mat = pipe2d.matrix;
            let sigma = matrix_background_sigma(&mat.data);
            Loaded2D {
                processing_source: "nmrpipe_matrix",
                experiment_type: "Unknown2D",
                is_phase_edited: mat.is_phase_edited,
                rows_f1: mat.rows_f1,
                cols_f2: mat.cols_f2,
                f2_ppm_axis: mat.f2_ppm_axis,
                f1_ppm_axis: mat.f1_ppm_axis,
                f2_nucleus: mat.f2_nucleus,
                f1_nucleus: mat.f1_nucleus,
                data: mat.data,
                raw_noise_sigma: sigma,
                warnings: Vec::new(),
            }
        }
        _ => unreachable!(),
    };

    let max_abs_intensity = loaded
        .data
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .map(f64::abs)
        .fold(0.0_f64, f64::max);
    let effective_sigma = if loaded.raw_noise_sigma.is_finite() && loaded.raw_noise_sigma > 0.0 {
        loaded.raw_noise_sigma
    } else if max_abs_intensity > 0.0 {
        (max_abs_intensity * 1e-4).max(1e-12)
    } else {
        1.0
    };
    let snr = if max_abs_intensity > 0.0 {
        max_abs_intensity / effective_sigma
    } else {
        0.0
    };

    let include_negative = explicit_include_neg.unwrap_or(loaded.is_phase_edited);
    let pick_cfg = CrossPeakConfig2D {
        noise_sigma: effective_sigma,
        min_snr,
        include_negative,
        exclude_diagonal_ppm,
        max_peaks,
    };
    let picked = pick_cross_peaks_2d(
        &loaded.data,
        loaded.rows_f1,
        loaded.cols_f2,
        &loaded.f2_ppm_axis,
        &loaded.f1_ppm_axis,
        &pick_cfg,
    )
    .map_err(|e| AiError::Nmr(format!("2D cross-peak picking failed: {e}")))?;

    let cross_peaks: Vec<Value> = picked
        .iter()
        .map(|p| {
            json!({
                "f2_ppm": round3(p.f2_ppm),
                "f1_ppm": round3(p.f1_ppm),
                "intensity": p.intensity,
                "volume": p.volume,
                "snr": round3(p.snr),
                "polarity": if p.intensity < 0.0 { "negative" } else { "positive" },
                "row_f1": p.row_f1,
                "col_f2": p.col_f2,
            })
        })
        .collect();

    let source_path = redact_path_for_privacy(&resolved, ctx);
    let summary = format!(
        "Processed 2D {} ({vendor_format}, {}x{}): {} cross-peak(s), SNR {:.1}, noise σ {:.4}",
        loaded.experiment_type,
        loaded.rows_f1,
        loaded.cols_f2,
        cross_peaks.len(),
        snr,
        effective_sigma
    );

    let safe_warnings: Vec<String> = loaded
        .warnings
        .iter()
        .map(|w| redact_error_message_for_privacy(w, ctx, &[&resolved]))
        .collect();

    Ok(ToolExecutionOutput {
        result: json!({
            "source_path": source_path,
            "vendor_format": vendor_format,
            "processing_source": loaded.processing_source,
            "experiment_type": loaded.experiment_type,
            "is_phase_edited": loaded.is_phase_edited,
            "rows_f1": loaded.rows_f1,
            "cols_f2": loaded.cols_f2,
            "axes": {
                "f2": axis_bounds_summary(&loaded.f2_nucleus, &loaded.f2_ppm_axis),
                "f1": axis_bounds_summary(&loaded.f1_nucleus, &loaded.f1_ppm_axis),
            },
            "noise_sigma": effective_sigma,
            "max_abs_intensity": max_abs_intensity,
            "snr": round3(snr),
            "cross_peak_count": cross_peaks.len(),
            "cross_peaks": cross_peaks,
            "warnings": safe_warnings,
        }),
        mutated_scene: None,
        summary,
    })
}

fn parse_finite_f64_vec(
    args: &Value,
    key: &str,
    tool: &str,
    max_len: usize,
) -> Result<Vec<f64>, AiError> {
    let Some(val) = args.get(key).filter(|v| !v.is_null()) else {
        return Ok(Vec::new());
    };
    let Some(arr) = val.as_array() else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("`{key}` must be an array of finite numbers"),
        });
    };
    if arr.len() > max_len {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("`{key}` length {} exceeds maximum ({max_len})", arr.len()),
        });
    }
    let mut out = Vec::with_capacity(arr.len());
    for (idx, item) in arr.iter().enumerate() {
        let v = item
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`{key}[{idx}]` must be a finite number"),
            })?;
        out.push(v);
    }
    Ok(out)
}

fn exec_rank_regioisomers_case(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let tool = "rank_regioisomers_case";
    let cand_arr = args
        .get("candidates")
        .and_then(Value::as_array)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`candidates` must be a non-empty array".to_owned(),
        })?;
    if cand_arr.is_empty() || cand_arr.len() > MAX_CASE_CANDIDATES {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "`candidates` count {} must be in 1..={MAX_CASE_CANDIDATES}",
                cand_arr.len()
            ),
        });
    }

    let mut candidates = Vec::with_capacity(cand_arr.len());
    for (idx, item) in cand_arr.iter().enumerate() {
        let Some(obj) = item.as_object() else {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("candidates[{idx}] must be an object"),
            });
        };
        let smiles = obj
            .get("smiles")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("candidates[{idx}].smiles is required"),
            })?
            .to_owned();
        let id = obj
            .get("id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| format!("cand_{}", idx + 1));
        let label = obj
            .get("label")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| id.clone());
        let mut noe_distances_3d = Vec::new();
        if let Some(arr) = obj.get("noe_distances_3d").and_then(Value::as_array) {
            if arr.len() > MAX_CASE_NOE_DISTANCES {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "candidates[{idx}].noe_distances_3d length {} exceeds {MAX_CASE_NOE_DISTANCES}",
                        arr.len()
                    ),
                });
            }
            for (didx, d) in arr.iter().enumerate() {
                let a = d.get("atom_a").and_then(Value::as_u64).filter(|&v| v >= 1);
                let b = d.get("atom_b").and_then(Value::as_u64).filter(|&v| v >= 1);
                let dist = d
                    .get("distance_angstrom")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite() && *v >= 0.0);
                let (Some(a), Some(b), Some(dist)) = (a, b, dist) else {
                    return Err(AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "candidates[{idx}].noe_distances_3d[{didx}] requires integer atom_a >= 1, atom_b >= 1, and finite distance_angstrom >= 0"
                        ),
                    });
                };
                noe_distances_3d.push((a, b, dist));
            }
        }
        candidates.push(CaseCandidate {
            id,
            label,
            smiles,
            noe_distances_3d,
        });
    }

    let observed_1h_ppm =
        parse_finite_f64_vec(&args, "observed_1h_ppm", tool, MAX_CASE_OBSERVATIONS)?;
    let observed_13c_ppm =
        parse_finite_f64_vec(&args, "observed_13c_ppm", tool, MAX_CASE_OBSERVATIONS)?;

    let mut observed_hsqc = Vec::new();
    if let Some(arr) = args.get("observed_hsqc").and_then(Value::as_array) {
        if arr.len() > MAX_CASE_OBSERVATIONS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`observed_hsqc` exceeds maximum ({MAX_CASE_OBSERVATIONS})"),
            });
        }
        for (idx, item) in arr.iter().enumerate() {
            let h = item
                .get("h_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let c = item
                .get("c_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let (Some(h), Some(c)) = (h, c) else {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("observed_hsqc[{idx}] requires finite `h_ppm` and `c_ppm`"),
                });
            };
            let is_ch2 = item.get("is_ch2").and_then(Value::as_bool).unwrap_or(false);
            observed_hsqc.push((h, c, is_ch2));
        }
    }

    let mut observed_hmbc = Vec::new();
    if let Some(arr) = args.get("observed_hmbc").and_then(Value::as_array) {
        if arr.len() > MAX_CASE_OBSERVATIONS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`observed_hmbc` exceeds maximum ({MAX_CASE_OBSERVATIONS})"),
            });
        }
        for (idx, item) in arr.iter().enumerate() {
            let h = item
                .get("h_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let c = item
                .get("c_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let (Some(h), Some(c)) = (h, c) else {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("observed_hmbc[{idx}] requires finite `h_ppm` and `c_ppm`"),
                });
            };
            observed_hmbc.push((h, c));
        }
    }

    let mut observed_noesy = Vec::new();
    if let Some(arr) = args.get("observed_noesy").and_then(Value::as_array) {
        if arr.len() > MAX_CASE_OBSERVATIONS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`observed_noesy` exceeds maximum ({MAX_CASE_OBSERVATIONS})"),
            });
        }
        for (idx, item) in arr.iter().enumerate() {
            let h1 = item
                .get("h1_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let h2 = item
                .get("h2_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let (Some(h1), Some(h2)) = (h1, h2) else {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("observed_noesy[{idx}] requires finite `h1_ppm` and `h2_ppm`"),
                });
            };
            let intensity = item
                .get("intensity")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .unwrap_or("medium")
                .to_owned();
            observed_noesy.push((h1, h2, intensity));
        }
    }

    let observed_hrms_mh = match args.get("observed_hrms_mh").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(
            v.as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`observed_hrms_mh` must be a finite positive m/z".to_owned(),
                })?,
        ),
    };
    let hrms_tol_ppm = match args.get("hrms_tol_ppm").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(
            v.as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`hrms_tol_ppm` must be a finite positive tolerance".to_owned(),
                })?,
        ),
    };

    let req = CaseRefereeRequest {
        candidates,
        observed_1h_ppm,
        observed_13c_ppm,
        observed_hsqc,
        observed_hmbc,
        observed_noesy,
        observed_hrms_mh,
        hrms_tol_ppm,
    };
    let report = referee_candidates(&req)?;
    let confidence_score = report
        .ranked_candidates
        .first()
        .map_or(0.0, |c| c.overall_score);
    let winner_posterior_probability = report
        .ranked_candidates
        .first()
        .map_or(0.0, |c| c.posterior_probability);

    let mut result = serde_json::to_value(&report)?;
    if let Some(obj) = result.as_object_mut() {
        obj.insert("confidence_score".to_owned(), json!(confidence_score));
        obj.insert(
            "winner_posterior_probability".to_owned(),
            json!(winner_posterior_probability),
        );
    }

    let summary = format!(
        "CASE referee ranked {} candidate(s): #1 {} (`{}`) score {:.3} (margin {:.3}, posterior {:.1}%, modalities: {})",
        report.ranked_candidates.len(),
        report.winner_label,
        report.winner_id,
        confidence_score,
        report.confidence_margin,
        winner_posterior_probability * 100.0,
        if report.active_modalities.is_empty() {
            "none".to_owned()
        } else {
            report.active_modalities.join("+")
        }
    );

    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn exec_deconvolve_nmr_region(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let tool = "deconvolve_nmr_region";
    let lo_ppm = args
        .get("lo_ppm")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`lo_ppm` must be a finite number".to_owned(),
        })?;
    let hi_ppm = args
        .get("hi_ppm")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`hi_ppm` must be a finite number".to_owned(),
        })?;

    let model_str = args
        .get("model")
        .and_then(Value::as_str)
        .map(str::trim)
        .unwrap_or("pseudo_voigt")
        .to_ascii_lowercase();
    let (model, model_label) = match model_str.as_str() {
        "pseudo_voigt" | "pseudovoigt" | "voigt" => (LineShapeModel::PseudoVoigt, "pseudo_voigt"),
        "lorentzian" => (LineShapeModel::Lorentzian, "lorentzian"),
        "gaussian" => (LineShapeModel::Gaussian, "gaussian"),
        other => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "unsupported `model` `{other}` (expected pseudo_voigt, lorentzian, or gaussian)"
                ),
            });
        }
    };
    let max_peaks = args
        .get("max_peaks")
        .and_then(Value::as_u64)
        .unwrap_or(16)
        .clamp(1, 32) as usize;
    let min_snr = args
        .get("min_snr")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v >= 1.0)
        .unwrap_or(5.0);
    let max_iterations = args
        .get("max_iterations")
        .and_then(Value::as_u64)
        .unwrap_or(60)
        .clamp(1, 200) as usize;
    let explicit_sfo1 = args
        .get("sfo1_mhz")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v >= 0.0);

    let has_ppm = args.get("ppm_axis").is_some_and(|v| !v.is_null());
    let has_int = args.get("intensity").is_some_and(|v| !v.is_null());

    let (ppm_axis, intensity, inferred_sfo1, source, source_path): (
        Vec<f64>,
        Vec<f64>,
        f64,
        &'static str,
        Option<String>,
    ) = if has_ppm || has_int {
        if !(has_ppm && has_int) {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "provide both `ppm_axis` and `intensity` arrays together".to_owned(),
            });
        }
        let ppm = parse_finite_f64_vec(&args, "ppm_axis", tool, MAX_DECONV_ARRAY_POINTS)?;
        let spec = parse_finite_f64_vec(&args, "intensity", tool, MAX_DECONV_ARRAY_POINTS)?;
        if ppm.is_empty() || ppm.len() != spec.len() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "`ppm_axis` (len {}) and `intensity` (len {}) must be non-empty and equal length",
                    ppm.len(),
                    spec.len()
                ),
            });
        }
        (ppm, spec, 0.0, "supplied_arrays", None)
    } else if let Some(bpath) = args
        .get("bruker_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        if bpath.eq_ignore_ascii_case("live") {
            let snap = resolve_live_nmr_snapshot(ctx).ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "no live NMR spectrum is attached for `bruker_path: \"live\"`".to_owned(),
            })?;
            let axis = snap.resolved_ppm_axis();
            (
                axis,
                snap.intensity,
                snap.spectrometer_mhz,
                "live_nmr_snapshot",
                None,
            )
        } else {
            let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
            let exp = Bruker1D::read(&resolved).map_err(|e| {
                let inner = redact_error_message_for_privacy(&e.to_string(), ctx, &[&resolved]);
                AiError::Nmr(format!(
                    "failed to read Bruker 1D at `{}`: {inner}",
                    redact_path_for_privacy(&resolved, ctx)
                ))
            })?;
            let is_dept = is_phase_edited_pulprog(&exp.acqus.pulprog);
            let is_c13 = is_carbon_nucleus(&exp.acqus.nuc1);
            let mut recipe = DspRecipe1D::for_experiment(&exp);
            if is_dept || is_c13 {
                recipe.baseline = BaselineMethod::None;
            }
            let mut pipe = nmr_pipeline
                .lock()
                .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
            let proc = pipe
                .process_bruker(&exp, &recipe)
                .map_err(|e| AiError::Nmr(format!("nmr-dsp processing failed: {e}")))?;
            let n = proc.real.len();
            let axis: Vec<f64> = (0..n)
                .map(|i| proc.offset_ppm - (i as f64 / n.max(1) as f64) * proc.sw_ppm)
                .collect();
            (
                axis,
                proc.real.to_vec(),
                exp.acqus.sfo1,
                "bruker_disk",
                Some(redact_path_for_privacy(&resolved, ctx)),
            )
        }
    } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
        let axis = snap.resolved_ppm_axis();
        (
            axis,
            snap.intensity,
            snap.spectrometer_mhz,
            "live_nmr_snapshot",
            None,
        )
    } else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message:
                "supply `ppm_axis` + `intensity`, a `bruker_path`, or attach a live 1D NMR spectrum"
                    .to_owned(),
        });
    };

    let sfo1_mhz = explicit_sfo1.unwrap_or(inferred_sfo1);
    let cfg = DeconvConfig {
        model,
        max_peaks,
        min_snr,
        max_iterations,
        sfo1_mhz,
    };
    let (reg_lo, reg_hi) = (lo_ppm.min(hi_ppm), lo_ppm.max(hi_ppm));
    let res = deconvolve_region(&ppm_axis, &intensity, (reg_lo, reg_hi), &cfg);
    let total_analytical_area: f64 = res.components.iter().map(|c| c.analytical_area).sum();
    let points_in_region = res.fitted_curve.len();

    let summary = format!(
        "Deconvolved [{reg_lo:.3}, {reg_hi:.3}] ppm ({model_label}, {source}): {} component(s), R^2 = {:.4}, converged = {}",
        res.components.len(),
        res.r_squared,
        res.converged
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "source": source,
            "source_path": source_path,
            "region_ppm": [reg_lo, reg_hi],
            "model": model_label,
            "sfo1_mhz": sfo1_mhz,
            "points_in_region": points_in_region,
            "component_count": res.components.len(),
            "components": res.components,
            "total_analytical_area": total_analytical_area,
            "r_squared": res.r_squared,
            "residual_rms": res.residual_rms,
            "iterations": res.iterations,
            "converged": res.converged,
        }),
        mutated_scene: None,
        summary,
    })
}

fn exec_detect_nmr_impurities(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let tool = "detect_nmr_impurities";
    let solvent_raw = args
        .get("solvent")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`solvent` is required (e.g. CDCl3, DMSO-d6, CD3OD, D2O, Acetone-d6, CD3CN, C6D6, CD2Cl2, THF-d8, Toluene-d8)".to_owned(),
        })?;
    if parse_solvent(solvent_raw).is_none() {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "unsupported deuterated solvent `{solvent_raw}` (supported: CDCl3, DMSO-d6, CD3OD, D2O, Acetone-d6, CD3CN, C6D6, CD2Cl2, THF-d8, Toluene-d8)"
            ),
        });
    }

    let (peak_1ds, inferred_nuc): (Vec<Peak1D>, Option<String>) = if let Some(p_val) =
        args.get("peaks").filter(|v| !v.is_null())
    {
        let Some(items) = p_val.as_array() else {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`peaks` must be an array".to_owned(),
            });
        };
        if items.len() > MAX_FLEXIBLE_PEAKS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "`peaks` count {} exceeds maximum ({MAX_FLEXIBLE_PEAKS})",
                    items.len()
                ),
            });
        }
        let mut out = Vec::with_capacity(items.len());
        for (idx, item) in items.iter().enumerate() {
            if let Some(ppm) = item.as_f64().filter(|v| v.is_finite()) {
                out.push(Peak1D {
                    index: idx,
                    ppm,
                    hz_unrounded: ppm * 500.0,
                    intensity: 1.0,
                    snr: 50.0,
                });
            } else if item.is_object() {
                let ppm = item
                    .get("ppm")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!("peaks[{idx}] missing finite numeric `ppm`"),
                    })?;
                let intensity = item
                    .get("intensity")
                    .or_else(|| item.get("rel_intensity"))
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .unwrap_or(1.0);
                out.push(Peak1D {
                    index: idx,
                    ppm,
                    hz_unrounded: ppm * 500.0,
                    intensity,
                    snr: 50.0,
                });
            } else {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("peaks[{idx}] must be a finite number or peak object"),
                });
            }
        }
        (out, None)
    } else if let Some(bpath) = args
        .get("bruker_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let proc = if bpath.eq_ignore_ascii_case("live") {
            let snap = resolve_live_nmr_snapshot(ctx).ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "no live NMR spectrum is attached for `bruker_path: \"live\"`".to_owned(),
            })?;
            process_live_nmr_snapshot(&snap, 200)?
        } else {
            let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
            let mut pipe = nmr_pipeline
                .lock()
                .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
            process_bruker_1d_with_pipeline(&resolved, 200, &mut pipe)
                .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved]))?
        };
        let sf = if proc.spectrometer_mhz.is_finite() && proc.spectrometer_mhz > 0.0 {
            proc.spectrometer_mhz
        } else {
            500.0
        };
        let pks = proc
            .peaks
            .iter()
            .enumerate()
            .map(|(i, p)| Peak1D {
                index: i,
                ppm: p.ppm,
                hz_unrounded: p.ppm * sf,
                intensity: p.rel_intensity,
                snr: 50.0,
            })
            .collect();
        (pks, Some(proc.nucleus))
    } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
        let proc = process_live_nmr_snapshot(&snap, 200)?;
        let sf = if proc.spectrometer_mhz.is_finite() && proc.spectrometer_mhz > 0.0 {
            proc.spectrometer_mhz
        } else {
            500.0
        };
        let pks = proc
            .peaks
            .iter()
            .enumerate()
            .map(|(i, p)| Peak1D {
                index: i,
                ppm: p.ppm,
                hz_unrounded: p.ppm * sf,
                intensity: p.rel_intensity,
                snr: 50.0,
            })
            .collect();
        (pks, Some(proc.nucleus))
    } else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "supply `peaks`, `bruker_path`, or attach a live NMR spectrum".to_owned(),
        });
    };

    let raw_nuc = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned)
        .or(inferred_nuc)
        .unwrap_or_else(|| "1H".to_owned());
    let nucleus = match raw_nuc
        .trim()
        .trim_matches(['<', '>'])
        .to_ascii_lowercase()
        .as_str()
    {
        "1h" | "h" | "h1" => "1H",
        "13c" | "c" | "c13" => "13C",
        other => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("unsupported `nucleus` `{other}` (expected \"1H\" or \"13C\")"),
            });
        }
    };

    let default_tol = if nucleus == "13C" { 0.50 } else { 0.05 };
    let tolerance_ppm = match args.get("tolerance_ppm").filter(|v| !v.is_null()) {
        None => default_tol,
        Some(v) => v
            .as_f64()
            .filter(|x| x.is_finite() && *x > 0.0 && *x <= 5.0)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`tolerance_ppm` must be finite and in (0, 5.0]".to_owned(),
            })?,
    };
    let min_conf = args
        .get("min_exclusion_confidence")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite())
        .map(|v| v.clamp(0.0, 1.0))
        .unwrap_or(DEFAULT_EXCLUSION_MIN_CONFIDENCE);

    let matches = detect_trace_impurities(&peak_1ds, solvent_raw, nucleus, tolerance_ppm);
    let windows = impurity_exclusion_windows_with_options(&matches, min_conf, None);
    let window_objs: Vec<Value> = windows
        .iter()
        .map(|&(lo, hi)| json!({ "low_ppm": round3(lo), "high_ppm": round3(hi) }))
        .collect();

    let summary = format!(
        "Detected {} Fulmer (2010) {nucleus} trace impurity match(es) in {solvent_raw} ({} exclusion window(s))",
        matches.len(),
        window_objs.len()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "library": "Fulmer et al., Organometallics 2010, 29, 2176-2179 (22 impurities x 10 solvents)",
            "solvent": solvent_raw,
            "nucleus": nucleus,
            "tolerance_ppm": tolerance_ppm,
            "input_peak_count": peak_1ds.len(),
            "match_count": matches.len(),
            "matches": matches,
            "exclusion_windows": window_objs,
        }),
        mutated_scene: None,
        summary,
    })
}

fn average_mw_from_smiles(smiles: &str) -> Result<f64, AiError> {
    if let Ok(rd) = chem_rdkit_bridge::bridge()
        && let Ok(mol) = rd.from_smiles(smiles)
        && let Ok(props) = mol.properties()
        && props.average_mw.is_finite()
        && props.average_mw > 0.0
    {
        return Ok(props.average_mw);
    }
    let dep = scene_from_smiles(smiles, DEFAULT_STYLE_ID, 14.4).ok_or_else(|| {
        AiError::Chemistry(format!("could not parse `analyte_smiles` `{smiles}`"))
    })?;
    let graph = scene_to_descriptor_graph(&dep.scene);
    let desc = compute_descriptors_from_graph(&graph);
    if desc.molecular_weight.is_finite() && desc.molecular_weight > 0.0 {
        Ok(desc.molecular_weight)
    } else {
        Err(AiError::Chemistry(format!(
            "failed to compute positive MW from SMILES `{smiles}`"
        )))
    }
}

fn exec_compute_qnmr_purity(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let tool = "compute_qnmr_purity";
    let mode_str = args
        .get("mode")
        .and_then(Value::as_str)
        .map(str::trim)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`mode` is required (\"internal_standard\" or \"external_calibration\")"
                .to_owned(),
        })?
        .to_ascii_lowercase();

    let analyte_name = args
        .get("analyte_name")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`analyte_name` is required and must be non-empty".to_owned(),
        })?
        .to_owned();
    let analyte_mass_mg = args
        .get("analyte_mass_mg")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v > 0.0)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`analyte_mass_mg` must be a finite positive number".to_owned(),
        })?;
    let analyte_mw = if let Some(mw) = args
        .get("analyte_mw")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v > 0.0)
    {
        mw
    } else if let Some(smi) = args
        .get("analyte_smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        average_mw_from_smiles(smi)?
    } else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "provide positive `analyte_mw` or `analyte_smiles`".to_owned(),
        });
    };

    let sig_arr = args
        .get("signals")
        .and_then(Value::as_array)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`signals` must be a non-empty array".to_owned(),
        })?;
    if sig_arr.is_empty() || sig_arr.len() > MAX_QNMR_SIGNALS {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "`signals` count {} must be in 1..={MAX_QNMR_SIGNALS}",
                sig_arr.len()
            ),
        });
    }
    let mut signals = Vec::with_capacity(sig_arr.len());
    for (idx, item) in sig_arr.iter().enumerate() {
        let label = item
            .get("label")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .unwrap_or("H")
            .to_owned();
        let ppm = item
            .get("ppm")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite())
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("signals[{idx}].ppm must be a finite number"),
            })?;
        let num_protons = item
            .get("num_protons")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("signals[{idx}].num_protons must be a finite positive number"),
            })?;
        let integral = item
            .get("integral")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("signals[{idx}].integral must be a finite positive number"),
            })?;
        signals.push(QnmrSignal {
            label,
            ppm,
            num_protons,
            integral,
        });
    }

    let req_pos = |k: &str| -> Result<f64, AiError> {
        args.get(k)
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`{k}` must be a finite positive number for `{mode_str}` mode"),
            })
    };

    let qnmr_mode = match mode_str.as_str() {
        "internal_standard" => QnmrMode::InternalStandard {
            std_name: args
                .get("std_name")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .unwrap_or("Internal standard")
                .to_owned(),
            std_mass_mg: req_pos("std_mass_mg")?,
            std_mw: req_pos("std_mw")?,
            std_purity_pct: req_pos("std_purity_pct")?,
            std_protons: req_pos("std_protons")?,
            std_integral: req_pos("std_integral")?,
        },
        "external_calibration" => QnmrMode::ExternalCalibration {
            calibration_factor_mmol_per_area: req_pos("calibration_factor_mmol_per_area")?,
            sample_volume_ml: req_pos("sample_volume_ml")?,
        },
        other => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "unsupported `mode` `{other}` (expected \"internal_standard\" or \"external_calibration\")"
                ),
            });
        }
    };

    let analyte = QnmrAnalyteInput {
        analyte_name: analyte_name.clone(),
        analyte_mass_mg,
        analyte_mw,
        signals,
    };
    let qres = dsp_compute_qnmr_purity(&qnmr_mode, &analyte)
        .map_err(|e| AiError::Nmr(format!("qNMR purity calculation failed: {e}")))?;

    let warnings_json: Vec<Value> = qres
        .warnings
        .iter()
        .map(|w| {
            let mut val = serde_json::to_value(w).unwrap_or_else(|_| json!({}));
            if let Some(obj) = val.as_object_mut() {
                obj.insert("message".to_owned(), Value::String(w.to_string()));
            }
            val
        })
        .collect();

    let rsd_part = qres
        .rsd_pct
        .map(|r| format!(", RSD {r:.2}%"))
        .unwrap_or_default();
    let conc_part = qres
        .concentration_mmol_per_l
        .map(|c| format!(", conc {c:.2} mmol/L"))
        .unwrap_or_default();
    let summary = format!(
        "qNMR purity for {analyte_name} ({mode_str}): {:.2}% w/w{rsd_part}{conc_part} ({} warning(s))",
        qres.mean_purity_pct,
        warnings_json.len()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "mode": mode_str,
            "analyte_name": qres.analyte_name,
            "analyte_mw": round4(analyte_mw),
            "analyte_mass_mg": analyte_mass_mg,
            "mean_purity_pct": round4(qres.mean_purity_pct),
            "sd_purity_pct": qres.sd_purity_pct.map(round4),
            "rsd_pct": qres.rsd_pct.map(round4),
            "analyte_mmol": round4(qres.analyte_mmol),
            "concentration_mmol_per_l": qres.concentration_mmol_per_l.map(round4),
            "signals": qres.signals,
            "warnings": warnings_json,
        }),
        mutated_scene: None,
        summary,
    })
}

fn parse_rf_spec(raw: &str) -> Option<RfSpec> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return None;
    }
    let (num_tok, rest) = match trimmed.find(|c: char| c.is_whitespace() || c == '(') {
        Some(pos) => (&trimmed[..pos], trimmed[pos..].trim()),
        None => (trimmed, ""),
    };
    let val = num_tok.parse::<f64>().ok().filter(|v| v.is_finite())?;
    let eluent = rest.trim_matches(|c| c == '(' || c == ')').trim();
    Some(RfSpec {
        value: val,
        eluent: (!eluent.is_empty()).then(|| eluent.to_owned()),
    })
}

fn scene_and_formula_from_smiles(
    smiles: &str,
    style: &JournalStyle,
) -> Result<(SceneGraph, String, Option<f64>), AiError> {
    if let Ok(rd) = chem_rdkit_bridge::bridge()
        && let Ok(mol) = rd.from_smiles(smiles)
    {
        let mut next_a = 1u64;
        let mut next_b = 1u64;
        let (atoms, bonds, _) = molecule_to_fragment(&mol, style, &mut next_a, &mut next_b, None);
        let mut scene = SceneGraph::new(&style.id);
        scene.atoms = atoms;
        scene.bonds = bonds;
        let (formula, mh) = match mol.properties() {
            Ok(p) => (p.hill_formula, p.adducts.map(|a| a.m_plus_h)),
            Err(_) => (String::new(), None),
        };
        return Ok((scene, formula, mh));
    }
    let dep = scene_from_smiles(smiles, &style.id, style.geometry.fixed_bond_length_pt)
        .ok_or_else(|| AiError::Chemistry(format!("failed to parse SMILES `{smiles}`")))?;
    let (formula, mh) = match compute_candidate_hrms_mh(smiles) {
        Ok((f, _, m_plus_h)) => (f, Some(m_plus_h)),
        Err(_) => (String::new(), None),
    };
    Ok((dep.scene, formula, mh))
}

struct NormalizedSiCompound {
    code: String,
    name: String,
    smiles: Option<String>,
    scene: SceneGraph,
    formula: String,
    appearance_and_yield: Option<String>,
    procedure: Option<String>,
    experimental_paragraph: String,
    hrms_method: String,
    hrms_adduct: String,
    hrms_calcd: Option<f64>,
    hrms_found: Option<f64>,
    mp_c: Option<String>,
    rf: Option<String>,
    ir_cm1: Option<String>,
    solvent: String,
    nmr_1h_mhz: f64,
    nmr_1h_text: Option<String>,
    nmr_1h_peaks: Vec<NmrPeakSpec>,
    nmr_13c_mhz: f64,
    nmr_13c_text: Option<String>,
    nmr_13c_peaks: Vec<NmrPeakSpec>,
    nmr_19f: Option<Nmr1DSpec>,
    nmr_31p: Option<Nmr1DSpec>,
    nmr_2d_summary: Option<String>,
    source_study_compound: Option<Compound>,
}

fn hydrate_study_for_si(
    study: Study,
    explicit_manuscript_title: Option<&str>,
) -> (Option<String>, Vec<NormalizedSiCompound>) {
    let fallback_title = if explicit_manuscript_title.is_none()
        && !study.manifest.title.trim().is_empty()
    {
        Some(study.manifest.title.clone())
    } else {
        None
    };

    let mut ordered_ids: Vec<String> = Vec::with_capacity(study.compounds.len());
    let mut seen: BTreeSet<String> = BTreeSet::new();
    for cid in &study.manifest.compound_order {
        if study.compounds.contains_key(cid) && seen.insert(cid.clone()) {
            ordered_ids.push(cid.clone());
        }
    }
    for cid in study.compounds.keys() {
        if seen.insert(cid.clone()) {
            ordered_ids.push(cid.clone());
        }
    }
    let mut compounds_map = study.compounds;
    let compound_labels = &study.manifest.compound_labels;
    let mut entries = Vec::with_capacity(ordered_ids.len());

    for cid in ordered_ids {
        let Some(c) = compounds_map.remove(&cid) else {
            continue;
        };
        let code = compound_labels
            .get(&c.meta.id)
            .map(String::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .or_else(|| {
                let trimmed = c.meta.display_label.trim();
                (!trimmed.is_empty()).then(|| trimmed.to_owned())
            })
            .unwrap_or_else(|| c.meta.id.clone());
        let name = c
            .meta
            .name
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| format!("Compound {code}"));
        let formula = c
            .meta
            .formula
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| calculate_scene_formula(&c.structure).formula);
        let smiles = c.meta.smiles.clone();
        let scene = c.structure.clone();

        let char_rec = c.meta.characterization.as_ref();
        let hrms_calcd = char_rec
            .and_then(|ch| ch.hrms_calcd_mz)
            .filter(|v| v.is_finite() && *v > 0.0)
            .or_else(|| c.meta.exact_mass.filter(|v| v.is_finite() && *v > 0.0));
        let hrms_found = char_rec
            .and_then(|ch| ch.hrms_found_mz)
            .filter(|v| v.is_finite() && *v > 0.0);
        let mp_c = char_rec
            .and_then(|ch| ch.mp_c.as_deref())
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned);
        let rf = char_rec
            .and_then(|ch| ch.rf.as_deref())
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned);
        let ir_cm1 = char_rec
            .and_then(|ch| ch.ir_cm1.as_deref())
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned);
        let appearance_and_yield = char_rec
            .and_then(|ch| ch.yield_pct)
            .filter(|y| y.is_finite())
            .map(|y| format!("{y:.0}% yield"));
        let experimental_paragraph = char_rec
            .and_then(|ch| ch.experimental_paragraph.as_deref())
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .or_else(|| {
                c.meta
                    .notes
                    .as_deref()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToOwned::to_owned)
            })
            .unwrap_or_default();
        let procedure =
            (!experimental_paragraph.is_empty()).then(|| experimental_paragraph.clone());

        let mut solvent_1h: Option<String> = None;
        let mut solvent_any: Option<String> = None;
        let mut nmr_1h_mhz = 500.0;
        let mut nmr_1h_peaks = Vec::new();
        let mut nmr_13c_mhz = 126.0;
        let mut nmr_13c_peaks = Vec::new();
        let mut nmr_19f: Option<Nmr1DSpec> = None;
        let mut nmr_31p: Option<Nmr1DSpec> = None;

        for spec in c.spectra.values() {
            let spec_solvent = spec
                .meta
                .solvent
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned);
            if solvent_any.is_none() && spec_solvent.is_some() {
                solvent_any = spec_solvent.clone();
            }
            let peaks: Vec<NmrPeakSpec> = spec
                .multiplets
                .iter()
                .take(MAX_SI_PEAKS_PER_SPECTRUM)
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
                .collect();
            match spec.meta.nucleus.trim().to_ascii_uppercase().as_str() {
                "1H" | "H1" => {
                    if spec.meta.spectrometer_mhz.is_finite() && spec.meta.spectrometer_mhz > 0.0 {
                        nmr_1h_mhz = spec.meta.spectrometer_mhz;
                    }
                    if solvent_1h.is_none() && spec_solvent.is_some() {
                        solvent_1h = spec_solvent;
                    }
                    nmr_1h_peaks = peaks;
                }
                "13C" | "C13" => {
                    if spec.meta.spectrometer_mhz.is_finite() && spec.meta.spectrometer_mhz > 0.0 {
                        nmr_13c_mhz = spec.meta.spectrometer_mhz;
                    }
                    nmr_13c_peaks = peaks;
                }
                "19F" | "F19" => {
                    nmr_19f = Some(Nmr1DSpec {
                        frequency_mhz: if spec.meta.spectrometer_mhz.is_finite()
                            && spec.meta.spectrometer_mhz > 0.0
                        {
                            spec.meta.spectrometer_mhz
                        } else {
                            471.0
                        },
                        solvent: spec_solvent.unwrap_or_else(|| "CDCl3".to_owned()),
                        proton_decoupled: true,
                        peaks,
                        raw_text: None,
                    });
                }
                "31P" | "P31" => {
                    nmr_31p = Some(Nmr1DSpec {
                        frequency_mhz: if spec.meta.spectrometer_mhz.is_finite()
                            && spec.meta.spectrometer_mhz > 0.0
                        {
                            spec.meta.spectrometer_mhz
                        } else {
                            202.0
                        },
                        solvent: spec_solvent.unwrap_or_else(|| "CDCl3".to_owned()),
                        proton_decoupled: true,
                        peaks,
                        raw_text: None,
                    });
                }
                _ => {}
            }
        }
        let solvent = solvent_1h
            .or(solvent_any)
            .unwrap_or_else(|| "CDCl3".to_owned());

        entries.push(NormalizedSiCompound {
            code,
            name,
            smiles,
            scene,
            formula,
            appearance_and_yield,
            procedure,
            experimental_paragraph,
            hrms_method: "ESI-TOF".to_owned(),
            hrms_adduct: "[M + H]+".to_owned(),
            hrms_calcd,
            hrms_found,
            mp_c,
            rf,
            ir_cm1,
            solvent,
            nmr_1h_mhz,
            nmr_1h_text: None,
            nmr_1h_peaks,
            nmr_13c_mhz,
            nmr_13c_text: None,
            nmr_13c_peaks,
            nmr_19f,
            nmr_31p,
            nmr_2d_summary: None,
            source_study_compound: Some(c),
        });
    }

    (fallback_title, entries)
}

fn exec_compile_supporting_info(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let tool = "compile_supporting_info";
    let fmt_raw = args
        .get("format")
        .and_then(Value::as_str)
        .map(str::trim)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`format` is required (pdf, docx, or nmredata_sdf)".to_owned(),
        })?
        .to_ascii_lowercase();
    let (fmt_norm, expected_ext, mime_type) = match fmt_raw.as_str() {
        "pdf" => ("pdf", "pdf", "application/pdf"),
        "docx" => (
            "docx",
            "docx",
            "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
        ),
        "nmredata_sdf" | "nmredata" => ("nmredata_sdf", "sdf", "chemical/x-mdl-sdfile"),
        other => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "unsupported `format` `{other}` (expected pdf, docx, or nmredata_sdf)"
                ),
            });
        }
    };

    let out_raw = args
        .get("output_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`output_path` is required and must be non-empty".to_owned(),
        })?;
    let out_path = Path::new(out_raw);
    let actual_ext = out_path.extension().and_then(|e| e.to_str()).unwrap_or("");
    if !actual_ext.eq_ignore_ascii_case(expected_ext) {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "output_path `{out_raw}` must end with `.{expected_ext}` for format `{fmt_norm}`"
            ),
        });
    }
    let overwrite = args
        .get("overwrite")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let resolved_out = resolve_workspace_path(ctx, out_path, false)?;
    validate_export_path_no_symlinks(tool, &resolved_out, out_raw)?;
    if let Some(ref allowed_dir) = ctx.allowed_export_dir {
        ensure_path_within_dir(tool, &resolved_out, allowed_dir)?;
    }

    let journal_raw = args
        .get("journal")
        .and_then(Value::as_str)
        .map(str::trim)
        .unwrap_or("jacs_acs")
        .to_ascii_lowercase();
    let (pdf_journal, docx_journal, journal_norm) = match journal_raw.as_str() {
        "jacs_acs" | "acs" | "jacs" => (
            SiJournalPreset::JacsAcs,
            ExperimentalDocxJournal::JacsAcs,
            "jacs_acs",
        ),
        "org_lett" | "orglett" => (
            SiJournalPreset::OrgLett,
            ExperimentalDocxJournal::OrgLett,
            "org_lett",
        ),
        "angew_wiley" | "wiley" | "angew" => (
            SiJournalPreset::AngewWiley,
            ExperimentalDocxJournal::AngewWiley,
            "angew_wiley",
        ),
        "rsc" => (
            SiJournalPreset::Rsc,
            ExperimentalDocxJournal::Rsc,
            "rsc",
        ),
        "nature_chem" | "nature" => (
            SiJournalPreset::NatureChem,
            ExperimentalDocxJournal::NatureChem,
            "nature_chem",
        ),
        other => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "unsupported `journal` `{other}` (expected jacs_acs, org_lett, angew_wiley, rsc, or nature_chem)"
                ),
            });
        }
    };

    let explicit_manuscript_title = args
        .get("manuscript_title")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned);
    let mut manuscript_title = explicit_manuscript_title
        .clone()
        .unwrap_or_else(|| "Supporting Information".to_owned());
    let subtitle = args
        .get("subtitle")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned);
    let general_methods = args
        .get("general_methods")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned);
    let authors: Vec<String> = match args.get("authors").and_then(Value::as_array) {
        Some(arr) => {
            if arr.len() > MAX_SI_AUTHORS {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`authors` exceeds maximum ({MAX_SI_AUTHORS})"),
                });
            }
            arr.iter()
                .filter_map(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .collect()
        }
        None => Vec::new(),
    };
    let include_toc = args
        .get("include_toc")
        .and_then(Value::as_bool)
        .unwrap_or(true);
    let include_hrms_summary_table = args
        .get("include_hrms_summary_table")
        .and_then(Value::as_bool)
        .unwrap_or(true);

    let default_style = ctx.resolve_style(None)?;

    let mut entries: Vec<NormalizedSiCompound> = Vec::new();

    if let Some(compounds_val) = args.get("compounds").filter(|v| !v.is_null()) {
        let Some(arr) = compounds_val.as_array() else {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`compounds` must be an array of compound objects".to_owned(),
            });
        };
        if arr.is_empty() || arr.len() > MAX_SI_COMPOUNDS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "`compounds` count {} must be in 1..={MAX_SI_COMPOUNDS}",
                    arr.len()
                ),
            });
        }
        for (idx, item) in arr.iter().enumerate() {
            let Some(obj) = item.as_object() else {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("compounds[{idx}] must be an object"),
                });
            };
            let code = obj
                .get("code")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("compounds[{idx}].code is required"),
                })?
                .to_owned();
            let name = obj
                .get("name")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("compounds[{idx}].name is required"),
                })?
                .to_owned();
            let smiles = obj
                .get("smiles")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned);

            let (scene, inferred_formula, inferred_mh) =
                if let Some(sc_val) = obj.get("scene_json").filter(|v| !v.is_null()) {
                    let sc = parse_scene_value(sc_val, tool, "scene_json")?;
                    (sc, String::new(), None)
                } else if let Some(ref smi) = smiles {
                    scene_and_formula_from_smiles(smi, &default_style)?
                } else {
                    (SceneGraph::new(&default_style.id), String::new(), None)
                };

            let formula = obj
                .get("formula")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .unwrap_or(inferred_formula);
            let hrms_calcd = obj
                .get("hrms_calcd")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite() && *v > 0.0)
                .or(inferred_mh);
            let hrms_found = obj
                .get("hrms_found")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite() && *v > 0.0);

            let opt_str = |k: &str| -> Option<String> {
                obj.get(k)
                    .and_then(Value::as_str)
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToOwned::to_owned)
            };

            let parse_nmr_peaks = |key: &str| -> Result<Vec<NmrPeakSpec>, AiError> {
                let Some(arr) = obj.get(key).and_then(Value::as_array) else {
                    return Ok(Vec::new());
                };
                if arr.len() > MAX_SI_PEAKS_PER_SPECTRUM {
                    return Err(AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "compounds[{idx}].{key} count {} exceeds {MAX_SI_PEAKS_PER_SPECTRUM}",
                            arr.len()
                        ),
                    });
                }
                let mut peaks = Vec::with_capacity(arr.len());
                for (pidx, p) in arr.iter().enumerate() {
                    let ppm = p
                        .get("ppm")
                        .and_then(Value::as_f64)
                        .filter(|v| v.is_finite())
                        .ok_or_else(|| AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "compounds[{idx}].{key}[{pidx}].ppm must be a finite number"
                            ),
                        })?;
                    let multiplicity = p
                        .get("multiplicity")
                        .and_then(Value::as_str)
                        .map(str::trim)
                        .filter(|s| !s.is_empty())
                        .map(ToOwned::to_owned);
                    let integral = p
                        .get("integral")
                        .and_then(Value::as_f64)
                        .filter(|v| v.is_finite() && *v > 0.0);
                    let j_hz = p
                        .get("j_hz")
                        .and_then(Value::as_array)
                        .map(|jarr| {
                            jarr.iter()
                                .filter_map(Value::as_f64)
                                .filter(|v| v.is_finite() && *v >= 0.0)
                                .collect::<Vec<f64>>()
                        })
                        .unwrap_or_default();
                    peaks.push(NmrPeakSpec {
                        shift_ppm: ppm,
                        shift_range_ppm: None,
                        multiplicity,
                        j_hz,
                        integral,
                        assignment: None,
                    });
                }
                Ok(peaks)
            };

            let nmr_1h_peaks = parse_nmr_peaks("nmr_1h_peaks")?;
            let nmr_13c_peaks = parse_nmr_peaks("nmr_13c_peaks")?;
            let experimental_paragraph = opt_str("experimental_paragraph")
                .or_else(|| opt_str("procedure"))
                .unwrap_or_default();

            entries.push(NormalizedSiCompound {
                code,
                name,
                smiles,
                scene,
                formula,
                appearance_and_yield: opt_str("appearance_and_yield"),
                procedure: opt_str("procedure"),
                experimental_paragraph,
                hrms_method: opt_str("hrms_method").unwrap_or_else(|| "ESI-TOF".to_owned()),
                hrms_adduct: opt_str("hrms_adduct").unwrap_or_else(|| "[M + H]+".to_owned()),
                hrms_calcd,
                hrms_found,
                mp_c: opt_str("mp_c"),
                rf: opt_str("rf"),
                ir_cm1: opt_str("ir_cm1"),
                solvent: opt_str("solvent").unwrap_or_else(|| "CDCl3".to_owned()),
                nmr_1h_mhz: obj
                    .get("nmr_1h_mhz")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .unwrap_or(500.0),
                nmr_1h_text: opt_str("nmr_1h_text"),
                nmr_1h_peaks,
                nmr_13c_mhz: obj
                    .get("nmr_13c_mhz")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .unwrap_or(126.0),
                nmr_13c_text: opt_str("nmr_13c_text"),
                nmr_13c_peaks,
                nmr_19f: None,
                nmr_31p: None,
                nmr_2d_summary: opt_str("nmr_2d_summary"),
                source_study_compound: None,
            });
        }
    } else if let Some(spath) = args
        .get("study_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let resolved_study = resolve_workspace_path(ctx, Path::new(spath), true)?;
        let study = load_study_path(&resolved_study)
            .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved_study]))?;
        if study.compounds.is_empty() {
            return Err(AiError::Scene("study contains no compounds".to_owned()));
        }
        if study.compounds.len() > MAX_SI_COMPOUNDS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "study compound count {} exceeds maximum allowed ({MAX_SI_COMPOUNDS})",
                    study.compounds.len()
                ),
            });
        }
        let (fallback_title, hydrated) =
            hydrate_study_for_si(study, explicit_manuscript_title.as_deref());
        if let Some(t) = fallback_title {
            manuscript_title = t;
        }
        entries.extend(hydrated);
    } else if let Some(active_scene) = resolve_active_or_live_scene(ctx) {
        entries.push(NormalizedSiCompound {
            code: "1".to_owned(),
            name: "Active Compound".to_owned(),
            smiles: None,
            scene: active_scene,
            formula: String::new(),
            appearance_and_yield: None,
            procedure: None,
            experimental_paragraph: String::new(),
            hrms_method: "ESI-TOF".to_owned(),
            hrms_adduct: "[M + H]+".to_owned(),
            hrms_calcd: None,
            hrms_found: None,
            mp_c: None,
            rf: None,
            ir_cm1: None,
            solvent: "CDCl3".to_owned(),
            nmr_1h_mhz: 500.0,
            nmr_1h_text: None,
            nmr_1h_peaks: Vec::new(),
            nmr_13c_mhz: 126.0,
            nmr_13c_text: None,
            nmr_13c_peaks: Vec::new(),
            nmr_19f: None,
            nmr_31p: None,
            nmr_2d_summary: None,
            source_study_compound: None,
        });
    } else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "supply `compounds`, `study_path`, or open a structure on the active canvas"
                .to_owned(),
        });
    }

    let compound_count = entries.len();
    let bytes: Vec<u8> = match fmt_norm {
        "pdf" => {
            let si_compounds: Vec<SiCompoundEntry> = entries
                .iter()
                .map(|c| SiCompoundEntry {
                    code: c.code.clone(),
                    name: c.name.clone(),
                    scene: c.scene.clone(),
                    style: default_style.clone(),
                    formula: c.formula.clone(),
                    hrms_calcd: c.hrms_calcd,
                    hrms_found: c.hrms_found,
                    mp_c: c.mp_c.clone(),
                    rf: c.rf.clone(),
                    ir_cm1: c.ir_cm1.clone(),
                    experimental_paragraph: c.experimental_paragraph.clone(),
                    spectra_1d: Vec::new(),
                    spectra_2d: Vec::new(),
                })
                .collect();
            let doc = SupportingInfoDocument {
                manuscript_title: manuscript_title.clone(),
                authors: authors.clone(),
                journal: pdf_journal,
                include_toc,
                include_hrms_summary_table,
                compounds: si_compounds,
            };
            let mut fonts = FontRegistry::new();
            compile_supporting_info_pdf(&doc, &mut fonts).map_err(|e| {
                AiError::Scene(format!("Supporting Information PDF compilation failed: {e}"))
            })?
        }
        "docx" => {
            let docx_compounds: Vec<CompoundExperimentalEntry> = entries
                .iter()
                .map(|c| {
                    let mut entry = CompoundExperimentalEntry::new(&c.code, &c.name);
                    if !c.formula.is_empty() {
                        entry.formula = Some(c.formula.clone());
                    }
                    entry.appearance_and_yield = c.appearance_and_yield.clone();
                    entry.procedure = c.procedure.clone().or_else(|| {
                        (!c.experimental_paragraph.is_empty())
                            .then(|| c.experimental_paragraph.clone())
                    });
                    entry.melting_point = c.mp_c.clone();
                    entry.rf = c.rf.as_deref().and_then(parse_rf_spec);
                    entry.ir = c.ir_cm1.as_deref().map(|raw| IrSpec {
                        medium: Some("neat".to_owned()),
                        wavenumbers_cm1: raw
                            .split([',', ';'])
                            .map(str::trim)
                            .filter(|s| !s.is_empty())
                            .map(ToOwned::to_owned)
                            .collect(),
                    });
                    if !c.nmr_1h_peaks.is_empty() || c.nmr_1h_text.is_some() {
                        entry.nmr_1h = Some(Nmr1DSpec {
                            frequency_mhz: c.nmr_1h_mhz,
                            solvent: c.solvent.clone(),
                            proton_decoupled: false,
                            peaks: c.nmr_1h_peaks.clone(),
                            raw_text: c.nmr_1h_text.clone(),
                        });
                    }
                    if !c.nmr_13c_peaks.is_empty() || c.nmr_13c_text.is_some() {
                        entry.nmr_13c = Some(Nmr1DSpec {
                            frequency_mhz: c.nmr_13c_mhz,
                            solvent: c.solvent.clone(),
                            proton_decoupled: true,
                            peaks: c.nmr_13c_peaks.clone(),
                            raw_text: c.nmr_13c_text.clone(),
                        });
                    }
                    if let Some(ref f19) = c.nmr_19f {
                        entry.nmr_19f = Some(f19.clone());
                    }
                    if let Some(ref p31) = c.nmr_31p {
                        entry.nmr_31p = Some(p31.clone());
                    }
                    entry.nmr_2d_summary = c.nmr_2d_summary.clone();
                    if let (Some(calc), Some(found)) = (c.hrms_calcd, c.hrms_found) {
                        entry.hrms = Some(HrmsSpec {
                            method: c.hrms_method.clone(),
                            formula: if c.formula.is_empty() {
                                c.name.clone()
                            } else {
                                c.formula.clone()
                            },
                            adduct: c.hrms_adduct.clone(),
                            calculated_mz: calc,
                            found_mz: found,
                        });
                    }
                    entry
                })
                .collect();
            let spec = ExperimentalDocxSpec {
                title: manuscript_title.clone(),
                subtitle,
                general_methods,
                journal: docx_journal,
                compounds: docx_compounds,
                include_hrms_summary_table,
            };
            generate_experimental_docx(&spec)
                .map_err(|e| AiError::Scene(format!("Experimental DOCX compilation failed: {e}")))?
        }
        "nmredata_sdf" => {
            let mut records = Vec::with_capacity(entries.len());
            for c in &entries {
                if c.scene.atoms.is_empty() {
                    return Err(AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "compound `{}` requires a structure (`smiles` or `scene_json`) for NMReData v2.0 export",
                            c.code
                        ),
                    });
                }
                let mut rec = if let Some(ref sc_cmpd) = c.source_study_compound {
                    NmreDataRecord::from_compound(sc_cmpd).map_err(|e| {
                        AiError::Scene(format!("NMReData conversion failed for `{}`: {e}", c.code))
                    })?
                } else {
                    let mut r =
                        NmreDataRecord::new(format!("{} ({})", c.name, c.code), c.scene.clone());
                    r.solvent = Some(c.solvent.clone());
                    r.smiles = c.smiles.clone();
                    if !c.formula.is_empty() {
                        r.formula = Some(c.formula.clone());
                    }
                    r
                };
                if !c.nmr_1h_peaks.is_empty() {
                    rec.spectra_1d.insert(
                        NmreDataNucleus::H1,
                        NmreDataSpectrum1D {
                            nucleus: NmreDataNucleus::H1,
                            larmor_mhz: Some(c.nmr_1h_mhz),
                            pulse_program: None,
                            spectrum_location: None,
                            peaks: c
                                .nmr_1h_peaks
                                .iter()
                                .map(|p| NmreDataPeak1D {
                                    shift_ppm: p.shift_ppm,
                                    shift_range_ppm: p.shift_range_ppm,
                                    label: None,
                                    multiplicity: p.multiplicity.clone(),
                                    couplings_hz: p
                                        .j_hz
                                        .iter()
                                        .map(|&j| NmreDataCoupling {
                                            j_hz: j,
                                            partner_label: None,
                                        })
                                        .collect(),
                                    integral: p.integral,
                                    intensity: None,
                                })
                                .collect(),
                        },
                    );
                }
                if !c.nmr_13c_peaks.is_empty() {
                    rec.spectra_1d.insert(
                        NmreDataNucleus::C13,
                        NmreDataSpectrum1D {
                            nucleus: NmreDataNucleus::C13,
                            larmor_mhz: Some(c.nmr_13c_mhz),
                            pulse_program: None,
                            spectrum_location: None,
                            peaks: c
                                .nmr_13c_peaks
                                .iter()
                                .map(|p| NmreDataPeak1D {
                                    shift_ppm: p.shift_ppm,
                                    shift_range_ppm: p.shift_range_ppm,
                                    label: None,
                                    multiplicity: p.multiplicity.clone(),
                                    couplings_hz: Vec::new(),
                                    integral: None,
                                    intensity: None,
                                })
                                .collect(),
                        },
                    );
                }
                records.push(rec);
            }
            let sdf_text = if records.len() == 1 {
                export_nmredata_sdf(&records[0])
            } else {
                export_nmredata_sdf_multi(&records)
            }
            .map_err(|e| AiError::Scene(format!("NMReData v2.0 SDF export failed: {e}")))?;
            sdf_text.into_bytes()
        }
        _ => unreachable!(),
    };

    let redacted_out = redact_path_for_privacy(&resolved_out, ctx);
    write_export_file_safely(tool, &resolved_out, &redacted_out, &bytes, overwrite)
        .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved_out]))?;
    let raw_sha256 = sha256_hex(&bytes);

    let summary = format!(
        "Compiled {fmt_norm} Supporting Information ({compound_count} compound(s), {journal_norm}, {} bytes) -> {redacted_out}",
        bytes.len()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "format": fmt_norm,
            "mime_type": mime_type,
            "extension": expected_ext,
            "output_path": redacted_out,
            "byte_length": bytes.len(),
            "raw_sha256": raw_sha256,
            "compound_count": compound_count,
            "journal": journal_norm,
            "manuscript_title": manuscript_title,
        }),
        mutated_scene: None,
        summary,
    })
}

fn infer_biopolymer_kind(sequence: &str) -> BiopolymerKind {
    let trimmed = sequence.trim();
    let upper = trimmed.to_ascii_uppercase();
    if upper.starts_with("PEPTIDE1{") || upper.contains("PEPTIDE1{") {
        return BiopolymerKind::Peptide;
    }
    if upper.starts_with("RNA1{") || upper.contains("RNA1{") {
        if trimmed.contains("[sP]")
            || trimmed.contains("[mR]")
            || trimmed.contains("[fR]")
            || trimmed.contains("[LR]")
            || trimmed.contains("[dR]")
        {
            return BiopolymerKind::ModifiedOligo;
        }
        return BiopolymerKind::Rna;
    }
    if trimmed.contains('*')
        || trimmed.starts_with("5'-")
        || trimmed.ends_with("-3'")
        || trimmed.contains("mA")
        || trimmed.contains("mG")
        || trimmed.contains("mC")
        || trimmed.contains("mU")
        || trimmed.contains("fA")
        || trimmed.contains("fG")
        || trimmed.contains("fC")
        || trimmed.contains("fU")
        || upper.contains("LNA")
    {
        return BiopolymerKind::ModifiedOligo;
    }
    BiopolymerKind::Peptide
}

fn exec_build_biopolymer_helm(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let tool = "build_biopolymer_helm";
    let sequence = args
        .get("sequence")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`sequence` is required and must be non-empty".to_owned(),
        })?;
    let kind = match args
        .get("kind")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        None => infer_biopolymer_kind(sequence),
        Some(raw) => match raw.to_ascii_lowercase().as_str() {
            "peptide" => BiopolymerKind::Peptide,
            "dna" => BiopolymerKind::Dna,
            "rna" => BiopolymerKind::Rna,
            "modified_oligo" | "oligo" => BiopolymerKind::ModifiedOligo,
            other => {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "unsupported `kind` `{other}` (expected peptide, dna, rna, or modified_oligo)"
                    ),
                });
            }
        },
    };
    let cyclic = args
        .get("cyclic")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let insert_to_canvas = args
        .get("insert_to_canvas")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let built = build_biopolymer(sequence, kind, cyclic)
        .map_err(|e| AiError::Chemistry(format!("biopolymer/HELM build failed: {e}")))?;

    let (width_pt, height_pt) = built
        .scene
        .bounding_box()
        .map(|(min, max)| ((max.x - min.x).max(0.0), (max.y - min.y).max(0.0)))
        .unwrap_or((0.0, 0.0));
    let scene_summary = json!({
        "style_id": built.scene.style_id,
        "atoms": built.scene.atoms.len(),
        "bonds": built.scene.bonds.len(),
        "superatoms": built.scene.superatoms.len(),
        "width_pt": round3(width_pt),
        "height_pt": round3(height_pt),
    });

    let mutated_scene = if insert_to_canvas {
        refresh_context_after_scene_mutation(ctx, &built.scene);
        Some(built.scene.clone())
    } else {
        None
    };

    let mh_text = built
        .esi_mz(1)
        .map(|m| format!(", [M+H]+ {m:.4}"))
        .unwrap_or_default();
    let summary = format!(
        "Built {:?} ({} monomers, {}{}): {}, mono {:.4} Da, avg {:.2} Da{mh_text}",
        built.kind,
        built.monomer_count,
        if built.cyclic { "cyclic" } else { "linear" },
        if insert_to_canvas {
            ", inserted to canvas"
        } else {
            ""
        },
        built.formula,
        built.monoisotopic_mass,
        built.average_mw
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "kind": built.kind,
            "normalized_sequence": built.normalized_sequence,
            "helm": built.helm,
            "cyclic": built.cyclic,
            "monomer_count": built.monomer_count,
            "formula": built.formula,
            "element_counts": built.element_counts,
            "monoisotopic_mass": round4(built.monoisotopic_mass),
            "average_mw": round4(built.average_mw),
            "esi_envelope": built.esi_envelope,
            "disulfide_bridges": built.disulfide_bridges,
            "smiles": built.smiles,
            "beads": built.beads,
            "scene_summary": scene_summary,
            "inserted_to_canvas": insert_to_canvas,
        }),
        mutated_scene,
        summary,
    })
}


// ============================================================================
// v1.1 Deterministic Offline Chemistry, Quantum NMR, 3D NMR, Adductomics &
// 25-Gate CASE Verification Engines (Tools 24-28)
// ============================================================================

fn dp4_candidate_item_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["label", "observations"],
        "properties": {
            "label": { "type": "string" },
            "observations": {
                "type": "array",
                "minItems": 1,
                "maxItems": 1024,
                "items": {
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["nucleus", "hybridization", "experimental_ppm"],
                    "properties": {
                        "nucleus": { "type": "string", "enum": ["1H", "13C"] },
                        "hybridization": { "type": "string", "enum": ["sp2", "sp3"] },
                        "experimental_ppm": { "type": "number" },
                        "shielding_ppm": { "type": "number" },
                        "unscaled_shift_ppm": { "type": "number" }
                    }
                }
            }
        }
    })
}

fn verify_25_candidate_item_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["smiles"],
        "properties": {
            "id": { "type": "string" },
            "label": { "type": "string" },
            "smiles": { "type": "string" },
            "noe_distances_3d": {
                "type": "array",
                "maxItems": 256,
                "items": {
                    "type": "object",
                    "additionalProperties": false,
                    "required": ["atom_a", "atom_b", "distance_angstrom"],
                    "properties": {
                        "atom_a": { "type": "integer", "minimum": 1 },
                        "atom_b": { "type": "integer", "minimum": 1 },
                        "distance_angstrom": { "type": "number", "minimum": 0.1 }
                    }
                }
            }
        }
    })
}

fn adduct_mechanism_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["kind"],
        "description": "Covalent reaction mechanism specification",
        "properties": {
            "kind": {
                "type": "string",
                "enum": [
                    "michael_addition",
                    "epoxide_ring_opening",
                    "schiff_base_imine",
                    "acylation_esterification",
                    "sn2_alkylation",
                    "crosslink"
                ]
            },
            "leaving_group": { "type": "string", "description": "Leaving-group formula lost per addition (for acylation_esterification or sn2_alkylation, e.g. \"H2O\", \"HCl\", \"HI\")" },
            "bridging_loss": { "type": "string", "description": "Bridging formula lost (for crosslink, e.g. \"H2O\", \"H2Cl2\")" }
        }
    })
}

fn adduct_custom_nucleophile_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["name", "formula"],
        "description": "Custom biological or synthetic nucleophile target",
        "properties": {
            "name": { "type": "string" },
            "formula": { "type": "string" },
            "smiles": { "type": "string" },
            "class": {
                "type": "string",
                "enum": [
                    "protein_peptide",
                    "dna_nucleoside",
                    "dna_depurinated_base",
                    "rna_nucleoside",
                    "custom"
                ]
            },
            "diagnostic_neutral_losses_da": { "type": "array", "maxItems": 32, "items": { "type": "number" } },
            "diagnostic_product_ions_mz": { "type": "array", "maxItems": 32, "items": { "type": "number" } }
        }
    })
}

fn adduct_custom_electrophile_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["name", "formula"],
        "description": "Custom reactive electrophile or xenobiotic reactant",
        "properties": {
            "name": { "type": "string" },
            "formula": { "type": "string" },
            "smiles": { "type": "string" },
            "category": {
                "type": "string",
                "enum": [
                    "oxidative_lipid_peroxidation",
                    "microplastic_polymer_additive",
                    "environmental_clinical_probe",
                    "custom"
                ]
            },
            "default_mechanism": adduct_mechanism_schema()
        }
    })
}

fn adduct_item_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "properties": {
            "nucleophile": { "type": "string" },
            "custom_nucleophile": adduct_custom_nucleophile_schema(),
            "electrophile": { "type": "string" },
            "custom_electrophile": adduct_custom_electrophile_schema(),
            "mechanism": adduct_mechanism_schema(),
            "stoichiometry": { "type": "integer", "minimum": 1, "maximum": 6 },
            "max_isotope_offset": { "type": "integer", "minimum": 0, "maximum": 8 },
            "charge_states": {
                "type": "array",
                "minItems": 1,
                "maxItems": 9,
                "items": {
                    "type": "string",
                    "enum": ["neutral", "[M+H]+", "[M+2H]2+", "[M+3H]3+", "[M+4H]4+", "[M+5H]5+", "[M+6H]6+", "[M+Na]+", "[M-H]-"]
                }
            }
        }
    })
}

fn parse_dft_preset_str(raw: &str, tool: &str) -> Result<DftFunctionalPreset, AiError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "mpw1pw91_6311g2dp_chcl3" => Ok(DftFunctionalPreset::Mpw1pw91_6311g2dp_Chcl3),
        "mpw1pw91_6311g2dp_dmso" => Ok(DftFunctionalPreset::Mpw1pw91_6311g2dp_Dmso),
        "mpw1pw91_6311g2dp_gas" => Ok(DftFunctionalPreset::Mpw1pw91_6311g2dp_Gas),
        "wb97xd_def2tzvp_chcl3" => Ok(DftFunctionalPreset::Wb97xd_Def2Tzvp_Chcl3),
        "wb97xd_def2tzvp_dmso" => Ok(DftFunctionalPreset::Wb97xd_Def2Tzvp_Dmso),
        "b3lyp_6311g2dp_chcl3" => Ok(DftFunctionalPreset::B3lyp_6311g2dp_Chcl3),
        "pbe0_pcsseg2_chcl3" => Ok(DftFunctionalPreset::Pbe0_Pcsseg2_Chcl3),
        "custom" => Ok(DftFunctionalPreset::Custom),
        other => Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unsupported DFT preset `{other}`"),
        }),
    }
}

fn parse_qm_nuclei_list(
    args: &Value,
    key: &str,
    tool: &str,
    default: Vec<QmNucleus>,
) -> Result<Vec<QmNucleus>, AiError> {
    let Some(arr) = args.get(key).filter(|v| !v.is_null()) else {
        return Ok(default);
    };
    let Some(items) = arr.as_array() else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("`{key}` must be an array of nucleus labels"),
        });
    };
    let mut out = Vec::with_capacity(items.len());
    for (idx, item) in items.iter().enumerate() {
        let s = item.as_str().ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("`{key}[{idx}]` must be a string"),
        })?;
        let nuc = QmNucleus::parse(s).ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unsupported nucleus `{s}` at `{key}[{idx}]`"),
        })?;
        if !out.contains(&nuc) {
            out.push(nuc);
        }
    }
    Ok(out)
}

fn exec_generate_dft_giao_deck(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let tool = "generate_dft_giao_deck";
    let engine_raw = args
        .get("engine")
        .and_then(Value::as_str)
        .map(str::trim)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`engine` is required (orca, gaussian, or xtb_crest)".to_owned(),
        })?
        .to_ascii_lowercase();
    let engine = match engine_raw.as_str() {
        "orca" | "orca5" | "orca6" => QmEngine::Orca,
        "gaussian" | "gaussian16" => QmEngine::Gaussian,
        "xtb_crest" => QmEngine::XtbCrest,
        other => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "unsupported `engine` `{other}` (expected orca, orca5, orca6, gaussian, gaussian16, or xtb_crest)"
                ),
            });
        }
    };

    let preset_raw = args
        .get("preset")
        .and_then(Value::as_str)
        .unwrap_or("mpw1pw91_6311g2dp_chcl3");
    let preset = parse_dft_preset_str(preset_raw, tool)?;

    let custom_level = match args.get("custom_level").filter(|v| !v.is_null()) {
        None => None,
        Some(obj) => {
            let functional = obj
                .get("functional")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`custom_level.functional` is required".to_owned(),
                })?
                .to_owned();
            let basis = obj
                .get("basis")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`custom_level.basis` is required".to_owned(),
                })?
                .to_owned();
            let solvent = obj
                .get("solvent")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned);
            let solvent_model = match obj
                .get("solvent_model")
                .and_then(Value::as_str)
                .unwrap_or("smd")
                .to_ascii_lowercase()
                .as_str()
            {
                "smd" => SolventModel::Smd,
                "pcm" => SolventModel::Pcm,
                other => {
                    return Err(AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!("unsupported `custom_level.solvent_model` `{other}`"),
                    });
                }
            };
            Some(CustomDftLevel {
                functional,
                basis,
                solvent,
                solvent_model,
            })
        }
    };

    let title = args
        .get("title")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("bondsmith_nmr")
        .to_owned();

    let explicit_charge = args
        .get("charge")
        .and_then(Value::as_i64)
        .map(|v| v.clamp(-16, 16) as i32);
    let multiplicity = args
        .get("multiplicity")
        .and_then(Value::as_u64)
        .unwrap_or(1)
        .clamp(1, 16) as u32;
    let nprocs = args
        .get("nprocs")
        .and_then(Value::as_u64)
        .unwrap_or(4)
        .clamp(1, 256) as u32;
    let maxcore_mb = args
        .get("maxcore_mb")
        .and_then(Value::as_u64)
        .unwrap_or(2000)
        .clamp(128, 1_048_576) as u32;
    let compute_j_couplings = args
        .get("compute_j_couplings")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let nuclei = parse_qm_nuclei_list(&args, "nuclei", tool, vec![QmNucleus::H1, QmNucleus::C13])?;
    let extra_keywords: Vec<String> = args
        .get("extra_keywords")
        .and_then(Value::as_array)
        .map(|arr| {
            arr.iter()
                .filter_map(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .collect()
        })
        .unwrap_or_default();

    let mut conformer_method: Option<String> = None;
    let mut inferred_charge = 0i32;

    let (atoms, conformers): (Vec<QmAtom>, Vec<QmConformerGeometry>) =
        if let Some(atom_arr) = args.get("atoms").and_then(Value::as_array) {
            if atom_arr.is_empty() || atom_arr.len() > 512 {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`atoms` must contain between 1 and 512 atoms".to_owned(),
                });
            }
            let mut qm_atoms = Vec::with_capacity(atom_arr.len());
            let mut base_coords = Vec::with_capacity(atom_arr.len());
            for (idx, item) in atom_arr.iter().enumerate() {
                let element = item
                    .get("element")
                    .and_then(Value::as_str)
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!("`atoms[{idx}].element` is required"),
                    })?
                    .to_owned();
                let x = item
                    .get("x")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!("`atoms[{idx}].x` must be finite"),
                    })?;
                let y = item
                    .get("y")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!("`atoms[{idx}].y` must be finite"),
                    })?;
                let z = item
                    .get("z")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!("`atoms[{idx}].z` must be finite"),
                    })?;
                let scene_atom_id = item
                    .get("scene_atom_id")
                    .and_then(Value::as_str)
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToOwned::to_owned);
                qm_atoms.push(QmAtom {
                    element,
                    scene_atom_id,
                });
                base_coords.push([x, y, z]);
            }

            let confs = if let Some(conf_arr) = args.get("conformers").and_then(Value::as_array) {
                if conf_arr.is_empty() || conf_arr.len() > 64 {
                    return Err(AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: "`conformers` count must be in 1..=64".to_owned(),
                    });
                }
                let mut out_confs = Vec::with_capacity(conf_arr.len());
                for (cidx, citem) in conf_arr.iter().enumerate() {
                    let label = citem
                        .get("label")
                        .and_then(Value::as_str)
                        .map(str::trim)
                        .filter(|s| !s.is_empty())
                        .map(ToOwned::to_owned)
                        .unwrap_or_else(|| format!("conf_{}", cidx + 1));
                    let coord_arr = citem
                        .get("coordinates_angstrom")
                        .and_then(Value::as_array)
                        .ok_or_else(|| AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "`conformers[{cidx}].coordinates_angstrom` must be an array"
                            ),
                        })?;
                    if coord_arr.len() != atom_arr.len() {
                        return Err(AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "`conformers[{cidx}].coordinates_angstrom` length ({}) must equal `atoms` length ({})",
                                coord_arr.len(),
                                atom_arr.len()
                            ),
                        });
                    }
                    let mut coords = Vec::with_capacity(coord_arr.len());
                    for (aidx, triple) in coord_arr.iter().enumerate() {
                        let t = triple.as_array().ok_or_else(|| AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "`conformers[{cidx}].coordinates_angstrom[{aidx}]` must be [x, y, z]"
                            ),
                        })?;
                        if t.len() != 3 {
                            return Err(AiError::InvalidArgs {
                                tool: tool.to_owned(),
                                message: format!(
                                    "`conformers[{cidx}].coordinates_angstrom[{aidx}]` must have 3 coordinates"
                                ),
                            });
                        }
                        let mut xyz = [0.0_f64; 3];
                        for axis in 0..3 {
                            xyz[axis] = t[axis]
                                .as_f64()
                                .filter(|v| v.is_finite())
                                .ok_or_else(|| AiError::InvalidArgs {
                                    tool: tool.to_owned(),
                                    message: format!(
                                        "`conformers[{cidx}].coordinates_angstrom[{aidx}][{axis}]` must be finite"
                                    ),
                                })?;
                        }
                        coords.push(xyz);
                    }
                    out_confs.push(QmConformerGeometry {
                        label,
                        coordinates_angstrom: coords,
                    });
                }
                out_confs
            } else {
                vec![QmConformerGeometry {
                    label: "conf_1".to_owned(),
                    coordinates_angstrom: base_coords,
                }]
            };
            (qm_atoms, confs)
        } else if let Some(smiles) = args
            .get("smiles")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            if smiles.len() > crate::rdkit_gates::MAX_SMILES_BYTES {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "`smiles` length ({} bytes) exceeds maximum allowed ({} bytes)",
                        smiles.len(),
                        crate::rdkit_gates::MAX_SMILES_BYTES
                    ),
                });
            }
            let max_confs = args
                .get("max_conformers")
                .and_then(Value::as_u64)
                .unwrap_or(1)
                .clamp(1, 64) as usize;
            let seed = args
                .get("seed")
                .and_then(Value::as_u64)
                .unwrap_or(42)
                .min(u64::from(u32::MAX)) as u32;
            if let Ok(mol2d) = smiles_to_molecule2d(smiles) {
                inferred_charge = mol2d.net_charge;
            }
            let ensemble = generate_conformer_ensemble(smiles, max_confs, seed)
                .map_err(|e| AiError::Chemistry(format!("ETKDGv3 conformer generation failed: {e}")))?;
            conformer_method = Some(ensemble.method.clone());
            let first = ensemble
                .conformers
                .first()
                .ok_or_else(|| AiError::Chemistry("conformer ensemble was empty".to_owned()))?;
            let qm_atoms: Vec<QmAtom> = first
                .atoms
                .iter()
                .map(|a| QmAtom {
                    element: a.symbol.clone(),
                    scene_atom_id: Some(format!("a_{}", a.index + 1)),
                })
                .collect();
            let confs: Vec<QmConformerGeometry> = ensemble
                .conformers
                .iter()
                .enumerate()
                .map(|(idx, c)| QmConformerGeometry {
                    label: format!("conf_{}", idx + 1),
                    coordinates_angstrom: c.atoms.iter().map(|a| [a.x, a.y, a.z]).collect(),
                })
                .collect();
            (qm_atoms, confs)
        } else {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "supply either `smiles` or explicit 3D `atoms`".to_owned(),
            });
        };

    let req = DftDeckRequest {
        title: title.clone(),
        engine,
        preset,
        custom_level,
        atoms,
        conformers,
        charge: explicit_charge.unwrap_or(inferred_charge),
        multiplicity,
        nprocs,
        maxcore_mb,
        compute_j_couplings,
        nuclei,
        extra_keywords,
    };

    let decks = generate_ensemble_dft_decks(&req)
        .map_err(|e| AiError::Nmr(format!("DFT-GIAO deck generation failed: {e}")))?;

    let mut written_path: Option<String> = None;
    let mut raw_sha256: Option<String> = None;
    if let Some(out_raw) = args
        .get("output_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        if decks.len() > 1 {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`output_path` supports writing a single conformer deck (`max_conformers: 1`); omit `output_path` to receive multi-conformer decks inline".to_owned(),
            });
        }
        let overwrite = args
            .get("overwrite")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let out_path = Path::new(out_raw);
        let allowed_exts: &[&str] = match engine {
            QmEngine::Orca => &["inp"],
            QmEngine::Gaussian => &["gjf", "com"],
            QmEngine::XtbCrest => &["xyz"],
        };
        let ext_ok = out_path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| {
                allowed_exts
                    .iter()
                    .any(|allowed| e.eq_ignore_ascii_case(allowed))
            });
        if !ext_ok {
            let expected = allowed_exts
                .iter()
                .map(|e| format!(".{e}"))
                .collect::<Vec<_>>()
                .join(", ");
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "`output_path` for {:?} must end with one of: {expected}",
                    engine
                ),
            });
        }
        let resolved_out = resolve_workspace_path(ctx, out_path, false)?;
        validate_export_path_no_symlinks(tool, &resolved_out, out_raw)?;
        if let Some(ref allowed_dir) = ctx.allowed_export_dir {
            ensure_path_within_dir(tool, &resolved_out, allowed_dir)?;
        }
        let bytes = decks[0].deck.as_bytes();
        let redacted_out = redact_path_for_privacy(&resolved_out, ctx);
        write_export_file_safely(tool, &resolved_out, &redacted_out, bytes, overwrite)
            .map_err(|e| redact_ai_error_for_privacy(e, ctx, &[&resolved_out]))?;
        raw_sha256 = Some(sha256_hex(bytes));
        written_path = Some(redacted_out);
    }

    let first_deck = &decks[0];
    let summary = format!(
        "Generated {} {:?} DFT-GIAO deck(s) ({}, {} atoms{})",
        decks.len(),
        engine,
        preset.label(),
        first_deck.atom_map.len(),
        written_path
            .as_deref()
            .map(|p| format!(", written to {p}"))
            .unwrap_or_default()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "engine": first_deck.engine,
            "preset": first_deck.preset,
            "title": title,
            "conformer_count": decks.len(),
            "conformer_method": conformer_method,
            "file_name": first_deck.file_name,
            "deck": first_deck.deck,
            "atom_map": first_deck.atom_map,
            "commands": first_deck.commands,
            "warnings": first_deck.warnings,
            "decks": decks,
            "written_path": written_path,
            "raw_sha256": raw_sha256,
        }),
        mutated_scene: None,
        summary,
    })
}

fn read_bounded_utf8_file(
    path: &Path,
    max_bytes: usize,
    tool: &str,
    ctx: &ToolContext,
) -> Result<String, AiError> {
    let display = redact_path_for_privacy(path, ctx);
    let file = std::fs::File::open(path).map_err(|e| {
        let inner = redact_error_message_for_privacy(&e.to_string(), ctx, &[path]);
        AiError::Nmr(format!("failed to open `{display}`: {inner}"))
    })?;
    let mut buf = Vec::new();
    let mut handle = file.take((max_bytes as u64).saturating_add(1));
    handle.read_to_end(&mut buf).map_err(|e| {
        let inner = redact_error_message_for_privacy(&e.to_string(), ctx, &[path]);
        AiError::Nmr(format!("failed to read `{display}`: {inner}"))
    })?;
    if buf.len() > max_bytes {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "file `{display}` exceeds maximum QM output size ({max_bytes} bytes)"
            ),
        });
    }
    String::from_utf8(buf).map_err(|_| AiError::InvalidArgs {
        tool: tool.to_owned(),
        message: format!("file `{display}` is not valid UTF-8 text"),
    })
}

fn parse_qm_text_with_engine(
    text: &str,
    label: &str,
    engine_hint: &str,
) -> Result<Vec<ParsedQmConformer>, AiError> {
    let parsed: Vec<ParsedQmConformer> = match engine_hint {
        "orca" => {
            let mut c = parse_orca_nmr_output(text)
                .map_err(|e| AiError::Nmr(format!("ORCA NMR output parse failed ({label}): {e}")))?;
            if c.label.is_empty() {
                c.label = label.to_owned();
            }
            vec![c]
        }
        "gaussian" => {
            let mut c = parse_gaussian_nmr_output(text).map_err(|e| {
                AiError::Nmr(format!("Gaussian NMR output parse failed ({label}): {e}"))
            })?;
            if c.label.is_empty() {
                c.label = label.to_owned();
            }
            vec![c]
        }
        "xtb_crest" => parse_xtb_ensemble_xyz(text)
            .map_err(|e| AiError::Nmr(format!("xTB/CREST ensemble parse failed ({label}): {e}")))?,
        _ => {
            // Auto-detect ORCA -> Gaussian -> xTB/CREST XYZ ensemble.
            if text.contains("CHEMICAL SHIELDING SUMMARY")
                || text.contains("O   R   C   A")
                || text.contains("ORCA TERMINATED NORMALLY")
            {
                let mut c = parse_orca_nmr_output(text).map_err(|e| {
                    AiError::Nmr(format!("ORCA NMR output parse failed ({label}): {e}"))
                })?;
                if c.label.is_empty() {
                    c.label = label.to_owned();
                }
                vec![c]
            } else if text.contains("SCF GIAO Magnetic shielding tensor")
                || text.contains("Entering Gaussian System")
                || text.contains("Normal termination of Gaussian")
            {
                let mut c = parse_gaussian_nmr_output(text).map_err(|e| {
                    AiError::Nmr(format!("Gaussian NMR output parse failed ({label}): {e}"))
                })?;
                if c.label.is_empty() {
                    c.label = label.to_owned();
                }
                vec![c]
            } else if let Ok(mut c) = parse_orca_nmr_output(text) {
                if c.label.is_empty() {
                    c.label = label.to_owned();
                }
                vec![c]
            } else if let Ok(mut c) = parse_gaussian_nmr_output(text) {
                if c.label.is_empty() {
                    c.label = label.to_owned();
                }
                vec![c]
            } else {
                parse_xtb_ensemble_xyz(text).map_err(|e| {
                    AiError::Nmr(format!(
                        "could not parse `{label}` as ORCA, Gaussian, or xTB/CREST output: {e}"
                    ))
                })?
            }
        }
    };
    Ok(parsed)
}

fn parse_dp4_level_str(raw: &str, field: &str, tool: &str) -> Result<Dp4Level, AiError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "b3lyp631_gas" => Ok(Dp4Level::B3lyp631Gas),
        "b3lyp6311_gas" => Ok(Dp4Level::B3lyp6311Gas),
        "b3lyp631_pcm" => Ok(Dp4Level::B3lyp631Pcm),
        "b3lyp6311_pcm" => Ok(Dp4Level::B3lyp6311Pcm),
        "mpw1pw91631_gas" => Ok(Dp4Level::Mpw1pw91631Gas),
        "mpw1pw916311_gas" => Ok(Dp4Level::Mpw1pw916311Gas),
        "mpw1pw91631_pcm" => Ok(Dp4Level::Mpw1pw91631Pcm),
        "mpw1pw916311_pcm" => Ok(Dp4Level::Mpw1pw916311Pcm),
        other => Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unsupported `{field}` `{other}`"),
        }),
    }
}

fn exec_analyze_dft_giao_nmr(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let tool = "analyze_dft_giao_nmr";
    let engine_hint = args
        .get("engine")
        .and_then(Value::as_str)
        .map(str::trim)
        .unwrap_or("auto")
        .to_ascii_lowercase();
    let preset = parse_dft_preset_str(
        args.get("preset")
            .and_then(Value::as_str)
            .unwrap_or("mpw1pw91_6311g2dp_chcl3"),
        tool,
    )?;
    let temp_k = args
        .get("temp_k")
        .and_then(Value::as_f64)
        .unwrap_or(DFT_DEFAULT_TEMP_K);
    if !temp_k.is_finite() || !(50.0..=1000.0).contains(&temp_k) {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`temp_k` must be finite and within 50.0..=1000.0 K".to_owned(),
        });
    }
    let max_rel_energy_kcal_mol = match args
        .get("max_rel_energy_kcal_mol")
        .filter(|v| !v.is_null())
    {
        None => None,
        Some(v) => {
            let cut = v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`max_rel_energy_kcal_mol` must be finite and >= 0".to_owned(),
                })?;
            Some(cut)
        }
    };
    let energy_source = match args
        .get("energy_source")
        .and_then(Value::as_str)
        .unwrap_or("auto")
        .to_ascii_lowercase()
        .as_str()
    {
        "auto" => EnergySource::Auto,
        "gibbs" => EnergySource::Gibbs,
        "electronic" => EnergySource::Electronic,
        other => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("unsupported `energy_source` `{other}`"),
            });
        }
    };

    let shielding_level = match args.get("shielding_level").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => {
            let raw = v.as_str().ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`shielding_level` must be a string".to_owned(),
            })?;
            Some(parse_dp4_level_str(raw, "shielding_level", tool)?)
        }
    };

    const MAX_QM_BATCH_INPUTS: usize = 64;
    const MAX_QM_TOTAL_INPUT_BYTES: usize = 64 * 1024 * 1024;
    const ALLOWED_QM_OUTPUT_EXTS: &[&str] = &["out", "log", "xyz", "txt", "orca", "g16", "fchk"];

    let output_texts_arr = args.get("output_texts").and_then(Value::as_array);
    let output_paths_arr = args.get("output_paths").and_then(Value::as_array);
    let texts_len = output_texts_arr.map_or(0, Vec::len);
    let paths_len = output_paths_arr.map_or(0, Vec::len);
    let total_inputs = texts_len.saturating_add(paths_len);
    if total_inputs > MAX_QM_BATCH_INPUTS {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "total QM output inputs ({total_inputs}) exceeds maximum allowed ({MAX_QM_BATCH_INPUTS})"
            ),
        });
    }

    let mut parsed_conformers: Vec<ParsedQmConformer> = Vec::new();
    let mut warnings: Vec<String> = Vec::new();
    let mut total_input_bytes: usize = 0;

    if let Some(texts) = output_texts_arr {
        for (idx, item) in texts.iter().enumerate() {
            let text = item.as_str().ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`output_texts[{idx}]` must be a string"),
            })?;
            total_input_bytes = total_input_bytes.saturating_add(text.len());
            if total_input_bytes > MAX_QM_TOTAL_INPUT_BYTES {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "cumulative QM input size exceeds maximum allowed ({MAX_QM_TOTAL_INPUT_BYTES} bytes)"
                    ),
                });
            }
        }
        for (idx, item) in texts.iter().enumerate() {
            let text = item.as_str().unwrap_or_default();
            let label = format!("text_{}", idx + 1);
            let parsed = parse_qm_text_with_engine(text, &label, &engine_hint)?;
            if parsed_conformers.len().saturating_add(parsed.len()) > MAX_QM_CONFORMERS {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "total parsed conformers exceeds maximum allowed ({MAX_QM_CONFORMERS})"
                    ),
                });
            }
            parsed_conformers.extend(parsed);
        }
    }

    if let Some(paths) = output_paths_arr {
        for (idx, item) in paths.iter().enumerate() {
            let raw_path = item
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`output_paths[{idx}]` must be a non-empty path string"),
                })?;
            let req_path = Path::new(raw_path);
            let ext_ok = req_path
                .extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| {
                    ALLOWED_QM_OUTPUT_EXTS
                        .iter()
                        .any(|allowed| e.eq_ignore_ascii_case(allowed))
                });
            if !ext_ok {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "`output_paths[{idx}]` must have a supported QM output extension (.out, .log, .xyz, .txt, .orca, .g16, .fchk)"
                    ),
                });
            }
            let resolved = resolve_workspace_path(ctx, req_path, true)?;
            if !resolved.is_file() {
                let display = redact_path_for_privacy(&resolved, ctx);
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`output_paths[{idx}]` (`{display}`) must be a regular file"),
                });
            }
            let remaining_budget = MAX_QM_TOTAL_INPUT_BYTES.saturating_sub(total_input_bytes);
            let read_limit = MAX_QM_OUTPUT_BYTES.min(remaining_budget);
            let text = read_bounded_utf8_file(&resolved, read_limit, tool, ctx)?;
            total_input_bytes = total_input_bytes.saturating_add(text.len());
            if total_input_bytes > MAX_QM_TOTAL_INPUT_BYTES {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "cumulative QM input size exceeds maximum allowed ({MAX_QM_TOTAL_INPUT_BYTES} bytes)"
                    ),
                });
            }
            let label = redact_path_for_privacy(&resolved, ctx);
            let parsed = parse_qm_text_with_engine(&text, &label, &engine_hint)?;
            if parsed_conformers.len().saturating_add(parsed.len()) > MAX_QM_CONFORMERS {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "total parsed conformers exceeds maximum allowed ({MAX_QM_CONFORMERS})"
                    ),
                });
            }
            parsed_conformers.extend(parsed);
        }
    }

    let has_dp4 = args
        .get("dp4_candidates")
        .and_then(Value::as_array)
        .is_some_and(|a| !a.is_empty());

    if parsed_conformers.is_empty() && !has_dp4 {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "supply at least one of `output_texts`, `output_paths`, or `dp4_candidates`"
                .to_owned(),
        });
    }

    let mut boltzmann_report = None;
    let mut xtb_populations: Option<Vec<Value>> = None;

    if !parsed_conformers.is_empty() {
        let any_shieldings = parsed_conformers.iter().any(|c| !c.shieldings.is_empty());
        if any_shieldings {
            let symmetry_groups: Vec<Vec<usize>> = match args
                .get("symmetry_groups")
                .and_then(Value::as_array)
            {
                None => Vec::new(),
                Some(groups) => {
                    let mut out = Vec::with_capacity(groups.len());
                    for (gidx, g) in groups.iter().enumerate() {
                        let arr = g.as_array().ok_or_else(|| AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!("`symmetry_groups[{gidx}]` must be an array"),
                        })?;
                        let mut grp = Vec::with_capacity(arr.len());
                        for val in arr {
                            let idx1 = val.as_u64().filter(|&x| x >= 1).ok_or_else(|| {
                                AiError::InvalidArgs {
                                    tool: tool.to_owned(),
                                    message: format!(
                                        "`symmetry_groups[{gidx}]` entries must be >= 1"
                                    ),
                                }
                            })? as usize;
                            grp.push(idx1);
                        }
                        out.push(grp);
                    }
                    out
                }
            };
            let nuclei = parse_qm_nuclei_list(&args, "nuclei", tool, Vec::new())?;
            let scaling_overrides: Vec<LinearScalingParams> = match args
                .get("scaling_overrides")
                .and_then(Value::as_array)
            {
                None => Vec::new(),
                Some(arr) => {
                    let mut out = Vec::with_capacity(arr.len());
                    for (idx, item) in arr.iter().enumerate() {
                        let nuc_str =
                            item.get("nucleus").and_then(Value::as_str).ok_or_else(|| {
                                AiError::InvalidArgs {
                                    tool: tool.to_owned(),
                                    message: format!("`scaling_overrides[{idx}].nucleus` required"),
                                }
                            })?;
                        let nucleus = QmNucleus::parse(nuc_str).ok_or_else(|| {
                            AiError::InvalidArgs {
                                tool: tool.to_owned(),
                                message: format!("unsupported nucleus `{nuc_str}`"),
                            }
                        })?;
                        let slope = item
                            .get("slope")
                            .and_then(Value::as_f64)
                            .filter(|v| v.is_finite())
                            .ok_or_else(|| AiError::InvalidArgs {
                                tool: tool.to_owned(),
                                message: format!("`scaling_overrides[{idx}].slope` must be finite"),
                            })?;
                        let intercept = item
                            .get("intercept")
                            .and_then(Value::as_f64)
                            .filter(|v| v.is_finite())
                            .ok_or_else(|| AiError::InvalidArgs {
                                tool: tool.to_owned(),
                                message: format!(
                                    "`scaling_overrides[{idx}].intercept` must be finite"
                                ),
                            })?;
                        let reference_compound = item
                            .get("reference_compound")
                            .and_then(Value::as_str)
                            .unwrap_or("TMS")
                            .to_owned();
                        out.push(LinearScalingParams {
                            nucleus,
                            slope,
                            intercept,
                            reference_compound,
                            provenance: ScalingProvenance::UserSupplied,
                            source: "user-supplied override".to_owned(),
                        });
                    }
                    out
                }
            };
            let experimental_shifts: Vec<ExperimentalShift> = match args
                .get("experimental_shifts")
                .and_then(Value::as_array)
            {
                None => Vec::new(),
                Some(arr) => {
                    let mut out = Vec::with_capacity(arr.len());
                    for (idx, item) in arr.iter().enumerate() {
                        let atom_index = item
                            .get("atom_index")
                            .and_then(Value::as_u64)
                            .filter(|&x| x >= 1)
                            .ok_or_else(|| AiError::InvalidArgs {
                                tool: tool.to_owned(),
                                message: format!(
                                    "`experimental_shifts[{idx}].atom_index` must be >= 1"
                                ),
                            })? as usize;
                        let shift_ppm = item
                            .get("shift_ppm")
                            .and_then(Value::as_f64)
                            .filter(|v| v.is_finite())
                            .ok_or_else(|| AiError::InvalidArgs {
                                tool: tool.to_owned(),
                                message: format!(
                                    "`experimental_shifts[{idx}].shift_ppm` must be finite"
                                ),
                            })?;
                        out.push(ExperimentalShift {
                            atom_index,
                            shift_ppm,
                        });
                    }
                    out
                }
            };

            let opts = BoltzmannNmrOptions {
                preset,
                temperature_k: temp_k,
                max_rel_energy_kcal_mol,
                energy_source,
                symmetry_groups,
                nuclei,
                scaling_overrides,
                experimental_shifts,
            };
            let report = compute_boltzmann_dft_nmr(&parsed_conformers, &opts)
                .map_err(|e| AiError::Nmr(format!("Boltzmann DFT NMR averaging failed: {e}")))?;
            warnings.extend(report.warnings.clone());
            boltzmann_report = Some(report);
        } else {
            // xTB/CREST geometry ensemble without GIAO shieldings: report Boltzmann populations.
            if parsed_conformers.len() > MAX_QM_CONFORMERS {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "total parsed conformers ({}) exceeds maximum allowed ({MAX_QM_CONFORMERS})",
                        parsed_conformers.len()
                    ),
                });
            }
            let energies_kcal: Vec<f64> = parsed_conformers
                .iter()
                .map(|c| {
                    c.relative_energy_kcal_mol.unwrap_or_else(|| {
                        c.electronic_energy_hartree
                            .map(|h| h * HARTREE_TO_KCAL_MOL)
                            .unwrap_or(0.0)
                    })
                })
                .collect();
            let min_e = energies_kcal
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min);
            let weights = boltzmann_weights_at_temperature(&energies_kcal, temp_k);
            let pops: Vec<Value> = parsed_conformers
                .iter()
                .zip(energies_kcal)
                .zip(weights)
                .map(|((c, e), w)| {
                    json!({
                        "label": c.label,
                        "atom_count": c.elements.len(),
                        "electronic_energy_hartree": c.electronic_energy_hartree,
                        "relative_energy_kcal_mol": round4((e - min_e).max(0.0)),
                        "weight": round4(w),
                    })
                })
                .collect();
            warnings.push(
                "xTB/CREST outputs provide conformer geometries and energies without GIAO magnetic shieldings; run ORCA or Gaussian on these conformers for DFT NMR chemical shifts."
                    .to_owned(),
            );
            xtb_populations = Some(pops);
        }
    }

    let dp4_report = if let Some(dp4_arr) = args.get("dp4_candidates").and_then(Value::as_array) {
        let mut dp4_inputs = Vec::with_capacity(dp4_arr.len());
        for (cidx, citem) in dp4_arr.iter().enumerate() {
            let label = citem
                .get("label")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`dp4_candidates[{cidx}].label` is required"),
                })?
                .to_owned();
            let obs_arr = citem
                .get("observations")
                .and_then(Value::as_array)
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`dp4_candidates[{cidx}].observations` must be an array"),
                })?;
            let mut observations = Vec::with_capacity(obs_arr.len());
            for (oidx, oitem) in obs_arr.iter().enumerate() {
                let nuc_raw = oitem.get("nucleus").and_then(Value::as_str).ok_or_else(|| {
                    AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "`dp4_candidates[{cidx}].observations[{oidx}].nucleus` required"
                        ),
                    }
                })?;
                let nucleus = match QmNucleus::parse(nuc_raw) {
                    Some(n @ (QmNucleus::H1 | QmNucleus::C13)) => n,
                    _ => {
                        return Err(AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "`dp4_candidates[{cidx}].observations[{oidx}].nucleus` must be 1H or 13C"
                            ),
                        });
                    }
                };
                let hybridization = match oitem
                    .get("hybridization")
                    .and_then(Value::as_str)
                    .unwrap_or("")
                    .to_ascii_lowercase()
                    .as_str()
                {
                    "sp2" => Dp4Hybridization::Sp2,
                    "sp3" => Dp4Hybridization::Sp3,
                    other => {
                        return Err(AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "invalid hybridization `{other}` at `dp4_candidates[{cidx}].observations[{oidx}]` (expected sp2 or sp3)"
                            ),
                        });
                    }
                };
                let experimental_ppm = oitem
                    .get("experimental_ppm")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "`dp4_candidates[{cidx}].observations[{oidx}].experimental_ppm` must be finite"
                        ),
                    })?;
                let shielding = oitem.get("shielding_ppm").and_then(Value::as_f64);
                let unscaled = oitem.get("unscaled_shift_ppm").and_then(Value::as_f64);
                let computed = match (shielding, unscaled) {
                    (Some(s), None) if s.is_finite() => Dp4Computed::Shielding(s),
                    (None, Some(u)) if u.is_finite() => Dp4Computed::UnscaledShift(u),
                    _ => {
                        return Err(AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "`dp4_candidates[{cidx}].observations[{oidx}]` must supply exactly one finite `shielding_ppm` or `unscaled_shift_ppm`"
                            ),
                        });
                    }
                };
                observations.push(Dp4Observation {
                    nucleus,
                    hybridization,
                    experimental_ppm,
                    computed,
                });
            }
            dp4_inputs.push(Dp4CandidateInput {
                label,
                observations,
            });
        }
        let level = parse_dp4_level_str(
            args.get("dp4_level")
                .and_then(Value::as_str)
                .unwrap_or("mpw1pw91631_pcm"),
            "dp4_level",
            tool,
        )?;
        let tms = match args.get("dp4_tms").filter(|v| !v.is_null()) {
            None => None,
            Some(obj) => {
                let h_ppm = obj
                    .get("h_ppm")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: "`dp4_tms.h_ppm` must be finite".to_owned(),
                    })?;
                let c_ppm = obj
                    .get("c_ppm")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: "`dp4_tms.c_ppm` must be finite".to_owned(),
                    })?;
                Some(TmsShielding { h_ppm, c_ppm })
            }
        };
        let dp4_opts = Dp4Options {
            level,
            tms,
            shielding_preset: if boltzmann_report.is_some() {
                Some(preset)
            } else {
                None
            },
            shielding_level,
            ..Dp4Options::default()
        };
        let rep = score_dp4_plus(&dp4_inputs, &dp4_opts)
            .map_err(|e| AiError::Nmr(format!("DP4+ probability scoring failed: {e}")))?;
        warnings.extend(rep.warnings.clone());
        Some(rep)
    } else {
        None
    };

    let summary = match (&boltzmann_report, &dp4_report, &xtb_populations) {
        (Some(b), Some(d), _) => format!(
            "Analyzed {} QM conformer(s) at {:.2} K ({} Boltzmann shifts) and ranked {} DP4+ candidates (best: {})",
            parsed_conformers.len(),
            temp_k,
            b.shifts.len(),
            d.candidates.len(),
            d.best_label
        ),
        (Some(b), None, _) => format!(
            "Analyzed {} QM conformer(s) at {:.2} K: {} Boltzmann-averaged shifts ({})",
            parsed_conformers.len(),
            temp_k,
            b.shifts.len(),
            b.preset.label()
        ),
        (None, Some(d), _) => format!(
            "Scored {} diastereomer candidates with DP4+ ({}): best = {}",
            d.candidates.len(),
            d.parameter_level,
            d.best_label
        ),
        (None, None, Some(pops)) => format!(
            "Parsed {} xTB/CREST conformer(s) and computed Boltzmann populations at {:.2} K",
            pops.len(),
            temp_k
        ),
        (None, None, None) => "Analyzed DFT-GIAO NMR inputs".to_owned(),
    };

    Ok(ToolExecutionOutput {
        result: json!({
            "parsed_conformer_count": parsed_conformers.len(),
            "boltzmann_report": boltzmann_report,
            "xtb_populations": xtb_populations,
            "dp4_report": dp4_report,
            "warnings": warnings,
        }),
        mutated_scene: None,
        summary,
    })
}

fn exec_predict_nmr_3d_forward(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let tool = "predict_nmr_3d_forward";
    let smiles = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`smiles` is required and must be non-empty".to_owned(),
        })?;
    let max_conformers = args
        .get("max_conformers")
        .and_then(Value::as_u64)
        .unwrap_or(16)
        .clamp(1, 128) as usize;
    let seed = args
        .get("seed")
        .and_then(Value::as_u64)
        .unwrap_or(42)
        .min(u64::from(u32::MAX)) as u32;
    let solvent_raw = args
        .get("solvent")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("CDCl3");
    let solvent = parse_solvent(solvent_raw).unwrap_or(Solvent::CdCl3);
    let temp_k = args
        .get("temp_k")
        .and_then(Value::as_f64)
        .unwrap_or(FORWARD_3D_DEFAULT_TEMP_K);
    if !temp_k.is_finite() || !(50.0..=1000.0).contains(&temp_k) {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`temp_k` must be finite and within 50.0..=1000.0 K".to_owned(),
        });
    }
    let nuclei: Vec<Nucleus3D> = match args.get("nuclei").and_then(Value::as_array) {
        None => Nucleus3D::ALL.to_vec(),
        Some(arr) => {
            if arr.is_empty() {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`nuclei` must be non-empty when provided".to_owned(),
                });
            }
            let mut out = Vec::with_capacity(arr.len());
            for (idx, item) in arr.iter().enumerate() {
                let s = item.as_str().ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`nuclei[{idx}]` must be a string"),
                })?;
                let nuc = match s.trim().to_ascii_uppercase().as_str() {
                    "1H" | "H1" | "H" => Nucleus3D::H1,
                    "13C" | "C13" | "C" => Nucleus3D::C13,
                    "19F" | "F19" | "F" => Nucleus3D::F19,
                    "31P" | "P31" | "P" => Nucleus3D::P31,
                    "15N" | "N15" | "N" => Nucleus3D::N15,
                    other => {
                        return Err(AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!(
                                "unsupported 3D forward NMR nucleus `{other}` (expected 1H, 13C, 19F, 31P, or 15N)"
                            ),
                        });
                    }
                };
                if !out.contains(&nuc) {
                    out.push(nuc);
                }
            }
            out
        }
    };
    let include_couplings = args
        .get("include_couplings")
        .and_then(Value::as_bool)
        .unwrap_or(true);
    let include_per_conformer = args
        .get("include_per_conformer")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let (ensemble, report) = predict_nmr_3d_from_smiles(
        smiles,
        max_conformers,
        seed,
        solvent,
        temp_k,
        nuclei,
        include_couplings,
        include_per_conformer,
    )?;

    let summary = format!(
        "Predicted 3D forward NMR for `{smiles}` ({}, {} conformer(s) at {:.2} K): {} atomic shifts, {} vicinal Karplus couplings, {} aromatic ring(s)",
        ensemble.method,
        ensemble.conformers.len(),
        report.temperature_k,
        report.shifts.len(),
        report.couplings.len(),
        report.aromatic_rings.len()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "smiles": smiles,
            "conformer_method": ensemble.method,
            "conformer_count": ensemble.conformers.len(),
            "solvent": format!("{:?}", report.solvent),
            "temperature_k": report.temperature_k,
            "conformer_weights": report.conformer_weights,
            "shifts": report.shifts,
            "couplings": report.couplings,
            "aromatic_rings": report.aromatic_rings,
            "warnings": report.warnings,
        }),
        mutated_scene: None,
        summary,
    })
}

fn parse_esi_charge_state_str(raw: &str, tool: &str) -> Result<EsiChargeState, AiError> {
    match raw.trim() {
        "neutral" | "Neutral" | "M" => Ok(EsiChargeState::Neutral),
        "[M+H]+" | "M+H" | "1+" | "+1" => Ok(EsiChargeState::Protonated(1)),
        "[M+2H]2+" | "2+" | "+2" => Ok(EsiChargeState::Protonated(2)),
        "[M+3H]3+" | "3+" | "+3" => Ok(EsiChargeState::Protonated(3)),
        "[M+4H]4+" | "4+" | "+4" => Ok(EsiChargeState::Protonated(4)),
        "[M+5H]5+" | "5+" | "+5" => Ok(EsiChargeState::Protonated(5)),
        "[M+6H]6+" | "6+" | "+6" => Ok(EsiChargeState::Protonated(6)),
        "[M+Na]+" | "M+Na" | "Na+" => Ok(EsiChargeState::Sodiated),
        "[M-H]-" | "M-H" | "1-" | "-1" => Ok(EsiChargeState::Deprotonated),
        other => Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unsupported ESI charge state `{other}`"),
        }),
    }
}

fn parse_adduct_mechanism_obj(obj: &Value, tool: &str) -> Result<AdductMechanism, AiError> {
    let kind = obj
        .get("kind")
        .and_then(Value::as_str)
        .map(str::trim)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`mechanism.kind` is required".to_owned(),
        })?
        .to_ascii_lowercase();
    let leaving_group = obj
        .get("leaving_group")
        .and_then(Value::as_str)
        .map(str::trim)
        .unwrap_or("")
        .to_owned();
    let bridging_loss = obj
        .get("bridging_loss")
        .and_then(Value::as_str)
        .map(str::trim)
        .unwrap_or("")
        .to_owned();
    match kind.as_str() {
        "michael_addition" => Ok(AdductMechanism::MichaelAddition),
        "epoxide_ring_opening" => Ok(AdductMechanism::EpoxideRingOpening),
        "schiff_base_imine" => Ok(AdductMechanism::SchiffBaseImine),
        "acylation_esterification" => Ok(AdductMechanism::AcylationEsterification { leaving_group }),
        "sn2_alkylation" => Ok(AdductMechanism::Sn2Alkylation { leaving_group }),
        "crosslink" => Ok(AdductMechanism::Crosslink { bridging_loss }),
        other => Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unsupported `mechanism.kind` `{other}`"),
        }),
    }
}

fn parse_adduct_panel_str(raw: &str, tool: &str) -> Result<AdductPanelKind, AiError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "dna_adductome" => Ok(AdductPanelKind::DnaAdductome),
        "microplastic_polymer_additives" => Ok(AdductPanelKind::MicroplasticPolymerAdditives),
        "oxidative_lipid_stress" => Ok(AdductPanelKind::OxidativeLipidStress),
        "protein_cysteine_probes" => Ok(AdductPanelKind::ProteinCysteineProbes),
        other => Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unsupported adduct `panel` `{other}`"),
        }),
    }
}

fn build_adduct_spec_from_json(
    obj: &Value,
    tool: &str,
) -> Result<spectra_io::adductome::CovalentAdductSpec, AiError> {
    let nucleophile: NucleophileInput = if let Some(cn) = obj.get("custom_nucleophile").filter(|v| !v.is_null()) {
        let name = cn
            .get("name")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`custom_nucleophile.name` is required".to_owned(),
            })?
            .to_owned();
        let formula_raw = cn
            .get("formula")
            .and_then(Value::as_str)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`custom_nucleophile.formula` is required".to_owned(),
            })?;
        let formula = parse_adduct_formula(formula_raw)
            .map_err(|e| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("invalid `custom_nucleophile.formula`: {e}"),
            })?;
        let smiles = cn
            .get("smiles")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned);
        let class = match cn
            .get("class")
            .and_then(Value::as_str)
            .unwrap_or("custom")
            .to_ascii_lowercase()
            .as_str()
        {
            "protein_peptide" => NucleophileClass::ProteinPeptide,
            "dna_nucleoside" => NucleophileClass::DnaNucleoside,
            "dna_depurinated_base" => NucleophileClass::DnaDepurinatedBase,
            "rna_nucleoside" => NucleophileClass::RnaNucleoside,
            "custom" => NucleophileClass::Custom,
            other => {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("unsupported `custom_nucleophile.class` `{other}`"),
                });
            }
        };
        let diagnostic_neutral_losses_da =
            parse_finite_f64_vec(cn, "diagnostic_neutral_losses_da", tool, 32)?;
        let diagnostic_product_ions_mz =
            parse_finite_f64_vec(cn, "diagnostic_product_ions_mz", tool, 32)?;
        NucleophileInput::Custom(CustomNucleophile {
            name,
            formula,
            smiles,
            class,
            diagnostic_neutral_losses_da,
            diagnostic_product_ions_mz,
        })
    } else if let Some(nuc_str) = obj
        .get("nucleophile")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let preset = lookup_nucleophile(nuc_str).ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unknown built-in `nucleophile` preset `{nuc_str}`"),
        })?;
        NucleophileInput::Builtin(preset.site)
    } else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "supply `nucleophile` or `custom_nucleophile`".to_owned(),
        });
    };

    let electrophile: ElectrophileInput = if let Some(ce) = obj.get("custom_electrophile").filter(|v| !v.is_null()) {
        let name = ce
            .get("name")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`custom_electrophile.name` is required".to_owned(),
            })?
            .to_owned();
        let formula_raw = ce
            .get("formula")
            .and_then(Value::as_str)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`custom_electrophile.formula` is required".to_owned(),
            })?;
        let formula = parse_adduct_formula(formula_raw).map_err(|e| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("invalid `custom_electrophile.formula`: {e}"),
        })?;
        let smiles = ce
            .get("smiles")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned);
        let category = match ce
            .get("category")
            .and_then(Value::as_str)
            .unwrap_or("custom")
            .to_ascii_lowercase()
            .as_str()
        {
            "oxidative_lipid_peroxidation" => ElectrophileCategory::OxidativeLipidPeroxidation,
            "microplastic_polymer_additive" => ElectrophileCategory::MicroplasticPolymerAdditive,
            "environmental_clinical_probe" => ElectrophileCategory::EnvironmentalClinicalProbe,
            "custom" => ElectrophileCategory::Custom,
            other => {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("unsupported `custom_electrophile.category` `{other}`"),
                });
            }
        };
        let default_mechanism = match ce.get("default_mechanism").filter(|v| !v.is_null()) {
            Some(m) => parse_adduct_mechanism_obj(m, tool)?,
            None => AdductMechanism::MichaelAddition,
        };
        ElectrophileInput::Custom(CustomElectrophile {
            name,
            formula,
            smiles,
            category,
            default_mechanism,
        })
    } else if let Some(elec_str) = obj
        .get("electrophile")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        if lookup_electrophile(elec_str).is_none() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("unknown built-in `electrophile` preset `{elec_str}`"),
            });
        }
        ElectrophileInput::Builtin(elec_str.to_owned())
    } else {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "supply `electrophile` or `custom_electrophile`".to_owned(),
        });
    };

    let mechanism = match obj.get("mechanism").filter(|v| !v.is_null()) {
        Some(m) => Some(parse_adduct_mechanism_obj(m, tool)?),
        None => None,
    };
    let stoichiometry = obj
        .get("stoichiometry")
        .and_then(Value::as_u64)
        .unwrap_or(1);
    if stoichiometry == 0 || stoichiometry > u64::from(MAX_ADDUCT_STOICHIOMETRY) {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("`stoichiometry` must be in 1..={MAX_ADDUCT_STOICHIOMETRY}"),
        });
    }
    let max_isotope_offset = obj
        .get("max_isotope_offset")
        .and_then(Value::as_u64)
        .unwrap_or(MAX_ISOTOPE_OFFSET as u64);
    if max_isotope_offset > MAX_ISOTOPE_OFFSET as u64 {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("`max_isotope_offset` must be in 0..={MAX_ISOTOPE_OFFSET}"),
        });
    }
    let charge_states = match obj.get("charge_states").and_then(Value::as_array) {
        None => Vec::new(),
        Some(arr) => {
            let mut out = Vec::with_capacity(arr.len());
            for (idx, item) in arr.iter().enumerate() {
                let s = item.as_str().ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`charge_states[{idx}]` must be a string"),
                })?;
                out.push(parse_esi_charge_state_str(s, tool)?);
            }
            out
        }
    };

    let req = AdductBuildRequest {
        nucleophile,
        electrophile,
        mechanism,
        stoichiometry: stoichiometry as u8,
        max_isotope_offset: max_isotope_offset as usize,
        charge_states,
    };
    build_covalent_adduct(&req)
        .map_err(|e| AiError::Chemistry(format!("covalent adduct construction failed: {e}")))
}

fn exec_build_or_screen_adductome(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let tool = "build_or_screen_adductome";
    let mode = args
        .get("mode")
        .and_then(Value::as_str)
        .map(str::trim)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`mode` is required (build, screen, or list_presets)".to_owned(),
        })?
        .to_ascii_lowercase();

    match mode.as_str() {
        "list_presets" => {
            let nucs = builtin_nucleophiles();
            let elecs = builtin_electrophiles();
            let summary = format!(
                "Listed {} built-in biological nucleophile presets, {} electrophile/microplastic presets, and 4 curated screening panels",
                nucs.len(),
                elecs.len()
            );
            Ok(ToolExecutionOutput {
                result: json!({
                    "mode": "list_presets",
                    "adduct": null,
                    "adducts": null,
                    "screen_report": null,
                    "source_path": null,
                    "nucleophiles": nucs,
                    "electrophiles": elecs,
                    "panels": [
                        "dna_adductome",
                        "microplastic_polymer_additives",
                        "oxidative_lipid_stress",
                        "protein_cysteine_probes"
                    ],
                }),
                mutated_scene: None,
                summary,
            })
        }
        "build" => {
            if let Some(panel_str) = args.get("panel").and_then(Value::as_str) {
                let kind = parse_adduct_panel_str(panel_str, tool)?;
                let specs = build_adduct_panel(kind).map_err(|e| {
                    AiError::Chemistry(format!("failed to build adduct panel: {e}"))
                })?;
                let summary = format!(
                    "Built curated adduct panel `{panel_str}` with {} covalent adduct specifications",
                    specs.len()
                );
                return Ok(ToolExecutionOutput {
                    result: json!({
                        "mode": "build",
                        "adduct": null,
                        "adducts": specs,
                        "screen_report": null,
                        "source_path": null,
                        "nucleophiles": null,
                        "electrophiles": null,
                        "panels": null,
                    }),
                    mutated_scene: None,
                    summary,
                });
            }
            if let Some(adduct_arr) = args.get("adducts").and_then(Value::as_array) {
                if adduct_arr.is_empty() || adduct_arr.len() > MAX_SCREEN_CANDIDATES {
                    return Err(AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "`adducts` count must be in 1..={MAX_SCREEN_CANDIDATES}"
                        ),
                    });
                }
                let mut specs = Vec::with_capacity(adduct_arr.len());
                for item in adduct_arr {
                    specs.push(build_adduct_spec_from_json(item, tool)?);
                }
                let summary = format!(
                    "Built {} covalent adduct specification(s)",
                    specs.len()
                );
                return Ok(ToolExecutionOutput {
                    result: json!({
                        "mode": "build",
                        "adduct": null,
                        "adducts": specs,
                        "screen_report": null,
                        "source_path": null,
                        "nucleophiles": null,
                        "electrophiles": null,
                        "panels": null,
                    }),
                    mutated_scene: None,
                    summary,
                });
            }
            let spec = build_adduct_spec_from_json(&args, tool)?;
            let mh = spec
                .mz_for(EsiChargeState::Protonated(1))
                .map(|m| format!(", [M+H]+ {m:.4}"))
                .unwrap_or_default();
            let summary = format!(
                "Built covalent adduct {} ({}, delta {:+.4} Da, mono {:.4} Da{mh}, {} MS2 rule(s))",
                spec.name,
                spec.adduct_formula_hill,
                spec.delta_mass_da,
                spec.monoisotopic_neutral_mass,
                spec.diagnostic_rules.len()
            );
            Ok(ToolExecutionOutput {
                result: json!({
                    "mode": "build",
                    "adduct": spec,
                    "adducts": null,
                    "screen_report": null,
                    "source_path": null,
                    "nucleophiles": null,
                    "electrophiles": null,
                    "panels": null,
                }),
                mutated_scene: None,
                summary,
            })
        }
        "screen" => {
            let mzml_raw = args
                .get("mzml_path")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`mzml_path` is required when `mode` is \"screen\"".to_owned(),
                })?;
            let resolved = resolve_workspace_path(ctx, Path::new(mzml_raw), true)?;
            if !resolved
                .extension()
                .is_some_and(|e| e.eq_ignore_ascii_case("mzml"))
            {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "`mzml_path` must point to a `.mzML` file".to_owned(),
                });
            }
            if !resolved.is_file() {
                let display = redact_path_for_privacy(&resolved, ctx);
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`mzml_path` (`{display}`) must be a regular file"),
                });
            }

            let mut candidates = Vec::new();
            if let Some(panel_str) = args.get("panel").and_then(Value::as_str) {
                let kind = parse_adduct_panel_str(panel_str, tool)?;
                candidates.extend(build_adduct_panel(kind).map_err(|e| {
                    AiError::Chemistry(format!("failed to build adduct panel: {e}"))
                })?);
            }
            if let Some(adduct_arr) = args.get("adducts").and_then(Value::as_array) {
                let total = candidates.len().saturating_add(adduct_arr.len());
                if total > MAX_SCREEN_CANDIDATES {
                    return Err(AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "total screening candidates ({total}) exceeds maximum allowed ({MAX_SCREEN_CANDIDATES})"
                        ),
                    });
                }
                for item in adduct_arr {
                    candidates.push(build_adduct_spec_from_json(item, tool)?);
                }
            }
            if candidates.is_empty()
                && (args.get("nucleophile").is_some() || args.get("custom_nucleophile").is_some())
            {
                candidates.push(build_adduct_spec_from_json(&args, tool)?);
            }
            if candidates.is_empty() {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: "supply `panel`, `adducts`, or a top-level nucleophile+electrophile pair to screen".to_owned(),
                });
            }
            if candidates.len() > MAX_SCREEN_CANDIDATES {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "total screening candidates ({}) exceeds maximum allowed ({MAX_SCREEN_CANDIDATES})",
                        candidates.len()
                    ),
                });
            }

            let run = MzmlRun::read(&resolved).map_err(|e| {
                let inner = redact_error_message_for_privacy(&e.to_string(), ctx, &[&resolved]);
                AiError::Nmr(format!(
                    "failed to read .mzML run at `{}`: {inner}",
                    redact_path_for_privacy(&resolved, ctx)
                ))
            })?;

            let mut cfg = AdductScreenConfig::default();
            if let Some(v) = args.get("ms1_ppm_tol").and_then(Value::as_f64) {
                cfg.ms1_ppm_tol = v;
            }
            if let Some(v) = args.get("ms2_ppm_tol").and_then(Value::as_f64) {
                cfg.ms2_ppm_tol = v;
            }
            if let Some(v) = args.get("precursor_isolation_da").and_then(Value::as_f64) {
                cfg.precursor_isolation_da = v;
            }
            if let Some(v) = args.get("rt_window_min").and_then(Value::as_f64) {
                cfg.rt_window_min = v;
            }
            if let Some(v) = args.get("min_ms1_intensity").and_then(Value::as_f64) {
                cfg.min_ms1_intensity = v;
            }
            if let Some(v) = args.get("min_ms2_intensity").and_then(Value::as_f64) {
                cfg.min_ms2_intensity = v;
            }
            if let Some(v) = args.get("min_isotope_cosine").and_then(Value::as_f64) {
                cfg.min_isotope_cosine = v;
            }
            if let Some(cs_arr) = args.get("charge_states").and_then(Value::as_array) {
                let mut states = Vec::with_capacity(cs_arr.len());
                for (idx, item) in cs_arr.iter().enumerate() {
                    let s = item.as_str().ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!("`charge_states[{idx}]` must be a string"),
                    })?;
                    states.push(parse_esi_charge_state_str(s, tool)?);
                }
                cfg.charge_states = states;
            }
            if let Some(pol_str) = args.get("polarity").and_then(Value::as_str) {
                cfg.polarity = match pol_str.trim().to_ascii_lowercase().as_str() {
                    "auto" => Polarity::Unknown,
                    "positive" => Polarity::Positive,
                    "negative" => Polarity::Negative,
                    other => {
                        return Err(AiError::InvalidArgs {
                            tool: tool.to_owned(),
                            message: format!("unsupported `polarity` `{other}`"),
                        });
                    }
                };
            }

            let report = screen_mzml_for_adducts(&run, &candidates, &cfg).map_err(|e| {
                AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("adductome screening failed: {e}"),
                }
            })?;
            let source_path = redact_path_for_privacy(&resolved, ctx);
            let summary = format!(
                "Screened `{source_path}` against {} adduct(s): {} total hit(s) (Tier 1: {}, Tier 2: {}, Tier 3: {})",
                report.candidates_screened,
                report.hits.len(),
                report.tier1_confirmed_count,
                report.tier2_putative_count,
                report.tier3_ms1_only_count
            );

            Ok(ToolExecutionOutput {
                result: json!({
                    "mode": "screen",
                    "adduct": null,
                    "adducts": null,
                    "screen_report": report,
                    "source_path": source_path,
                    "nucleophiles": null,
                    "electrophiles": null,
                    "panels": null,
                }),
                mutated_scene: None,
                summary,
            })
        }
        other => Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!("unsupported `mode` `{other}` (expected build, screen, or list_presets)"),
        }),
    }
}

fn exec_verify_structure_25_gates(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let tool = "verify_structure_25_gates";
    let cand_arr = args
        .get("candidates")
        .and_then(Value::as_array)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: "`candidates` must be a non-empty array".to_owned(),
        })?;
    if cand_arr.is_empty() || cand_arr.len() > MAX_COHORT_CANDIDATES {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "`candidates` count {} must be in 1..={MAX_COHORT_CANDIDATES}",
                cand_arr.len()
            ),
        });
    }

    let mut candidates = Vec::with_capacity(cand_arr.len());
    for (idx, item) in cand_arr.iter().enumerate() {
        let smiles = item
            .get("smiles")
            .and_then(Value::as_str)
            .map(str::trim)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`candidates[{idx}].smiles` must be a string"),
            })?
            .to_owned();
        let id = item
            .get("id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| format!("cand_{}", idx + 1));
        let label = item
            .get("label")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| format!("Candidate {}", idx + 1));
        let mut noe_distances_3d = Vec::new();
        if let Some(noe_arr) = item.get("noe_distances_3d").and_then(Value::as_array) {
            if noe_arr.len() > MAX_CASE_NOE_DISTANCES {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "`candidates[{idx}].noe_distances_3d` exceeds max ({MAX_CASE_NOE_DISTANCES})"
                    ),
                });
            }
            for (nidx, nitem) in noe_arr.iter().enumerate() {
                let a = nitem
                    .get("atom_a")
                    .and_then(Value::as_u64)
                    .filter(|&x| x >= 1)
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "`candidates[{idx}].noe_distances_3d[{nidx}].atom_a` must be >= 1"
                        ),
                    })?;
                let b = nitem
                    .get("atom_b")
                    .and_then(Value::as_u64)
                    .filter(|&x| x >= 1)
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "`candidates[{idx}].noe_distances_3d[{nidx}].atom_b` must be >= 1"
                        ),
                    })?;
                let d = nitem
                    .get("distance_angstrom")
                    .and_then(Value::as_f64)
                    .filter(|x| x.is_finite() && *x > 0.0)
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: tool.to_owned(),
                        message: format!(
                            "`candidates[{idx}].noe_distances_3d[{nidx}].distance_angstrom` must be finite and > 0"
                        ),
                    })?;
                noe_distances_3d.push((a, b, d));
            }
        }
        candidates.push(CandidateProposal {
            id,
            label,
            smiles,
            noe_distances_3d,
        });
    }

    let observed_1h_ppm = parse_finite_f64_vec(&args, "observed_1h_ppm", tool, MAX_CASE_OBSERVATIONS)?;
    let observed_13c_ppm = parse_finite_f64_vec(&args, "observed_13c_ppm", tool, MAX_CASE_OBSERVATIONS)?;
    let observed_3j_hz = parse_finite_f64_vec(&args, "observed_3j_hz", tool, 256)?;

    let mut observed_hsqc = Vec::new();
    if let Some(arr) = args.get("observed_hsqc").and_then(Value::as_array) {
        if arr.len() > MAX_CASE_OBSERVATIONS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`observed_hsqc` exceeds max ({MAX_CASE_OBSERVATIONS})"),
            });
        }
        for (idx, item) in arr.iter().enumerate() {
            let h = item
                .get("h_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`observed_hsqc[{idx}].h_ppm` must be finite"),
                })?;
            let c = item
                .get("c_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`observed_hsqc[{idx}].c_ppm` must be finite"),
                })?;
            let is_ch2 = item
                .get("is_ch2")
                .and_then(Value::as_bool)
                .unwrap_or(false);
            observed_hsqc.push((h, c, is_ch2));
        }
    }

    let mut observed_hmbc = Vec::new();
    if let Some(arr) = args.get("observed_hmbc").and_then(Value::as_array) {
        if arr.len() > MAX_CASE_OBSERVATIONS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`observed_hmbc` exceeds max ({MAX_CASE_OBSERVATIONS})"),
            });
        }
        for (idx, item) in arr.iter().enumerate() {
            let h = item
                .get("h_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`observed_hmbc[{idx}].h_ppm` must be finite"),
                })?;
            let c = item
                .get("c_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`observed_hmbc[{idx}].c_ppm` must be finite"),
                })?;
            observed_hmbc.push((h, c));
        }
    }

    let mut observed_noesy = Vec::new();
    if let Some(arr) = args.get("observed_noesy").and_then(Value::as_array) {
        if arr.len() > MAX_CASE_OBSERVATIONS {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("`observed_noesy` exceeds max ({MAX_CASE_OBSERVATIONS})"),
            });
        }
        for (idx, item) in arr.iter().enumerate() {
            let h1 = item
                .get("h1_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`observed_noesy[{idx}].h1_ppm` must be finite"),
                })?;
            let h2 = item
                .get("h2_ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`observed_noesy[{idx}].h2_ppm` must be finite"),
                })?;
            let intensity = item
                .get("intensity")
                .and_then(Value::as_str)
                .unwrap_or("medium")
                .to_owned();
            observed_noesy.push((h1, h2, intensity));
        }
    }

    let observed_carbon_multiplicities = args
        .get("observed_carbon_multiplicities")
        .filter(|v| !v.is_null())
        .map(|obj| CarbonMultiplicityCounts {
            ch: obj.get("ch").and_then(Value::as_u64).map(|v| v as usize),
            ch2: obj.get("ch2").and_then(Value::as_u64).map(|v| v as usize),
            ch3: obj.get("ch3").and_then(Value::as_u64).map(|v| v as usize),
            cq: obj.get("cq").and_then(Value::as_u64).map(|v| v as usize),
            ch_or_ch3: obj
                .get("ch_or_ch3")
                .and_then(Value::as_u64)
                .map(|v| v as usize),
        });

    let req = CaseVerificationRequest {
        candidates,
        target_formula: args
            .get("target_formula")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned),
        target_exact_mass_da: args
            .get("target_exact_mass_da")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0),
        hrms_ppm_tol: args
            .get("hrms_ppm_tol")
            .and_then(Value::as_f64)
            .unwrap_or(crate::rdkit_gates::DEFAULT_HRMS_PPM_TOL),
        max_rounds: args
            .get("max_rounds")
            .and_then(Value::as_u64)
            .unwrap_or(1) as usize,
        target_score: args
            .get("target_score")
            .and_then(Value::as_f64)
            .unwrap_or(crate::rdkit_gates::DEFAULT_TARGET_SCORE),
        min_confidence_margin: args
            .get("min_confidence_margin")
            .and_then(Value::as_f64)
            .unwrap_or(0.0),
        use_forward_nmr_3d: args
            .get("use_forward_nmr_3d")
            .and_then(Value::as_bool)
            .unwrap_or(false),
        sidecar_url: args
            .get("sidecar_url")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned),
        expected_net_charge: args
            .get("expected_net_charge")
            .and_then(Value::as_i64)
            .unwrap_or(0)
            .clamp(-16, 16) as i32,
        allow_radicals: args
            .get("allow_radicals")
            .and_then(Value::as_bool)
            .unwrap_or(false),
        allow_multi_component: args
            .get("allow_multi_component")
            .and_then(Value::as_bool)
            .unwrap_or(false),
        require_defined_stereo: args
            .get("require_defined_stereo")
            .and_then(Value::as_bool)
            .unwrap_or(false),
        h1_integral_tolerance: args
            .get("h1_integral_tolerance")
            .and_then(Value::as_f64)
            .unwrap_or(crate::rdkit_gates::DEFAULT_H1_INTEGRAL_TOL),
        observed: CaseObservedEvidence {
            observed_1h_ppm,
            observed_13c_ppm,
            observed_hsqc,
            observed_hmbc,
            observed_noesy,
            observed_hrms_mh: args
                .get("observed_hrms_mh")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite() && *v > 0.0),
            observed_1h_integral_total: args
                .get("observed_1h_integral_total")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite() && *v >= 0.0),
            observed_3j_hz,
            solvent: args
                .get("solvent")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned),
            observed_carbon_multiplicities,
            ..CaseObservedEvidence::default()
        },
    };

    let report = run_case_verification_request(&req, |_, _, _| Vec::new())?;
    let defects = report
        .rounds
        .last()
        .map(|r| r.defects.clone())
        .unwrap_or_default();
    let directives = report
        .rounds
        .last()
        .map(|r| r.directives.clone())
        .unwrap_or_default();
    let zero_failure_count = report
        .ranked_candidates
        .iter()
        .filter(|c| c.gate_report.failed_count == 0)
        .count();
    let top_candidate_id = report.ranked_candidates.first().map(|c| c.id.clone());

    let summary = if let Some(top) = report.ranked_candidates.first() {
        format!(
            "Verified {} candidate(s) across 25 RDKit gates ({zero_failure_count} cleared all hard gates): #1 {} ({}/25 passed, {} failed, {} defect(s))",
            report.ranked_candidates.len(),
            top.label,
            top.gate_report.passed_count,
            top.gate_report.failed_count,
            defects.len()
        )
    } else {
        "Verified 0 candidates".to_owned()
    };

    Ok(ToolExecutionOutput {
        result: json!({
            "top_candidate_id": top_candidate_id,
            "zero_failure_count": zero_failure_count,
            "stop_reason": report.stop_reason,
            "ranked_candidates": report.ranked_candidates,
            "defects": defects,
            "directives": directives,
            "rounds": report.rounds,
            "evidence_trail": report.evidence_trail,
            "markdown_summary": report.markdown_summary,
        }),
        mutated_scene: None,
        summary,
    })
}


#[cfg(test)]
mod nested_schema_tests {
    use super::*;

    #[test]
    fn nullable_anyof_object_schema_rejects_unknown_keys() {
        let schema = json!({
            "anyOf": [
                {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "allowed": { "type": "string" }
                    }
                },
                { "type": "null" }
            ]
        });
        assert!(
            validate_nested_additional_properties("test_tool", "$.opt", &schema, &Value::Null)
                .is_ok()
        );
        assert!(
            validate_nested_additional_properties(
                "test_tool",
                "$.opt",
                &schema,
                &json!({ "allowed": "ok" })
            )
            .is_ok()
        );
        let err = validate_nested_additional_properties(
            "test_tool",
            "$.opt",
            &schema,
            &json!({ "allowed": "ok", "sneaky": 1 }),
        )
        .expect_err("nullable object anyOf must NOT short-circuit on type:null");
        assert!(err.to_string().contains("UNKNOWN_ARGUMENT"), "{err}");
        assert!(err.to_string().contains("sneaky"), "{err}");
    }

    #[test]
    fn bh5_p1_5_compile_supporting_info_hydrates_study_path_metadata_order_labels_and_nmr() {
        use chem_model::study::CharacterizationRecord;
        use chem_model::{DspRecipe, MultipletRecord, SceneAtom, SpectrumMeta, SpectrumRecord, save_chemz};

        let mut g1 = SceneGraph::new("acs_journal_14_4pt");
        g1.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        let mut g2 = SceneGraph::new("acs_journal_14_4pt");
        g2.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        g2.atoms.push(SceneAtom::new(AtomId(2), "F", 14.4, 0.0));

        let mut c1 = Compound::new("c1", "orig_1", g1);
        c1.meta.name = Some("Notes Fallback Compound".to_owned());
        c1.meta.exact_mass = Some(142.0624);
        c1.meta.notes = Some("Fallback experimental procedure from notes.".to_owned());

        let mut c2 = Compound::new("c2", "orig_2", g2);
        c2.meta.name = Some("4-Fluorobiphenyl".to_owned());
        c2.meta.formula = Some("C12H9F".to_owned());
        c2.meta.characterization = Some(CharacterizationRecord {
            hrms_calcd_mz: Some(173.0761),
            hrms_found_mz: Some(173.0763),
            mp_c: Some("73-74".to_owned()),
            rf: Some("0.42 (10% EtOAc/hexanes)".to_owned()),
            ir_cm1: Some("1602, 1485, 1221".to_owned()),
            yield_pct: Some(91.0),
            experimental_paragraph: Some("Prepared via Suzuki cross-coupling.".to_owned()),
            ..Default::default()
        });
        c2.spectra.insert(
            "spec_1h".to_owned(),
            SpectrumRecord {
                meta: SpectrumMeta {
                    id: "spec_1h".to_owned(),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: 600.13,
                    solvent: Some("DMSO-d6".to_owned()),
                    pulse_program: Some("zg30".to_owned()),
                    vendor: "bruker".to_owned(),
                    raw_ref: None,
                    raw_sha256: sha256_hex(b"fid-1h-test"),
                    folder_name: None,
                    title: None,
                    raw_blob_key: None,
                },
                recipe: DspRecipe::default(),
                multiplets: vec![MultipletRecord {
                    fit: None,
                    id: uuid::Uuid::new_v4(),
                    k_start: 10,
                    k_end: 20,
                    ppm_center: 7.55,
                    ppm_high: 7.57,
                    ppm_low: 7.53,
                    raw_area: 2.0,
                    n_h: Some(2.0),
                    lines_hz: vec![4530.0, 4538.4],
                    multiplicity: "dd".to_owned(),
                    j_hz: vec![8.4, 5.4],
                    label: Some("H2,6".to_owned()),
                }],
                manual_peaks: Vec::new(),
                raw_files: BTreeMap::new(),
            },
        );
        c2.spectra.insert(
            "spec_13c".to_owned(),
            SpectrumRecord {
                meta: SpectrumMeta {
                    id: "spec_13c".to_owned(),
                    nucleus: "13C".to_owned(),
                    spectrometer_mhz: 150.9,
                    solvent: Some("DMSO-d6".to_owned()),
                    pulse_program: Some("zgpg30".to_owned()),
                    vendor: "bruker".to_owned(),
                    raw_ref: None,
                    raw_sha256: sha256_hex(b"fid-13c-test"),
                    folder_name: None,
                    title: None,
                    raw_blob_key: None,
                },
                recipe: DspRecipe::default(),
                multiplets: vec![MultipletRecord {
                    fit: None,
                    id: uuid::Uuid::new_v4(),
                    k_start: 5,
                    k_end: 8,
                    ppm_center: 162.4,
                    ppm_high: 162.41,
                    ppm_low: 162.39,
                    raw_area: 1.0,
                    n_h: None,
                    lines_hz: vec![24506.0],
                    multiplicity: "d".to_owned(),
                    j_hz: vec![245.0],
                    label: Some("C-F".to_owned()),
                }],
                manual_peaks: Vec::new(),
                raw_files: BTreeMap::new(),
            },
        );

        let mut study = Study::new("Catalytic Cross-Coupling Supporting Information");
        study.insert_compound(c1);
        study.insert_compound(c2);
        study.manifest.compound_order = vec!["c2".to_owned(), "c1".to_owned()];
        study
            .manifest
            .compound_labels
            .insert("c2".to_owned(), "2b".to_owned());
        study
            .manifest
            .compound_labels
            .insert("c1".to_owned(), "1a".to_owned());

        // 1. Direct hydration check: order, labels, title fallback, characterization, notes, NMR.
        let (fallback_title, hydrated) = hydrate_study_for_si(study.clone(), None);
        assert_eq!(
            fallback_title.as_deref(),
            Some("Catalytic Cross-Coupling Supporting Information")
        );
        assert_eq!(hydrated.len(), 2);
        assert_eq!(hydrated[0].code, "2b");
        assert_eq!(hydrated[0].name, "4-Fluorobiphenyl");
        assert_eq!(hydrated[0].hrms_calcd, Some(173.0761));
        assert_eq!(hydrated[0].hrms_found, Some(173.0763));
        assert_eq!(hydrated[0].mp_c.as_deref(), Some("73-74"));
        assert_eq!(hydrated[0].rf.as_deref(), Some("0.42 (10% EtOAc/hexanes)"));
        assert_eq!(hydrated[0].ir_cm1.as_deref(), Some("1602, 1485, 1221"));
        assert_eq!(hydrated[0].appearance_and_yield.as_deref(), Some("91% yield"));
        assert_eq!(
            hydrated[0].experimental_paragraph,
            "Prepared via Suzuki cross-coupling."
        );
        assert_eq!(hydrated[0].solvent, "DMSO-d6");
        assert!((hydrated[0].nmr_1h_mhz - 600.13).abs() < 1e-6);
        assert_eq!(hydrated[0].nmr_1h_peaks.len(), 1);
        assert!((hydrated[0].nmr_1h_peaks[0].shift_ppm - 7.55).abs() < 1e-6);
        assert!((hydrated[0].nmr_13c_mhz - 150.9).abs() < 1e-6);
        assert_eq!(hydrated[0].nmr_13c_peaks.len(), 1);
        assert!((hydrated[0].nmr_13c_peaks[0].shift_ppm - 162.4).abs() < 1e-6);

        assert_eq!(hydrated[1].code, "1a");
        assert_eq!(hydrated[1].hrms_calcd, Some(142.0624));
        assert_eq!(
            hydrated[1].experimental_paragraph,
            "Fallback experimental procedure from notes."
        );

        // 2. End-to-end compile_supporting_info execution on .chemz for PDF, DOCX, and NMReData SDF.
        let dir = std::env::temp_dir().join(format!(
            "bondsmith-bh5-p1-5-si-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let study_file = dir.join("study.chemz");
        save_chemz(&study, &study_file).expect("save study.chemz");

        let engine = ToolEngine::new();
        let mut ctx = ToolContext::new()
            .with_workspace_root(dir.clone())
            .with_allowed_export_dir(dir.clone());
        for (fmt, fname) in [("pdf", "si.pdf"), ("docx", "si.docx"), ("nmredata_sdf", "si.sdf")] {
            let out_file = dir.join(fname);
            let res = engine
                .execute(
                    "compile_supporting_info",
                    json!({
                        "study_path": "study.chemz",
                        "format": fmt,
                        "output_path": fname,
                        "overwrite": true
                    }),
                    &mut ctx,
                )
                .unwrap_or_else(|e| panic!("compile_supporting_info ({fmt}) failed: {e}"));
            assert_eq!(res.result["compound_count"].as_u64(), Some(2));
            let bytes = std::fs::read(&out_file).expect("written SI file");
            assert!(!bytes.is_empty());
            if fmt == "nmredata_sdf" {
                let text = String::from_utf8(bytes).expect("utf8 sdf");
                assert!(
                    text.contains("7.55") || (text.contains("7.57") && text.contains("7.53")),
                    "expected 1H shift/range in NMReData SDF:\n{text}"
                );
                assert!(
                    text.contains("162.4"),
                    "expected 13C shift in NMReData SDF:\n{text}"
                );
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}

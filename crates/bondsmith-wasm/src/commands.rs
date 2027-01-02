//! Command names, arguments and replies of `plugin:bondsmith|*`, over JSON strings.
//!
//! Top-level argument keys are camelCase (what Tauri derives from Rust parameter names); nested
//! `req` / `op` / `payload` / `selection` objects keep the snake_case fields of their own types.
//!
//! Commands that take a file `path` also take its contents as `bytesBase64`: a page has no files,
//! so the client reads them (vault, file input, drop) and sends them along.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use bondsmith_engine::RuntimeCapabilities;
use bondsmith_engine::backend::{EditMultipletSpec, EngineCore, prepare_bruker_import, sha256_bytes};
use bondsmith_engine::draw_ops::{self, DrawOp};
use bondsmith_engine::multi_spectra_import::{
    DetectedVendorFormat, detect_vendor_format, load_multi_vendor_1d,
};
use bondsmith_engine::payload::{self, ExportRequest};
use bondsmith_engine::scheme_ops::{AlignMode, SchemeSelection};
use bondsmith_engine::scheme_templates::TEMPLATES;
use bondsmith_engine::v04_dto::{
    ChemicalCopyTextResult, OVERLAY_TRACE_PALETTE, QuickInsertPayloadDto, SpectraLoadResultDto,
    StoichRowInputDto, imported_spectrum_to_overlay_trace,
};
#[cfg(not(feature = "viewer-only"))]
use bondsmith_engine::v05_dto::{
    AutoAssign2DRequestDto, CompileSiPdfRequestDto, Export2DFigureRequestDto, ExtractEicRequestDto,
    MatchHrmsRequestDto, Measure3DGeometryRequestDto, MechanismCheckRequestDto,
    Pick2DPeaksRequestDto, Process2DSpectrumRequestDto, Pseudo2DRequestDto, QnmrRequestDto,
    Render2DFrameRequestDto, TlcPlateInputDto,
};
#[cfg(not(feature = "viewer-only"))]
use bondsmith_engine::v05_engine::{
    HrmsCanvasFallback, StudyExportSnapshot, attach_2d_summary_to_engine,
    attach_mzml_summary_to_engine, chem_check_mechanism_step_impl, chem_compile_si_pdf_impl,
    chem_measure_3d_geometry_impl, chem_render_tlc_svg_impl, ms_extract_eic_impl,
    ms_load_mzml_impl, ms_match_hrms_envelope_impl, nmr_auto_assign_2d_impl,
    nmr_clear_2d_peaks_impl, nmr_compute_qnmr_impl, nmr_export_2d_figure_impl,
    nmr_fit_pseudo2d_impl, nmr_load_2d_spectrum_with_options_impl, nmr_pick_2d_peaks_impl,
    nmr_process_2d_spectrum_impl, nmr_render_2d_frame_nmr2_impl, nmr_set_2d_linear_prediction_impl,
};
use bondsmith_engine::v05_pure::{
    self, BuildHelmBiopolymerRequest, DeconvolveNmrRegionRequest, DetectNmrImpuritiesRequest,
    ExportChemfigRequest, ExportNmreDataRequest, ExportSiDocxRequest,
};
use bondsmith_engine::v12_ops::{
    CompoundRenumberUpdateDto, ExportOverleafStyRequestDto, PatchDocxInPlaceRequestDto,
    PreSubmissionAuditRequestDto, SpectroscopyCliContextDto, exec_spectroscopy_cli,
    export_overleaf_compounds_sty_impl, patch_docx_in_place_impl, renumber_compounds_atomic_impl,
    run_pre_submission_audit_impl,
};
#[cfg(not(feature = "viewer-only"))]
use bondsmith_engine::v13_ops::{
    ChiralCertifiedRequest, PdaHomogeneityRequest, ms_analyze_chiral_certified_impl,
    ms_analyze_pda_homogeneity_impl,
};
use serde::Serialize;
use serde::de::DeserializeOwned;
use serde_json::{Map, Value, json};

/// Commands answered by [`run_json`]. `tests` checks that each one has a match arm.
pub const JSON_COMMANDS: &[&str] = &[
    "get_runtime_status",
    "get_runtime_capabilities",
    // Draw CAD
    "draw_get_scene_json",
    "draw_set_style",
    "draw_load_smiles",
    "draw_insert_smiles",
    "draw_smart_paste",
    "draw_import_file",
    "draw_apply_action",
    "draw_apply_edit",
    "draw_preview_edit",
    "draw_refresh_properties",
    "draw_validate_structure",
    "draw_apply_lint_fix",
    "draw_flip_chair",
    "draw_auto_abbreviate",
    "draw_diff_reaction_step",
    // Schemes
    "scheme_align",
    "scheme_group",
    "scheme_ungroup",
    "scheme_copy_selection",
    "scheme_insert_template",
    "scheme_list_templates",
    // Clipboard + export payloads (native CDX/CDXML supported)
    "clipboard_serialize_ios",
    "export_payload_bytes",
    "export_open_in_figsmith",
    // Study documents + compounds
    "document_is_dirty",
    "document_mark_clean",
    "study_state",
    "study_new_empty",
    "study_save_compound",
    "study_export_compound_bytes",
    "study_open_path",
    "study_files",
    "study_files_reorder",
    "study_file_new",
    "study_file_select",
    "study_file_close",
    "study_export_bytes",
    "study_open_lab_example",
    "study_run_pre_submission_audit",
    "study_renumber_compounds_atomic",
    "study_set_characterization",
    "compound_new",
    "compound_select",
    "compound_rename",
    "compound_duplicate",
    "compound_delete",
    // 1D NMR & Spectroscopy CLI
    "list_dev_bmrb_fixtures",
    "open_bruker_1d",
    "spectra_import_path",
    "spectra_import_jcamp_bytes",
    "spectra_import_bruker_bytes",
    "spectra_load_overlay_path",
    "spectra_update_recipe",
    "spectra_auto_phase",
    "spectra_set_open_options",
    "nmr_update_processing_params",
    "nmr_edit_multiplet",
    "nmr_merge_multiplets",
    "nmr_delete_multiplets",
    "nmr_delete_multiplet_line",
    "nmr_delete_peaks_in_region",
    "nmr_split_multiplet",
    "spectra_analyze_multiplets",
    "spectra_exclude_impurities",
    "spectra_get_multiplets",
    "spectra_add_integral_region",
    "spectra_delete_multiplet",
    "spectra_calibrate_integral",
    "spectra_update_integral_bias",
    "spectra_classify_multiplet_from_peaks",
    "spectra_toggle_signal_peak",
    "spectra_signals_from_fit",
    "spectra_suggest_signal_peaks",
    "spectra_get_study_1d_traces",
    "spectra_copy_to_compound",
    "spectra_pick_peaks_in_region",
    "list_compound_spectra",
    "reorder_compounds",
    "spectra_move",
    "spectra_remove",
    "spectra_move_between_files",
    "select_compound_spectrum",
    "nmr_add_manual_peak",
    "nmr_delete_manual_peak",
    "spectra_set_linear_prediction",
    "spectra_scan_nmr_path",
    "spectra_open_detected_nmr",
    "spectra_draft_experimental",
    "spectra_export_figure",
    "spectra_set_view_state",
    "nmr_exec_cli",
    // Structure <-> NMR assignment
    "assign_list_links",
    "assign_create_link",
    "assign_delete_link",
    "nmr_predict_shifts",
    "nmr_auto_assign",
    // v0.5–v1.2 pure-compute 1D/2D NMR, qNMR, pseudo-2D, .mzML
    "nmr_detect_impurities",
    "nmr_deconvolve_region",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_load_2d_spectrum",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_process_2d_spectrum",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_set_2d_linear_prediction",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_render_2d_frame_nmr2",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_pick_2d_peaks",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_clear_2d_peaks",
    "nmr_2d_peak_at",
    "nmr_set_2d_markers",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_auto_assign_2d",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_export_2d_figure",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_compute_qnmr",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_fit_pseudo2d",
    #[cfg(not(feature = "viewer-only"))]
    "ms_load_mzml",
    #[cfg(not(feature = "viewer-only"))]
    "ms_extract_eic",
    #[cfg(not(feature = "viewer-only"))]
    "ms_match_hrms_envelope",
    #[cfg(not(feature = "viewer-only"))]
    "ms_analyze_chiral_certified",
    #[cfg(not(feature = "viewer-only"))]
    "ms_analyze_pda_homogeneity",
    // Naming, templates, med-chem, MS, stoichiometry, 3D, TLC, mechanism
    "chem_search_names",
    "chem_resolve_name",
    "chem_structure_to_name",
    "chem_list_templates",
    "chem_insert_quick",
    "chem_compute_descriptors",
    "chem_simulate_isotope",
    "chem_compute_stoichiometry",
    "chem_generate_conformer_3d",
    "chem_copy_format_text",
    #[cfg(not(feature = "viewer-only"))]
    "chem_measure_3d_geometry",
    #[cfg(not(feature = "viewer-only"))]
    "chem_check_mechanism_step",
    #[cfg(not(feature = "viewer-only"))]
    "chem_render_tlc_svg",
    // v0.5–v1.2 pure-compute publishing, Track-Changes DOCX, Overleaf .sty, SI PDF & biopolymers
    "chem_export_chemfig",
    "chem_export_nmredata",
    "chem_export_si_docx",
    #[cfg(not(feature = "viewer-only"))]
    "chem_compile_si_pdf",
    "chem_patch_docx_in_place",
    "chem_export_overleaf_compounds_sty",
    "chem_build_helm_biopolymer",
];

/// Commands answered by [`run_binary`].
pub const BINARY_COMMANDS: &[&str] = &["draw_get_scene_binary", "drag_phase_frame"];

const NO_INCHIKEY: &str = "Not available in the browser version (needs RDKit)";

/// Validates a standard 27-character InChIKey (`XXXXXXXXXXXXXX-YYYYYYYYYY-Z`).
#[must_use]
pub fn is_valid_inchikey(raw: &str) -> bool {
    bondsmith_engine::is_valid_inchikey(raw)
}

/// Maximum decoded upload size accepted by `Args::file()` (64 MiB).
const MAX_UPLOAD_DECODED_BYTES: usize = 64 * 1024 * 1024;
/// Exact maximum standard-base64 encoded length for `MAX_UPLOAD_DECODED_BYTES`.
const MAX_UPLOAD_ENCODED_BYTES: usize = MAX_UPLOAD_DECODED_BYTES.div_ceil(3) * 4;

static UPLOAD_COUNTER: AtomicUsize = AtomicUsize::new(1);

fn upload_base_dir() -> PathBuf {
    #[cfg(target_arch = "wasm32")]
    {
        PathBuf::from("/uploads")
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        std::env::temp_dir().join(format!("bondsmith-wasm-uploads-{}", std::process::id()))
    }
}

#[cfg(not(feature = "viewer-only"))]
fn active_mzml_slot_path() -> PathBuf {
    #[cfg(target_arch = "wasm32")]
    {
        PathBuf::from("/tmp/active_mzml.mzML")
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        std::env::temp_dir().join(format!("bondsmith-wasm-active-mzml-{}.mzML", std::process::id()))
    }
}

fn clear_active_mzml_slot() {
    #[cfg(not(feature = "viewer-only"))]
    {
        let _ = fs::remove_file(active_mzml_slot_path());
    }
}

fn clear_wasm_study_session(e: &mut EngineCore) {
    e.upload_sha256 = None;
    e.v05_session().clear_study_session();
    refresh_wasm_views(e);
}

/// Drops what the views cached for the study shown before.
fn refresh_wasm_views(e: &EngineCore) {
    e.viewport_snapshots().invalidate_bsds();
    e.viewport_snapshots().clear_nmr1();
    e.viewport_snapshots().clear_nmr2();
    e.sync_nmr1_snapshot();
    clear_active_mzml_slot();
}

fn sanitize_upload_file_name(raw: &str) -> Result<String, String> {
    let base = raw
        .trim()
        .rsplit(['/', '\\'])
        .find(|s| !s.is_empty())
        .ok_or_else(|| "path is empty".to_owned())?;
    let clean: String = base
        .chars()
        .map(|c| {
            if c.is_alphanumeric() || matches!(c, '.' | '-' | '_' | ' ') {
                c
            } else {
                '_'
            }
        })
        .collect();
    let trimmed = clean.trim();
    if trimmed.is_empty()
        || trimmed == "."
        || trimmed == ".."
        || Path::new(trimmed).components().count() != 1
        || !matches!(
            Path::new(trimmed).components().next(),
            Some(std::path::Component::Normal(_))
        )
    {
        return Err("invalid upload file name".to_owned());
    }
    Ok(trimmed.to_owned())
}

/// Named arguments of one call.
struct Args(Map<String, Value>);

impl Args {
    fn parse(raw: &str) -> Result<Self, String> {
        if raw.trim().is_empty() {
            return Ok(Self(Map::new()));
        }
        match serde_json::from_str(raw).map_err(|e| format!("invalid arguments: {e}"))? {
            Value::Object(map) => Ok(Self(map)),
            Value::Null => Ok(Self(Map::new())),
            _ => Err("invalid arguments: expected a JSON object".to_owned()),
        }
    }

    /// An optional argument: absent and `null` are the same, a wrong type is an error.
    fn opt<T: DeserializeOwned>(&mut self, key: &str) -> Result<Option<T>, String> {
        match self.0.remove(key) {
            None | Some(Value::Null) => Ok(None),
            Some(value) => serde_json::from_value(value)
                .map(Some)
                .map_err(|e| format!("invalid argument `{key}`: {e}")),
        }
    }

    fn req<T: DeserializeOwned>(&mut self, key: &str) -> Result<T, String> {
        self.opt(key)?
            .ok_or_else(|| format!("missing argument `{key}`"))
    }

    /// The file named by `path`, with the contents sent as `bytesBase64` (if any) mounted under
    /// an isolated `/uploads/<counter>/<sanitized_file_name>` directory so uploads can never
    /// overwrite or delete `/samples/bmrb/*`.
    fn file(&mut self) -> Result<InputFile, String> {
        let raw_path: String = self.req("path")?;
        let trimmed_path = raw_path.trim();
        let path = PathBuf::from(trimmed_path);
        if path.file_name().is_none() {
            return Err("path is empty".to_owned());
        }
        let Some(encoded) = self.opt::<String>("bytesBase64")? else {
            return Ok(InputFile {
                path,
                display_name: None,
                mounted: None,
                mounted_dir: None,
            });
        };
        let encoded_trimmed = encoded.trim();
        if encoded_trimmed.len() > MAX_UPLOAD_ENCODED_BYTES {
            return Err(format!(
                "uploaded file exceeds 64 MiB limit ({} encoded bytes)",
                encoded_trimmed.len()
            ));
        }
        let file_name = sanitize_upload_file_name(trimmed_path)?;
        let bytes = BASE64
            .decode(encoded_trimmed)
            .map_err(|e| format!("cannot decode `{file_name}`: {e}"))?;
        if bytes.len() > MAX_UPLOAD_DECODED_BYTES {
            return Err(format!(
                "uploaded file exceeds 64 MiB limit ({} bytes)",
                bytes.len()
            ));
        }
        let counter = UPLOAD_COUNTER.fetch_add(1, Ordering::Relaxed);
        let upload_dir = upload_base_dir().join(counter.to_string());
        fs::create_dir_all(&upload_dir).map_err(|e| e.to_string())?;
        let mounted_path = upload_dir.join(&file_name);
        fs::write(&mounted_path, bytes).map_err(|e| e.to_string())?;
        Ok(InputFile {
            path: mounted_path.clone(),
            display_name: Some(file_name),
            mounted: Some(mounted_path),
            mounted_dir: Some(upload_dir),
        })
    }
}

/// An uploaded file that lives as long as the command that reads it.
struct InputFile {
    path: PathBuf,
    #[cfg_attr(feature = "viewer-only", allow(dead_code))]
    display_name: Option<String>,
    mounted: Option<PathBuf>,
    mounted_dir: Option<PathBuf>,
}

impl InputFile {
    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for InputFile {
    fn drop(&mut self) {
        if let Some(path) = &self.mounted {
            let _ = fs::remove_file(path);
        }
        if let Some(dir) = &self.mounted_dir {
            let _ = fs::remove_dir_all(dir);
        }
    }
}

fn reply<T: Serialize>(value: T) -> Result<Value, String> {
    serde_json::to_value(value).map_err(|e| format!("cannot encode reply: {e}"))
}

/// The shared engine reports a missing InChIKey as "RDKit warming up" / "RDKit unavailable: …".
/// Here RDKit never arrives, so say that plainly.
fn explain_missing_inchikey(reply: &mut Value) {
    let Value::Object(map) = reply else { return };
    if let Some(Value::String(key)) = map.get_mut("inchi_key")
        && (key.starts_with("pending (RDKit") || key.starts_with("RDKit unavailable"))
    {
        *key = NO_INCHIKEY.to_owned();
    }
    for nested in ["properties", "study"] {
        if let Some(value) = map.get_mut(nested) {
            explain_missing_inchikey(value);
        }
    }
}

pub fn run_json(engine: &mut EngineCore, cmd: &str, args_json: &str) -> Result<String, String> {
    let mut args = Args::parse(args_json)?;
    let mut reply = run(engine, cmd, &mut args)?;
    explain_missing_inchikey(&mut reply);
    Ok(reply.to_string())
}

/// Runs a direct v0.5 WASM helper accepting either `{ "req": { ... } }` or top-level request
/// fields directly (empty string or `"{}"` maps to `{ "req": {} }`).
pub fn run_v05_direct(
    engine: &mut EngineCore,
    cmd: &str,
    args_json: &str,
) -> Result<String, String> {
    let trimmed = args_json.trim();
    let wrapped = if trimmed.is_empty() {
        r#"{"req":{}}"#.to_owned()
    } else {
        match serde_json::from_str::<Value>(trimmed)
            .map_err(|e| format!("invalid arguments: {e}"))?
        {
            Value::Null => r#"{"req":{}}"#.to_owned(),
            Value::Object(ref map) if map.contains_key("req") => trimmed.to_owned(),
            other => json!({ "req": other }).to_string(),
        }
    };
    run_json(engine, cmd, &wrapped)
}

pub fn run_binary(engine: &mut EngineCore, cmd: &str, args_json: &str) -> Result<Vec<u8>, String> {
    let mut args = Args::parse(args_json)?;
    match cmd {
        "draw_get_scene_binary" => {
            let style_id: Option<String> = args.opt("styleId")?;
            if let Some(cached) = engine.viewport_snapshots().read_bsds(style_id.as_deref()) {
                return Ok((*cached).clone());
            }
            engine.encode_active_scene_bsds(style_id.as_deref())
        }
        "drag_phase_frame" => {
            let req = args.req("req")?;
            engine
                .viewport_snapshots()
                .render_nmr1_frame(&req)
                .or_else(|| engine.render_spectra_frame_nmr1(&req))
                .ok_or_else(|| "no spectrum loaded".to_owned())
        }
        _ => Err(unknown(cmd)),
    }
}

fn unknown(cmd: &str) -> String {
    format!("`{cmd}` is not available in the browser version of BondSmith")
}

/// Explicit capability flags exposed by the browser / WASM engine so callers never confuse
/// the pure-Rust fallback engine with native RDKit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct WasmCapabilities {
    /// Native IUPAC InChIKey generation (unavailable in WASM without RDKit).
    #[serde(rename = "chem.inchikey")]
    pub chem_inchikey: bool,
    /// Native Cahn-Ingold-Prelog (R/S, E/Z) assignment (unavailable in WASM without RDKit).
    #[serde(rename = "chem.cip")]
    pub chem_cip: bool,
    /// Native CoordGen 2D layout / Clean Up 2D (unavailable in WASM without RDKit).
    #[serde(rename = "chem.layout2d")]
    pub chem_layout2d: bool,
    /// Native RDKit canonical SMILES generation (unavailable in WASM without RDKit).
    #[serde(rename = "chem.canonical_smiles")]
    pub chem_canonical_smiles: bool,
    /// Pure-Rust chemistry engine fallback is active.
    #[serde(rename = "chem.pure_rust_fallback")]
    pub chem_pure_rust_fallback: bool,
    /// Unified `RuntimeCapabilities` flags for `client.ts`.
    pub rdkit: bool,
    pub nmr2d: bool,
    pub mzml: bool,
    pub native_fs: bool,
    pub ai: bool,
    pub zero_egress_policy: bool,
    pub open_lookup: bool,
}

impl WasmCapabilities {
    /// Exact capability matrix for the active browser / WASM pure-Rust build.
    #[must_use]
    pub const fn current() -> Self {
        let caps = RuntimeCapabilities::for_wasm();
        Self {
            chem_inchikey: false,
            chem_cip: false,
            chem_layout2d: false,
            chem_canonical_smiles: false,
            chem_pure_rust_fallback: true,
            rdkit: caps.rdkit,
            nmr2d: caps.nmr2d,
            mzml: caps.mzml,
            native_fs: caps.native_fs,
            ai: caps.ai,
            zero_egress_policy: caps.zero_egress_policy,
            open_lookup: caps.open_lookup,
        }
    }
}

impl Default for WasmCapabilities {
    fn default() -> Self {
        Self::current()
    }
}

fn runtime_status() -> Value {
    json!({
        "app_name": "BondSmith",
        "version": env!("CARGO_PKG_VERSION"),
        "promotion_status": "non_mac_os",
        "low_power_mode": false,
        "rdkit_ready": false,
        "capabilities": WasmCapabilities::current(),
        "linux_guard": {
            "platform": "web",
            "effective_mode": if cfg!(feature = "viewer-only") { "wasm-viewer" } else { "wasm" },
            "crash_sentinel_stepped_down": false,
            "notice": null,
        },
    })
}

/// `EngineCore::load_smiles` needs RDKit. Quick Insert does the same without it, except that it
/// also renames the compound.
fn load_smiles(engine: &mut EngineCore, smiles: String) -> Result<Value, String> {
    if smiles.trim().is_empty() {
        return Err("SMILES input is empty".to_owned());
    }
    let id = engine.properties.compound_id.clone();
    let label = engine.properties.label.clone();
    engine.insert_quick(&QuickInsertPayloadDto {
        smiles: Some(smiles),
        name: None,
        template_id: None,
        mode: "replace".to_owned(),
    })?;
    if !label.trim().is_empty() {
        engine.rename_compound(&id, &label)?;
    }
    reply(&engine.properties)
}

/// Same steps as `spectra_import_path` in `tauri-plugin-bondsmith`.
fn import_spectrum(engine: &mut EngineCore, path: &Path) -> Result<SpectraLoadResultDto, String> {
    match detect_vendor_format(path) {
        Some(
            DetectedVendorFormat::JcampDx
            | DetectedVendorFormat::VarianAgilent
            | DetectedVendorFormat::CsvTsv
            | DetectedVendorFormat::JeolJdf
            | DetectedVendorFormat::MagritekSpinsolve,
        ) => {
            let spectrum = load_multi_vendor_1d(path)?;
            engine.install_imported_spectrum_1d(&spectrum, path, Some(Vec::new()), true)
        }
        Some(
            vendor @ (DetectedVendorFormat::Bruker2D
            | DetectedVendorFormat::Varian2D
            | DetectedVendorFormat::NmrPipe2D),
        ) => Err(format!(
            "{} is a 2D NMR dataset; use `nmr_load_2d_spectrum`",
            vendor.label()
        )),
        Some(DetectedVendorFormat::MzmlLcMs) => Err(
            "LC-MS / HRMS (.mzML) files use `ms_load_mzml` instead of the 1D NMR importer"
                .to_owned(),
        ),
        Some(DetectedVendorFormat::Bruker) | None => {
            let prepared = prepare_bruker_import(&path.to_string_lossy())?;
            let imported = engine.finish_bruker_import(prepared)?;
            let vendor = DetectedVendorFormat::Bruker;
            Ok(SpectraLoadResultDto {
                message: Some(format!(
                    "Loaded {} ({})",
                    imported.loaded.name,
                    vendor.label()
                )),
                loaded: imported.loaded,
                vendor,
                vendor_label: Some(vendor.label().to_owned()),
                experiments: Some(imported.experiments),
                cancelled: Some(false),
            })
        }
    }
}

fn load_overlay(path: &Path) -> Result<Value, String> {
    static NEXT_COLOR: AtomicUsize = AtomicUsize::new(0);

    let spectrum = load_multi_vendor_1d(path)?;
    let color = OVERLAY_TRACE_PALETTE
        [NEXT_COLOR.fetch_add(1, Ordering::Relaxed) % OVERLAY_TRACE_PALETTE.len()];
    reply(imported_spectrum_to_overlay_trace(&spectrum, color)?)
}

fn export_request(kind: String, args: &mut Args) -> Result<ExportRequest, String> {
    Ok(ExportRequest {
        kind,
        format: args.req("format")?,
        transparent_bg: args.opt("transparentBg")?,
        outline_text: args.opt("outlineText")?,
        dpi: args.opt("dpi")?,
        inset_ppm_high: args.opt("insetPpmHigh")?,
        inset_ppm_low: args.opt("insetPpmLow")?,
        include_hydrogens: args.opt("includeHydrogens")?,
    })
}

#[allow(clippy::too_many_lines)]
fn run(e: &mut EngineCore, cmd: &str, args: &mut Args) -> Result<Value, String> {
    match cmd {
        "get_runtime_status" => Ok(runtime_status()),
        "get_runtime_capabilities" => reply(RuntimeCapabilities::for_wasm()),

        // Draw CAD
        "draw_get_scene_json" => Ok(e.scene_json()),
        "draw_set_style" => reply(e.set_style(&args.req::<String>("styleId")?)?),
        "draw_load_smiles" => load_smiles(e, args.req("smiles")?),
        "draw_insert_smiles" => {
            let (x, y) = (args.opt("xPt")?, args.opt("yPt")?);
            reply(e.insert_smiles(&args.req::<String>("smiles")?, x, y)?)
        }
        "draw_smart_paste" => {
            let unavailable = "Nothing copied in BondSmith yet. The browser version cannot paste \
                               from other apps: open the file or use Quick Insert instead";
            let (x, y) = (args.opt("xPt")?, args.opt("yPt")?);
            reply(e.smart_paste_with_os_result(Err(unavailable.to_owned()), x, y)?)
        }
        "draw_import_file" => {
            let file = args.file()?;
            let replace = args.opt("replace")?.unwrap_or(false);
            reply(e.import_file(file.path(), replace)?)
        }
        "draw_apply_action" => {
            let target: Option<String> = args.opt("targetId")?;
            reply(e.apply_draw_action(&args.req::<String>("action")?, target.as_deref())?)
        }
        "draw_apply_edit" => reply(e.apply_edit(&args.req("op")?)?),
        "draw_preview_edit" => reply(e.preview_edit(&args.req("op")?)?),
        "draw_refresh_properties" => {
            e.refresh_properties(true);
            reply(&e.properties)
        }
        "draw_validate_structure" => reply(e.validate_active_structure()),
        "draw_apply_lint_fix" => reply(e.apply_lint_fix(
            &args.req::<String>("warningId")?,
            &args.req::<String>("code")?,
            &args.req::<Vec<String>>("atomIds")?,
            &args.req::<Vec<String>>("bondIds")?,
        )?),
        "draw_flip_chair" => {
            let atom_id: Option<String> = args.opt("atomId")?.or(args.opt("atom_id")?);
            reply(e.apply_edit(&DrawOp::FlipChair { atom_id })?)
        }
        "draw_auto_abbreviate" => reply(e.apply_edit(&DrawOp::AutoAbbreviate)?),
        "draw_diff_reaction_step" => {
            let reactant_atom_ids: Option<Vec<String>> = args
                .opt("reactantAtomIds")?
                .or(args.opt("reactant_atom_ids")?);
            let product_atom_ids: Option<Vec<String>> = args
                .opt("productAtomIds")?
                .or(args.opt("product_atom_ids")?);
            let mut next = e.scene.clone();
            let report = draw_ops::diff_reaction_step(
                &mut next,
                reactant_atom_ids.as_deref(),
                product_atom_ids.as_deref(),
            )?;
            let _ = e.apply_edit(&DrawOp::DiffReactionStep {
                reactant_atom_ids,
                product_atom_ids,
            })?;
            reply(report)
        }

        // Schemes
        "scheme_align" => {
            let selection: SchemeSelection = args.req("selection")?;
            let mode: AlignMode = args.req("mode")?;
            reply(e.apply_edit(&DrawOp::AlignSelection { selection, mode })?)
        }
        "scheme_group" => {
            let selection: SchemeSelection = args.req("selection")?;
            let name: Option<String> = args.opt("name")?;
            reply(e.apply_edit(&DrawOp::GroupSelection { selection, name })?)
        }
        "scheme_ungroup" => {
            let group_id: Option<String> = args.opt("groupId")?.or(args.opt("group_id")?);
            let selection: Option<SchemeSelection> = args.opt("selection")?;
            reply(e.apply_edit(&DrawOp::UngroupSelection {
                group_id,
                selection,
            })?)
        }
        "scheme_copy_selection" => {
            reply(e.copy_selection_to_canvas_clipboard(&args.req("selection")?)?)
        }
        "scheme_insert_template" => {
            reply(e.insert_scheme_template(&args.req::<String>("templateId")?)?)
        }
        "scheme_list_templates" => reply(TEMPLATES),

        // Clipboard + export payloads (native CDX/CDXML included)
        "clipboard_serialize_ios" => reply(payload::clipboard_payload(
            e,
            &args.req::<String>("profile")?,
        )?),
        "export_payload_bytes" => {
            let kind = args.req("kind")?;
            reply(payload::export_bytes(e, &export_request(kind, args)?)?)
        }
        "export_open_in_figsmith" => {
            let format: String = args.opt("format")?.unwrap_or_else(|| "svg".to_owned());
            if !matches!(format.as_str(), "svg" | "pdf") {
                return Err(format!(
                    "unsupported FigSmith handoff format `{format}` (expected svg or pdf)"
                ));
            }
            let request = ExportRequest {
                kind: "structure".to_owned(),
                format,
                ..Default::default()
            };
            reply(payload::export_bytes(e, &request)?)
        }

        // Study documents + compounds
        "document_is_dirty" => reply(e.is_dirty()),
        "document_mark_clean" => {
            e.mark_clean();
            Ok(Value::Null)
        }
        "study_state" => reply(e.study_state("")),
        "study_new_empty" => {
            let state = e.new_empty_study();
            clear_wasm_study_session(e);
            reply(state)
        }
        "study_save_compound" => {
            let raw_path: String = args.req("path")?;
            let path = bondsmith_engine::v05_dto::validate_path_syntax(&raw_path)?;
            let compound_id: Option<String> =
                args.opt("compoundId")?.or(args.opt("compound_id")?);
            let include_raw_2d: bool = args
                .opt("includeRaw2d")?
                .or(args.opt("include_raw_2d")?)
                .unwrap_or(true);
            reply(e.save_single_compound(&path, compound_id.as_deref(), include_raw_2d)?)
        }
        "study_files" => reply(e.study_files()),
        "study_files_reorder" => {
            let order: Vec<u32> = args.req("order")?;
            reply(e.reorder_study_files(&order)?)
        }
        "study_file_new" => {
            e.new_study_file();
            refresh_wasm_views(e);
            reply(e.study_state("New study file"))
        }
        "study_file_select" => {
            e.select_study_file(args.req("id")?)?;
            if let Some(compound_id) = args.opt::<String>("compoundId")? {
                e.select_compound(&compound_id)?;
            }
            refresh_wasm_views(e);
            reply(e.study_state(""))
        }
        "study_file_close" => {
            e.close_study_file(args.req("id")?)?;
            refresh_wasm_views(e);
            reply(e.study_state("Closed study file"))
        }
        "study_export_compound_bytes" => {
            let compound_id: Option<String> = args.opt("compoundId")?;
            let file_name: String = args.req("fileName")?;
            let include_raw_2d: bool = args.opt("includeRaw2d")?.unwrap_or(true);
            reply(payload::compound_bytes(e, compound_id.as_deref(), &file_name, include_raw_2d)?)
        }
        "study_open_path" => {
            let file = args.file()?;
            let sha256 = fs::read(file.path()).ok().map(|bytes| sha256_bytes(&bytes));
            if sha256.is_some_and(|sha256| e.select_uploaded_file(&sha256)) {
                refresh_wasm_views(e);
                let name = file.path().file_name().map(|n| n.to_string_lossy().into_owned());
                return reply(e.study_state(format!("{} is already open", name.unwrap_or_default())));
            }
            let study = e.open_in_new_file(|e| payload::open_study(e, file.path()))?;
            clear_wasm_study_session(e);
            e.upload_sha256 = sha256;
            reply(study)
        }
        "study_export_bytes" => {
            let include_raw_2d = args
                .opt("includeRaw2d")?
                .or(args.opt("include_raw_2d")?)
                .unwrap_or(true);
            reply(payload::study_bytes_with_options(e, include_raw_2d)?)
        }
        "study_open_lab_example" => {
            let res = e.open_lab_example(&args.req::<String>("exampleId")?)?;
            clear_wasm_study_session(e);
            reply(res)
        }
        "study_run_pre_submission_audit" => {
            let req: Option<PreSubmissionAuditRequestDto> = args.opt("req")?;
            reply(run_pre_submission_audit_impl(e, req.as_ref())?)
        }
        "study_renumber_compounds_atomic" => {
            let updates: Vec<CompoundRenumberUpdateDto> = args.req("updates")?;
            reply(renumber_compounds_atomic_impl(e, &updates)?)
        }
        "study_set_characterization" => {
            let compound_id: Option<String> =
                args.opt("compoundId")?.or(args.opt("compound_id")?);
            let record = args.req("record")?;
            reply(e.set_compound_characterization(compound_id.as_deref(), record)?)
        }
        "compound_new" => reply(e.new_compound()),
        "compound_select" => reply(e.select_compound(&args.req::<String>("id")?)?),
        "compound_rename" => {
            let label: String = args.req("label")?;
            reply(e.rename_compound(&args.req::<String>("id")?, &label)?)
        }
        "compound_duplicate" => reply(e.duplicate_compound(&args.req::<String>("id")?)?),
        "compound_delete" => reply(e.delete_compound(&args.req::<String>("id")?)?),

        // 1D NMR & Spectroscopy CLI
        "list_dev_bmrb_fixtures" => reply(EngineCore::list_dev_bmrb_fixtures()),
        "open_bruker_1d" => {
            let mark_dirty = args.opt("markDirty")?.unwrap_or(true);
            reply(e.open_bruker_1d_with_dirty(&args.req::<String>("folderPath")?, mark_dirty)?)
        }
        "spectra_import_path" | "spectra_import_jcamp_bytes" | "spectra_import_bruker_bytes" => {
            reply(import_spectrum(e, args.file()?.path())?)
        }
        "spectra_load_overlay_path" => load_overlay(args.file()?.path()),
        "spectra_update_recipe" => reply(e.reprocess_bruker_recipe(args.req("req")?)?),
        "nmr_update_processing_params" => reply(e.reprocess_bruker_recipe(args.req("req")?)?),
        "nmr_edit_multiplet" => {
            reply(e.edit_multiplet_full(&args.req::<EditMultipletSpec>("req")?)?)
        }
        "nmr_delete_peaks_in_region" => {
            let count = e.delete_peaks_in_region(
                args.req::<f64>("hi")?,
                args.req::<f64>("lo")?,
                args.req::<bool>("singleLines")?,
            )?;
            reply((count, e.list_manual_peaks()))
        }
        "nmr_delete_multiplet_line" => reply(
            e.delete_multiplet_line(&args.req::<String>("id")?, args.req::<f64>("ppm")?)?,
        ),
        "nmr_delete_multiplets" => reply(e.delete_multiplets(&args.req::<Vec<String>>("ids")?)),
        "nmr_merge_multiplets" => reply(e.merge_multiplets(&args.req::<Vec<String>>("ids")?)?),
        "nmr_split_multiplet" => {
            let split_ppm = args.req("splitPpm")?;
            reply(e.split_multiplet(&args.req::<String>("id")?, split_ppm)?)
        }
        "spectra_set_open_options" => {
            e.open_options = args.req("options")?;
            Ok(Value::Null)
        }
        "spectra_auto_phase" => reply(e.run_auto_phase()?),
        "spectra_exclude_impurities" => reply(e.exclude_impurity_signals(args.req("signals")?)?),
        "spectra_analyze_multiplets" => reply(e.analyze_multiplets(args.opt("expectedTotalH")?)?),
        "spectra_get_multiplets" => reply(e.get_multiplets()),
        "spectra_add_integral_region" => {
            reply(e.add_integral_region(args.req("ppmHigh")?, args.req("ppmLow")?)?)
        }
        "spectra_delete_multiplet" => reply(e.delete_multiplet(&args.req::<String>("id")?)?),
        "spectra_calibrate_integral" => {
            let reference_h = args.req("referenceH")?;
            reply(e.calibrate_integral(&args.req::<String>("id")?, reference_h)?)
        }
        "spectra_update_integral_bias" => {
            let id: String = args
                .opt("id")?
                .or(args.opt("multipletId")?)
                .or(args.opt("multiplet_id")?)
                .ok_or_else(|| "missing argument `id`".to_owned())?;
            let bias: f64 = args.req("bias")?;
            let slope: f64 = args.req("slope")?;
            reply(e.update_integral_bias(&id, bias, slope)?)
        }
        "spectra_suggest_signal_peaks" => {
            let id: String = args.req("id")?;
            reply(e.suggest_signal_peaks(&id))
        }
        "spectra_signals_from_fit" => {
            let lines: Vec<[f64; 3]> = args.req("lines")?;
            reply(e.signals_from_fit(args.req("ppmHigh")?, args.req("ppmLow")?, &lines)?)
        }
        "spectra_toggle_signal_peak" => {
            let id: String = args.req("id")?;
            reply(e.toggle_signal_peak(&id, args.req("ppm")?, args.req("reach")?)?)
        }
        "spectra_classify_multiplet_from_peaks" => {
            let multiplet_id: String = args
                .opt("multipletId")?
                .or(args.opt("multiplet_id")?)
                .or(args.opt("id")?)
                .ok_or_else(|| "missing argument `multipletId`".to_owned())?;
            let peak_ppms: Vec<f64> = args
                .opt("peakPpms")?
                .or(args.opt("peak_ppms")?)
                .unwrap_or_default();
            reply(e.classify_multiplet_from_peaks(&multiplet_id, &peak_ppms)?)
        }
        "spectra_get_study_1d_traces" => {
            let max_points: usize = args
                .opt("maxPoints")?
                .or(args.opt("max_points")?)
                .unwrap_or(2048);
            let spectrum_id: Option<String> = args
                .opt("spectrumId")?
                .or(args.opt("spectrum_id")?);
            reply(e.get_study_1d_traces_filtered(max_points, spectrum_id.as_deref()))
        }
        "spectra_copy_to_compound" => {
            let spectrum_id: String = args
                .opt("spectrumId")?
                .or(args.opt("spectrum_id")?)
                .ok_or_else(|| "missing argument `spectrumId`".to_owned())?;
            let target_compound_id: String = args
                .opt("targetCompoundId")?
                .or(args.opt("target_compound_id")?)
                .ok_or_else(|| "missing argument `targetCompoundId`".to_owned())?;
            reply(e.copy_spectrum_to_compound(&spectrum_id, &target_compound_id)?)
        }
        "spectra_pick_peaks_in_region" => {
            let ppm_high: f64 = args
                .opt("ppmHigh")?
                .or(args.opt("ppm_high")?)
                .ok_or_else(|| "missing argument `ppmHigh`".to_owned())?;
            let ppm_low: f64 = args
                .opt("ppmLow")?
                .or(args.opt("ppm_low")?)
                .ok_or_else(|| "missing argument `ppmLow`".to_owned())?;
            let y_threshold: f64 = args
                .opt("yThreshold")?
                .or(args.opt("y_threshold")?)
                .ok_or_else(|| "missing argument `yThreshold`".to_owned())?;
            let marked: Vec<f64> = args.opt("marked")?.unwrap_or_default();
            reply(e.pick_peaks_in_region(ppm_high, ppm_low, y_threshold, &marked)?)
        }
        "reorder_compounds" => {
            let order: Vec<String> = args.req("order")?;
            reply(e.reorder_compounds(&order)?)
        }
        "spectra_move" => {
            let spectrum_id: String = args.req("spectrumId")?;
            let source: String = args.req("sourceCompoundId")?;
            let target: String = args.req("targetCompoundId")?;
            let before: Option<String> = args.opt("beforeId")?;
            let moved_id = e.move_spectrum(&spectrum_id, &source, &target, before.as_deref())?;
            Ok(json!({ "spectrum_id": moved_id, "study": reply(e.study_state("Moved spectrum"))? }))
        }
        "spectra_move_between_files" => {
            let spectrum_id: String = args.req("spectrumId")?;
            let source_compound: String = args.req("sourceCompoundId")?;
            let target_compound: String = args.req("targetCompoundId")?;
            let before: Option<String> = args.opt("beforeId")?;
            let moved_id = e.move_spectrum_between_files(
                &spectrum_id,
                (args.req("sourceFileId")?, &source_compound),
                (args.req("targetFileId")?, &target_compound),
                before.as_deref(),
            )?;
            Ok(json!({ "spectrum_id": moved_id, "study": reply(e.study_state("Moved spectrum"))? }))
        }
        "spectra_remove" => {
            let spectrum_id: String = args.req("spectrumId")?;
            let compound_id: String = args.req("compoundId")?;
            e.remove_spectrum(&spectrum_id, &compound_id)?;
            reply(e.study_state("Removed spectrum"))
        }
        "list_compound_spectra" => {
            let compound_id: Option<String> =
                args.opt("compoundId")?.or(args.opt("compound_id")?);
            reply(e.list_compound_spectra(compound_id.as_deref())?)
        }
        "select_compound_spectrum" => {
            let spectrum_id: String = args
                .opt("spectrumId")?
                .or(args.opt("spectrum_id")?)
                .ok_or_else(|| "missing argument `spectrumId`".to_owned())?;
            reply(e.select_compound_spectrum(&spectrum_id)?)
        }
        "nmr_add_manual_peak" => {
            let ppm: f64 = args.req("ppm")?;
            reply(e.add_manual_peak(ppm)?)
        }
        "nmr_delete_manual_peak" => {
            let peak_id: String = args
                .opt("peakId")?
                .or(args.opt("peak_id")?)
                .ok_or_else(|| "missing argument `peakId`".to_owned())?;
            reply(e.delete_manual_peak(&peak_id)?)
        }
        "spectra_set_linear_prediction" => {
            let mode: String = args.req("mode")?;
            let order: usize = args.opt("order")?.unwrap_or(16);
            let forward_points: usize = args
                .opt("forwardPoints")?
                .or(args.opt("forward_points")?)
                .unwrap_or(0);
            let backward_points: usize = args
                .opt("backwardPoints")?
                .or(args.opt("backward_points")?)
                .unwrap_or(0);
            reply(e.set_linear_prediction(&mode, order, forward_points, backward_points)?)
        }
        "spectra_scan_nmr_path" => {
            let file = args.file()?;
            reply(EngineCore::scan_nmr_path(&file.path().to_string_lossy())?)
        }
        "spectra_open_detected_nmr" => {
            let file = args.file()?;
            let selected_ids: Option<Vec<String>> = args
                .opt("selectedIds")?
                .or(args.opt("selected_ids")?);
            let skip_auto_pick_2d: bool = args
                .opt("skipAutoPick2d")?
                .or(args.opt("skip_auto_pick_2d")?)
                .unwrap_or(false);
            reply(e.open_detected_nmr(
                &file.path().to_string_lossy(),
                selected_ids.as_deref(),
                skip_auto_pick_2d,
            )?)
        }
        "spectra_draft_experimental" => reply(e.draft_experimental(&args.req::<String>("style")?)?),
        "spectra_export_figure" => {
            let request = export_request("spectrum".to_owned(), args)?;
            reply(payload::export_bytes(e, &request)?)
        }
        "spectra_set_view_state" => {
            let spectrum_id: Option<String> =
                args.opt("spectrumId")?.or(args.opt("spectrum_id")?);
            let view = args.req("view")?;
            reply(e.set_spectrum_view_state(spectrum_id.as_deref(), view)?)
        }
        "nmr_exec_cli" => {
            let cmd_line: String = args
                .opt("commandLine")?
                .or(args.opt("command_line")?)
                .or(args.opt("cmd")?)
                .ok_or_else(|| "missing argument `commandLine`".to_owned())?;
            let ctx: Option<SpectroscopyCliContextDto> = args.opt("ctx")?;
            reply(exec_spectroscopy_cli(e, &cmd_line, ctx.as_ref())?)
        }

        // Structure <-> NMR assignment
        "assign_list_links" => reply(e.list_assignment_links()),
        "assign_create_link" => {
            let h_slot: Option<String> = args.opt("hSlot")?;
            reply(e.create_assignment_link(
                &args.req::<String>("atomId")?,
                &args.req::<String>("multipletId")?,
                h_slot.as_deref(),
            )?)
        }
        "assign_delete_link" => reply(e.delete_assignment_link(&args.req::<String>("id")?)?),
        "nmr_predict_shifts" => reply(e.predict_nmr_shifts()),
        "nmr_auto_assign" => reply(e.auto_assign_nmr()),
        "nmr_detect_impurities" => {
            let req: DetectNmrImpuritiesRequest = args.opt("req")?.unwrap_or_default();
            reply(v05_pure::run_detect_impurities(e, &req)?)
        }
        "nmr_deconvolve_region" => {
            let req: DeconvolveNmrRegionRequest = args.req("req")?;
            reply(v05_pure::run_deconvolve_region(e, &req)?)
        }

        // Pure-Rust 2D NMR2 (`IST-S` NUS & `IN0` phase), qNMR, pseudo-2D, `.mzML` (full profile)
        #[cfg(not(feature = "viewer-only"))]
        "nmr_load_2d_spectrum" => {
            let file = args.file()?;
            let skip_auto_pick: bool = args
                .opt("skipAutoPick")?
                .or(args.opt("skip_auto_pick")?)
                .unwrap_or(false);
            e.keep_2d_state();
            let v05 = e.v05_session();
            let summary = nmr_load_2d_spectrum_with_options_impl(
                &file.path().to_string_lossy(),
                skip_auto_pick,
                &v05,
            )?;
            attach_2d_summary_to_engine(e, &summary);
            reply(summary)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_process_2d_spectrum" => {
            let recipe: Process2DSpectrumRequestDto = args
                .opt("recipe")?
                .or(args.opt("req")?)
                .unwrap_or_default();
            let v05 = e.v05_session();
            reply(nmr_process_2d_spectrum_impl(&recipe, &v05)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_set_2d_linear_prediction" => {
            let enabled: bool = args.req("enabled")?;
            let order: usize = args.opt("order")?.unwrap_or(16);
            let points: usize = args.opt("points")?.unwrap_or(0);
            let v05 = e.v05_session();
            reply(nmr_set_2d_linear_prediction_impl(enabled, order, points, &v05)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_render_2d_frame_nmr2" => {
            let req: Render2DFrameRequestDto = args.opt("req")?.unwrap_or_default();
            if let Some(res) = e.viewport_snapshots().render_nmr2_frame(&req) {
                reply(res?)
            } else {
                let v05 = e.v05_session();
                reply(nmr_render_2d_frame_nmr2_impl(&req, &v05)?)
            }
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_pick_2d_peaks" => {
            let req: Pick2DPeaksRequestDto = args.opt("req")?.unwrap_or_default();
            let v05 = e.v05_session();
            reply(nmr_pick_2d_peaks_impl(&req, &v05)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_2d_peak_at" => {
            let v05 = e.v05_session();
            reply(bondsmith_engine::v05_engine::nmr_2d_peak_at_impl(
                args.req("f2Ppm")?,
                args.req("f1Ppm")?,
                args.req("f2Reach")?,
                args.req("f1Reach")?,
                &v05,
            )?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_set_2d_markers" => {
            e.set_2d_markers(
                &args.req::<String>("datasetId")?,
                args.req("markers")?,
            )?;
            Ok(Value::Null)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_clear_2d_peaks" => {
            let v05 = e.v05_session();
            reply(nmr_clear_2d_peaks_impl(&v05)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_auto_assign_2d" => {
            let req: AutoAssign2DRequestDto = args.opt("req")?.unwrap_or_default();
            let v05 = e.v05_session();
            reply(nmr_auto_assign_2d_impl(e, &v05, &req)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_export_2d_figure" => {
            let mut req: Export2DFigureRequestDto = args.req("req")?;
            req.path = None;
            let v05 = e.v05_session();
            reply(nmr_export_2d_figure_impl(&req, &v05)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_compute_qnmr" => {
            let req: QnmrRequestDto = args.req("req")?;
            reply(nmr_compute_qnmr_impl(&req)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "nmr_fit_pseudo2d" => {
            let req: Pseudo2DRequestDto = args.req("req")?;
            reply(nmr_fit_pseudo2d_impl(&req)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "ms_load_mzml" => {
            let file = args.file()?;
            let v05 = e.v05_session();
            let summary = if file.mounted.is_some() {
                let slot = active_mzml_slot_path();
                if let Some(parent) = slot.parent() {
                    fs::create_dir_all(parent).map_err(|err| err.to_string())?;
                }
                let prev = fs::read(&slot).ok();
                let bytes = fs::read(file.path()).map_err(|err| err.to_string())?;
                fs::write(&slot, bytes).map_err(|err| err.to_string())?;
                match ms_load_mzml_impl(&slot.to_string_lossy(), &v05) {
                    Ok(mut summary) => {
                        if let Some(ref name) = file.display_name {
                            summary.name.clone_from(name);
                        }
                        summary
                    }
                    Err(err) => {
                        match prev {
                            Some(old_bytes) => {
                                let _ = fs::write(&slot, old_bytes);
                            }
                            None => {
                                let _ = fs::remove_file(&slot);
                            }
                        }
                        return Err(err);
                    }
                }
            } else {
                let summary = ms_load_mzml_impl(&file.path().to_string_lossy(), &v05)?;
                clear_active_mzml_slot();
                summary
            };
            attach_mzml_summary_to_engine(e, &summary);
            reply(summary)
        }
        #[cfg(not(feature = "viewer-only"))]
        "ms_extract_eic" => {
            let req: ExtractEicRequestDto = args.req("req")?;
            let v05 = e.v05_session();
            reply(ms_extract_eic_impl(&req, &v05)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "ms_match_hrms_envelope" => {
            let req: MatchHrmsRequestDto = args.req("req")?;
            let canvas_fallback = if req.theoretical_peaks.as_ref().is_none_or(Vec::is_empty)
                && req.formula.as_deref().map(str::trim).is_none_or(str::is_empty)
            {
                let adduct = req.adduct.as_deref().unwrap_or("M+H");
                e.simulate_isotope(adduct, Some(10_000.0)).map(|pat| {
                    let peaks: Vec<(f64, f64)> = pat
                        .peaks
                        .into_iter()
                        .map(|p| (p.mz, p.rel_intensity))
                        .collect();
                    HrmsCanvasFallback {
                        formula: pat.formula.unwrap_or_default(),
                        adduct: adduct.to_owned(),
                        peaks,
                    }
                })
            } else {
                None
            };
            let v05 = e.v05_session();
            reply(ms_match_hrms_envelope_impl(
                &req,
                canvas_fallback.as_ref(),
                &v05,
            )?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "ms_analyze_chiral_certified" => {
            let req: ChiralCertifiedRequest = match args.opt("req")? {
                Some(r) => r,
                None => serde_json::from_value(Value::Object(args.0.clone()))
                    .map_err(|e| format!("invalid argument `req`: {e}"))?,
            };
            let v05 = e.v05_session();
            reply(ms_analyze_chiral_certified_impl(&req, Some(&v05))?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "ms_analyze_pda_homogeneity" => {
            let req: PdaHomogeneityRequest = match args.opt("req")? {
                Some(r) => r,
                None => serde_json::from_value(Value::Object(args.0.clone()))
                    .map_err(|e| format!("invalid argument `req`: {e}"))?,
            };
            let v05 = e.v05_session();
            reply(ms_analyze_pda_homogeneity_impl(&req, Some(&v05))?)
        }

        // Naming, templates, med-chem, MS, stoichiometry, 3D, TLC, mechanism
        "chem_search_names" => {
            let limit = args.opt("limit")?;
            reply(e.search_names(&args.req::<String>("query")?, limit))
        }
        "chem_resolve_name" => reply(e.resolve_name(&args.req::<String>("query")?)),
        "chem_structure_to_name" => reply(e.structure_to_name()),
        "chem_list_templates" => {
            reply(e.list_templates(args.opt::<String>("category")?.as_deref()))
        }
        "chem_insert_quick" => reply(e.insert_quick(&args.req("payload")?)?),
        "chem_compute_descriptors" => reply(e.compute_descriptors()),
        "chem_simulate_isotope" => {
            let resolution = args.opt("resolution")?;
            reply(e.simulate_isotope(&args.req::<String>("adduct")?, resolution))
        }
        "chem_compute_stoichiometry" => {
            let overrides: Option<Vec<StoichRowInputDto>> = args.opt("overrides")?;
            reply(e.compute_stoichiometry(
                overrides.as_deref(),
                args.opt("scaleMmol")?,
                args.opt("isolatedMg")?,
            ))
        }
        "chem_generate_conformer_3d" => {
            let include_hydrogens = args.opt("includeHydrogens")?.unwrap_or(true);
            reply(e.generate_conformer_3d(include_hydrogens))
        }
        "chem_copy_format_text" => {
            let result = e.generate_chemical_copy_text(&args.req::<String>("format")?);
            let (text, error) = match result {
                Ok(text) => (Some(text), None),
                Err(error) => (None, Some(error)),
            };
            reply(ChemicalCopyTextResult {
                ok: error.is_none(),
                text,
                error,
            })
        }
        #[cfg(not(feature = "viewer-only"))]
        "chem_measure_3d_geometry" => {
            let req: Measure3DGeometryRequestDto = args.req("req")?;
            let v05 = e.v05_session();
            reply(chem_measure_3d_geometry_impl(&req, &v05)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "chem_check_mechanism_step" => {
            let req: MechanismCheckRequestDto = args.req("req")?;
            reply(chem_check_mechanism_step_impl(e, &req)?)
        }
        #[cfg(not(feature = "viewer-only"))]
        "chem_render_tlc_svg" => {
            let plate: TlcPlateInputDto = args.req("plate")?;
            reply(chem_render_tlc_svg_impl(&plate)?)
        }
        "chem_export_chemfig" => {
            let req: ExportChemfigRequest = args.opt("req")?.unwrap_or_default();
            reply(v05_pure::run_export_chemfig(e, &req)?)
        }
        "chem_export_nmredata" => {
            let req: ExportNmreDataRequest = args.opt("req")?.unwrap_or_default();
            reply(v05_pure::run_export_nmredata(e, &req)?)
        }
        "chem_export_si_docx" => {
            let req: ExportSiDocxRequest = args.opt("req")?.unwrap_or_default();
            let (dto, _bytes) = v05_pure::run_export_si_docx(e, &req)?;
            reply(dto)
        }
        #[cfg(not(feature = "viewer-only"))]
        "chem_compile_si_pdf" => {
            let mut req: CompileSiPdfRequestDto = args.req("req")?;
            req.output_path = None;
            let snap = StudyExportSnapshot::capture(e);
            let v05 = e.v05_session();
            reply(chem_compile_si_pdf_impl(&req, Some(&snap), Some(&v05))?)
        }
        "chem_patch_docx_in_place" => {
            let mut req: PatchDocxInPlaceRequestDto = args.opt("req")?.unwrap_or_default();
            req.output_path = None;
            reply(patch_docx_in_place_impl(e, &req)?)
        }
        "chem_export_overleaf_compounds_sty" => {
            let mut req: ExportOverleafStyRequestDto = args.opt("req")?.unwrap_or_default();
            req.output_path = None;
            reply(export_overleaf_compounds_sty_impl(e, &req)?)
        }
        "chem_build_helm_biopolymer" => {
            let req: BuildHelmBiopolymerRequest = args.req("req")?;
            reply(v05_pure::run_build_helm_biopolymer(e, &req)?)
        }

        _ => Err(unknown(cmd)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::{Mutex, MutexGuard, PoisonError};

    /// The mzML slot is one file for the whole process: tests that open studies would remove it from
    /// under a test that is using it, so these run one at a time.
    fn mzml_slot_guard() -> MutexGuard<'static, ()> {
        static SLOT: Mutex<()> = Mutex::new(());
        SLOT.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Every listed command must reach its arm. Missing arguments may fail, "not available" may
    /// not.
    #[test]
    fn listed_commands_are_dispatched_and_exist_in_the_native_plugin() {
        let _slot = mzml_slot_guard();
        let native: &[&str] = include!("../../tauri-plugin-bondsmith/src/command_list.rs");
        let mut engine = EngineCore::new();
        for cmd in JSON_COMMANDS {
            if let Err(e) = run_json(&mut engine, cmd, "{}") {
                assert_ne!(e, unknown(cmd), "command `{cmd}` fell through to unknown()");
            }
            let browser_only = cmd.ends_with("_bytes") && cmd.starts_with("spectra_import_");
            assert!(
                browser_only || native.contains(cmd),
                "WASM command `{cmd}` missing from tauri-plugin-bondsmith/src/command_list.rs"
            );
        }
        for cmd in BINARY_COMMANDS {
            if let Err(e) = run_binary(&mut engine, cmd, "{}") {
                assert_ne!(e, unknown(cmd));
            }
            assert!(native.contains(cmd), "{cmd}");
        }
    }

    #[test]
    fn wasm_capabilities_explicitly_report_pure_rust_fallback_and_missing_rdkit_features() {
        let mut engine = EngineCore::new();
        let status_str = run_json(&mut engine, "get_runtime_status", "{}").unwrap();
        let status: Value = serde_json::from_str(&status_str).unwrap();
        assert_eq!(status["rdkit_ready"], Value::Bool(false));

        let expected = json!({
            "chem.inchikey": false,
            "chem.cip": false,
            "chem.layout2d": false,
            "chem.canonical_smiles": false,
            "chem.pure_rust_fallback": true,
            "rdkit": false,
            "nmr2d": !cfg!(feature = "viewer-only"),
            "mzml": !cfg!(feature = "viewer-only"),
            "native_fs": false,
            "ai": false,
            "zero_egress_policy": true,
            "open_lookup": false,
        });
        assert_eq!(status["capabilities"], expected);

        let direct: Value = serde_json::from_str(&crate::wasm_capabilities()).unwrap();
        assert_eq!(direct, expected);

        let rc_str = run_json(&mut engine, "get_runtime_capabilities", "{}").unwrap();
        let rc: RuntimeCapabilities = serde_json::from_str(&rc_str).unwrap();
        assert_eq!(rc, RuntimeCapabilities::for_wasm());
    }

    #[test]
    fn v05_and_v12_pure_rust_wasm_commands_work_end_to_end() {
        let _slot = mzml_slot_guard();
        let mut engine = EngineCore::new();

        // 1. chemfig (direct + dispatch_json)
        let cf: Value = serde_json::from_str(
            &run_v05_direct(&mut engine, "chem_export_chemfig", "{}").unwrap(),
        )
        .unwrap();
        assert_eq!(cf["ok"], true);
        assert!(cf["latex"].as_str().unwrap().contains("\\chemfig{"));

        // 2. nmredata (direct + provenance check)
        let nmre: Value = serde_json::from_str(
            &run_v05_direct(
                &mut engine,
                "chem_export_nmredata",
                r#"{"solvent":"CDCl3"}"#,
            )
            .unwrap(),
        )
        .unwrap();
        assert_eq!(nmre["ok"], true);
        let sdf = nmre["sdf_text"].as_str().unwrap();
        assert!(sdf.contains("NMREDATA_VERSION"));
        assert!(chem_model::nmredata::verify_nmredata_provenance(sdf).unwrap());

        // 3. SI DOCX (via dispatch_json)
        let docx: Value = serde_json::from_str(
            &run_json(
                &mut engine,
                "chem_export_si_docx",
                r#"{"req":{"manuscript_title":"WASM SI","journal_style":"jacs_acs"}}"#,
            )
            .unwrap(),
        )
        .unwrap();
        assert_eq!(docx["ok"], true);
        let docx_bytes = BASE64
            .decode(docx["bytes_base64"].as_str().unwrap())
            .unwrap();
        assert!(docx_bytes.starts_with(b"PK\x03\x04"));

        // 4. HELM biopolymer builder
        let helm: Value = serde_json::from_str(
            &run_v05_direct(
                &mut engine,
                "chem_build_helm_biopolymer",
                r#"{"sequence":"AGS","kind":"peptide","cyclic":false}"#,
            )
            .unwrap(),
        )
        .unwrap();
        assert_eq!(helm["formula"], "C8H15N3O5");
        assert_eq!(helm["monomer_count"], 3);

        // 5. Fulmer (2010) trace-impurity detector
        let imp: Value = serde_json::from_str(
            &run_v05_direct(
                &mut engine,
                "nmr_detect_impurities",
                r#"{"solvent":"CDCl3","nucleus":"1H","peaks":[
                    {"ppm":4.12,"intensity":0.5},
                    {"ppm":2.05,"intensity":0.8},
                    {"ppm":1.26,"intensity":0.7}
                ]}"#,
            )
            .unwrap(),
        )
        .unwrap();
        let matches = imp["matches"].as_array().unwrap();
        assert!(
            matches
                .iter()
                .any(|m| m["short_name"] == "EtOAc" && m["multi_signal_confirmed"] == true)
        );

        // 6. 1D line-shape deconvolution
        let n = 401;
        let axis: Vec<f64> = (0..n).map(|i| 4.0 - i as f64 * 0.005).collect();
        let spec: Vec<f64> = axis
            .iter()
            .map(|&x| {
                let d1 = (x - 3.10) / 0.015;
                let d2 = (x - 2.95) / 0.015;
                1.0 / (1.0 + d1 * d1) + 0.8 / (1.0 + d2 * d2)
            })
            .collect();
        let deconv_args = json!({
            "ppm_axis": axis,
            "spectrum": spec,
            "ppm_high": 3.4,
            "ppm_low": 2.6,
            "model": "lorentzian",
            "sfo1_mhz": 500.0
        })
        .to_string();
        let deconv: Value = serde_json::from_str(
            &run_v05_direct(&mut engine, "nmr_deconvolve_region", &deconv_args).unwrap(),
        )
        .unwrap();
        assert_eq!(deconv["converged"], true);
        assert_eq!(deconv["components"].as_array().unwrap().len(), 2);
        assert!(deconv["r_squared"].as_f64().unwrap() > 0.99);

        // 7. Spectroscopy CLI (`;`-chained)
        let cli: Value = serde_json::from_str(
            &run_json(
                &mut engine,
                "nmr_exec_cli",
                r#"{"commandLine":"lb 0.3; efp; apk; abs; sref; pp; int; xfb; zf 4"}"#,
            )
            .unwrap(),
        )
        .unwrap();
        assert_eq!(cli["ok"], true);
        assert_eq!(cli["steps"].as_array().unwrap().len(), 9);

        // 8. Reviewer #2 Pre-Submission Audit & Overleaf compounds.sty
        let audit: Value = serde_json::from_str(
            &run_json(&mut engine, "study_run_pre_submission_audit", "{}").unwrap(),
        )
        .unwrap();
        assert!(audit["audit_summary_markdown"].as_str().unwrap().contains("Raw-FID Provenance"));

        let sty: Value = serde_json::from_str(
            &run_json(&mut engine, "chem_export_overleaf_compounds_sty", "{}").unwrap(),
        )
        .unwrap();
        assert_eq!(sty["ok"], true);
        assert!(sty["sty_text"].as_str().unwrap().contains("\\ProvidesPackage{compounds}"));

        // 9. Native CDX & CDXML clipboard payload
        let clip: Value = serde_json::from_str(
            &run_json(
                &mut engine,
                "clipboard_serialize_ios",
                r#"{"profile":"universal_mac_pdf14"}"#,
            )
            .unwrap(),
        )
        .unwrap();
        assert!(clip["cdxBase64"].as_str().is_some_and(|s| !s.is_empty()));
        assert!(clip["cdxmlString"].as_str().is_some_and(|s| s.contains("<CDXML")));

        // 10. v1.3 pure-Rust certified chiral %ee & 3D PDA homogeneity in WASM
        #[cfg(not(feature = "viewer-only"))]
        {
            let mut rt = Vec::new();
            let mut rac_y = Vec::new();
            let mut samp_y = Vec::new();
            for i in 0..=400 {
                let t = i as f64 * 0.05;
                let g1 = (-0.5 * ((t - 6.0) / 0.20).powi(2)).exp();
                let g2 = (-0.5 * ((t - 9.0) / 0.20).powi(2)).exp();
                rt.push(t);
                rac_y.push(100.0 * g1 + 100.0 * g2);
                samp_y.push(190.0 * g1 + 10.0 * g2);
            }
            let chiral_args = json!({
                "req": {
                    "sample_trace_json": json!({"rt_min": rt, "intensities": samp_y}).to_string(),
                    "racemate_trace_json": json!({"rt_min": rt, "intensities": rac_y}).to_string(),
                    "convention": "usp621_harmonized",
                    "split_mode": "auto"
                }
            })
            .to_string();
            let chiral: Value = serde_json::from_str(
                &run_json(&mut engine, "ms_analyze_chiral_certified", &chiral_args).unwrap(),
            )
            .unwrap();
            assert_eq!(chiral["certified"], true);
            assert!((chiral["ee_pct"].as_f64().unwrap() - 90.0).abs() < 0.5);
            assert!((chiral["er_major"].as_f64().unwrap() - 95.0).abs() < 0.5);

            let enc = |vals: &[f64]| {
                let mut raw = Vec::with_capacity(vals.len() * 8);
                for &v in vals {
                    raw.extend_from_slice(&v.to_le_bytes());
                }
                BASE64.encode(&raw)
            };
            let wl_b64 = enc(&[220.0, 254.0, 280.0]);
            let mut specs = String::new();
            for idx in 0..7usize {
                let t = 4.0 + idx as f64 * 0.25;
                let env = (-(t - 4.75).powi(2) / (2.0 * 0.35_f64.powi(2))).exp();
                let abs_b64 = enc(&[0.3 * env, 0.7 * env, 0.2 * env]);
                specs.push_str(&format!(
                    r#"<spectrum index="{idx}" id="p={idx}" defaultArrayLength="3">
                    <cvParam accession="MS:1000806"/><scanList count="1"><scan>
                    <cvParam accession="MS:1000016" value="{t}" unitAccession="UO:0000031"/>
                    </scan></scanList><binaryDataArrayList count="2">
                    <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000617"/><binary>{wl_b64}</binary></binaryDataArray>
                    <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000618"/><binary>{abs_b64}</binary></binaryDataArray>
                    </binaryDataArrayList></spectrum>"#
                ));
            }
            let pda_xml = format!(
                r#"<mzML><run id="wasm_pda"><spectrumList count="7">{specs}</spectrumList></run></mzML>"#
            );
            let pda_args = json!({
                "req": {
                    "mzml_bytes_b64": BASE64.encode(pda_xml.as_bytes()),
                    "start_min": 4.2,
                    "end_min": 5.3,
                    "noise_floor_au": 0.01
                }
            })
            .to_string();
            let pda: Value = serde_json::from_str(
                &run_json(&mut engine, "ms_analyze_pda_homogeneity", &pda_args).unwrap(),
            )
            .unwrap();
            assert_eq!(
                pda["label"],
                "PDA Spectral Homogeneity (Chromophore Similarity)"
            );
            assert_eq!(pda["saturation_warning"], false);
            assert_eq!(pda["is_homogeneous"], true);
        }
    }

    #[test]
    fn bh6_p2_2_upload_size_cap_and_isolated_upload_prefix() {
        // 1. Oversized base64 payload (> 64 MiB encoded) is rejected before decoding.
        let oversized = "A".repeat(MAX_UPLOAD_ENCODED_BYTES + 4);
        let mut args = Args::parse(
            &json!({
                "path": "huge.mzML",
                "bytesBase64": oversized,
            })
            .to_string(),
        )
        .unwrap();
        let err = args.file().err().expect("oversized upload must fail");
        assert!(err.contains("64 MiB"), "unexpected err: {err}");

        // 2. Hostile path targeting `/samples/bmrb/...` mounts under isolated upload dir and never touches target.
        let mut args = Args::parse(
            &json!({
                "path": "/samples/bmrb/bmse000427_1H/acqus",
                "bytesBase64": BASE64.encode(b"payload"),
            })
            .to_string(),
        )
        .unwrap();
        let mounted_path = {
            let file = args.file().expect("isolated upload mount");
            assert!(
                !file.path().starts_with("/samples"),
                "upload must never mount under /samples: {}",
                file.path().display()
            );
            assert!(
                file.path().starts_with(upload_base_dir()),
                "upload must mount under isolated upload base dir: {}",
                file.path().display()
            );
            assert_eq!(
                file.path().file_name().and_then(|n| n.to_str()),
                Some("acqus")
            );
            assert_eq!(fs::read(file.path()).unwrap(), b"payload");
            file.path().to_path_buf()
        };
        assert!(!mounted_path.exists(), "upload cleaned up on InputFile::drop");
    }

    #[cfg(not(feature = "viewer-only"))]
    #[test]
    fn bh6_p1_3_p1_1_p2_3_wasm_mzml_persists_for_pda_attaches_and_clears_on_study_open() {
        let _slot = mzml_slot_guard();
        let mut engine = EngineCore::new();
        let enc = |vals: &[f64]| {
            let mut raw = Vec::with_capacity(vals.len() * 8);
            for &v in vals {
                raw.extend_from_slice(&v.to_le_bytes());
            }
            BASE64.encode(&raw)
        };
        let wl_b64 = enc(&[220.0, 254.0, 280.0]);
        let mut specs = String::new();
        for idx in 0..7usize {
            let t = 4.0 + idx as f64 * 0.25;
            let env = (-(t - 4.75).powi(2) / (2.0 * 0.35_f64.powi(2))).exp();
            let abs_b64 = enc(&[0.3 * env, 0.7 * env, 0.2 * env]);
            specs.push_str(&format!(
                r#"<spectrum index="{idx}" id="p={idx}" defaultArrayLength="3">
                <cvParam accession="MS:1000806"/><scanList count="1"><scan>
                <cvParam accession="MS:1000016" value="{t}" unitAccession="UO:0000031"/>
                </scan></scanList><binaryDataArrayList count="2">
                <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000617"/><binary>{wl_b64}</binary></binaryDataArray>
                <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000618"/><binary>{abs_b64}</binary></binaryDataArray>
                </binaryDataArrayList></spectrum>"#
            ));
        }
        let pda_xml = format!(
            r#"<mzML><run id="wasm_pda_slot"><spectrumList count="7">{specs}</spectrumList></run></mzML>"#
        );

        // 1. Load via `ms_load_mzml` with `bytesBase64` -> persists in replaceable slot and attaches to engine.
        let load_args = json!({
            "path": "my_run.mzML",
            "bytesBase64": BASE64.encode(pda_xml.as_bytes()),
        })
        .to_string();
        let loaded: Value = serde_json::from_str(
            &run_json(&mut engine, "ms_load_mzml", &load_args).expect("ms_load_mzml"),
        )
        .unwrap();
        assert_eq!(loaded["name"], "my_run.mzML");
        assert!(active_mzml_slot_path().is_file());
        assert!(
            engine
                .list_compound_spectra(None)
                .unwrap()
                .iter()
                .any(|s| s.vendor == "mzml" && s.name == "my_run.mzML"),
            "ms_load_mzml must attach summary to EngineCore"
        );

        // 2. Follow-up `ms_analyze_pda_homogeneity` without `mzml_path` / `mzml_bytes_b64` succeeds using active slot!
        let pda_args = json!({
            "req": {
                "start_min": 4.2,
                "end_min": 5.3,
                "noise_floor_au": 0.01
            }
        })
        .to_string();
        let pda: Value = serde_json::from_str(
            &run_json(&mut engine, "ms_analyze_pda_homogeneity", &pda_args)
                .expect("follow-up PDA homogeneity from persisted active mzML"),
        )
        .unwrap();
        assert_eq!(pda["is_homogeneous"], true);

        // 3. Opening a new study clears `v05_session` AND removes the persisted active mzML slot.
        let exported = payload::study_bytes(&mut engine).unwrap();
        let reopen_args = json!({
            "path": "reopen.chemz",
            "bytesBase64": exported.bytes_base64,
        })
        .to_string();
        run_json(&mut engine, "study_open_path", &reopen_args).expect("study_open_path");
        assert!(engine.v05_session().inner.lock().unwrap().active_mzml.is_none());
        assert!(
            !active_mzml_slot_path().exists(),
            "study reset must clean active mzML slot"
        );
    }

    #[test]
    fn issue13_wasm_commands_execute_natively() {
        let _slot = mzml_slot_guard();
        let mut engine = EngineCore::new();

        // 1. study_new_empty
        let empty: Value =
            serde_json::from_str(&run_json(&mut engine, "study_new_empty", "{}").unwrap()).unwrap();
        assert_eq!(empty["active_id"], "cmpd_001");
        assert_eq!(empty["compounds"][0]["label"], "Compound 1");
        assert_eq!(empty["compounds"][0]["atoms"], 0);
        assert!(empty["spectra_by_compound"]["cmpd_001"].as_array().unwrap().is_empty());

        // 2. Load a synthetic 1D JCAMP spectrum via bytesBase64 -> pick_peaks_in_region + LP
        let mut xy = String::from(
            "##TITLE=WASM Issue13 Test\n##JCAMP-DX=5.00\n##DATA TYPE=NMR SPECTRUM\n\
             ##.OBSERVE NUCLEUS=^1H\n##.OBSERVE FREQUENCY=500.0\n##XUNITS=PPM\n##YUNITS=ARBITRARY UNITS\n\
             ##FIRSTX=10.0\n##LASTX=0.0\n##NPOINTS=201\n##XYPOINTS=(XY..XY)\n",
        );
        for i in 0..=200usize {
            let x = 10.0 - i as f64 * 0.05;
            let y = 100.0 / (1.0 + ((x - 7.0) / 0.08).powi(2))
                + 15.0 / (1.0 + ((x - 3.0) / 0.08).powi(2));
            xy.push_str(&format!("{x:.4} {y:.4}\n"));
        }
        xy.push_str("##END=\n");

        let import_args = json!({
            "path": "wasm_test.jdx",
            "bytesBase64": BASE64.encode(xy.as_bytes()),
        })
        .to_string();
        run_json(&mut engine, "spectra_import_path", &import_args).expect("import jcamp in wasm");

        let picked: Value = serde_json::from_str(
            &run_json(
                &mut engine,
                "spectra_pick_peaks_in_region",
                r#"{"ppmHigh":8.0,"ppmLow":6.0,"yThreshold":50.0}"#,
            )
            .expect("spectra_pick_peaks_in_region"),
        )
        .unwrap();
        assert_eq!(picked.as_array().unwrap().len(), 1);

        let lp: Value = serde_json::from_str(
            &run_json(
                &mut engine,
                "spectra_set_linear_prediction",
                r#"{"mode":"forward","order":8,"forwardPoints":16,"backwardPoints":0}"#,
            )
            .expect("spectra_set_linear_prediction"),
        )
        .unwrap();
        assert_eq!(lp["lp_mode"], "forward");
        assert_eq!(lp["lp_order"], 8);
        assert_eq!(lp["lp_forward_points"], 16);

        // 3. scan_nmr_path via bytesBase64
        let scan_args = json!({
            "path": "wasm_scan.jdx",
            "bytesBase64": BASE64.encode(xy.as_bytes()),
        })
        .to_string();
        let scanned: Value = serde_json::from_str(
            &run_json(&mut engine, "spectra_scan_nmr_path", &scan_args)
                .expect("spectra_scan_nmr_path"),
        )
        .unwrap();
        assert_eq!(scanned.as_array().unwrap().len(), 1);
        assert_eq!(scanned[0]["dimension"], "1d");
    }
}

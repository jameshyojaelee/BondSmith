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
use bondsmith_engine::backend::{EngineCore, prepare_bruker_import};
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
    HrmsCanvasFallback, StudyExportSnapshot, chem_check_mechanism_step_impl,
    chem_compile_si_pdf_impl, chem_measure_3d_geometry_impl, chem_render_tlc_svg_impl,
    ms_extract_eic_impl, ms_load_mzml_impl, ms_match_hrms_envelope_impl, nmr_auto_assign_2d_impl,
    nmr_compute_qnmr_impl, nmr_export_2d_figure_impl, nmr_fit_pseudo2d_impl,
    nmr_load_2d_spectrum_impl, nmr_pick_2d_peaks_impl, nmr_process_2d_spectrum_impl,
    nmr_render_2d_frame_nmr2_impl,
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
    "study_open_path",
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
    "spectra_analyze_multiplets",
    "spectra_get_multiplets",
    "spectra_add_integral_region",
    "spectra_delete_multiplet",
    "spectra_calibrate_integral",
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
    "nmr_render_2d_frame_nmr2",
    #[cfg(not(feature = "viewer-only"))]
    "nmr_pick_2d_peaks",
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

    /// The file named by `path`, with the contents sent as `bytesBase64` (if any) in place.
    fn file(&mut self) -> Result<InputFile, String> {
        let path: String = self.req("path")?;
        let path = PathBuf::from(path.trim());
        if path.file_name().is_none() {
            return Err("path is empty".to_owned());
        }
        let Some(encoded) = self.opt::<String>("bytesBase64")? else {
            return Ok(InputFile {
                path,
                mounted: None,
            });
        };
        let bytes = BASE64
            .decode(encoded.trim())
            .map_err(|e| format!("cannot decode `{}`: {e}", path.display()))?;
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        fs::write(&path, bytes).map_err(|e| e.to_string())?;
        let mounted = Some(path.clone());
        Ok(InputFile { path, mounted })
    }
}

/// An uploaded file that lives as long as the command that reads it.
struct InputFile {
    path: PathBuf,
    mounted: Option<PathBuf>,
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
        "study_open_path" => reply(payload::open_study(e, args.file()?.path())?),
        "study_export_bytes" => reply(payload::study_bytes(e)?),
        "study_open_lab_example" => reply(e.open_lab_example(&args.req::<String>("exampleId")?)?),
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
        "spectra_auto_phase" => reply(e.run_auto_phase()?),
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
            let v05 = e.v05_session();
            reply(nmr_load_2d_spectrum_impl(
                &file.path().to_string_lossy(),
                &v05,
            )?)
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
            reply(ms_load_mzml_impl(&file.path().to_string_lossy(), &v05)?)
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

    /// Every listed command must reach its arm. Missing arguments may fail, "not available" may
    /// not.
    #[test]
    fn listed_commands_are_dispatched_and_exist_in_the_native_plugin() {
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
}

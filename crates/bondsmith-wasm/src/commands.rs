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
use serde::Serialize;
use serde::de::DeserializeOwned;
use serde_json::{Map, Value, json};

use crate::backend::{EngineCore, prepare_bruker_import};
use crate::draw_ops::DrawOp;
use crate::multi_spectra_import::{
    DetectedVendorFormat, detect_vendor_format, load_multi_vendor_1d,
};
use crate::payload::{self, ExportRequest};
use crate::scheme_ops::{AlignMode, SchemeSelection};
use crate::scheme_templates::TEMPLATES;
use crate::v04_dto::{
    ChemicalCopyTextResult, OVERLAY_TRACE_PALETTE, QuickInsertPayloadDto, SpectraLoadResultDto,
    StoichRowInputDto, imported_spectrum_to_overlay_trace,
};
use crate::v05_pure::{
    self, BuildHelmBiopolymerRequest, DeconvolveNmrRegionRequest, DetectNmrImpuritiesRequest,
    ExportChemfigRequest, ExportNmreDataRequest, ExportSiDocxRequest,
};

/// Commands answered by [`run_json`]. `tests` checks that each one has a match arm.
pub const JSON_COMMANDS: &[&str] = &[
    "get_runtime_status",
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
    // Schemes
    "scheme_align",
    "scheme_copy_selection",
    "scheme_insert_template",
    "scheme_list_templates",
    // Clipboard + export payloads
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
    "compound_new",
    "compound_select",
    "compound_rename",
    "compound_duplicate",
    "compound_delete",
    // 1D NMR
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
    // Structure <-> NMR assignment
    "assign_list_links",
    "assign_create_link",
    "assign_delete_link",
    "nmr_predict_shifts",
    "nmr_auto_assign",
    // v0.5 pure-compute NMR analysis
    "nmr_detect_impurities",
    "nmr_deconvolve_region",
    // Naming, templates, med-chem, MS, stoichiometry, 3D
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
    // v0.5 pure-compute publishing & biopolymers
    "chem_export_chemfig",
    "chem_export_nmredata",
    "chem_export_si_docx",
    "chem_build_helm_biopolymer",
];

/// Commands answered by [`run_binary`].
pub const BINARY_COMMANDS: &[&str] = &["draw_get_scene_binary", "drag_phase_frame"];

const NO_INCHIKEY: &str = "Not available in the browser version (needs RDKit)";

/// Validates a standard 27-character InChIKey (`XXXXXXXXXXXXXX-YYYYYYYYYY-Z`).
/// The shared `backend` module calls this as `crate::commands::is_valid_inchikey`.
#[must_use]
pub fn is_valid_inchikey(raw: &str) -> bool {
    let b = raw.trim().as_bytes();
    b.len() == 27
        && b.iter().enumerate().all(|(i, c)| match i {
            14 | 25 => *c == b'-',
            _ => c.is_ascii_uppercase(),
        })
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

/// An uploaded file that lives as long as the command that reads it. What the engine still needs
/// afterwards (parsed scenes, extracted zip folders) it keeps itself.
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
/// Here RDKit never arrives, so say that plainly. `properties` sits in the reply itself or in
/// `properties` / `study`.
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
            engine.encode_active_scene_bsds(style_id.as_deref())
        }
        // The client draws its own labelled "Synthetic preview" when nothing is loaded.
        "drag_phase_frame" => engine
            .render_spectra_frame_nmr1(&args.req("req")?)
            .ok_or_else(|| "no spectrum loaded".to_owned()),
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
}

impl WasmCapabilities {
    /// Exact capability matrix for the browser / WASM pure-Rust build.
    #[must_use]
    pub const fn current() -> Self {
        Self {
            chem_inchikey: false,
            chem_cip: false,
            chem_layout2d: false,
            chem_canonical_smiles: false,
            chem_pure_rust_fallback: true,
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
            "effective_mode": "wasm",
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
            "{} is a 2D NMR dataset and is not supported by the 1D spectrum importer",
            vendor.label()
        )),
        Some(DetectedVendorFormat::MzmlLcMs) => Err(
            "LC-MS / HRMS (.mzML) files are not supported by the 1D NMR spectrum importer"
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

fn run(e: &mut EngineCore, cmd: &str, args: &mut Args) -> Result<Value, String> {
    match cmd {
        "get_runtime_status" => Ok(runtime_status()),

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

        // Schemes
        "scheme_align" => {
            let selection: SchemeSelection = args.req("selection")?;
            let mode: AlignMode = args.req("mode")?;
            reply(e.apply_edit(&DrawOp::AlignSelection { selection, mode })?)
        }
        "scheme_copy_selection" => {
            reply(e.copy_selection_to_canvas_clipboard(&args.req("selection")?)?)
        }
        "scheme_insert_template" => {
            reply(e.insert_scheme_template(&args.req::<String>("templateId")?)?)
        }
        "scheme_list_templates" => reply(TEMPLATES),

        // Clipboard + export payloads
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
        "compound_new" => reply(e.new_compound()),
        "compound_select" => reply(e.select_compound(&args.req::<String>("id")?)?),
        "compound_rename" => {
            let label: String = args.req("label")?;
            reply(e.rename_compound(&args.req::<String>("id")?, &label)?)
        }
        "compound_duplicate" => reply(e.duplicate_compound(&args.req::<String>("id")?)?),
        "compound_delete" => reply(e.delete_compound(&args.req::<String>("id")?)?),

        // 1D NMR
        "list_dev_bmrb_fixtures" => reply(EngineCore::list_dev_bmrb_fixtures()),
        // Another experiment of an imported zip: its folder is still in the temp directory.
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
        // The caller copies the text itself (`copyToClipboard` is a desktop feature).
        "spectra_draft_experimental" => reply(e.draft_experimental(&args.req::<String>("style")?)?),
        "spectra_export_figure" => {
            let request = export_request("spectrum".to_owned(), args)?;
            reply(payload::export_bytes(e, &request)?)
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

        // Naming, templates, med-chem, MS, stoichiometry, 3D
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
                assert_ne!(e, unknown(cmd));
            }
            let browser_only = cmd.ends_with("_bytes") && cmd.starts_with("spectra_import_");
            assert!(browser_only || native.contains(cmd), "{cmd}");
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
        });
        assert_eq!(status["capabilities"], expected);

        let direct: Value = serde_json::from_str(&crate::wasm_capabilities()).unwrap();
        assert_eq!(direct, expected);
    }

    #[test]
    fn v05_pure_rust_wasm_commands_and_direct_helpers_work() {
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
    }
}

//! Tauri v2 command handlers wired to BondSmith Rust workspace crates.

use std::collections::BTreeMap;
use std::f32::consts::PI;
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex, mpsc};
use std::time::Instant;

use serde::Serialize;
use tauri::ipc::{InvokeResponseBody, Response};
use tauri::{AppHandle, State};

use crate::backend::{
    ActionReceipt, AssignmentLinkDto, AutoPhaseDto, CompoundPropertiesDto, DevBmrbFixture,
    EditPreviewDto, EditReceipt, EngineCore, MultipletDto, SpectraFrameRequest, SpectraLoadedDto,
    StudyStateDto, UpdateRecipeRequest,
};
use crate::draw_ops::DrawOp;
use crate::scheme_ops::{AlignMode, SchemeSelection};
use crate::scheme_templates::{SchemeTemplateInfo, TEMPLATES};
use crate::ipc_wire::{
    NMR1_FLAG_AUTO_PHASED, NMR1_FLAG_BASELINE_APPLIED, NMR1_FLAG_SOLVENT_REFERENCED, Nmr1Envelope,
};
use crate::linux_guard::LinuxGraphicsGuardReport;
use crate::macos_promotion::{self, PromotionStatus};

#[derive(Debug, Clone, Serialize)]
pub struct RuntimeStatus {
    pub app_name: &'static str,
    pub version: &'static str,
    pub promotion_status: PromotionStatus,
    pub low_power_mode: bool,
    pub rdkit_ready: bool,
    pub linux_guard: LinuxGraphicsGuardReport,
}

#[derive(Debug)]
pub struct DesktopState {
    pub promotion_status: Mutex<PromotionStatus>,
    pub linux_guard: LinuxGraphicsGuardReport,
    pub engine: Mutex<EngineCore>,
    /// Loopback Live MCP Canvas Bridge (`None` while disabled).
    pub live_bridge: Mutex<Option<crate::ai_bridge::LiveBridgeServer>>,
    /// File paths received from CLI args or macOS Finder `RunEvent::Opened` awaiting frontend consumption.
    pub pending_open_paths: Mutex<Vec<String>>,
    /// Currently selected object IDs synced from the Draw canvas for live AI / MCP grounding.
    pub live_selection_ids: Mutex<Vec<String>>,
    /// Active per-request cancellation flags for `ai_chat_stream`.
    pub ai_cancel_tokens: Arc<Mutex<BTreeMap<String, Arc<AtomicBool>>>>,
}

impl DesktopState {
    pub fn new(linux_guard: LinuxGraphicsGuardReport) -> Self {
        Self {
            promotion_status: Mutex::new(PromotionStatus::NonMacOs),
            linux_guard,
            engine: Mutex::new(EngineCore::new()),
            live_bridge: Mutex::new(None),
            pending_open_paths: Mutex::new(Vec::new()),
            live_selection_ids: Mutex::new(Vec::new()),
            ai_cancel_tokens: Arc::new(Mutex::new(BTreeMap::new())),
        }
    }
}

/// Validates a standard 27-character IUPAC InChIKey (`XXXXXXXXXXXXXX-YYYYYYYYYY-Z`).
#[must_use]
pub fn is_valid_inchikey(raw: &str) -> bool {
    let b = raw.trim().as_bytes();
    b.len() == 27
        && b[14] == b'-'
        && b[25] == b'-'
        && b.iter()
            .enumerate()
            .all(|(i, &c)| i == 14 || i == 25 || c.is_ascii_uppercase())
}

#[tauri::command]
pub fn get_runtime_status(state: State<'_, DesktopState>) -> RuntimeStatus {
    let promotion_status = state
        .promotion_status
        .lock()
        .map(|g| *g)
        .unwrap_or(PromotionStatus::Error);
    RuntimeStatus {
        app_name: "BondSmith",
        version: env!("CARGO_PKG_VERSION"),
        promotion_status,
        low_power_mode: macos_promotion::is_low_power_mode(),
        rdkit_ready: chem_rdkit_bridge::is_loaded(),
        linux_guard: state.linux_guard.clone(),
    }
}

#[tauri::command]
pub fn draw_get_scene_binary(
    style_id: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<Response, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    let bytes = engine.encode_active_scene_bsds(style_id.as_deref())?;
    Ok(Response::new(InvokeResponseBody::Raw(bytes)))
}

#[tauri::command]
pub fn draw_set_style(
    style_id: String,
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.set_style(&style_id)
}

/// Runs off the main thread: the first call may wait for the lazy `libchem_rdkit` load.
#[tauri::command(async)]
pub fn draw_load_smiles(
    smiles: String,
    state: State<'_, DesktopState>,
) -> Result<CompoundPropertiesDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.load_smiles(&smiles)
}

#[tauri::command]
pub fn draw_apply_action(
    action: String,
    target_id: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_draw_action(&action, target_id.as_deref())
}

/// Structured interactive Draw edit (rings, bonds, chains, eraser, labels, move, delete).
#[tauri::command]
pub fn draw_apply_edit(op: DrawOp, state: State<'_, DesktopState>) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_edit(&op)
}

/// Canonical `SceneGraph` JSON of the active compound (Inspector style panel reads scheme objects).
#[tauri::command]
pub fn draw_get_scene_json(state: State<'_, DesktopState>) -> Result<serde_json::Value, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.scene_json())
}

/// `Align Center Y` / `Align Center X` / `Distribute Horizontally` (one atomic undo step).
#[tauri::command]
pub fn scheme_align(
    selection: SchemeSelection,
    mode: AlignMode,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_edit(&DrawOp::AlignSelection { selection, mode })
}

/// Stores the selection in the in-app canvas clipboard (pasted with fresh ids via `paste_fragment`).
#[tauri::command]
pub fn scheme_copy_selection(
    selection: SchemeSelection,
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.copy_selection_to_canvas_clipboard(&selection)
}

/// Inserts one of the built-in publication scheme templates as a new compound.
#[tauri::command]
pub fn scheme_insert_template(
    template_id: String,
    state: State<'_, DesktopState>,
) -> Result<StudyStateDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.insert_scheme_template(&template_id)
}

#[tauri::command]
pub fn scheme_list_templates() -> Vec<SchemeTemplateInfo> {
    TEMPLATES.to_vec()
}

/// Exact Rust dry-run of a Draw edit for the Layer-1 ghost preview (never mutates the scene).
#[tauri::command]
pub fn draw_preview_edit(
    op: DrawOp,
    state: State<'_, DesktopState>,
) -> Result<EditPreviewDto, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.preview_edit(&op)
}

/// Re-derives live properties, waiting for RDKit if needed (off the main thread).
#[tauri::command(async)]
pub fn draw_refresh_properties(
    state: State<'_, DesktopState>,
) -> Result<CompoundPropertiesDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.refresh_properties(true);
    Ok(engine.properties.clone())
}

/// Runs live chemical structure validation (pure-Rust lint rules + RDKit sanitization diagnostics).
#[tauri::command]
pub fn draw_validate_structure(
    state: State<'_, DesktopState>,
) -> Result<chem_model::LintReport, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.validate_active_structure())
}

/// Applies a deterministic 1-click quick-fix for a structure warning (1 atomic undo step).
#[tauri::command]
pub fn draw_apply_lint_fix(
    warning_id: String,
    code: String,
    atom_ids: Vec<String>,
    bond_ids: Vec<String>,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_lint_fix(&warning_id, &code, &atom_ids, &bond_ids)
}

/// Renders multi-representation vector payload (`chem-render`) and writes to native OS clipboard
/// (`chem-clipboard`) strictly on the main thread via `app.run_on_main_thread(...)` for AppKit safety.
/// The command itself runs on a worker thread so 600-DPI rendering never stalls the UI.
#[tauri::command(async)]
pub fn clipboard_copy(
    profile: String,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    let started = Instant::now();

    if profile == "canonical_smiles" || profile == "inchikey_text" {
        let (text, what) = {
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            if engine.scene.atoms.is_empty() {
                return Err("Canvas is empty: nothing to copy".into());
            }
            // Always derive from the CURRENT drawing (never a stale load-time SMILES).
            engine.refresh_properties(true);
            if profile == "canonical_smiles" {
                (engine.properties.smiles.clone(), "canonical SMILES")
            } else {
                (engine.properties.inchi_key.clone(), "InChIKey")
            }
        };
        if text.is_empty()
            || text == "—"
            || text.starts_with("N/A")
            || text.starts_with("RDKit")
            || text.starts_with("pending")
            || (profile == "inchikey_text" && !is_valid_inchikey(&text))
        {
            return Err(format!("Could not derive {what}: {text}"));
        }
        let smiles = text;
        let (tx, rx) = mpsc::sync_channel::<Result<(), String>>(1);
        let smiles_clone = smiles.clone();
        app.run_on_main_thread(move || {
            let res = chem_clipboard::copy_smiles_text(&smiles_clone)
                .map_err(|e| format!("clipboard copy_smiles_text failed: {e}"));
            let _ = tx.send(res);
        })
        .map_err(|e| format!("main-thread dispatch failed: {e}"))?;

        rx.recv()
            .map_err(|_| "clipboard main-thread channel closed".to_owned())??;

        if let Ok(mut engine) = state.engine.lock() {
            engine.record_os_text_copy();
        }

        return Ok(ActionReceipt {
            ok: true,
            message: format!("Copied {what} {smiles}"),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        });
    }

    let copy_profile = EngineCore::parse_copy_profile(&profile)
        .ok_or_else(|| format!("unknown clipboard profile `{profile}`"))?;

    let (payload, scene_json_for_hash) = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        if crate::scheme_ops::fragment_is_empty(&engine.scene) {
            return Err("Canvas is empty: nothing to copy".into());
        }
        engine.active_copy_profile = profile.clone();
        let payload = engine.build_clipboard_payload()?;
        let scene_json = payload.scene_json.clone();
        (payload, scene_json)
    };

    let (tx, rx) = mpsc::sync_channel::<Result<(), String>>(1);
    app.run_on_main_thread(move || {
        let res = chem_clipboard::copy_vector(payload, copy_profile)
            .map_err(|e| format!("native clipboard copy_vector failed: {e}"));
        let _ = tx.send(res);
    })
    .map_err(|e| format!("main-thread dispatch failed: {e}"))?;

    rx.recv()
        .map_err(|_| "clipboard main-thread channel closed".to_owned())??;

    if let Ok(mut engine) = state.engine.lock() {
        engine.record_os_vector_copy(&scene_json_for_hash);
    }

    let label = match copy_profile {
        chem_clipboard::CopyProfile::UniversalMac => "Universal Mac (PDF 1.4 -> SVG -> 600-DPI PNG)",
        chem_clipboard::CopyProfile::MsOfficeSvgFirst => {
            "MS Office Cross-Platform (SVG-First -> PDF 1.4 -> 600-DPI PNG)"
        }
    };
    Ok(ActionReceipt {
        ok: true,
        message: format!("Copied vector to OS clipboard: {label}"),
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

#[tauri::command]
pub fn document_save(
    path: String,
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    let target = resolve_doc_path(&path);
    engine.save_document(&target)
}

#[tauri::command]
pub fn document_open(
    path: String,
    state: State<'_, DesktopState>,
) -> Result<CompoundPropertiesDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    let target = resolve_doc_path(&path);
    engine.open_document(&target)
}

#[tauri::command]
pub fn document_is_dirty(state: State<'_, DesktopState>) -> Result<bool, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.is_dirty())
}

#[tauri::command]
pub fn document_mark_clean(state: State<'_, DesktopState>) -> Result<(), String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.mark_clean();
    Ok(())
}

/// Drains and returns file paths queued via CLI arguments or macOS Finder `RunEvent::Opened`.
#[tauri::command]
pub fn app_consume_pending_open_paths(
    state: State<'_, DesktopState>,
) -> Result<Vec<String>, String> {
    let mut guard = state
        .pending_open_paths
        .lock()
        .map_err(|_| "pending_open_paths lock poisoned".to_owned())?;
    Ok(std::mem::take(&mut *guard))
}

/// Inserts a SMILES molecule into the active scene with fresh unique IDs without wiping
/// existing molecules or arrows.
#[tauri::command(async)]
pub fn draw_insert_smiles(
    smiles: String,
    x_pt: Option<f64>,
    y_pt: Option<f64>,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.insert_smiles(&smiles, x_pt, y_pt)
}

/// Smart Paste: reads OS clipboard FIRST (`SceneJson` / `SVG` / `PDF` / `PNG` / `MOL` / `CDXML` /
/// `SMILES`) on the main thread so externally copied molecules are never shadowed by a stale
/// in-app `canvas_clipboard`; falls back to `canvas_clipboard` only when the OS clipboard matches
/// our own last `clipboard_copy` or carries no valid chemical payload.
#[tauri::command(async)]
pub fn draw_smart_paste(
    x_pt: Option<f64>,
    y_pt: Option<f64>,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let (tx, rx) = mpsc::sync_channel::<Result<chem_clipboard::ClipboardReadResult, String>>(1);
    let os_clip = match app.run_on_main_thread(move || {
        let res = chem_clipboard::read_smart_paste()
            .map_err(|e| format!("OS clipboard read failed: {e}"));
        let _ = tx.send(res);
    }) {
        Ok(()) => rx
            .recv()
            .map_err(|_| "clipboard main-thread channel closed".to_owned())
            .and_then(|r| r),
        Err(e) => Err(format!("main-thread clipboard dispatch failed: {e}")),
    };

    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.smart_paste_with_os_result(os_clip, x_pt, y_pt)
}

/// Imports `.mol`, `.sdf` (multi-record SDF adds compounds), `.cdxml`, `.png`/`.pdf`/`.svg`
/// (with embedded BondSmith structure data), or `.json` (`SceneGraph`).
#[tauri::command(async)]
pub fn draw_import_file(
    path: String,
    replace: bool,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let target = resolve_doc_path(&path);
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.import_file(&target, replace)
}

/// Exports the active structure with explicit transparency, outline-text, and DPI options.
/// When `path` is omitted or empty, opens a native Save dialog on the main thread.
#[tauri::command(async)]
pub fn export_structure_with_options(
    format: String,
    path: Option<String>,
    transparent_bg: bool,
    outline_text: bool,
    dpi: u32,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    let normalized_format = match format.trim().to_ascii_lowercase().as_str() {
        "pdf" | "pdf14" => "pdf".to_owned(),
        "png" | "png600" => "png".to_owned(),
        other => other.to_owned(),
    };
    {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        if crate::scheme_ops::fragment_is_empty(&engine.scene) {
            return Err("Canvas is empty: nothing to export".into());
        }
    }
    let target = match path.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(raw) => resolve_doc_path(raw),
        None => {
            let ext = match normalized_format.as_str() {
                "pdf" => "pdf",
                "png" => "png",
                _ => "svg",
            };
            let title = format!("Export Structure as {}", ext.to_ascii_uppercase());
            let default_name = format!("bondsmith-structure.{ext}");
            let ext_owned = ext.to_owned();
            let (tx, rx) = mpsc::sync_channel::<Option<PathBuf>>(1);
            app.run_on_main_thread(move || {
                let picked = rfd::FileDialog::new()
                    .set_title(&title)
                    .add_filter(ext_owned.to_ascii_uppercase(), &[ext_owned.as_str()])
                    .set_file_name(&default_name)
                    .save_file();
                let _ = tx.send(picked);
            })
            .map_err(|e| format!("main-thread export dialog failed: {e}"))?;
            match rx.recv().map_err(|_| "export dialog channel closed".to_owned())? {
                Some(mut p) => {
                    if p.extension().is_none() {
                        p.set_extension(ext);
                    }
                    p
                }
                None => {
                    return Ok(ActionReceipt {
                        ok: false,
                        message: "Export cancelled".to_owned(),
                        elapsed_ms: 0.0,
                    });
                }
            }
        }
    };
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.export_structure_with_options(
        &normalized_format,
        &target,
        transparent_bg,
        outline_text,
        dpi,
    )
}

/// Exports a semantic grouped editable-text transparent SVG and opens it in FigSmith.
#[tauri::command(async)]
pub fn export_open_in_figsmith(state: State<'_, DesktopState>) -> Result<ActionReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.export_open_in_figsmith()
}

#[tauri::command]
pub fn list_dev_bmrb_fixtures() -> Vec<DevBmrbFixture> {
    EngineCore::list_dev_bmrb_fixtures()
}

#[tauri::command]
pub fn open_bruker_1d(
    folder_path: String,
    mark_dirty: Option<bool>,
    state: State<'_, DesktopState>,
) -> Result<SpectraLoadedDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.open_bruker_1d_with_dirty(&folder_path, mark_dirty.unwrap_or(true))
}

/// Smart multi-vendor & Bruker 1D NMR import for Finder drag-and-drop paths (off the main thread;
/// vendor detection, ZIP extraction, and disk reads happen outside the engine mutex).
#[tauri::command(async)]
pub fn spectra_import_path(
    path: String,
    state: State<'_, DesktopState>,
) -> Result<crate::backend::BrukerImportDto, String> {
    let p = PathBuf::from(&path);
    if matches!(
        crate::multi_spectra_import::detect_vendor_format(&p),
        Some(
            crate::multi_spectra_import::DetectedVendorFormat::JcampDx
                | crate::multi_spectra_import::DetectedVendorFormat::VarianAgilent
                | crate::multi_spectra_import::DetectedVendorFormat::CsvTsv
        )
    ) {
        let spec = crate::multi_spectra_import::load_multi_vendor_1d(&p)?;
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        let res = engine.install_imported_spectrum_1d(&spec, &p, None, true)?;
        return Ok(crate::backend::BrukerImportDto {
            loaded: res.loaded,
            experiments: Vec::new(),
        });
    }

    let prepared = crate::backend::prepare_bruker_import(&path)?;
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.finish_bruker_import(prepared)
}

#[tauri::command(async)]
pub fn spectra_update_recipe(
    req: UpdateRecipeRequest,
    state: State<'_, DesktopState>,
) -> Result<SpectraLoadedDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.reprocess_bruker_recipe(req)
}

#[tauri::command(async)]
pub fn spectra_analyze_multiplets(
    expected_total_h: Option<f64>,
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.analyze_multiplets(expected_total_h)
}

#[tauri::command]
pub fn spectra_get_multiplets(
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.get_multiplets())
}

#[tauri::command]
pub fn spectra_add_integral_region(
    ppm_high: f64,
    ppm_low: f64,
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.add_integral_region(ppm_high, ppm_low)
}

#[tauri::command]
pub fn spectra_delete_multiplet(
    id: String,
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.delete_multiplet(&id)
}

#[tauri::command]
pub fn spectra_calibrate_integral(
    id: String,
    reference_h: f64,
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.calibrate_integral(&id, reference_h)
}

#[tauri::command(async)]
pub fn spectra_draft_experimental(
    style: String,
    copy_to_clipboard: Option<bool>,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<String, String> {
    let text = {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        engine.draft_experimental(&style)?
    };
    if copy_to_clipboard == Some(true) {
        let (tx, rx) = mpsc::sync_channel::<Result<(), String>>(1);
        let text_clone = text.clone();
        app.run_on_main_thread(move || {
            let res = chem_clipboard::copy_smiles_text(&text_clone)
                .map_err(|e| format!("clipboard copy failed: {e}"));
            let _ = tx.send(res);
        })
        .map_err(|e| format!("main-thread clipboard dispatch failed: {e}"))?;
        rx.recv()
            .map_err(|_| "clipboard main-thread channel closed".to_owned())??;
        if let Ok(mut engine) = state.engine.lock() {
            engine.record_os_text_copy();
        }
    }
    Ok(text)
}

#[tauri::command(async)]
pub fn spectra_export_figure(
    format: String,
    path: Option<String>,
    transparent_bg: bool,
    inset_ppm_high: Option<f64>,
    inset_ppm_low: Option<f64>,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    let fmt = format.trim().to_ascii_lowercase();
    if !matches!(fmt.as_str(), "svg" | "pdf") {
        return Err(format!(
            "unsupported spectrum figure format `{format}` (expected \"svg\" or \"pdf\")"
        ));
    }
    {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        if engine.bruker.is_none() {
            return Err("no Bruker 1D spectrum loaded".to_owned());
        }
    }
    let target = match path.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(raw) => resolve_doc_path(raw),
        None => {
            let ext = if fmt == "pdf" { "pdf" } else { "svg" };
            let title = format!("Export 1D NMR Spectrum as {}", ext.to_ascii_uppercase());
            let default_name = format!("bondsmith-spectrum.{ext}");
            let ext_owned = ext.to_owned();
            let (tx, rx) = mpsc::sync_channel::<Option<PathBuf>>(1);
            app.run_on_main_thread(move || {
                let picked = rfd::FileDialog::new()
                    .set_title(&title)
                    .add_filter(ext_owned.to_ascii_uppercase(), &[ext_owned.as_str()])
                    .set_file_name(&default_name)
                    .save_file();
                let _ = tx.send(picked);
            })
            .map_err(|e| format!("main-thread spectrum export dialog failed: {e}"))?;
            match rx.recv().map_err(|_| "spectrum export dialog channel closed".to_owned())? {
                Some(mut p) => {
                    if p.extension().is_none() {
                        p.set_extension(ext);
                    }
                    p
                }
                None => {
                    return Ok(ActionReceipt {
                        ok: false,
                        message: "Spectrum export cancelled".to_owned(),
                        elapsed_ms: 0.0,
                    });
                }
            }
        }
    };
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.export_spectrum_figure(
        &format,
        &target,
        transparent_bg,
        inset_ppm_high,
        inset_ppm_low,
    )
}

#[tauri::command]
pub fn assign_list_links(
    state: State<'_, DesktopState>,
) -> Result<Vec<AssignmentLinkDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.list_assignment_links())
}

#[tauri::command]
pub fn assign_create_link(
    atom_id: String,
    multiplet_id: String,
    h_slot: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<Vec<AssignmentLinkDto>, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.create_assignment_link(&atom_id, &multiplet_id, h_slot.as_deref())
}

#[tauri::command]
pub fn assign_delete_link(
    id: String,
    state: State<'_, DesktopState>,
) -> Result<Vec<AssignmentLinkDto>, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.delete_assignment_link(&id)
}

#[tauri::command]
pub fn spectra_auto_phase(state: State<'_, DesktopState>) -> Result<AutoPhaseDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.run_auto_phase()
}

#[tauri::command]
pub fn drag_phase_frame(
    req: SpectraFrameRequest,
    state: State<'_, DesktopState>,
) -> Result<Response, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    if let Some(raw_nmr1) = engine.render_spectra_frame_nmr1(&req) {
        return Ok(Response::new(InvokeResponseBody::Raw(raw_nmr1)));
    }
    let bins = req.num_bins.clamp(128, 4096) as usize;
    Ok(synthesize_fallback_nmr1_frame(&req, bins).into_tauri_response())
}

/// Relative study names resolve into a discoverable `~/Documents/BondSmith/` folder
/// (falls back to the OS temp dir only when no home directory is known).
pub fn resolve_doc_path(raw: &str) -> PathBuf {
    let p = PathBuf::from(raw.trim());
    if p.is_absolute() {
        return p;
    }
    let base = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(|h| PathBuf::from(h).join("Documents").join("BondSmith"))
        .unwrap_or_else(|| std::env::temp_dir().join("bondsmith-studies"));
    let _ = std::fs::create_dir_all(&base);
    base.join(p)
}

/// Lightweight fallback 1H preview envelope when no Bruker 1D folder has been dropped yet.
fn synthesize_fallback_nmr1_frame(req: &SpectraFrameRequest, num_bins: usize) -> Nmr1Envelope {
    let ref_shift = req.solvent_ref_ppm.unwrap_or(7.26) - 7.26;
    let peaks: [(f32, f32, f32); 14] = [
        (11.35, 0.22, 0.065),
        (8.11, 0.42, 0.008),
        (8.09, 0.42, 0.008),
        (7.63, 0.24, 0.008),
        (7.61, 0.46, 0.008),
        (7.59, 0.24, 0.008),
        (7.36, 0.25, 0.008),
        (7.34, 0.48, 0.008),
        (7.32, 0.25, 0.008),
        (7.26, 0.58, 0.004),
        (7.14, 0.41, 0.008),
        (7.12, 0.41, 0.008),
        (2.35, 1.00, 0.006),
        (1.56, 0.16, 0.015),
    ];

    let ppm_left = req.ppm_left;
    let ppm_right = req.ppm_right;
    let span = (ppm_left - ppm_right).max(1e-4);
    let ph0_rad = req.ph0_deg * PI / 180.0;
    let ph1_rad = req.ph1_deg * PI / 180.0;
    let samples_per_bin = 4usize;

    let mut min_max_bins = Vec::with_capacity(num_bins * 2);
    let mut global_min = f32::INFINITY;
    let mut global_max = f32::NEG_INFINITY;

    let baseline_residual_scale = if req.arpls_enabled {
        0.008 * ((req.arpls_log10_lambda - 6.0).abs() * 0.25).min(1.0)
    } else {
        1.0
    };

    for b in 0..num_bins {
        let mut b_min = f32::INFINITY;
        let mut b_max = f32::NEG_INFINITY;
        for s in 0..samples_per_bin {
            let frac = (b as f32 + (s as f32 + 0.5) / samples_per_bin as f32) / num_bins as f32;
            let ppm = ppm_left - frac * span;
            let theta = ph0_rad + ph1_rad * ((ppm - req.pivot_ppm) / 12.5);
            let cos_t = theta.cos();
            let sin_t = theta.sin();

            let mut re = 0.0_f32;
            let mut im = 0.0_f32;
            for &(p0, amp, g) in &peaks {
                let d = ppm - (p0 + ref_shift);
                let g2 = g * g;
                let denom = d * d + g2;
                re += amp * (g2 / denom);
                im += amp * (g * d / denom);
            }

            let hump = 0.065 * (-((ppm - 4.2) / 3.4).powi(2)).exp()
                + 0.025 * ((ppm * 0.45).sin());
            let phased = re * cos_t - im * sin_t + hump * baseline_residual_scale;

            if phased < b_min {
                b_min = phased;
            }
            if phased > b_max {
                b_max = phased;
            }
        }
        if b_min < global_min {
            global_min = b_min;
        }
        if b_max > global_max {
            global_max = b_max;
        }
        min_max_bins.push(b_min);
        min_max_bins.push(b_max);
    }

    let mut flags = NMR1_FLAG_SOLVENT_REFERENCED;
    if req.arpls_enabled {
        flags |= NMR1_FLAG_BASELINE_APPLIED;
    }
    if req.ph0_deg.abs() < 1e-3 && req.ph1_deg.abs() < 1e-3 {
        flags |= NMR1_FLAG_AUTO_PHASED;
    }

    Nmr1Envelope {
        flags,
        ppm_left,
        ppm_right,
        y_min: global_min.min(-0.08),
        y_max: global_max.max(0.2),
        min_max_bins,
    }
}

fn with_engine<T>(
    state: &State<'_, DesktopState>,
    f: impl FnOnce(&mut EngineCore) -> Result<T, String>,
) -> Result<T, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    f(&mut engine)
}

#[tauri::command]
pub fn study_state(state: State<'_, DesktopState>) -> Result<StudyStateDto, String> {
    with_engine(&state, |e| Ok(e.study_state("")))
}

#[tauri::command]
pub fn compound_new(state: State<'_, DesktopState>) -> Result<StudyStateDto, String> {
    with_engine(&state, |e| Ok(e.new_compound()))
}

#[tauri::command]
pub fn compound_select(id: String, state: State<'_, DesktopState>) -> Result<StudyStateDto, String> {
    with_engine(&state, |e| e.select_compound(&id))
}

#[tauri::command]
pub fn compound_rename(
    id: String,
    label: String,
    state: State<'_, DesktopState>,
) -> Result<StudyStateDto, String> {
    with_engine(&state, |e| e.rename_compound(&id, &label))
}

#[tauri::command]
pub fn compound_duplicate(id: String, state: State<'_, DesktopState>) -> Result<StudyStateDto, String> {
    with_engine(&state, |e| e.duplicate_compound(&id))
}

#[tauri::command]
pub fn compound_delete(id: String, state: State<'_, DesktopState>) -> Result<StudyStateDto, String> {
    with_engine(&state, |e| e.delete_compound(&id))
}

// =============================================================================
// BondSmith v0.4.0 Commands (Naming, Templates, Quick Insert, Med-Chem, Isotope,
// Stoichiometry, 3D Conformer, Chemical Clipboard Copy, NMR Predict & Auto-Assign,
// and 1-Click Curated Lab Examples)
// =============================================================================

#[tauri::command]
pub fn chem_search_names(
    query: String,
    limit: Option<usize>,
    state: State<'_, DesktopState>,
) -> Result<Vec<crate::v04_dto::QuickInsertHitDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.search_names(&query, limit))
}

#[tauri::command]
pub fn chem_resolve_name(
    query: String,
    state: State<'_, DesktopState>,
) -> Result<Option<crate::v04_dto::NameResolutionDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.resolve_name(&query))
}

#[tauri::command]
pub fn chem_structure_to_name(
    state: State<'_, DesktopState>,
) -> Result<Option<String>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.structure_to_name())
}

#[tauri::command]
pub fn chem_list_templates(
    category: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<Vec<crate::v04_dto::ChemTemplateDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.list_templates(category.as_deref()))
}

#[tauri::command(async)]
pub fn chem_insert_quick(
    payload: crate::v04_dto::QuickInsertPayloadDto,
    state: State<'_, DesktopState>,
) -> Result<crate::v04_dto::SceneRefreshDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.insert_quick(&payload)
}

#[tauri::command]
pub fn chem_compute_descriptors(
    state: State<'_, DesktopState>,
) -> Result<Option<crate::v04_dto::PhyschemDescriptorsDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.compute_descriptors())
}

#[tauri::command]
pub fn chem_simulate_isotope(
    adduct: String,
    resolution: Option<f64>,
    state: State<'_, DesktopState>,
) -> Result<Option<crate::v04_dto::IsotopePatternDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.simulate_isotope(&adduct, resolution))
}

#[tauri::command]
pub fn chem_compute_stoichiometry(
    overrides: Option<Vec<crate::v04_dto::StoichRowInputDto>>,
    scale_mmol: Option<f64>,
    isolated_mg: Option<f64>,
    state: State<'_, DesktopState>,
) -> Result<Option<crate::v04_dto::StoichTableDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.compute_stoichiometry(overrides.as_deref(), scale_mmol, isolated_mg))
}

#[tauri::command(async)]
pub fn chem_generate_conformer_3d(
    include_hydrogens: bool,
    state: State<'_, DesktopState>,
) -> Result<Option<crate::v04_dto::Conformer3DDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.generate_conformer_3d(include_hydrogens))
}

/// Copies `"smiles"`, `"mol_v2000"`, or `"cdxml"` text to the system clipboard when available
/// and returns `{ ok, text }`.
#[tauri::command(async)]
pub fn chem_copy_format_text(
    format: String,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<crate::v04_dto::ChemicalCopyTextResult, String> {
    let text = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        match engine.generate_chemical_copy_text(&format) {
            Ok(t) => t,
            Err(err) => {
                return Ok(crate::v04_dto::ChemicalCopyTextResult {
                    ok: false,
                    text: None,
                    error: Some(err),
                });
            }
        }
    };

    let (tx, rx) = mpsc::sync_channel::<Result<(), String>>(1);
    let text_clone = text.clone();
    let clip_ok = match app.run_on_main_thread(move || {
        let res = chem_clipboard::copy_smiles_text(&text_clone)
            .map_err(|e| format!("clipboard copy failed: {e}"));
        let _ = tx.send(res);
    }) {
        Ok(()) => rx.recv().ok().is_some_and(|r| r.is_ok()),
        Err(_) => false,
    };

    if clip_ok
        && let Ok(mut engine) = state.engine.lock()
    {
        engine.record_os_text_copy();
    }

    Ok(crate::v04_dto::ChemicalCopyTextResult {
        ok: true,
        text: Some(text),
        error: None,
    })
}

#[tauri::command]
pub fn nmr_predict_shifts(
    state: State<'_, DesktopState>,
) -> Result<Option<crate::v04_dto::NmrPredictionReportDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.predict_nmr_shifts())
}

#[tauri::command]
pub fn nmr_auto_assign(
    state: State<'_, DesktopState>,
) -> Result<Vec<crate::v04_dto::AutoAssignSuggestionDto>, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    Ok(engine.auto_assign_nmr())
}

#[tauri::command(async)]
pub fn study_open_lab_example(
    example_id: String,
    state: State<'_, DesktopState>,
) -> Result<crate::v04_dto::LabExampleLoadResultDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.open_lab_example(&example_id)
}

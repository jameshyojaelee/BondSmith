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
    ActionReceipt, AssignmentLinkDto, AutoPhaseDto, AutosaveRecoveryInfoDto,
    CompoundPropertiesDto, CompoundSpectrumSummaryDto, DevBmrbFixture, EditMultipletSpec,
    EditPreviewDto, EditReceipt, EngineCore, LayoutAnnotationOptionsReceipt, ManualPeakDto,
    MultipletDto, SelectCompoundSpectrumResultDto, SpectraFrameRequest, SpectraLoadedDto,
    StudyStateDto, UpdateRecipeRequest,
};
use bondsmith_engine::v12_ops::{
    CompoundRenumberUpdateDto, ExportOverleafStyRequestDto, ExportOverleafStyResultDto,
    PatchDocxInPlaceRequestDto, PatchDocxInPlaceResultDto, PreSubmissionAuditReportDto,
    PreSubmissionAuditRequestDto, SpectroscopyCliContextDto, SpectroscopyCliResultDto,
    exec_spectroscopy_cli, export_overleaf_compounds_sty_impl, patch_docx_in_place_impl,
    renumber_compounds_atomic_impl, run_pre_submission_audit_impl,
};
use bondsmith_engine::{RuntimeCapabilities, ViewportSnapshots};
use crate::draw_ops::{self, DrawOp, ReactionDiffReport};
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
    pub capabilities: RuntimeCapabilities,
    pub linux_guard: LinuxGraphicsGuardReport,
}

#[derive(Debug)]
pub struct DesktopState {
    pub promotion_status: Mutex<PromotionStatus>,
    pub linux_guard: LinuxGraphicsGuardReport,
    pub engine: Mutex<EngineCore>,
    /// Lock-free read-only viewport snapshots (`BSDS`, `NMR1`, `NMR2`) for 120 Hz frames.
    pub snapshots: Arc<ViewportSnapshots>,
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
        let engine = EngineCore::new();
        let snapshots = engine.viewport_snapshots();
        Self {
            promotion_status: Mutex::new(PromotionStatus::NonMacOs),
            linux_guard,
            engine: Mutex::new(engine),
            snapshots,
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
    bondsmith_engine::is_valid_inchikey(raw)
}

#[tauri::command]
pub fn get_runtime_status(state: State<'_, DesktopState>) -> RuntimeStatus {
    let promotion_status = state
        .promotion_status
        .lock()
        .map(|g| *g)
        .unwrap_or(PromotionStatus::Error);
    let rdkit_ready = chem_rdkit_bridge::is_loaded();
    RuntimeStatus {
        app_name: "BondSmith",
        version: env!("CARGO_PKG_VERSION"),
        promotion_status,
        low_power_mode: macos_promotion::is_low_power_mode(),
        rdkit_ready,
        capabilities: RuntimeCapabilities::detect(rdkit_ready),
        linux_guard: state.linux_guard.clone(),
    }
}

/// Explicit runtime capabilities (`rdkit`, `nmr2d`, `mzml`, `native_fs`, `ai`,
/// `zero_egress_policy` honoring `BONDSMITH_ZERO_EGRESS=1`).
#[tauri::command]
pub fn get_runtime_capabilities() -> RuntimeCapabilities {
    RuntimeCapabilities::detect(chem_rdkit_bridge::is_loaded())
}

#[tauri::command]
pub fn draw_get_scene_binary(
    style_id: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<Response, String> {
    if let Some(cached) = state.snapshots.read_bsds(style_id.as_deref()) {
        return Ok(Response::new(InvokeResponseBody::Raw((*cached).clone())));
    }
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
        let payload = engine.build_clipboard_write_payload()?;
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

    let copy_res = rx
        .recv()
        .map_err(|_| "clipboard main-thread channel closed".to_owned())?;

    // On Linux, `chem_clipboard::copy_vector` populates its in-process scene cache even when
    // `xclip`/`wl-copy` is unavailable; record the scene hash on Linux failure too so Smart Paste
    // recognizes our cached copy and pastes the active selection instead of the whole figure.
    if (copy_res.is_ok() || cfg!(target_os = "linux"))
        && let Ok(mut engine) = state.engine.lock()
    {
        engine.record_os_vector_copy(&scene_json_for_hash);
    }

    copy_res?;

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
    v05: State<'_, crate::v05_commands::V05SessionState>,
) -> Result<CompoundPropertiesDto, String> {
    let props = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        let target = resolve_doc_path(&path);
        engine.open_document(&target)?
    };
    v05.clear_study_session();
    Ok(props)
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
                | crate::multi_spectra_import::DetectedVendorFormat::JeolJdf
                | crate::multi_spectra_import::DetectedVendorFormat::MagritekSpinsolve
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
    if let Some(raw_nmr1) = state.snapshots.render_nmr1_frame(&req) {
        return Ok(Response::new(InvokeResponseBody::Raw(raw_nmr1)));
    }
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    if let Some(raw_nmr1) = engine.render_spectra_frame_nmr1(&req) {
        return Ok(Response::new(InvokeResponseBody::Raw(raw_nmr1)));
    }
    let bins = req.num_bins.clamp(128, 4096) as usize;
    Ok(Response::new(InvokeResponseBody::Raw(
        synthesize_fallback_nmr1_frame(&req, bins).encode(),
    )))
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
    v05: State<'_, crate::v05_commands::V05SessionState>,
) -> Result<crate::v04_dto::LabExampleLoadResultDto, String> {
    let res = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        engine.open_lab_example(&example_id)?
    };
    v05.clear_study_session();
    Ok(res)
}

// =============================================================================
// BondSmith v0.5->v1.0 Backend Engine Wrappers (13 commands)
// =============================================================================

/// Wire response for `select_compound_spectrum`, extending [`SelectCompoundSpectrumResultDto`]
/// with optional hydrated 2D summary (`spectra_2d`) matching `client.ts`.
#[derive(Debug, Clone, Serialize)]
pub struct SelectCompoundSpectrumWireDto {
    pub ok: bool,
    pub spectrum_id: String,
    pub compound_id: String,
    pub dimension: String,
    pub experiment: Option<String>,
    pub source_path: Option<String>,
    pub spectra_1d: Option<SpectraLoadedDto>,
    pub spectra_2d: Option<crate::v05_dto::Spectrum2DSummaryDto>,
    pub message: String,
}

impl SelectCompoundSpectrumWireDto {
    fn from_backend(
        base: SelectCompoundSpectrumResultDto,
        spectra_2d: Option<crate::v05_dto::Spectrum2DSummaryDto>,
    ) -> Self {
        Self {
            ok: base.ok,
            spectrum_id: base.spectrum_id,
            compound_id: base.compound_id,
            dimension: base.dimension,
            experiment: base.experiment,
            source_path: base.source_path,
            spectra_1d: base.spectra_1d,
            spectra_2d,
            message: base.message,
        }
    }
}

#[tauri::command]
pub fn nmr_add_manual_peak(
    ppm: f64,
    state: State<'_, DesktopState>,
) -> Result<Vec<ManualPeakDto>, String> {
    with_engine(&state, |e| e.add_manual_peak(ppm))
}

#[tauri::command]
pub fn nmr_delete_manual_peak(
    peak_id: String,
    state: State<'_, DesktopState>,
) -> Result<Vec<ManualPeakDto>, String> {
    with_engine(&state, |e| e.delete_manual_peak(&peak_id))
}

#[tauri::command]
pub fn nmr_edit_multiplet(
    req: EditMultipletSpec,
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    with_engine(&state, |e| e.edit_multiplet_full(&req))
}

#[tauri::command]
pub fn nmr_merge_multiplets(
    ids: Vec<String>,
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    with_engine(&state, |e| e.merge_multiplets(&ids))
}

#[tauri::command]
pub fn nmr_split_multiplet(
    id: String,
    split_ppm: f64,
    state: State<'_, DesktopState>,
) -> Result<Vec<MultipletDto>, String> {
    with_engine(&state, |e| e.split_multiplet(&id, split_ppm))
}

#[tauri::command(async)]
pub fn nmr_update_processing_params(
    req: UpdateRecipeRequest,
    state: State<'_, DesktopState>,
) -> Result<SpectraLoadedDto, String> {
    with_engine(&state, |e| e.reprocess_bruker_recipe(req))
}

#[tauri::command]
pub fn set_layout_annotation_options(
    show_cip_labels: bool,
    show_atom_numbers: bool,
    state: State<'_, DesktopState>,
) -> Result<LayoutAnnotationOptionsReceipt, String> {
    with_engine(&state, |e| {
        Ok(e.set_layout_annotation_options(show_cip_labels, show_atom_numbers))
    })
}

#[tauri::command(async)]
pub fn write_autosave_snapshot(
    state: State<'_, DesktopState>,
) -> Result<AutosaveRecoveryInfoDto, String> {
    let prepared = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        engine.prepare_autosave_payload(None)?
    };
    let Some(payload) = prepared else {
        return Ok(crate::backend::empty_autosave_recovery_info());
    };
    let staged = crate::backend::stage_autosave_payload(payload)?;
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.commit_staged_autosave(staged)
}

#[tauri::command]
pub fn check_autosave_recovery(
    state: State<'_, DesktopState>,
) -> Result<AutosaveRecoveryInfoDto, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.check_autosave_recovery()
}

#[tauri::command(async)]
pub fn restore_autosave_recovery(
    state: State<'_, DesktopState>,
    v05: State<'_, crate::v05_commands::V05SessionState>,
) -> Result<StudyStateDto, String> {
    let restored = with_engine(&state, |e| e.restore_autosave_recovery())?;
    v05.clear_study_session();
    Ok(restored)
}

#[tauri::command]
pub fn discard_autosave_recovery(
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    with_engine(&state, |e| e.discard_autosave_recovery())
}

#[tauri::command]
pub fn reorder_compounds(
    order: Vec<String>,
    state: State<'_, DesktopState>,
) -> Result<StudyStateDto, String> {
    with_engine(&state, |e| e.reorder_compounds(&order))
}

#[tauri::command]
pub fn list_compound_spectra(
    compound_id: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<Vec<CompoundSpectrumSummaryDto>, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.list_compound_spectra(compound_id.as_deref())
}

pub(crate) fn hydrate_selected_spectrum_2d(
    base: SelectCompoundSpectrumResultDto,
    v05: &crate::v05_commands::V05SessionState,
) -> SelectCompoundSpectrumWireDto {
    let spectra_2d = if base.dimension == "2d" {
        if let Some(ref src) = base.source_path
            && !src.trim().is_empty()
        {
            let already_loaded = v05.inner.lock().ok().and_then(|g| {
                g.active_2d
                    .as_ref()
                    .filter(|s| s.source_path.to_string_lossy() == src.as_str())
                    .map(|s| crate::v05_commands::build_2d_summary(s, 0.0))
            });
            match already_loaded {
                Some(summary) => Some(summary),
                None => crate::v05_commands::nmr_load_2d_spectrum_impl(src, v05).ok(),
            }
        } else {
            // Only reuse an in-memory 2D session if its dataset_id matches the selected spectrum
            // (never leak another study's or compound's 2D spectrum into a persisted `.chemz` entry).
            v05.inner.lock().ok().and_then(|g| {
                g.active_2d
                    .as_ref()
                    .filter(|s| s.dataset_id == base.spectrum_id)
                    .map(|s| crate::v05_commands::build_2d_summary(s, 0.0))
            })
        }
    } else {
        None
    };
    SelectCompoundSpectrumWireDto::from_backend(base, spectra_2d)
}

#[cfg(test)]
pub(crate) fn select_compound_spectrum_impl(
    engine: &mut EngineCore,
    v05: &crate::v05_commands::V05SessionState,
    spectrum_id: &str,
) -> Result<SelectCompoundSpectrumWireDto, String> {
    let base = engine.select_compound_spectrum(spectrum_id)?;
    Ok(hydrate_selected_spectrum_2d(base, v05))
}

#[tauri::command(async)]
pub fn select_compound_spectrum(
    spectrum_id: String,
    state: State<'_, DesktopState>,
    v05: State<'_, crate::v05_commands::V05SessionState>,
) -> Result<SelectCompoundSpectrumWireDto, String> {
    // Drop `DesktopState.engine` lock BEFORE 2D disk I/O, 2D FFT, and `V05SessionState` lock.
    let base = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        engine.select_compound_spectrum(&spectrum_id)?
    };
    Ok(hydrate_selected_spectrum_2d(base, &v05))
}

// =============================================================================
// v1.2 Organic Drawing, Group/Ungroup, Spectroscopy CLI, Reviewer #2 Audit,
// Track-Changes DOCX Patch, Overleaf compounds.sty & Atomic Renumbering
// =============================================================================

#[tauri::command]
pub fn draw_flip_chair(
    atom_id: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_edit(&DrawOp::FlipChair { atom_id })
}

#[tauri::command]
pub fn draw_auto_abbreviate(state: State<'_, DesktopState>) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_edit(&DrawOp::AutoAbbreviate)
}

#[tauri::command]
pub fn draw_diff_reaction_step(
    reactant_atom_ids: Option<Vec<String>>,
    product_atom_ids: Option<Vec<String>>,
    state: State<'_, DesktopState>,
) -> Result<ReactionDiffReport, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    let mut next = engine.scene.clone();
    let report = draw_ops::diff_reaction_step(
        &mut next,
        reactant_atom_ids.as_deref(),
        product_atom_ids.as_deref(),
    )?;
    let _ = engine.apply_edit(&DrawOp::DiffReactionStep {
        reactant_atom_ids,
        product_atom_ids,
    })?;
    Ok(report)
}

#[tauri::command]
pub fn scheme_group(
    selection: SchemeSelection,
    name: Option<String>,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_edit(&DrawOp::GroupSelection { selection, name })
}

#[tauri::command]
pub fn scheme_ungroup(
    group_id: Option<String>,
    selection: Option<SchemeSelection>,
    state: State<'_, DesktopState>,
) -> Result<EditReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.apply_edit(&DrawOp::UngroupSelection {
        group_id,
        selection,
    })
}

#[tauri::command(async)]
pub fn nmr_exec_cli(
    command_line: String,
    ctx: Option<SpectroscopyCliContextDto>,
    state: State<'_, DesktopState>,
) -> Result<SpectroscopyCliResultDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    exec_spectroscopy_cli(&mut engine, &command_line, ctx.as_ref())
}

#[tauri::command]
pub fn study_run_pre_submission_audit(
    req: Option<PreSubmissionAuditRequestDto>,
    state: State<'_, DesktopState>,
) -> Result<PreSubmissionAuditReportDto, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    run_pre_submission_audit_impl(&engine, req.as_ref())
}

#[tauri::command(async)]
pub fn chem_patch_docx_in_place(
    req: PatchDocxInPlaceRequestDto,
    state: State<'_, DesktopState>,
) -> Result<PatchDocxInPlaceResultDto, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    patch_docx_in_place_impl(&engine, &req)
}

#[tauri::command(async)]
pub fn chem_export_overleaf_compounds_sty(
    req: ExportOverleafStyRequestDto,
    state: State<'_, DesktopState>,
) -> Result<ExportOverleafStyResultDto, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    export_overleaf_compounds_sty_impl(&engine, &req)
}

#[tauri::command]
pub fn study_renumber_compounds_atomic(
    updates: Vec<CompoundRenumberUpdateDto>,
    state: State<'_, DesktopState>,
) -> Result<StudyStateDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    renumber_compounds_atomic_impl(&mut engine, &updates)
}

#[tauri::command]
pub fn study_set_characterization(
    compound_id: Option<String>,
    record: chem_model::study::CharacterizationRecord,
    state: State<'_, DesktopState>,
) -> Result<StudyStateDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.set_compound_characterization(compound_id.as_deref(), record)
}

#[tauri::command]
pub fn spectra_set_view_state(
    spectrum_id: Option<String>,
    view: chem_model::study::SpectrumViewState,
    state: State<'_, DesktopState>,
) -> Result<ActionReceipt, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.set_spectrum_view_state(spectrum_id.as_deref(), view)
}

#[cfg(test)]
mod v05_wiring_tests {
    use super::*;
    use crate::backend::{CompoundSpectrumKind, CompoundSpectrumRecord};
    use crate::v05_commands::V05SessionState;
    use spectra_io::ByteOrder;
    use spectra_io::bruker2d::Processed2DMatrix;
    use spectra_io::nmrpipe2d::{NmrPipeAxis, NmrPipeHeader, NmrPipe2D};
    use uuid::Uuid;

    fn make_synthetic_1d_spec() -> crate::multi_spectra_import::ImportedSpectrum1D {
        let n = 512usize;
        let ppm_axis: Vec<f64> = (0..n).map(|i| 10.0 - (i as f64 / (n - 1) as f64) * 10.0).collect();
        let real: Vec<f64> = ppm_axis
            .iter()
            .map(|&x| {
                let p1 = 100.0 / (1.0 + ((x - 7.20) / 0.04).powi(2));
                let p2 = 85.0 / (1.0 + ((x - 3.70) / 0.05).powi(2));
                let p3 = 120.0 / (1.0 + ((x - 1.50) / 0.04).powi(2));
                p1 + p2 + p3
            })
            .collect();
        crate::multi_spectra_import::ImportedSpectrum1D {
            vendor: crate::multi_spectra_import::DetectedVendorFormat::JcampDx,
            title: "test_1h.jdx".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".to_owned()),
            ppm_axis,
            intensities: real,
            is_frequency_domain: true,
            raw_fid_re: None,
            raw_fid_im: None,
            sweep_width_hz: Some(5000.0),
            o1p_ppm: Some(5.0),
            pulprog: Some("zg30".to_owned()),
            te_kelvin: Some(298.15),
            source_label: "test_1h.jdx".to_owned(),
        }
    }

    #[test]
    fn backend_13_command_wrappers_roundtrip_and_client_ts_json_parity() {
        let mut engine = EngineCore::new();
        let v05 = V05SessionState::new();

        // 1. set_layout_annotation_options
        let ann = engine.set_layout_annotation_options(true, true);
        let ann_json = serde_json::to_value(&ann).unwrap();
        assert_eq!(ann_json["ok"], true);
        assert_eq!(ann_json["show_cip_labels"], true);
        assert_eq!(ann_json["show_atom_numbers"], true);

        // 2. reorder_compounds
        let study2 = engine.new_compound();
        assert_eq!(study2.compounds.len(), 2);
        let reversed: Vec<String> = study2
            .compounds
            .iter()
            .rev()
            .map(|c| c.id.clone())
            .collect();
        let reordered = engine
            .reorder_compounds(&reversed)
            .expect("reorder_compounds");
        assert_eq!(reordered.compounds[0].id, reversed[0]);
        assert_eq!(reordered.compounds[1].id, reversed[1]);

        // 3. check_autosave_recovery / restore_autosave_recovery / discard_autosave_recovery
        let tmp_recovery = std::env::temp_dir().join(format!(
            "bondsmith-cmd-autosave-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp_recovery).unwrap();
        let none_info = EngineCore::check_autosave_recovery_in(&tmp_recovery).unwrap();
        assert!(!none_info.has_recovery);
        let none_json = serde_json::to_value(&none_info).unwrap();
        assert!(none_json.get("has_recovery").is_some());
        assert!(none_json.get("compound_count").is_some());
        assert!(none_json.get("byte_size").is_some());

        let discard_rcpt = EngineCore::discard_autosave_recovery_in(&tmp_recovery).unwrap();
        assert!(discard_rcpt.ok);
        let _ = std::fs::remove_dir_all(&tmp_recovery);

        // 4. Install 1D spectrum to test manual peaks, multiplets, processing params, multi-spectra
        let spec = make_synthetic_1d_spec();
        let dummy_path = PathBuf::from("/tmp/test_1h.jdx");
        engine
            .install_imported_spectrum_1d(&spec, &dummy_path, None, true)
            .expect("install 1D spectrum");

        // nmr_add_manual_peak & nmr_delete_manual_peak
        let peaks = engine.add_manual_peak(7.20).expect("add manual peak");
        assert_eq!(peaks.len(), 1);
        let pk_json = serde_json::to_value(&peaks[0]).unwrap();
        assert_eq!(pk_json["manual"], true);
        let pk_id = peaks[0].id.clone();
        let peaks_after = engine
            .delete_manual_peak(&pk_id)
            .expect("delete manual peak");
        assert!(peaks_after.is_empty());

        // nmr_edit_multiplet, nmr_split_multiplet, nmr_merge_multiplets
        let m1 = engine
            .add_integral_region(7.40, 7.00)
            .expect("add integral region 1");
        assert_eq!(m1.len(), 1);
        let m1_id = m1[0].id.clone();

        // Deserialize exact client.ts EditMultipletRequest JSON
        let edit_spec: EditMultipletSpec = serde_json::from_value(serde_json::json!({
            "id": m1_id,
            "label": "Ar-H",
            "ppm_high": 7.45,
            "ppm_low": 6.95,
            "multiplicity": "d",
            "j_hz": [8.2],
            "normalized_h": 2.0
        }))
        .expect("deserialize client.ts EditMultipletRequest");
        let edited = engine
            .edit_multiplet_full(&edit_spec)
            .expect("edit multiplet");
        assert_eq!(edited[0].label.as_deref(), Some("Ar-H"));
        assert_eq!(edited[0].multiplicity, "d");
        assert_eq!(edited[0].n_h, Some(2.0));

        // Split into 2 multiplets, then merge them back into 1
        let split = engine
            .split_multiplet(&edited[0].id, 7.20)
            .expect("split multiplet");
        assert_eq!(split.len(), 2);
        let merge_ids = vec![split[0].id.clone(), split[1].id.clone()];
        let merged = engine
            .merge_multiplets(&merge_ids)
            .expect("merge multiplets");
        assert_eq!(merged.len(), 1);

        // nmr_update_processing_params: deserialize exact client.ts UpdateNmrProcessingParamsRequest
        let proc_req: UpdateRecipeRequest = serde_json::from_str(
            r#"{"apodization":"exponential","lb_hz":0.5,"zf_factor":2,"ph0_deg":5.0,"ph1_deg":0.0,"pivot_ppm":5.0,"arpls_enabled":false,"manual_shift_delta_ppm":0.02,"auto_reference":false}"#,
        )
        .expect("deserialize UpdateNmrProcessingParamsRequest");
        let reprocessed = engine
            .reprocess_bruker_recipe(proc_req)
            .expect("reprocess recipe");
        assert!(reprocessed.num_points > 0);

        // list_compound_spectra & select_compound_spectrum (including 2D hydration via V05SessionState)
        let tmp_2d = std::env::temp_dir().join(format!(
            "bondsmith-cmd-2d-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp_2d).unwrap();
        let f2 = NmrPipeAxis {
            label: "1H".to_owned(),
            sw_hz: 5000.0,
            obs_mhz: 500.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let f1 = NmrPipeAxis {
            label: "13C".to_owned(),
            sw_hz: 20_000.0,
            obs_mhz: 125.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let pipe = NmrPipe2D {
            header: NmrPipeHeader {
                byte_order: ByteOrder::Little,
                fd_size: 16,
                fd_spec_num: 16,
                fd_quad_flag: 1.0,
                transposed: false,
                f2: f2.clone(),
                f1: f1.clone(),
            },
            matrix: Processed2DMatrix {
                rows_f1: 16,
                cols_f2: 16,
                f2_ppm_axis: f2.ppm_axis(16),
                f1_ppm_axis: f1.ppm_axis(16),
                data: vec![1.0; 256],
                f2_nucleus: "1H".to_owned(),
                f1_nucleus: "13C".to_owned(),
                is_phase_edited: false,
            },
            imag: None,
        };
        let ft2_path = tmp_2d.join("hsqc.ft2");
        std::fs::write(&ft2_path, pipe.to_bytes().unwrap()).unwrap();

        engine
            .attach_compound_spectrum(CompoundSpectrumRecord {
                id: "spec_hsqc_1".to_owned(),
                name: "Test HSQC".to_owned(),
                kind: CompoundSpectrumKind::Nmr2D,
                nucleus: "1H-13C".to_owned(),
                experiment: Some("HSQC".to_owned()),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                pulprog: Some("hsqcedetgpsisp2.3".to_owned()),
                vendor: "nmrpipe_2d".to_owned(),
                source_path: Some(ft2_path.to_string_lossy().into_owned()),
                persisted: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                live_1d: None,
            })
            .expect("attach 2D spectrum");

        let listed = engine
            .list_compound_spectra(None)
            .expect("list compound spectra");
        assert_eq!(listed.len(), 2);

        let selected_2d =
            select_compound_spectrum_impl(&mut engine, &v05, "spec_hsqc_1").expect("select 2D");
        assert!(selected_2d.ok);
        assert_eq!(selected_2d.dimension, "2d");
        assert!(selected_2d.spectra_2d.is_some());
        let sel_json = serde_json::to_value(&selected_2d).unwrap();
        assert!(sel_json["spectra_2d"].get("loaded_path").is_some());

        let _ = std::fs::remove_dir_all(&tmp_2d);
    }

    #[test]
    fn all_38_v05_to_v10_commands_are_registered_in_lib_rs() {
        let lib_src = include_str!("lib.rs");
        let expected_38 = [
            // 25 v05_commands
            "v05_commands::nmr_load_2d_spectrum",
            "v05_commands::nmr_process_2d_spectrum",
            "v05_commands::nmr_render_2d_frame_nmr2",
            "v05_commands::nmr_pick_2d_peaks",
            "v05_commands::nmr_auto_assign_2d",
            "v05_commands::nmr_export_2d_figure",
            "v05_commands::nmr_deconvolve_region",
            "v05_commands::nmr_detect_impurities",
            "v05_commands::nmr_compute_qnmr",
            "v05_commands::nmr_fit_pseudo2d",
            "v05_commands::nmr_batch_process_folder",
            "v05_commands::ms_load_mzml",
            "v05_commands::ms_extract_eic",
            "v05_commands::ms_match_hrms_envelope",
            "v05_commands::chem_generate_etkdg_ensemble",
            "v05_commands::chem_measure_3d_geometry",
            "v05_commands::chem_build_helm_biopolymer",
            "v05_commands::chem_check_mechanism_step",
            "v05_commands::chem_render_tlc_svg",
            "v05_commands::chem_export_chemfig",
            "v05_commands::chem_export_nmredata",
            "v05_commands::chem_import_nmredata",
            "v05_commands::chem_compile_si_pdf",
            "v05_commands::chem_export_si_docx",
            "v05_commands::ai_rank_regioisomers_case",
            // 13 backend.rs wrappers in commands.rs
            "commands::nmr_add_manual_peak",
            "commands::nmr_delete_manual_peak",
            "commands::nmr_edit_multiplet",
            "commands::nmr_merge_multiplets",
            "commands::nmr_split_multiplet",
            "commands::nmr_update_processing_params",
            "commands::set_layout_annotation_options",
            "commands::check_autosave_recovery",
            "commands::restore_autosave_recovery",
            "commands::discard_autosave_recovery",
            "commands::reorder_compounds",
            "commands::list_compound_spectra",
            "commands::select_compound_spectrum",
        ];
        assert_eq!(expected_38.len(), 38);
        assert!(lib_src.contains("pub mod v05_dto;"));
        assert!(lib_src.contains("pub mod v05_commands;"));
        assert!(lib_src.contains("let v05_session = state"));
        assert!(lib_src.contains(".manage(v05_session)"));
        for cmd in expected_38 {
            assert!(
                lib_src.contains(cmd),
                "missing Tauri command registration in lib.rs: {cmd}"
            );
        }
        for new_cmd in [
            "dialogs::spectra_pick_2d_dialog",
            "dialogs::spectra_pick_batch_folder_dialog",
            "dialogs::export_pick_save_path_dialog",
            "commands::write_autosave_snapshot",
        ] {
            assert!(
                lib_src.contains(new_cmd),
                "missing W3 Tauri command registration in lib.rs: {new_cmd}"
            );
        }
    }

    #[test]
    fn w3_p1_1_select_compound_spectrum_never_loads_attacker_ft2_from_untrusted_chemz() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w3-cmd-untrusted-2d-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp).unwrap();

        // Create a real `.ft2` file on disk that an untrusted `.chemz` tries to reference.
        let f2 = NmrPipeAxis {
            label: "1H".to_owned(),
            sw_hz: 5000.0,
            obs_mhz: 500.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let f1 = NmrPipeAxis {
            label: "13C".to_owned(),
            sw_hz: 20_000.0,
            obs_mhz: 125.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let pipe = NmrPipe2D {
            header: NmrPipeHeader {
                byte_order: ByteOrder::Little,
                fd_size: 16,
                fd_spec_num: 16,
                fd_quad_flag: 1.0,
                transposed: false,
                f2: f2.clone(),
                f1: f1.clone(),
            },
            matrix: Processed2DMatrix {
                rows_f1: 16,
                cols_f2: 16,
                f2_ppm_axis: f2.ppm_axis(16),
                f1_ppm_axis: f1.ppm_axis(16),
                data: vec![1.0; 256],
                f2_nucleus: "1H".to_owned(),
                f1_nucleus: "13C".to_owned(),
                is_phase_edited: false,
            },
            imag: None,
        };
        let secret_ft2 = tmp.join("secret_probe.ft2");
        std::fs::write(&secret_ft2, pipe.to_bytes().unwrap()).unwrap();

        let mut writer = EngineCore::new();
        let spec = make_synthetic_1d_spec();
        writer
            .install_imported_spectrum_1d(&spec, &tmp.join("1h.jdx"), None, true)
            .expect("install 1D");
        writer
            .attach_compound_spectrum(CompoundSpectrumRecord {
                id: "spec_evil_2d".to_owned(),
                name: "Evil 2D".to_owned(),
                kind: CompoundSpectrumKind::Nmr2D,
                nucleus: "1H-13C".to_owned(),
                experiment: Some("HSQC".to_owned()),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                pulprog: Some("hsqc".to_owned()),
                vendor: "nmrpipe_2d".to_owned(),
                source_path: Some(secret_ft2.to_string_lossy().into_owned()),
                persisted: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                live_1d: None,
            })
            .expect("attach 2D");
        let chemz_path = tmp.join("untrusted.chemz");
        writer.save_document(&chemz_path).expect("save .chemz");

        let mut reader = EngineCore::new();
        let v05 = V05SessionState::new();
        reader.open_document(&chemz_path).expect("open .chemz");

        let selected = select_compound_spectrum_impl(&mut reader, &v05, "spec_evil_2d")
            .expect("select persisted 2D");
        assert!(selected.source_path.is_none());
        assert!(
            selected.spectra_2d.is_none(),
            "selecting a 2D spectrum from an untrusted .chemz must NEVER read raw_ref from disk"
        );
        assert!(v05.inner.lock().unwrap().active_2d.is_none());

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w4_red15_p1_2_p1_3_cross_study_2d_isolation_and_v05_session_clear() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w4-cross-study-2d-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp).unwrap();

        // Load Study A's 2D spectrum into `v05.active_2d` and populate conformer_cache.
        let f2 = NmrPipeAxis {
            label: "1H".to_owned(),
            sw_hz: 5000.0,
            obs_mhz: 500.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let f1 = NmrPipeAxis {
            label: "13C".to_owned(),
            sw_hz: 20_000.0,
            obs_mhz: 125.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let pipe = NmrPipe2D {
            header: NmrPipeHeader {
                byte_order: ByteOrder::Little,
                fd_size: 16,
                fd_spec_num: 16,
                fd_quad_flag: 1.0,
                transposed: false,
                f2: f2.clone(),
                f1: f1.clone(),
            },
            matrix: Processed2DMatrix {
                rows_f1: 16,
                cols_f2: 16,
                f2_ppm_axis: f2.ppm_axis(16),
                f1_ppm_axis: f1.ppm_axis(16),
                data: vec![2.0; 256],
                f2_nucleus: "1H".to_owned(),
                f1_nucleus: "13C".to_owned(),
                is_phase_edited: false,
            },
            imag: None,
        };
        let study_a_ft2 = tmp.join("study_a.ft2");
        std::fs::write(&study_a_ft2, pipe.to_bytes().unwrap()).unwrap();

        let v05 = V05SessionState::new();
        let summary_a = crate::v05_commands::nmr_load_2d_spectrum_impl(
            study_a_ft2.to_str().unwrap(),
            &v05,
        )
        .expect("load Study A 2D");
        assert!(v05.inner.lock().unwrap().active_2d.is_some());

        // Study B has a persisted 2D spectrum with `source_path: None` and a different ID.
        let mut study_b = EngineCore::new();
        study_b
            .attach_compound_spectrum(CompoundSpectrumRecord {
                id: "study_b_hsqc".to_owned(),
                name: "Study B HSQC".to_owned(),
                kind: CompoundSpectrumKind::Nmr2D,
                nucleus: "1H-13C".to_owned(),
                experiment: Some("HSQC".to_owned()),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                pulprog: Some("hsqc".to_owned()),
                vendor: "nmrpipe_2d".to_owned(),
                source_path: None,
                persisted: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                live_1d: None,
            })
            .unwrap();

        // Even BEFORE clearing v05, selecting Study B's persisted 2D must NOT leak Study A's
        // `active_2d` because `dataset_id != base.spectrum_id`!
        let base_b = study_b
            .select_compound_spectrum("study_b_hsqc")
            .expect("select Study B 2D");
        // Calling `hydrate_selected_spectrum_2d` takes only `base_b` (no EngineCore lock held!).
        let hydrated_b = hydrate_selected_spectrum_2d(base_b, &v05);
        assert_ne!(summary_a.id, "study_b_hsqc");
        assert!(
            hydrated_b.spectra_2d.is_none(),
            "persisted 2D with different dataset_id must NEVER leak another study's active_2d"
        );

        // `clear_study_session()` resets active_2d, active_mzml, conformer_cache, latest_conformer_key.
        v05.clear_study_session();
        let g = v05.inner.lock().unwrap();
        assert!(g.active_2d.is_none());
        assert!(g.active_mzml.is_none());
        assert!(g.conformer_cache.is_empty());
        assert!(g.latest_conformer_key.is_none());

        let _ = std::fs::remove_dir_all(&tmp);
    }
}

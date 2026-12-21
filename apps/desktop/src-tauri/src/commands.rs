//! Tauri v2 command handlers wired to BondSmith Rust workspace crates.

use std::f32::consts::PI;
use std::path::PathBuf;
use std::sync::{Mutex, mpsc};
use std::time::Instant;

use serde::Serialize;
use tauri::ipc::{InvokeResponseBody, Response};
use tauri::{AppHandle, State};

use crate::backend::{
    ActionReceipt, AutoPhaseDto, CompoundPropertiesDto, DevBmrbFixture, EditPreviewDto,
    EditReceipt, EngineCore, SpectraFrameRequest, SpectraLoadedDto, StudyStateDto,
    UpdateRecipeRequest,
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
    /// Loopback Live MCP Canvas Bridge (`None` while disabled). Its 8 sibling commands
    /// (`ai_*`, `mcp_*`, `app_*update*`) live in `ai_bridge` / `updater` and share this state.
    pub live_bridge: Mutex<Option<crate::ai_bridge::LiveBridgeServer>>,
}

impl DesktopState {
    pub fn new(linux_guard: LinuxGraphicsGuardReport) -> Self {
        Self {
            promotion_status: Mutex::new(PromotionStatus::NonMacOs),
            linux_guard,
            engine: Mutex::new(EngineCore::new()),
            live_bridge: Mutex::new(None),
        }
    }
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
        if text.is_empty() || text.starts_with("RDKit") || text.starts_with("pending") {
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

        return Ok(ActionReceipt {
            ok: true,
            message: format!("Copied {what} {smiles}"),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        });
    }

    let copy_profile = EngineCore::parse_copy_profile(&profile)
        .ok_or_else(|| format!("unknown clipboard profile `{profile}`"))?;

    let payload = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        if crate::scheme_ops::fragment_is_empty(&engine.scene) {
            return Err("Canvas is empty: nothing to copy".into());
        }
        engine.active_copy_profile = profile.clone();
        engine.build_clipboard_payload()?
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
pub fn list_dev_bmrb_fixtures() -> Vec<DevBmrbFixture> {
    EngineCore::list_dev_bmrb_fixtures()
}

#[tauri::command]
pub fn open_bruker_1d(
    folder_path: String,
    state: State<'_, DesktopState>,
) -> Result<SpectraLoadedDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.open_bruker_1d(&folder_path)
}

/// Smart Bruker import for Finder drag-and-drop paths (off the main thread; ZIP extraction
/// and disk reads happen outside the engine mutex).
#[tauri::command(async)]
pub fn spectra_import_path(
    path: String,
    state: State<'_, DesktopState>,
) -> Result<crate::backend::BrukerImportDto, String> {
    let prepared = crate::backend::prepare_bruker_import(&path)?;
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    engine.finish_bruker_import(prepared)
}

#[tauri::command]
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

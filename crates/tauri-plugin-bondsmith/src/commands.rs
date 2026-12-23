//! `plugin:bondsmith|*` commands for drawing, schemes, study documents, 1D NMR and export.
//!
//! Names, argument names and JSON shapes match the desktop commands, so `client.ts` only has to
//! add the `plugin:bondsmith|` prefix. Commands that read or write files, run RDKit or process
//! spectra are `(async)`: they run on a worker thread so the iOS main thread is never blocked.

use std::sync::Once;
use std::sync::atomic::{AtomicUsize, Ordering};

use serde::Serialize;
use serde_json::Value;
use tauri::State;
use tauri::ipc::{InvokeResponseBody, Response};

use crate::backend::{
    ActionReceipt, AssignmentLinkDto, AutoPhaseDto, CompoundPropertiesDto, DevBmrbFixture,
    EditPreviewDto, EditReceipt, EngineCore, MultipletDto, SpectraFrameRequest, SpectraLoadedDto,
    StudyStateDto, UpdateRecipeRequest, prepare_bruker_import,
};
use crate::draw_ops::DrawOp;
use crate::ipc_wire::{
    NMR1_FLAG_AUTO_PHASED, NMR1_FLAG_BASELINE_APPLIED, NMR1_FLAG_SOLVENT_REFERENCED, Nmr1Envelope,
};
use crate::multi_spectra_import::{
    DetectedVendorFormat, detect_vendor_format, load_multi_vendor_1d,
};
use crate::payload::{self, ExportPayloadBytesDto, ExportRequest, MultiUtiClipboardPayload};
use crate::scheme_ops::{AlignMode, SchemeSelection};
use crate::scheme_templates::{SchemeTemplateInfo, TEMPLATES};
use crate::state::BondSmithState;
use crate::v04_dto::{
    AutoAssignSuggestionDto, ChemTemplateDto, ChemicalCopyTextResult, Conformer3DDto,
    IsotopePatternDto, LabExampleLoadResultDto, NameResolutionDto, NmrPredictionReportDto,
    OVERLAY_TRACE_PALETTE, PhyschemDescriptorsDto, QuickInsertHitDto, QuickInsertPayloadDto,
    SceneRefreshDto, SpectraLoadResultDto, SpectraOverlayTraceDto, StoichRowInputDto,
    StoichTableDto, imported_spectrum_to_overlay_trace,
};

type BondSmith<'a> = State<'a, BondSmithState>;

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

// =============================================================================
// Runtime
// =============================================================================

/// Same JSON shape as the desktop status; the frontend reads `linux_guard.notice` unconditionally.
#[derive(Debug, Clone, Serialize)]
pub struct RuntimeStatus {
    pub app_name: &'static str,
    pub version: &'static str,
    pub promotion_status: &'static str,
    pub low_power_mode: bool,
    pub rdkit_ready: bool,
    pub linux_guard: GraphicsStatus,
}

#[derive(Debug, Clone, Serialize)]
pub struct GraphicsStatus {
    pub platform: &'static str,
    pub effective_mode: &'static str,
    pub crash_sentinel_stepped_down: bool,
    pub notice: Option<String>,
}

/// First call of the studio page. Also starts loading RDKit, so that a host session that never
/// opens BondSmith does not pay for it.
#[tauri::command]
pub fn get_runtime_status() -> RuntimeStatus {
    static WARM_UP: Once = Once::new();
    WARM_UP.call_once(|| drop(chem_rdkit_bridge::init_in_background()));

    RuntimeStatus {
        app_name: "BondSmith",
        version: env!("CARGO_PKG_VERSION"),
        promotion_status: "non_mac_os",
        low_power_mode: false,
        rdkit_ready: chem_rdkit_bridge::is_loaded(),
        linux_guard: GraphicsStatus {
            platform: std::env::consts::OS,
            effective_mode: "auto",
            crash_sentinel_stepped_down: false,
            notice: None,
        },
    }
}

// =============================================================================
// Draw CAD
// =============================================================================

/// `BSDS` display scene as raw bytes (an `ArrayBuffer` in the webview, no JSON).
#[tauri::command]
pub fn draw_get_scene_binary(
    style_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<Response, String> {
    let bytes = state.with_engine(|e| e.encode_active_scene_bsds(style_id.as_deref()))?;
    Ok(Response::new(InvokeResponseBody::Raw(bytes)))
}

#[tauri::command]
pub fn draw_get_scene_json(state: BondSmith<'_>) -> Result<Value, String> {
    state.with_engine(|e| Ok(e.scene_json()))
}

#[tauri::command]
pub fn draw_set_style(style_id: String, state: BondSmith<'_>) -> Result<ActionReceipt, String> {
    state.with_engine(|e| e.set_style(&style_id))
}

#[tauri::command(async)]
pub fn draw_load_smiles(
    smiles: String,
    state: BondSmith<'_>,
) -> Result<CompoundPropertiesDto, String> {
    state.with_engine(|e| e.load_smiles(&smiles))
}

#[tauri::command(async)]
pub fn draw_insert_smiles(
    smiles: String,
    x_pt: Option<f64>,
    y_pt: Option<f64>,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.insert_smiles(&smiles, x_pt, y_pt))
}

/// Pastes what was last copied inside BondSmith. `plugin:osi-platform` has no command to read
/// the iOS pasteboard, so content copied in other apps is not available here.
#[tauri::command(async)]
pub fn draw_smart_paste(
    x_pt: Option<f64>,
    y_pt: Option<f64>,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    let unavailable = "Nothing copied in BondSmith yet. Pasting from other apps is not available \
                       on iOS: open the file or use Quick Insert instead";
    state.with_engine(|e| e.smart_paste_with_os_result(Err(unavailable.to_owned()), x_pt, y_pt))
}

/// `.mol`, `.sdf`, `.cdx`, `.cdxml`, `.json`, and `.png` / `.pdf` / `.svg` with an embedded scene.
#[tauri::command(async)]
pub fn draw_import_file(
    path: String,
    replace: bool,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    let path = state.resolve_document_path(&path)?;
    state.with_engine(|e| e.import_file(&path, replace))
}

#[tauri::command]
pub fn draw_apply_action(
    action: String,
    target_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.apply_draw_action(&action, target_id.as_deref()))
}

#[tauri::command]
pub fn draw_apply_edit(op: DrawOp, state: BondSmith<'_>) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.apply_edit(&op))
}

#[tauri::command]
pub fn draw_preview_edit(op: DrawOp, state: BondSmith<'_>) -> Result<EditPreviewDto, String> {
    state.with_engine(|e| e.preview_edit(&op))
}

#[tauri::command(async)]
pub fn draw_refresh_properties(state: BondSmith<'_>) -> Result<CompoundPropertiesDto, String> {
    state.with_engine(|e| {
        e.refresh_properties(true);
        Ok(e.properties.clone())
    })
}

#[tauri::command]
pub fn draw_validate_structure(state: BondSmith<'_>) -> Result<chem_model::LintReport, String> {
    state.with_engine(|e| Ok(e.validate_active_structure()))
}

#[tauri::command]
pub fn draw_apply_lint_fix(
    warning_id: String,
    code: String,
    atom_ids: Vec<String>,
    bond_ids: Vec<String>,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.apply_lint_fix(&warning_id, &code, &atom_ids, &bond_ids))
}

// =============================================================================
// Schemes
// =============================================================================

#[tauri::command]
pub fn scheme_align(
    selection: SchemeSelection,
    mode: AlignMode,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.apply_edit(&DrawOp::AlignSelection { selection, mode }))
}

#[tauri::command]
pub fn scheme_copy_selection(
    selection: SchemeSelection,
    state: BondSmith<'_>,
) -> Result<ActionReceipt, String> {
    state.with_engine(|e| e.copy_selection_to_canvas_clipboard(&selection))
}

#[tauri::command]
pub fn scheme_insert_template(
    template_id: String,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.insert_scheme_template(&template_id))
}

#[tauri::command]
pub fn scheme_list_templates() -> Vec<SchemeTemplateInfo> {
    TEMPLATES.to_vec()
}

// =============================================================================
// Clipboard + export payloads
// =============================================================================

/// Builds the payload for `plugin:osi-platform|write_clipboard_multi_uti`. Unlike the desktop
/// command of the same name it does not write the pasteboard itself.
#[tauri::command(async)]
pub fn clipboard_copy(
    profile: String,
    state: BondSmith<'_>,
) -> Result<MultiUtiClipboardPayload, String> {
    state.with_engine(|e| payload::clipboard_payload(e, &profile))
}

/// The name `client.ts` uses for [`clipboard_copy`] inside the iOS host.
#[tauri::command(async)]
pub fn clipboard_serialize_ios(
    profile: String,
    state: BondSmith<'_>,
) -> Result<MultiUtiClipboardPayload, String> {
    state.with_engine(|e| payload::clipboard_payload(e, &profile))
}

/// Renders an export for `plugin:osi-platform|save_or_share_file` or `create_handoff`.
#[tauri::command(async)]
#[allow(clippy::too_many_arguments)] // one argument per key of the IPC call
pub fn export_payload_bytes(
    kind: String,
    format: String,
    transparent_bg: Option<bool>,
    outline_text: Option<bool>,
    dpi: Option<u32>,
    inset_ppm_high: Option<f64>,
    inset_ppm_low: Option<f64>,
    include_hydrogens: Option<bool>,
    state: BondSmith<'_>,
) -> Result<ExportPayloadBytesDto, String> {
    let request = ExportRequest {
        kind,
        format,
        transparent_bg,
        outline_text,
        dpi,
        inset_ppm_high,
        inset_ppm_low,
        include_hydrogens,
    };
    state.with_engine(|e| payload::export_bytes(e, &request))
}

/// Transparent editable-text SVG (default) or PDF of the active structure, ready for
/// `plugin:osi-platform|create_handoff` to FigSmith.
#[tauri::command(async)]
pub fn export_open_in_figsmith(
    format: Option<String>,
    state: BondSmith<'_>,
) -> Result<ExportPayloadBytesDto, String> {
    let format = format.unwrap_or_else(|| "svg".to_owned());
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
    state.with_engine(|e| payload::export_bytes(e, &request))
}

fn required_path(
    path: Option<String>,
    state: &BondSmithState,
) -> Result<std::path::PathBuf, String> {
    let path = path.ok_or_else(|| {
        "a destination path is required on iOS; use export_payload_bytes for the share sheet"
            .to_owned()
    })?;
    state.resolve_document_path(&path)
}

/// Writes the structure to a known path, e.g. in the vault. There is no save dialog to fall back
/// to when `path` is missing.
#[tauri::command(async)]
pub fn export_structure_with_options(
    format: String,
    path: Option<String>,
    transparent_bg: bool,
    outline_text: bool,
    dpi: u32,
    state: BondSmith<'_>,
) -> Result<ActionReceipt, String> {
    let path = required_path(path, &state)?;
    state.with_engine(|e| {
        e.export_structure_with_options(&format, &path, transparent_bg, outline_text, dpi)
    })
}

// =============================================================================
// Study documents + compounds
// =============================================================================

#[tauri::command(async)]
pub fn document_save(path: String, state: BondSmith<'_>) -> Result<ActionReceipt, String> {
    let path = state.resolve_document_path(&path)?;
    state.with_engine(|e| e.save_document(&path))
}

#[tauri::command(async)]
pub fn document_open(path: String, state: BondSmith<'_>) -> Result<CompoundPropertiesDto, String> {
    let path = state.resolve_document_path(&path)?;
    state.with_engine(|e| e.open_document(&path))
}

#[tauri::command]
pub fn document_is_dirty(state: BondSmith<'_>) -> Result<bool, String> {
    state.with_engine(|e| Ok(e.is_dirty()))
}

#[tauri::command]
pub fn document_mark_clean(state: BondSmith<'_>) -> Result<(), String> {
    state.with_engine(|e| {
        e.mark_clean();
        Ok(())
    })
}

#[tauri::command]
pub fn study_state(state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| Ok(e.study_state("")))
}

/// Opens a file picked with `plugin:osi-platform|pick_files` as the current study.
#[tauri::command(async)]
pub fn study_open_path(path: String, state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    let path = state.resolve_document_path(&path)?;
    state.with_engine(|e| payload::open_study(e, &path))
}

/// The whole study as `.chemz` bytes. The client's `saveAs` flag has no meaning here: the share
/// sheet always asks for a destination.
#[tauri::command(async)]
pub fn study_export_bytes(state: BondSmith<'_>) -> Result<ExportPayloadBytesDto, String> {
    state.with_engine(payload::study_bytes)
}

#[tauri::command(async)]
pub fn study_open_lab_example(
    example_id: String,
    state: BondSmith<'_>,
) -> Result<LabExampleLoadResultDto, String> {
    state.with_engine(|e| e.open_lab_example(&example_id))
}

#[tauri::command]
pub fn compound_new(state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| Ok(e.new_compound()))
}

#[tauri::command]
pub fn compound_select(id: String, state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.select_compound(&id))
}

#[tauri::command]
pub fn compound_rename(
    id: String,
    label: String,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.rename_compound(&id, &label))
}

#[tauri::command]
pub fn compound_duplicate(id: String, state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.duplicate_compound(&id))
}

#[tauri::command]
pub fn compound_delete(id: String, state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.delete_compound(&id))
}

// =============================================================================
// 1D NMR
// =============================================================================

/// Empty on a device: the BMRB sample folders are not bundled. The lab examples are.
#[tauri::command]
pub fn list_dev_bmrb_fixtures() -> Vec<DevBmrbFixture> {
    EngineCore::list_dev_bmrb_fixtures()
}

#[tauri::command(async)]
pub fn open_bruker_1d(
    folder_path: String,
    mark_dirty: Option<bool>,
    state: BondSmith<'_>,
) -> Result<SpectraLoadedDto, String> {
    let path = state.resolve_document_path(&folder_path)?;
    state.with_engine(|e| {
        e.open_bruker_1d_with_dirty(&path.to_string_lossy(), mark_dirty.unwrap_or(true))
    })
}

/// Imports a Bruker folder / `.zip`, JCAMP-DX, Varian or CSV/TSV spectrum.
///
/// The reply is a superset of the desktop one: it always names the detected vendor, which
/// `client.ts` would otherwise guess from the file extension (wrong for zipped Varian data).
#[tauri::command(async)]
pub fn spectra_import_path(
    path: String,
    state: BondSmith<'_>,
) -> Result<SpectraLoadResultDto, String> {
    let path = state.resolve_document_path(&path)?;
    // Unzipping and parsing happen before the engine is locked.
    match detect_vendor_format(&path) {
        Some(
            DetectedVendorFormat::JcampDx
            | DetectedVendorFormat::VarianAgilent
            | DetectedVendorFormat::CsvTsv,
        ) => {
            let spectrum = load_multi_vendor_1d(&path)?;
            state.with_engine(|e| {
                e.install_imported_spectrum_1d(&spectrum, &path, Some(Vec::new()), true)
            })
        }
        Some(DetectedVendorFormat::Bruker) | None => {
            let prepared = prepare_bruker_import(&path.to_string_lossy())?;
            let imported = state.with_engine(|e| e.finish_bruker_import(prepared))?;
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

/// Reads a second spectrum for on-screen comparison; the study is not changed.
#[tauri::command(async)]
pub fn spectra_load_overlay_path(
    path: String,
    state: BondSmith<'_>,
) -> Result<SpectraOverlayTraceDto, String> {
    static NEXT_COLOR: AtomicUsize = AtomicUsize::new(0);

    let spectrum = load_multi_vendor_1d(&state.resolve_document_path(&path)?)?;
    let color = OVERLAY_TRACE_PALETTE
        [NEXT_COLOR.fetch_add(1, Ordering::Relaxed) % OVERLAY_TRACE_PALETTE.len()];
    imported_spectrum_to_overlay_trace(&spectrum, color)
}

#[tauri::command(async)]
pub fn spectra_update_recipe(
    req: UpdateRecipeRequest,
    state: BondSmith<'_>,
) -> Result<SpectraLoadedDto, String> {
    state.with_engine(|e| e.reprocess_bruker_recipe(req))
}

#[tauri::command(async)]
pub fn spectra_auto_phase(state: BondSmith<'_>) -> Result<AutoPhaseDto, String> {
    state.with_engine(EngineCore::run_auto_phase)
}

/// `NMR1` viewport / phase-drag frame as raw bytes, called once per display frame while dragging.
#[tauri::command]
pub fn drag_phase_frame(
    req: SpectraFrameRequest,
    state: BondSmith<'_>,
) -> Result<Response, String> {
    let bytes = state.with_engine(|e| Ok(nmr1_frame(e, &req)))?;
    Ok(Response::new(InvokeResponseBody::Raw(bytes)))
}

/// The loaded spectrum's frame, or the synthetic preview when none is loaded (the frontend badges
/// that state as "Synthetic preview").
#[must_use]
pub fn nmr1_frame(engine: &EngineCore, req: &SpectraFrameRequest) -> Vec<u8> {
    engine
        .render_spectra_frame_nmr1(req)
        .unwrap_or_else(|| synthetic_preview(req).encode())
}

#[tauri::command(async)]
pub fn spectra_analyze_multiplets(
    expected_total_h: Option<f64>,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.analyze_multiplets(expected_total_h))
}

#[tauri::command]
pub fn spectra_get_multiplets(state: BondSmith<'_>) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| Ok(e.get_multiplets()))
}

#[tauri::command]
pub fn spectra_add_integral_region(
    ppm_high: f64,
    ppm_low: f64,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.add_integral_region(ppm_high, ppm_low))
}

#[tauri::command]
pub fn spectra_delete_multiplet(
    id: String,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.delete_multiplet(&id))
}

#[tauri::command]
pub fn spectra_calibrate_integral(
    id: String,
    reference_h: f64,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.calibrate_integral(&id, reference_h))
}

/// Journal-style experimental text. The caller copies it with `write_clipboard_multi_uti`, so
/// asking this command to do it is an error rather than a silent no-op.
#[tauri::command(async)]
pub fn spectra_draft_experimental(
    style: String,
    copy_to_clipboard: Option<bool>,
    state: BondSmith<'_>,
) -> Result<String, String> {
    if copy_to_clipboard == Some(true) {
        return Err(
            "copy the text with plugin:osi-platform|write_clipboard_multi_uti on iOS".to_owned(),
        );
    }
    state.with_engine(|e| e.draft_experimental(&style))
}

/// Writes the spectrum figure to a known path; see [`export_structure_with_options`].
#[tauri::command(async)]
pub fn spectra_export_figure(
    format: String,
    path: Option<String>,
    transparent_bg: bool,
    inset_ppm_high: Option<f64>,
    inset_ppm_low: Option<f64>,
    state: BondSmith<'_>,
) -> Result<ActionReceipt, String> {
    let path = required_path(path, &state)?;
    state.with_engine(|e| {
        e.export_spectrum_figure(
            &format,
            &path,
            transparent_bg,
            inset_ppm_high,
            inset_ppm_low,
        )
    })
}

/// Port of the desktop's `synthesize_fallback_nmr1_frame`: an aspirin-like ¹H spectrum that
/// follows the phase, baseline and reference controls.
fn synthetic_preview(req: &SpectraFrameRequest) -> Nmr1Envelope {
    /// (ppm, amplitude, half width)
    const PEAKS: [(f32, f32, f32); 14] = [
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
    const SAMPLES_PER_BIN: usize = 4;

    let bins = req.num_bins.clamp(128, 4096) as usize;
    let span = (req.ppm_left - req.ppm_right).max(1e-4);
    let shift = req.solvent_ref_ppm.unwrap_or(7.26) - 7.26;
    let baseline = if req.arpls_enabled {
        0.008 * ((req.arpls_log10_lambda - 6.0).abs() * 0.25).min(1.0)
    } else {
        1.0
    };
    let intensity = |ppm: f32| {
        let theta =
            req.ph0_deg.to_radians() + req.ph1_deg.to_radians() * ((ppm - req.pivot_ppm) / 12.5);
        let (re, im) = PEAKS
            .iter()
            .fold((0.0_f32, 0.0_f32), |(re, im), &(p0, amp, g)| {
                let d = ppm - (p0 + shift);
                let denom = d * d + g * g;
                (re + amp * (g * g / denom), im + amp * (g * d / denom))
            });
        let hump = 0.065 * (-((ppm - 4.2) / 3.4).powi(2)).exp() + 0.025 * (ppm * 0.45).sin();
        re * theta.cos() - im * theta.sin() + hump * baseline
    };

    let mut min_max_bins = Vec::with_capacity(bins * 2);
    let (mut y_min, mut y_max) = (-0.08_f32, 0.2_f32);
    for bin in 0..bins {
        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
        for sample in 0..SAMPLES_PER_BIN {
            let frac = (bin as f32 + (sample as f32 + 0.5) / SAMPLES_PER_BIN as f32) / bins as f32;
            let y = intensity(req.ppm_left - frac * span);
            lo = lo.min(y);
            hi = hi.max(y);
        }
        y_min = y_min.min(lo);
        y_max = y_max.max(hi);
        min_max_bins.extend([lo, hi]);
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
        ppm_left: req.ppm_left,
        ppm_right: req.ppm_right,
        y_min,
        y_max,
        min_max_bins,
    }
}

// =============================================================================
// Structure <-> NMR assignment
// =============================================================================

#[tauri::command]
pub fn assign_list_links(state: BondSmith<'_>) -> Result<Vec<AssignmentLinkDto>, String> {
    state.with_engine(|e| Ok(e.list_assignment_links()))
}

#[tauri::command]
pub fn assign_create_link(
    atom_id: String,
    multiplet_id: String,
    h_slot: Option<String>,
    state: BondSmith<'_>,
) -> Result<Vec<AssignmentLinkDto>, String> {
    state.with_engine(|e| e.create_assignment_link(&atom_id, &multiplet_id, h_slot.as_deref()))
}

#[tauri::command]
pub fn assign_delete_link(
    id: String,
    state: BondSmith<'_>,
) -> Result<Vec<AssignmentLinkDto>, String> {
    state.with_engine(|e| e.delete_assignment_link(&id))
}

#[tauri::command]
pub fn nmr_predict_shifts(state: BondSmith<'_>) -> Result<Option<NmrPredictionReportDto>, String> {
    state.with_engine(|e| Ok(e.predict_nmr_shifts()))
}

#[tauri::command]
pub fn nmr_auto_assign(state: BondSmith<'_>) -> Result<Vec<AutoAssignSuggestionDto>, String> {
    state.with_engine(|e| Ok(e.auto_assign_nmr()))
}

// =============================================================================
// Naming, templates, med-chem, MS, stoichiometry, 3D
// =============================================================================

#[tauri::command]
pub fn chem_search_names(
    query: String,
    limit: Option<usize>,
    state: BondSmith<'_>,
) -> Result<Vec<QuickInsertHitDto>, String> {
    state.with_engine(|e| Ok(e.search_names(&query, limit)))
}

#[tauri::command]
pub fn chem_resolve_name(
    query: String,
    state: BondSmith<'_>,
) -> Result<Option<NameResolutionDto>, String> {
    state.with_engine(|e| Ok(e.resolve_name(&query)))
}

#[tauri::command]
pub fn chem_structure_to_name(state: BondSmith<'_>) -> Result<Option<String>, String> {
    state.with_engine(|e| Ok(e.structure_to_name()))
}

#[tauri::command]
pub fn chem_list_templates(
    category: Option<String>,
    state: BondSmith<'_>,
) -> Result<Vec<ChemTemplateDto>, String> {
    state.with_engine(|e| Ok(e.list_templates(category.as_deref())))
}

#[tauri::command(async)]
pub fn chem_insert_quick(
    payload: QuickInsertPayloadDto,
    state: BondSmith<'_>,
) -> Result<SceneRefreshDto, String> {
    state.with_engine(|e| e.insert_quick(&payload))
}

#[tauri::command]
pub fn chem_compute_descriptors(
    state: BondSmith<'_>,
) -> Result<Option<PhyschemDescriptorsDto>, String> {
    state.with_engine(|e| Ok(e.compute_descriptors()))
}

#[tauri::command]
pub fn chem_simulate_isotope(
    adduct: String,
    resolution: Option<f64>,
    state: BondSmith<'_>,
) -> Result<Option<IsotopePatternDto>, String> {
    state.with_engine(|e| Ok(e.simulate_isotope(&adduct, resolution)))
}

#[tauri::command]
pub fn chem_compute_stoichiometry(
    overrides: Option<Vec<StoichRowInputDto>>,
    scale_mmol: Option<f64>,
    isolated_mg: Option<f64>,
    state: BondSmith<'_>,
) -> Result<Option<StoichTableDto>, String> {
    state
        .with_engine(|e| Ok(e.compute_stoichiometry(overrides.as_deref(), scale_mmol, isolated_mg)))
}

#[tauri::command(async)]
pub fn chem_generate_conformer_3d(
    include_hydrogens: bool,
    state: BondSmith<'_>,
) -> Result<Option<Conformer3DDto>, String> {
    state.with_engine(|e| Ok(e.generate_conformer_3d(include_hydrogens)))
}

/// Returns `smiles`, `mol_v2000` or `cdxml` text. Nothing is written to the pasteboard.
#[tauri::command(async)]
pub fn chem_copy_format_text(
    format: String,
    state: BondSmith<'_>,
) -> Result<ChemicalCopyTextResult, String> {
    let result = state.with_engine(|e| e.generate_chemical_copy_text(&format));
    let (text, error) = match result {
        Ok(text) => (Some(text), None),
        Err(error) => (None, Some(error)),
    };
    Ok(ChemicalCopyTextResult {
        ok: error.is_none(),
        text,
        error,
    })
}

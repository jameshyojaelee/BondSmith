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

use crate::RuntimeCapabilities;
use crate::backend::{
    ActionReceipt, AssignmentLinkDto, CompoundSpectrumSummaryDto, EditMultipletSpec, SelectCompoundSpectrumResultDto,
    SpectrumOpenOptions, StudyFileDto, AutoPhaseDto, CompoundPropertiesDto, DevBmrbFixture,
    EditPreviewDto, EditReceipt, EngineCore, ManualPeakDto, MultipletDto, PreparedBrukerImport,
    SpectraFrameRequest, SpectraLoadedDto, Study1DTraceDto, StudySaveReceiptDto, StudyStateDto,
    UpdateRecipeRequest, prepare_bruker_import_confined,
};
use crate::draw_ops::{self, DrawOp, ReactionDiffReport};
use crate::v05_dto::{
    AutoAssign2DRequestDto, CompileSiPdfRequestDto, CompileSiPdfResultDto,
    DiscoveredNmrExperimentDto, Export2DFigureRequestDto, Export2DFigureResultDto,
    ExtractEicRequestDto, ExtractEicResultDto, Geometry3DMeasurementDto, HrmsMatchReportDto,
    JointAssignmentReportDto, MatchHrmsRequestDto, Measure3DGeometryRequestDto,
    MechanismCheckRequestDto, MechanismStepResultDto, MzmlSummaryDto, Nmr2FrameResponseDto,
    OpenDetectedNmrResultDto, Pick2DPeaksRequestDto, Pick2DPeaksResultDto,
    Process2DSpectrumRequestDto, Pseudo2DRequestDto, Pseudo2DResultDto, QnmrRequestDto,
    Render2DFrameRequestDto, RenderTlcSvgResultDto, Spectrum2DSummaryDto, TlcPlateInputDto,
};
use crate::v05_engine::{
    HrmsCanvasFallback, StudyExportSnapshot, attach_2d_summary_to_engine,
    attach_mzml_summary_to_engine, chem_check_mechanism_step_impl, chem_compile_si_pdf_impl,
    chem_measure_3d_geometry_impl, chem_render_tlc_svg_impl, ms_extract_eic_impl,
    ms_load_mzml_impl, ms_match_hrms_envelope_impl, nmr_auto_assign_2d_impl,
    nmr_clear_2d_peaks_impl, nmr_compute_qnmr_impl, nmr_export_2d_figure_impl,
    nmr_fit_pseudo2d_impl, nmr_load_2d_spectrum_with_options_impl, nmr_pick_2d_peaks_impl,
    nmr_process_2d_spectrum_impl, nmr_render_2d_frame_nmr2_impl,
    nmr_set_2d_linear_prediction_impl,
};
use crate::v12_ops::{
    CompoundRenumberUpdateDto, ExportOverleafStyRequestDto, ExportOverleafStyResultDto,
    PatchDocxInPlaceRequestDto, PatchDocxInPlaceResultDto, PreSubmissionAuditReportDto,
    PreSubmissionAuditRequestDto, SpectroscopyCliContextDto, SpectroscopyCliResultDto,
    exec_spectroscopy_cli, export_overleaf_compounds_sty_impl, patch_docx_in_place_impl,
    renumber_compounds_atomic_impl, run_pre_submission_audit_impl,
};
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
use crate::v05_pure::{
    self, BuildHelmBiopolymerRequest, BuildHelmBiopolymerResult, DeconvolveNmrRegionRequest,
    DeconvolveNmrRegionResult, DetectNmrImpuritiesRequest, DetectNmrImpuritiesResult,
    ExportChemfigRequest, ExportChemfigResult, ExportNmreDataRequest, ExportNmreDataResult,
    ExportSiDocxRequest, ExportSiDocxResult,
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
    pub capabilities: RuntimeCapabilities,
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

    let rdkit_ready = chem_rdkit_bridge::is_loaded();
    RuntimeStatus {
        app_name: "BondSmith",
        version: env!("CARGO_PKG_VERSION"),
        promotion_status: "non_mac_os",
        low_power_mode: false,
        rdkit_ready,
        capabilities: RuntimeCapabilities::detect(rdkit_ready),
        linux_guard: GraphicsStatus {
            platform: std::env::consts::OS,
            effective_mode: "auto",
            crash_sentinel_stepped_down: false,
            notice: None,
        },
    }
}

/// Explicit runtime capabilities (`rdkit`, `nmr2d`, `mzml`, `native_fs`, `ai`,
/// `zero_egress_policy` honoring `BONDSMITH_ZERO_EGRESS=1`).
#[tauri::command]
pub fn get_runtime_capabilities() -> RuntimeCapabilities {
    RuntimeCapabilities::detect(chem_rdkit_bridge::is_loaded())
}

// =============================================================================
// Draw CAD
// =============================================================================

/// `BSDS` display scene as raw bytes (an `ArrayBuffer` in the webview, no JSON).
/// Reads lock-free from `ViewportSnapshots` when cached so 120 Hz draws never stall on I/O.
#[tauri::command]
pub fn draw_get_scene_binary(
    style_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<Response, String> {
    if let Some(cached) = state.snapshots.read_bsds(style_id.as_deref()) {
        return Ok(Response::new(InvokeResponseBody::Raw((*cached).clone())));
    }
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

/// Transparent editable-text SVG (default) or PDF of the active structure together with its
/// canonical `osi.molecule/1` sidecar, ready for `plugin:osi-platform|create_handoff` to FigSmith.
#[tauri::command(async)]
pub fn export_open_in_figsmith(
    format: Option<String>,
    state: BondSmith<'_>,
) -> Result<ExportPayloadBytesDto, String> {
    let format = format.unwrap_or_else(|| "svg".to_owned());
    state.with_engine(|e| payload::export_figsmith_handoff(e, &format))
}

fn required_export_path(
    path: Option<String>,
    state: &BondSmithState,
    required_ext: &str,
) -> Result<std::path::PathBuf, String> {
    let path = path.ok_or_else(|| {
        "a destination path is required on iOS; use export_payload_bytes for the share sheet"
            .to_owned()
    })?;
    resolve_vault_export_path(state, &path, required_ext)
}

/// Validates and resolves a `document_save` destination: strictly confined to the OSI Vault (or
/// host picker grant), never targeting the vault root or Chemistry directory, and enforcing an
/// explicit `.chem` or `.chemz` extension with matching existing entry type so `save_chem_dir`
/// can never replace or wipe arbitrary vault directories.
pub(crate) fn resolve_document_save_path(
    state: &BondSmithState,
    raw: &str,
) -> Result<std::path::PathBuf, String> {
    let resolved = state.resolve_document_path(raw)?;
    crate::state::reject_colon_in_non_prefix_components(&resolved)?;
    let (canonical_vault_root, canonical_chemistry) = state.paths.canonical_vault_dirs()?;
    if resolved == canonical_vault_root || resolved == canonical_chemistry {
        return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
    }
    let ext = resolved
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    match ext.as_deref() {
        Some("chemz") => {
            if std::fs::symlink_metadata(&resolved)
                .ok()
                .is_some_and(|m| m.file_type().is_dir())
            {
                return Err(format!(
                    "document save destination `{}` is a directory (expected a `.chemz` file)",
                    resolved.display()
                ));
            }
        }
        Some("chem") => {
            if let Ok(meta) = std::fs::symlink_metadata(&resolved)
                && !meta.file_type().is_dir()
            {
                return Err(format!(
                    "document save destination `{}` is not a directory (expected a `.chem` package directory)",
                    resolved.display()
                ));
            }
        }
        _ => {
            return Err(format!(
                "unsupported document save extension for `{}` (expected `.chem` or `.chemz`)",
                resolved.display()
            ));
        }
    }
    Ok(resolved)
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
    let required_ext = match format.trim().to_ascii_lowercase().as_str() {
        "pdf" | "pdf14" => "pdf",
        "svg" => "svg",
        "png" | "png600" => "png",
        _ => return Err(format!("unsupported export format `{format}`")),
    };
    let path = required_export_path(path, &state, required_ext)?;
    state.with_engine(|e| {
        e.export_structure_with_options(&format, &path, transparent_bg, outline_text, dpi)
    })
}

// =============================================================================
// Study documents + compounds
// =============================================================================

#[tauri::command(async)]
pub fn document_save(
    path: String,
    include_raw_2d: Option<bool>,
    state: BondSmith<'_>,
) -> Result<StudySaveReceiptDto, String> {
    let path = resolve_document_save_path(&state, &path)?;
    state.with_engine(|e| e.save_study_with_options(&path, include_raw_2d.unwrap_or(true)))
}

fn clear_study_session_and_snapshots(state: &BondSmithState, engine: &EngineCore) {
    state.snapshots.invalidate_bsds();
    state.snapshots.clear_nmr1();
    state.snapshots.clear_nmr2();
    engine.v05_session().clear_study_session();
    engine.sync_nmr1_snapshot();
}

#[tauri::command(async)]
pub fn document_open(path: String, state: BondSmith<'_>) -> Result<CompoundPropertiesDto, String> {
    let path = state.resolve_document_path(&path)?;
    state.with_engine(|e| {
        if let Some(existing_id) = e.find_open_file_by_path(&path) {
            e.select_study_file(existing_id)?;
            refresh_views(&state, e);
            return Ok(e.properties.clone());
        }
        let props = e.open_in_new_file(|e| e.open_document(&path))?;
        clear_study_session_and_snapshots(&state, e);
        Ok(props)
    })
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

#[tauri::command]
pub fn study_new_empty(state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| {
        let study = e.new_empty_study();
        clear_study_session_and_snapshots(&state, e);
        Ok(study)
    })
}

#[tauri::command(async)]
pub fn study_save_compound(
    path: String,
    compound_id: Option<String>,
    include_raw_2d: Option<bool>,
    state: BondSmith<'_>,
) -> Result<StudySaveReceiptDto, String> {
    let path = resolve_document_save_path(&state, &path)?;
    state.with_engine(|e| {
        e.save_single_compound(
            &path,
            compound_id.as_deref(),
            include_raw_2d.unwrap_or(true),
        )
    })
}

/// Opens a file picked with `plugin:osi-platform|pick_files` as the current study.
#[tauri::command(async)]
pub fn study_open_path(path: String, state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    let path = state.resolve_document_path(&path)?;
    state.with_engine(|e| {
        if let Some(existing_id) = e.find_open_file_by_path(&path) {
            e.select_study_file(existing_id)?;
            refresh_views(&state, e);
            let msg = format!("Switched to {}", e.document_name());
            return Ok(e.study_state(msg));
        }
        let study = e.open_in_new_file(|e| payload::open_study(e, &path))?;
        clear_study_session_and_snapshots(&state, e);
        Ok(study)
    })
}

/// The whole study as `.chemz` bytes. The client's `saveAs` flag has no meaning here: the share
/// sheet always asks for a destination.
#[tauri::command(async)]
pub fn study_export_bytes(
    include_raw_2d: Option<bool>,
    state: BondSmith<'_>,
) -> Result<ExportPayloadBytesDto, String> {
    state.with_engine(|e| payload::study_bytes_with_options(e, include_raw_2d.unwrap_or(true)))
}

#[tauri::command(async)]
pub fn study_open_lab_example(
    example_id: String,
    state: BondSmith<'_>,
) -> Result<LabExampleLoadResultDto, String> {
    state.with_engine(|e| {
        let res = e.open_lab_example(&example_id)?;
        clear_study_session_and_snapshots(&state, e);
        Ok(res)
    })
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
    let path = state.resolve_bruker_experiment_path(&folder_path)?;
    reject_symlinks_in_bruker_experiment_dir(&path)?;
    state.with_engine(|e| {
        e.open_bruker_1d_with_dirty(&path.to_string_lossy(), mark_dirty.unwrap_or(true))
    })
}

/// Returns the lexical suffix of `candidate` relative to `raw_root` or `canonical_root`,
/// refusing any path that climbs above the root or uses non-normal components (`..`, `.`,
/// prefixes, or root overrides).
fn relative_normal_suffix_under(
    candidate: &std::path::Path,
    raw_root: &std::path::Path,
    canonical_root: &std::path::Path,
) -> Option<std::path::PathBuf> {
    let rel = candidate
        .strip_prefix(canonical_root)
        .or_else(|_| candidate.strip_prefix(raw_root))
        .map(std::path::Path::to_path_buf)
        .ok()
        .or_else(|| {
            let resolved_cand = crate::state::resolve_system_symlink(candidate);
            let resolved_root = crate::state::resolve_system_symlink(raw_root);
            resolved_cand
                .strip_prefix(&resolved_root)
                .ok()
                .map(std::path::Path::to_path_buf)
        })?;
    if !rel
        .components()
        .all(|c| matches!(c, std::path::Component::Normal(_)))
    {
        return None;
    }
    Some(rel)
}

/// Rejects symlinks on Bruker 1D experiment data entries (`acqus`, `acqu`, `fid`, `title`,
/// `pdata` and entries inside `pdata/<procno>`) so an in-scope folder cannot smuggle out-of-scope
/// files via file-level symlinks.
fn reject_symlinks_in_bruker_experiment_dir(exp_dir: &std::path::Path) -> Result<(), String> {
    let rd =
        std::fs::read_dir(exp_dir).map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
    for entry in rd {
        let entry = entry.map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
        let entry_path = entry.path();
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        let is_bruker_entry = name_str.eq_ignore_ascii_case("acqus")
            || name_str.eq_ignore_ascii_case("acqu")
            || name_str.eq_ignore_ascii_case("fid")
            || name_str.eq_ignore_ascii_case("title")
            || name_str.eq_ignore_ascii_case("pdata");
        if !is_bruker_entry {
            continue;
        }
        let meta = std::fs::symlink_metadata(&entry_path)
            .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
        if meta.file_type().is_symlink() {
            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
        }
        if name_str.eq_ignore_ascii_case("pdata") && meta.file_type().is_dir() {
            let pdata_rd = std::fs::read_dir(&entry_path)
                .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
            for proc_entry in pdata_rd {
                let proc_entry =
                    proc_entry.map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
                let proc_path = proc_entry.path();
                let proc_meta = std::fs::symlink_metadata(&proc_path)
                    .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
                if proc_meta.file_type().is_symlink() {
                    return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
                }
                if proc_meta.file_type().is_dir() {
                    let sub_rd = std::fs::read_dir(&proc_path)
                        .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
                    for f_entry in sub_rd {
                        let f_entry =
                            f_entry.map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
                        let f_meta = std::fs::symlink_metadata(f_entry.path())
                            .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
                        if f_meta.file_type().is_symlink() {
                            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// Validates a single discovered Bruker experiment path against the authorized import scope,
/// rejecting parent climbs, symlinks (intermediate, leaf, or Bruker data files), out-of-scope
/// canonical targets, vault root targets, hidden `.osi` segments, and NTFS ADS colons.
fn validate_discovered_bruker_exp_path(
    candidate: &std::path::Path,
    raw_scope_root: &std::path::Path,
    canonical_scope_root: &std::path::Path,
    vault_root_if_in_vault: Option<&std::path::Path>,
    canonical_vault_root: &std::path::Path,
) -> Result<std::path::PathBuf, String> {
    if let Some(s) = candidate.to_str()
        && (s.contains('\0') || s.chars().any(char::is_control))
    {
        return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
    }
    crate::state::reject_unsafe_path_prefixes_or_roots(candidate)?;
    crate::state::reject_colon_in_non_prefix_components(candidate)?;

    let rel = relative_normal_suffix_under(candidate, raw_scope_root, canonical_scope_root)
        .ok_or_else(|| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;

    let mut cur = canonical_scope_root.to_path_buf();
    for comp in rel.components() {
        if let std::path::Component::Normal(seg) = comp {
            cur.push(seg);
            let meta = std::fs::symlink_metadata(&cur)
                .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
            if meta.file_type().is_symlink() {
                return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
            }
        }
    }

    let leaf_meta = std::fs::symlink_metadata(&cur)
        .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
    if leaf_meta.file_type().is_symlink() || !leaf_meta.file_type().is_dir() {
        return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
    }

    let canonical_exp = std::fs::canonicalize(&cur)
        .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
    crate::state::reject_colon_in_non_prefix_components(&canonical_exp)?;
    if !canonical_exp.starts_with(canonical_scope_root) {
        return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
    }

    if let Some(vault_root) = vault_root_if_in_vault {
        if !canonical_exp.starts_with(vault_root) || canonical_exp == vault_root {
            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
        }
        crate::state::reject_hidden_osi_under(&canonical_exp, vault_root)?;
    } else if canonical_exp.starts_with(canonical_vault_root) {
        if canonical_exp == canonical_vault_root {
            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
        }
        crate::state::reject_hidden_osi_under(&canonical_exp, canonical_vault_root)?;
    }

    reject_symlinks_in_bruker_experiment_dir(&canonical_exp)?;
    Ok(canonical_exp)
}

/// Validates every discovered experiment path (and `first_path`) in `prepared` before
/// `finish_bruker_import` or `grant_bruker_experiment_path` runs, failing closed on any scope
/// escape, parent climb, or symlink.
pub(crate) fn validate_prepared_bruker_import(
    state: &BondSmithState,
    canonical_input_path: &std::path::Path,
    prepared: &PreparedBrukerImport,
) -> Result<Vec<std::path::PathBuf>, String> {
    if prepared.experiments.is_empty() {
        return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
    }
    let (canonical_vault_root, _) = state.paths.canonical_vault_dirs()?;

    let (raw_scope_root, canonical_scope_root, vault_root_if_in_vault) =
        if let Some(ref tmp) = prepared.temp_dir {
            let tmp_meta = std::fs::symlink_metadata(tmp)
                .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
            if tmp_meta.file_type().is_symlink() || !tmp_meta.file_type().is_dir() {
                return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
            }
            let canonical_tmp = std::fs::canonicalize(tmp)
                .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
            (tmp.as_path(), canonical_tmp, None)
        } else {
            let input_meta = std::fs::symlink_metadata(canonical_input_path)
                .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
            if input_meta.file_type().is_symlink() || !input_meta.file_type().is_dir() {
                return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
            }
            let in_vault = canonical_input_path.starts_with(&canonical_vault_root);
            if in_vault && canonical_input_path == canonical_vault_root {
                return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
            }
            (
                canonical_input_path,
                canonical_input_path.to_path_buf(),
                in_vault.then_some(canonical_vault_root.as_path()),
            )
        };

    validate_discovered_bruker_exp_path(
        &prepared.first_path,
        raw_scope_root,
        &canonical_scope_root,
        vault_root_if_in_vault,
        &canonical_vault_root,
    )?;

    let mut validated_paths = Vec::with_capacity(prepared.experiments.len());
    for exp in &prepared.experiments {
        let canonical_exp = validate_discovered_bruker_exp_path(
            std::path::Path::new(&exp.path),
            raw_scope_root,
            &canonical_scope_root,
            vault_root_if_in_vault,
            &canonical_vault_root,
        )?;
        validated_paths.push(canonical_exp);
    }
    Ok(validated_paths)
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
            | DetectedVendorFormat::CsvTsv
            | DetectedVendorFormat::JeolJdf
            | DetectedVendorFormat::MagritekSpinsolve,
        ) => {
            let spectrum = load_multi_vendor_1d(&path)?;
            state.with_engine(|e| {
                e.install_imported_spectrum_1d(&spectrum, &path, Some(Vec::new()), true)
            })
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
            let canonical_input_path = std::fs::canonicalize(&path)
                .map_err(|e| format!("cannot inspect `{}`: {e}", path.display()))?;
            let (canonical_vault_root, _) = state.paths.canonical_vault_dirs()?;
            let confinement_root = if canonical_input_path.is_dir() {
                canonical_input_path.as_path()
            } else if canonical_input_path.starts_with(&canonical_vault_root) {
                canonical_vault_root.as_path()
            } else {
                canonical_input_path.as_path()
            };
            let prepared = match prepare_bruker_import_confined(
                &canonical_input_path.to_string_lossy(),
                Some(confinement_root),
            ) {
                Ok(p) => p,
                Err(err) => {
                    if !err.contains("PATH_TRAVERSAL") && canonical_input_path.is_dir() {
                        if reject_symlinks_in_bruker_experiment_dir(&canonical_input_path).is_err()
                        {
                            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
                        }
                        if let Ok(rd) = std::fs::read_dir(&canonical_input_path) {
                            for entry in rd.flatten() {
                                let p = entry.path();
                                if let Ok(meta) = std::fs::symlink_metadata(&p)
                                    && (meta.file_type().is_symlink()
                                        || (meta.file_type().is_dir()
                                            && reject_symlinks_in_bruker_experiment_dir(&p)
                                                .is_err()))
                                {
                                    return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
                                }
                            }
                        }
                    }
                    return Err(err);
                }
            };
            let validated_paths =
                match validate_prepared_bruker_import(&state, &canonical_input_path, &prepared) {
                    Ok(paths) => paths,
                    Err(err) => {
                        if let Some(ref tmp) = prepared.temp_dir {
                            let _ = std::fs::remove_dir_all(tmp);
                        }
                        return Err(err);
                    }
                };
            let imported = state.with_engine(|e| e.finish_bruker_import(prepared))?;
            for canonical_exp in &validated_paths {
                state.grant_bruker_experiment_path(canonical_exp)?;
            }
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
/// Reads lock-free from `ViewportSnapshots` when populated so 120 Hz drags never stall on mutexes.
#[tauri::command]
pub fn drag_phase_frame(
    req: SpectraFrameRequest,
    state: BondSmith<'_>,
) -> Result<Response, String> {
    if let Some(bytes) = state.snapshots.render_nmr1_frame(&req) {
        return Ok(Response::new(InvokeResponseBody::Raw(bytes)));
    }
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

/// Leaves the signals of impurities out of the integrated ones of the active spectrum.
#[tauri::command(async)]
pub fn spectra_exclude_impurities(
    signals: Vec<bondsmith_engine::impurity_exclusion::ExcludedSignal>,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.exclude_impurity_signals(signals))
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

#[tauri::command]
pub fn spectra_update_integral_bias(
    id: String,
    bias: f64,
    slope: f64,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.update_integral_bias(&id, bias, slope))
}

#[tauri::command]
pub fn spectra_suggest_signal_peaks(id: String, state: BondSmith<'_>) -> Result<Vec<f64>, String> {
    state.with_engine(|e| Ok(e.suggest_signal_peaks(&id)))
}

#[tauri::command]
pub fn spectra_signals_from_fit(
    ppm_high: f64,
    ppm_low: f64,
    lines: Vec<[f64; 3]>,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.signals_from_fit(ppm_high, ppm_low, &lines))
}

#[tauri::command]
pub fn spectra_toggle_signal_peak(
    id: String,
    ppm: f64,
    reach: f64,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.toggle_signal_peak(&id, ppm, reach))
}

#[tauri::command]
pub fn spectra_classify_multiplet_from_peaks(
    multiplet_id: String,
    peak_ppms: Vec<f64>,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.classify_multiplet_from_peaks(&multiplet_id, &peak_ppms))
}

#[tauri::command]
pub fn spectra_get_study_1d_traces(
    max_points: Option<usize>,
    spectrum_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<Vec<Study1DTraceDto>, String> {
    state.with_engine(|e| {
        Ok(e.get_study_1d_traces_filtered(max_points.unwrap_or(2048), spectrum_id.as_deref()))
    })
}

#[tauri::command]
pub fn spectra_copy_to_compound(
    spectrum_id: String,
    target_compound_id: String,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.copy_spectrum_to_compound(&spectrum_id, &target_compound_id))
}

#[tauri::command]
pub fn spectra_pick_peaks_in_region(
    ppm_high: f64,
    ppm_low: f64,
    y_threshold: f64,
    marked: Option<Vec<f64>>,
    state: BondSmith<'_>,
) -> Result<Vec<ManualPeakDto>, String> {
    state.with_engine(|e| e.pick_peaks_in_region(ppm_high, ppm_low, y_threshold, &marked.unwrap_or_default()))
}

/// Drops what the views cached for the study shown before.
fn refresh_views(state: &BondSmith<'_>, engine: &EngineCore) {
    state.snapshots.invalidate_bsds();
    state.snapshots.clear_nmr1();
    state.snapshots.clear_nmr2();
    engine.sync_nmr1_snapshot();
}

#[tauri::command(async)]
pub fn study_export_compound_bytes(
    compound_id: Option<String>,
    file_name: String,
    include_raw_2d: Option<bool>,
    state: BondSmith<'_>,
) -> Result<ExportPayloadBytesDto, String> {
    state.with_engine(|e| {
        payload::compound_bytes(e, compound_id.as_deref(), &file_name, include_raw_2d.unwrap_or(true))
    })
}

#[tauri::command]
pub fn study_files_reorder(order: Vec<u32>, state: BondSmith<'_>) -> Result<Vec<StudyFileDto>, String> {
    state.with_engine(|e| e.reorder_study_files(&order))
}

#[tauri::command]
pub fn study_files(
    state: BondSmith<'_>,
) -> Result<Vec<StudyFileDto>, String> {
    state.with_engine(|e| Ok(e.study_files()))
}

#[tauri::command]
pub fn study_file_new(state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| {
        e.new_study_file();
        refresh_views(&state, e);
        Ok(e.study_state("New study file"))
    })
}

#[tauri::command]
pub fn study_file_select(
    id: u32,
    compound_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| {
        e.select_study_file(id)?;
        if let Some(compound_id) = compound_id {
            e.select_compound(&compound_id)?;
        }
        refresh_views(&state, e);
        Ok(e.study_state(""))
    })
}

#[tauri::command]
pub fn study_file_close(id: u32, state: BondSmith<'_>) -> Result<StudyStateDto, String> {
    state.with_engine(|e| {
        e.close_study_file(id)?;
        refresh_views(&state, e);
        Ok(e.study_state("Closed study file"))
    })
}

#[tauri::command]
pub fn spectra_set_open_options(
    options: SpectrumOpenOptions,
    state: BondSmith<'_>,
) -> Result<(), String> {
    state.with_engine(|e| {
        e.open_options = options;
        Ok(())
    })
}

#[tauri::command(async)]
pub fn nmr_update_processing_params(
    req: UpdateRecipeRequest,
    state: BondSmith<'_>,
) -> Result<SpectraLoadedDto, String> {
    state.with_engine(|e| e.reprocess_bruker_recipe(req))
}

#[tauri::command]
pub fn nmr_edit_multiplet(
    req: EditMultipletSpec,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.edit_multiplet_full(&req))
}

#[tauri::command]
pub fn nmr_merge_multiplets(
    ids: Vec<String>,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.merge_multiplets(&ids))
}

#[tauri::command]
pub fn nmr_delete_multiplets(
    ids: Vec<String>,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| Ok(e.delete_multiplets(&ids)))
}

#[tauri::command]
pub fn nmr_delete_multiplet_line(
    id: String,
    ppm: f64,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.delete_multiplet_line(&id, ppm))
}

#[tauri::command]
pub fn nmr_delete_peaks_in_region(
    hi: f64,
    lo: f64,
    single_lines: bool,
    state: BondSmith<'_>,
) -> Result<(usize, Vec<ManualPeakDto>), String> {
    state.with_engine(|e| {
        let count = e.delete_peaks_in_region(hi, lo, single_lines)?;
        Ok((count, e.list_manual_peaks()))
    })
}

#[tauri::command]
pub fn nmr_split_multiplet(
    id: String,
    split_ppm: f64,
    state: BondSmith<'_>,
) -> Result<Vec<MultipletDto>, String> {
    state.with_engine(|e| e.split_multiplet(&id, split_ppm))
}

#[tauri::command]
pub fn list_compound_spectra(
    compound_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<Vec<CompoundSpectrumSummaryDto>, String> {
    state.with_engine(|e| e.list_compound_spectra(compound_id.as_deref()))
}

#[tauri::command]
pub fn reorder_compounds(
    order: Vec<String>,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.reorder_compounds(&order))
}

#[tauri::command]
pub fn spectra_move(
    spectrum_id: String,
    source_compound_id: String,
    target_compound_id: String,
    before_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<Value, String> {
    state.with_engine(|e| {
        let moved_id = e.move_spectrum(
            &spectrum_id,
            &source_compound_id,
            &target_compound_id,
            before_id.as_deref(),
        )?;
        let study = serde_json::to_value(e.study_state("Moved spectrum")).map_err(|err| err.to_string())?;
        Ok(serde_json::json!({ "spectrum_id": moved_id, "study": study }))
    })
}

#[tauri::command]
pub fn spectra_remove(
    spectrum_id: String,
    compound_id: String,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| {
        e.remove_spectrum(&spectrum_id, &compound_id)?;
        Ok(e.study_state("Removed spectrum"))
    })
}

#[tauri::command]
pub fn spectra_move_between_files(
    spectrum_id: String,
    source_file_id: u32,
    source_compound_id: String,
    target_file_id: u32,
    target_compound_id: String,
    before_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<Value, String> {
    state.with_engine(|e| {
        let moved_id = e.move_spectrum_between_files(
            &spectrum_id,
            (source_file_id, &source_compound_id),
            (target_file_id, &target_compound_id),
            before_id.as_deref(),
        )?;
        let study = serde_json::to_value(e.study_state("Moved spectrum")).map_err(|err| err.to_string())?;
        Ok(serde_json::json!({ "spectrum_id": moved_id, "study": study }))
    })
}

#[tauri::command(async)]
pub fn select_compound_spectrum(
    spectrum_id: String,
    state: BondSmith<'_>,
) -> Result<SelectCompoundSpectrumResultDto, String> {
    state.with_engine(|e| e.select_compound_spectrum(&spectrum_id))
}

#[tauri::command]
pub fn nmr_add_manual_peak(
    ppm: f64,
    state: BondSmith<'_>,
) -> Result<Vec<ManualPeakDto>, String> {
    state.with_engine(|e| e.add_manual_peak(ppm))
}

#[tauri::command]
pub fn nmr_delete_manual_peak(
    peak_id: String,
    state: BondSmith<'_>,
) -> Result<Vec<ManualPeakDto>, String> {
    state.with_engine(|e| e.delete_manual_peak(&peak_id))
}

#[tauri::command(async)]
pub fn spectra_set_linear_prediction(
    mode: String,
    order: usize,
    forward_points: usize,
    backward_points: usize,
    state: BondSmith<'_>,
) -> Result<SpectraLoadedDto, String> {
    state.with_engine(|e| {
        e.set_linear_prediction(&mode, order, forward_points, backward_points)
    })
}

#[tauri::command(async)]
pub fn spectra_scan_nmr_path(
    path: String,
    state: BondSmith<'_>,
) -> Result<Vec<DiscoveredNmrExperimentDto>, String> {
    let resolved = state.resolve_document_path(&path)?;
    EngineCore::scan_nmr_path(&resolved.to_string_lossy())
}

#[tauri::command(async)]
pub fn spectra_open_detected_nmr(
    path: String,
    selected_ids: Option<Vec<String>>,
    skip_auto_pick_2d: Option<bool>,
    state: BondSmith<'_>,
) -> Result<OpenDetectedNmrResultDto, String> {
    let resolved = state.resolve_document_path(&path)?;
    let path_str = resolved.to_string_lossy().into_owned();
    state.with_engine(|e| {
        e.open_detected_nmr(
            &path_str,
            selected_ids.as_deref(),
            skip_auto_pick_2d.unwrap_or(false),
        )
    })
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
    let required_ext = match format.trim().to_ascii_lowercase().as_str() {
        "svg" => "svg",
        "pdf" => "pdf",
        _ => {
            return Err(format!(
                "unsupported spectrum figure format `{format}` (expected \"svg\" or \"pdf\")"
            ));
        }
    };
    let path = required_export_path(path, &state, required_ext)?;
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

// =============================================================================
// v0.5 Pure-Compute Publishing, Biopolymers & 1D NMR Analysis
// =============================================================================

/// Resolves an optional vault export path via OSI Vault confinement and enforces a strict
/// case-insensitive file extension allowlist so unrelated vault files (such as `.chemz` studies)
/// can never be overwritten.
pub(crate) fn resolve_vault_export_path(
    state: &BondSmithState,
    raw: &str,
    required_ext: &str,
) -> Result<std::path::PathBuf, String> {
    let resolved = state.resolve_document_path(raw)?;
    crate::state::reject_colon_in_non_prefix_components(&resolved)?;
    let ext = resolved
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    if ext.as_deref() != Some(required_ext) {
        return Err(format!(
            "unsupported export extension for `{}` (expected `.{required_ext}`)",
            resolved.display()
        ));
    }
    if std::fs::symlink_metadata(&resolved)
        .ok()
        .is_some_and(|m| m.file_type().is_dir())
    {
        return Err(format!(
            "export destination `{}` is a directory",
            resolved.display()
        ));
    }
    Ok(resolved)
}

/// Writes an export payload atomically (`create_new(true)` sibling staging file + `sync_all` +
/// symlink checks + atomic `rename`).
pub(crate) fn write_vault_export_atomic(
    dest: &std::path::Path,
    bytes: &[u8],
    label: &str,
) -> Result<(), String> {
    crate::v04_dto::symlink_safe_atomic_write(dest, bytes)
        .map_err(|e| format!("cannot atomically write {label}: {e}"))
}

/// Exports the active scene as editable LaTeX `chemfig` or standalone TikZ source.
#[tauri::command(async)]
pub fn chem_export_chemfig(
    req: Option<ExportChemfigRequest>,
    state: BondSmith<'_>,
) -> Result<ExportChemfigResult, String> {
    let req = req.unwrap_or_default();
    state.with_engine(|e| v05_pure::run_export_chemfig(e, &req))
}

/// Exports a FAIR-compliant NMReData v2.0 `.sdf` record in memory, optionally writing to a
/// `.sdf` path confined strictly to the OSI Vault or an explicit host picker grant.
#[tauri::command(async)]
pub fn chem_export_nmredata(
    req: Option<ExportNmreDataRequest>,
    state: BondSmith<'_>,
) -> Result<ExportNmreDataResult, String> {
    let req = req.unwrap_or_default();
    let dest = match req.path.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(raw) => Some(resolve_vault_export_path(&state, raw, "sdf")?),
        None => None,
    };
    let mut out = state.with_engine(|e| v05_pure::run_export_nmredata(e, &req))?;
    if let Some(resolved) = dest {
        write_vault_export_atomic(&resolved, out.sdf_text.as_bytes(), "NMReData SDF")?;
        out.path = Some(resolved.to_string_lossy().into_owned());
    }
    Ok(out)
}

/// Compiles a Supporting Information `.docx` (OOXML) experimental section in memory, returning
/// base64 bytes for the share sheet and optionally writing to an OSI-Vault-confined `.docx` path.
#[tauri::command(async)]
pub fn chem_export_si_docx(
    req: ExportSiDocxRequest,
    state: BondSmith<'_>,
) -> Result<ExportSiDocxResult, String> {
    let dest = match req
        .output_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(raw) => Some(resolve_vault_export_path(&state, raw, "docx")?),
        None => None,
    };
    let (mut out, bytes) = state.with_engine(|e| v05_pure::run_export_si_docx(e, &req))?;
    if let Some(resolved) = dest {
        write_vault_export_atomic(&resolved, &bytes, "SI DOCX")?;
        out.output_path = resolved.to_string_lossy().into_owned();
    }
    Ok(out)
}

/// Builds a peptide, DNA, RNA, or modified oligonucleotide from 1-letter, 3-letter, or HELM 1.0
/// notation and optionally inserts the atomic scene into the active canvas.
#[tauri::command(async)]
pub fn chem_build_helm_biopolymer(
    req: BuildHelmBiopolymerRequest,
    state: BondSmith<'_>,
) -> Result<BuildHelmBiopolymerResult, String> {
    state.with_engine(|e| v05_pure::run_build_helm_biopolymer(e, &req))
}

/// Detects Fulmer (2010) residual solvent / laboratory trace impurities in the active 1D NMR
/// spectrum or an explicit peak list.
#[tauri::command(async)]
pub fn nmr_detect_impurities(
    req: Option<DetectNmrImpuritiesRequest>,
    state: BondSmith<'_>,
) -> Result<DetectNmrImpuritiesResult, String> {
    let req = req.unwrap_or_default();
    state.with_engine(|e| v05_pure::run_detect_impurities(e, &req))
}

/// Deconvolves overlapping 1D NMR resonances in a chemical-shift region into Lorentzian,
/// Gaussian, or pseudo-Voigt line-shape components.
#[tauri::command(async)]
pub fn nmr_deconvolve_region(
    req: DeconvolveNmrRegionRequest,
    state: BondSmith<'_>,
) -> Result<DeconvolveNmrRegionResult, String> {
    state.with_engine(|e| v05_pure::run_deconvolve_region(e, &req))
}

// =============================================================================
// v1.2 Organic Drawing, Group/Ungroup, 2D NMR2, .mzML, CLI, Audit & Sync Commands
// =============================================================================

#[tauri::command]
pub fn draw_flip_chair(
    atom_id: Option<String>,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.apply_edit(&DrawOp::FlipChair { atom_id }))
}

#[tauri::command]
pub fn draw_auto_abbreviate(state: BondSmith<'_>) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.apply_edit(&DrawOp::AutoAbbreviate))
}

#[tauri::command]
pub fn draw_diff_reaction_step(
    reactant_atom_ids: Option<Vec<String>>,
    product_atom_ids: Option<Vec<String>>,
    state: BondSmith<'_>,
) -> Result<ReactionDiffReport, String> {
    state.with_engine(|e| {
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
        Ok(report)
    })
}

#[tauri::command]
pub fn scheme_group(
    selection: SchemeSelection,
    name: Option<String>,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    state.with_engine(|e| e.apply_edit(&DrawOp::GroupSelection { selection, name }))
}

#[tauri::command]
pub fn scheme_ungroup(
    group_id: Option<String>,
    selection: Option<SchemeSelection>,
    state: BondSmith<'_>,
) -> Result<EditReceipt, String> {
    state.with_engine(|e| {
        e.apply_edit(&DrawOp::UngroupSelection {
            group_id,
            selection,
        })
    })
}

#[tauri::command]
pub fn study_run_pre_submission_audit(
    req: Option<PreSubmissionAuditRequestDto>,
    state: BondSmith<'_>,
) -> Result<PreSubmissionAuditReportDto, String> {
    state.with_engine(|e| run_pre_submission_audit_impl(e, req.as_ref()))
}

#[tauri::command]
pub fn study_renumber_compounds_atomic(
    updates: Vec<CompoundRenumberUpdateDto>,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| renumber_compounds_atomic_impl(e, &updates))
}

#[tauri::command]
pub fn study_set_characterization(
    compound_id: Option<String>,
    record: chem_model::study::CharacterizationRecord,
    state: BondSmith<'_>,
) -> Result<StudyStateDto, String> {
    state.with_engine(|e| e.set_compound_characterization(compound_id.as_deref(), record))
}

#[tauri::command]
pub fn spectra_set_view_state(
    spectrum_id: Option<String>,
    view: chem_model::study::SpectrumViewState,
    state: BondSmith<'_>,
) -> Result<ActionReceipt, String> {
    state.with_engine(|e| e.set_spectrum_view_state(spectrum_id.as_deref(), view))
}

#[tauri::command(async)]
pub fn nmr_exec_cli(
    command_line: String,
    ctx: Option<SpectroscopyCliContextDto>,
    state: BondSmith<'_>,
) -> Result<SpectroscopyCliResultDto, String> {
    state.with_engine(|e| exec_spectroscopy_cli(e, &command_line, ctx.as_ref()))
}

fn reject_symlinks_recursive(dir: &std::path::Path, max_depth: usize) -> Result<(), String> {
    if max_depth == 0 {
        return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
    }
    let rd = std::fs::read_dir(dir).map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
    for entry in rd {
        let entry = entry.map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
        let path = entry.path();
        let meta = std::fs::symlink_metadata(&path)
            .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
        if meta.file_type().is_symlink() {
            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
        }
        if meta.file_type().is_dir() {
            reject_symlinks_recursive(&path, max_depth - 1)?;
        }
    }
    Ok(())
}

/// Rejects symlinks on 2D NMR experiment entries (`acqus`, `acqu2s`, `acqu`, `acqu2`, `ser`,
/// `fid`, `procpar`, `title`, `nuslist`, and recursively everything under `pdata/**`) so an
/// in-scope 2D folder cannot smuggle out-of-scope files via file-level or subdirectory symlinks.
fn reject_symlinks_in_2d_experiment_dir(exp_dir: &std::path::Path) -> Result<(), String> {
    let rd =
        std::fs::read_dir(exp_dir).map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
    for entry in rd {
        let entry = entry.map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
        let entry_path = entry.path();
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        let is_2d_entry = name_str.eq_ignore_ascii_case("acqus")
            || name_str.eq_ignore_ascii_case("acqu2s")
            || name_str.eq_ignore_ascii_case("acqu")
            || name_str.eq_ignore_ascii_case("acqu2")
            || name_str.eq_ignore_ascii_case("ser")
            || name_str.eq_ignore_ascii_case("fid")
            || name_str.eq_ignore_ascii_case("procpar")
            || name_str.eq_ignore_ascii_case("title")
            || name_str.eq_ignore_ascii_case("nuslist")
            || name_str.eq_ignore_ascii_case("pdata");
        if !is_2d_entry {
            continue;
        }
        let meta = std::fs::symlink_metadata(&entry_path)
            .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
        if meta.file_type().is_symlink() {
            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
        }
        if name_str.eq_ignore_ascii_case("pdata") && meta.file_type().is_dir() {
            reject_symlinks_recursive(&entry_path, 8)?;
        }
    }
    Ok(())
}

fn has_file_case_insensitive(dir: &std::path::Path, target: &str) -> bool {
    std::fs::read_dir(dir).ok().is_some_and(|rd| {
        rd.flatten()
            .any(|e| e.file_name().to_string_lossy().eq_ignore_ascii_case(target))
    })
}

fn is_varian_2d_dir(dir: &std::path::Path) -> bool {
    dir.is_dir() && has_file_case_insensitive(dir, "procpar") && has_file_case_insensitive(dir, "fid")
}

/// Mirrors `bondsmith_engine::v05_engine`'s Bruker/Varian 2D directory discovery (`0..=3` parent
/// climb) so the plugin can reject any climb above `resolved` or outside the authorized scope.
fn discover_2d_dir_root(path: &std::path::Path) -> Option<std::path::PathBuf> {
    let start = if path.is_dir() {
        Some(path)
    } else {
        path.parent()
    };
    let mut cur = start;
    for _ in 0..=3 {
        let p = cur?;
        if p.is_dir() && spectra_io::bruker2d::is_2d_experiment_dir(p) {
            return Some(p.to_path_buf());
        }
        cur = p.parent();
    }
    let dir = if path.is_dir() { path } else { path.parent()? };
    if is_varian_2d_dir(dir) {
        return Some(dir.to_path_buf());
    }
    None
}

/// Validates and confines a 2D NMR input path (`nmr_load_2d_spectrum`) before handing it to
/// `nmr_load_2d_spectrum_impl`: disallows parent-directory climbing beyond `resolved` (blocking
/// single-file climb escapes and unauthorized ancestor reads) and recursively rejects symlinks on
/// `acqus`, `acqu2s`, `acqu`, `acqu2`, `ser`, `fid`, `procpar`, `title`, and `pdata/**`.
pub(crate) fn validate_2d_spectrum_input_path(
    state: &BondSmithState,
    raw: &str,
) -> Result<std::path::PathBuf, String> {
    let resolved = state.resolve_document_path(raw)?;
    let meta = std::fs::symlink_metadata(&resolved)
        .map_err(|e| format!("cannot inspect `{}`: {e}", resolved.display()))?;
    if meta.file_type().is_symlink() {
        return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
    }
    let (canonical_vault_root, _) = state.paths.canonical_vault_dirs()?;
    if let Some(discovered_root) = discover_2d_dir_root(&resolved) {
        let canonical_discovered = std::fs::canonicalize(&discovered_root)
            .map_err(|_| crate::state::PATH_TRAVERSAL_ERR.to_owned())?;
        if !meta.file_type().is_dir() || !canonical_discovered.starts_with(&resolved) {
            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
        }
        if canonical_discovered.starts_with(&canonical_vault_root) {
            if canonical_discovered == canonical_vault_root {
                return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
            }
            crate::state::reject_hidden_osi_under(&canonical_discovered, &canonical_vault_root)?;
        } else if canonical_discovered != resolved {
            return Err(crate::state::PATH_TRAVERSAL_ERR.to_owned());
        }
        reject_symlinks_in_2d_experiment_dir(&canonical_discovered)?;
    } else if meta.file_type().is_dir() {
        reject_symlinks_in_2d_experiment_dir(&resolved)?;
    }
    Ok(resolved)
}

#[tauri::command(async)]
pub fn nmr_load_2d_spectrum(
    path: String,
    skip_auto_pick: Option<bool>,
    state: BondSmith<'_>,
) -> Result<Spectrum2DSummaryDto, String> {
    let resolved = validate_2d_spectrum_input_path(&state, &path)?;
    let v05 = state.with_engine(|e| {
        e.keep_2d_state();
        Ok(e.v05_session())
    })?;
    let summary = nmr_load_2d_spectrum_with_options_impl(
        &resolved.to_string_lossy(),
        skip_auto_pick.unwrap_or(false),
        &v05,
    )?;
    let _ = state.with_engine(|e| {
        attach_2d_summary_to_engine(e, &summary);
        Ok(())
    });
    Ok(summary)
}

#[tauri::command(async)]
pub fn nmr_process_2d_spectrum(
    recipe: Process2DSpectrumRequestDto,
    state: BondSmith<'_>,
) -> Result<Spectrum2DSummaryDto, String> {
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    nmr_process_2d_spectrum_impl(&recipe, &v05)
}

#[tauri::command(async)]
pub fn nmr_set_2d_linear_prediction(
    enabled: bool,
    order: usize,
    points: usize,
    state: BondSmith<'_>,
) -> Result<Spectrum2DSummaryDto, String> {
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    nmr_set_2d_linear_prediction_impl(enabled, order, points, &v05)
}

#[tauri::command]
pub fn nmr_render_2d_frame_nmr2(
    req: Render2DFrameRequestDto,
    state: BondSmith<'_>,
) -> Result<Nmr2FrameResponseDto, String> {
    if let Some(res) = state.snapshots.render_nmr2_frame(&req) {
        return res;
    }
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    nmr_render_2d_frame_nmr2_impl(&req, &v05)
}

#[tauri::command(async)]
pub fn nmr_pick_2d_peaks(
    req: Pick2DPeaksRequestDto,
    state: BondSmith<'_>,
) -> Result<Pick2DPeaksResultDto, String> {
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    nmr_pick_2d_peaks_impl(&req, &v05)
}

/// Top of the peak nearest to a place of the open 2D spectrum.
#[tauri::command]
pub fn nmr_2d_peak_at(
    f2_ppm: f64,
    f1_ppm: f64,
    f2_reach: f64,
    f1_reach: f64,
    state: BondSmith<'_>,
) -> Result<(f64, f64, f64), String> {
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    bondsmith_engine::v05_engine::nmr_2d_peak_at_impl(f2_ppm, f1_ppm, f2_reach, f1_reach, &v05)
}

/// Peaks of the open 2D spectrum as they were left by hand; they are saved with the study.
#[tauri::command]
pub fn nmr_set_2d_markers(
    dataset_id: String,
    markers: Vec<bondsmith_engine::v05_dto::CrossPeak2DDto>,
    state: BondSmith<'_>,
) -> Result<(), String> {
    state.with_engine(|e| e.set_2d_markers(&dataset_id, markers))
}

#[tauri::command]
pub fn nmr_clear_2d_peaks(state: BondSmith<'_>) -> Result<Spectrum2DSummaryDto, String> {
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    nmr_clear_2d_peaks_impl(&v05)
}

#[tauri::command(async)]
pub fn nmr_auto_assign_2d(
    req: AutoAssign2DRequestDto,
    state: BondSmith<'_>,
) -> Result<JointAssignmentReportDto, String> {
    state.with_engine(|e| {
        let v05 = e.v05_session();
        nmr_auto_assign_2d_impl(e, &v05, &req)
    })
}

#[tauri::command(async)]
pub fn nmr_export_2d_figure(
    mut req: Export2DFigureRequestDto,
    state: BondSmith<'_>,
) -> Result<Export2DFigureResultDto, String> {
    req.path = None;
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    nmr_export_2d_figure_impl(&req, &v05)
}

#[tauri::command(async)]
pub fn nmr_compute_qnmr(
    mut req: QnmrRequestDto,
    state: BondSmith<'_>,
) -> Result<nmr_dsp::qnmr::QnmrResult, String> {
    if (req.d1_s.is_none() || req.aq_s.is_none())
        && let Ok(Some((d1_s, aq_s))) = state.with_engine(|e| {
            Ok(e.bruker
                .as_ref()
                .map(|b| (b.exp.acq_params.d1_s, b.exp.acq_params.aq_s)))
        })
    {
        if req.d1_s.is_none() {
            req.d1_s = d1_s;
        }
        if req.aq_s.is_none() {
            req.aq_s = aq_s;
        }
    }
    nmr_compute_qnmr_impl(&req)
}

#[tauri::command(async)]
pub fn nmr_fit_pseudo2d(req: Pseudo2DRequestDto) -> Result<Pseudo2DResultDto, String> {
    nmr_fit_pseudo2d_impl(&req)
}

#[tauri::command(async)]
pub fn ms_load_mzml(path: String, state: BondSmith<'_>) -> Result<MzmlSummaryDto, String> {
    let resolved = state.resolve_document_path(&path)?;
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    let summary = ms_load_mzml_impl(&resolved.to_string_lossy(), &v05)?;
    let _ = state.with_engine(|e| {
        attach_mzml_summary_to_engine(e, &summary);
        Ok(())
    });
    Ok(summary)
}

#[tauri::command(async)]
pub fn ms_extract_eic(
    req: ExtractEicRequestDto,
    state: BondSmith<'_>,
) -> Result<ExtractEicResultDto, String> {
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    ms_extract_eic_impl(&req, &v05)
}

#[tauri::command(async)]
pub fn ms_match_hrms_envelope(
    req: MatchHrmsRequestDto,
    state: BondSmith<'_>,
) -> Result<HrmsMatchReportDto, String> {
    let (canvas_fallback, v05) = state.with_engine(|e| {
        let fb = if req.theoretical_peaks.as_ref().is_none_or(Vec::is_empty)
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
        Ok((fb, e.v05_session()))
    })?;
    ms_match_hrms_envelope_impl(&req, canvas_fallback.as_ref(), &v05)
}

#[tauri::command(async)]
pub fn chem_measure_3d_geometry(
    req: Measure3DGeometryRequestDto,
    state: BondSmith<'_>,
) -> Result<Geometry3DMeasurementDto, String> {
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    chem_measure_3d_geometry_impl(&req, &v05)
}

#[tauri::command(async)]
pub fn chem_check_mechanism_step(
    req: MechanismCheckRequestDto,
    state: BondSmith<'_>,
) -> Result<MechanismStepResultDto, String> {
    state.with_engine(|e| chem_check_mechanism_step_impl(e, &req))
}

#[tauri::command(async)]
pub fn chem_render_tlc_svg(plate: TlcPlateInputDto) -> Result<RenderTlcSvgResultDto, String> {
    chem_render_tlc_svg_impl(&plate)
}

#[tauri::command(async)]
pub fn chem_compile_si_pdf(
    mut req: CompileSiPdfRequestDto,
    state: BondSmith<'_>,
) -> Result<CompileSiPdfResultDto, String> {
    let dest = match req
        .output_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(raw) => Some(resolve_vault_export_path(&state, raw, "pdf")?),
        None => None,
    };
    req.output_path = dest.as_ref().map(|p| p.to_string_lossy().into_owned());
    let (snap, v05) = state.with_engine(|e| Ok((StudyExportSnapshot::capture(e), e.v05_session())))?;
    chem_compile_si_pdf_impl(&req, Some(&snap), Some(&v05))
}

#[tauri::command(async)]
pub fn chem_patch_docx_in_place(
    mut req: PatchDocxInPlaceRequestDto,
    state: BondSmith<'_>,
) -> Result<PatchDocxInPlaceResultDto, String> {
    if let Some(ref existing) = req.existing_docx_path
        && !existing.trim().is_empty()
    {
        let resolved = state.resolve_document_path(existing)?;
        req.existing_docx_path = Some(resolved.to_string_lossy().into_owned());
    }
    if let Some(ref out_p) = req.output_path
        && !out_p.trim().is_empty()
    {
        let resolved = resolve_vault_export_path(&state, out_p, "docx")?;
        req.output_path = Some(resolved.to_string_lossy().into_owned());
    }
    state.with_engine(|e| patch_docx_in_place_impl(e, &req))
}

#[tauri::command(async)]
pub fn chem_export_overleaf_compounds_sty(
    mut req: ExportOverleafStyRequestDto,
    state: BondSmith<'_>,
) -> Result<ExportOverleafStyResultDto, String> {
    if let Some(ref out_p) = req.output_path
        && !out_p.trim().is_empty()
    {
        let resolved = resolve_vault_export_path(&state, out_p, "sty")?;
        req.output_path = Some(resolved.to_string_lossy().into_owned());
    }
    state.with_engine(|e| export_overleaf_compounds_sty_impl(e, &req))
}

// =============================================================================
// v1.3 Open Chemistry Lookup, Verified ORD Deposit, Certified Chiral & 3D PDA
// =============================================================================

#[tauri::command]
pub async fn lookup_get_status() -> Result<crate::v13_ops::LookupStatusDto, String> {
    tauri::async_runtime::spawn_blocking(crate::v13_ops::lookup_get_status_impl)
        .await
        .map_err(|e| format!("lookup task failed: {e}"))?
}

#[tauri::command]
pub async fn lookup_blur_reaction_preview(
    req: crate::v13_ops::BlurReactionPreviewRequest,
) -> Result<crate::v13_ops::BlurredReactionPreview, String> {
    tauri::async_runtime::spawn_blocking(move || {
        crate::v13_ops::lookup_blur_reaction_preview_impl(&req)
    })
    .await
    .map_err(|e| format!("lookup task failed: {e}"))?
}

#[tauri::command]
pub async fn lookup_reaction_precedents(
    req: crate::v13_ops::ReactionLookupRequest,
) -> Result<crate::v13_ops::ReactionLookupResponse, String> {
    tauri::async_runtime::spawn_blocking(move || {
        crate::v13_ops::lookup_reaction_precedents_impl(&req)
    })
    .await
    .map_err(|e| format!("lookup task failed: {e}"))?
}

#[tauri::command]
pub async fn lookup_compound_novelty(
    req: crate::v13_ops::CompoundLookupRequest,
) -> Result<crate::v13_ops::CompoundLookupResponse, String> {
    tauri::async_runtime::spawn_blocking(move || {
        crate::v13_ops::lookup_compound_novelty_impl(&req)
    })
    .await
    .map_err(|e| format!("lookup task failed: {e}"))?
}

#[tauri::command]
pub async fn lookup_reference_nmr(
    req: crate::v13_ops::NmrRefLookupRequest,
) -> Result<crate::v13_ops::NmrRefLookupResponse, String> {
    tauri::async_runtime::spawn_blocking(move || crate::v13_ops::lookup_reference_nmr_impl(&req))
        .await
        .map_err(|e| format!("lookup task failed: {e}"))?
}

#[tauri::command]
pub async fn lookup_export_verified_ord(
    req: crate::v13_ops::OrdDepositRequestDto,
) -> Result<crate::v13_ops::OrdDepositBundle, String> {
    tauri::async_runtime::spawn_blocking(move || {
        crate::v13_ops::lookup_export_verified_ord_impl(&req)
    })
    .await
    .map_err(|e| format!("lookup task failed: {e}"))?
}

#[tauri::command(async)]
pub fn ms_analyze_chiral_certified(
    mut req: crate::v13_ops::ChiralCertifiedRequest,
    state: BondSmith<'_>,
) -> Result<crate::v13_ops::CertifiedChiralEeReportDto, String> {
    if let Some(ref p) = req.sample_mzml_path
        && !p.trim().is_empty()
    {
        let resolved = state.resolve_document_path(p)?;
        req.sample_mzml_path = Some(resolved.to_string_lossy().into_owned());
    }
    if let Some(ref p) = req.racemate_mzml_path
        && !p.trim().is_empty()
    {
        let resolved = state.resolve_document_path(p)?;
        req.racemate_mzml_path = Some(resolved.to_string_lossy().into_owned());
    }
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    crate::v13_ops::ms_analyze_chiral_certified_impl(&req, Some(&v05))
}

#[tauri::command(async)]
pub fn ms_analyze_pda_homogeneity(
    mut req: crate::v13_ops::PdaHomogeneityRequest,
    state: BondSmith<'_>,
) -> Result<crate::v13_ops::PdaHomogeneityReport, String> {
    if let Some(ref p) = req.mzml_path
        && !p.trim().is_empty()
    {
        let resolved = state.resolve_document_path(p)?;
        req.mzml_path = Some(resolved.to_string_lossy().into_owned());
    }
    let v05 = state.with_engine(|e| Ok(e.v05_session()))?;
    crate::v13_ops::ms_analyze_pda_homogeneity_impl(&req, Some(&v05))
}

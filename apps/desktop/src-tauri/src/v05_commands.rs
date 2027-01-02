//! Thin Tauri v2 IPC command handlers for BondSmith v0.5->v1.2 delegating directly to
//! [`bondsmith_engine::v05_engine`], sharing the unified [`V05SessionState`] and lock-free
//! [`bondsmith_engine::ViewportSnapshots`] with [`crate::commands::DesktopState`].

use std::sync::mpsc;

use bondsmith_ai::case_referee::CaseRefereeRequest;
use nmr_dsp::qnmr::QnmrResult;
use tauri::{AppHandle, State};

pub use bondsmith_engine::v05_engine::*;

use crate::commands::DesktopState;
use crate::v05_dto::{
    AutoAssign2DRequestDto, BatchNmrRequestDto, BatchNmrSummaryDto, BiopolymerBuildDto,
    BuildHelmRequestDto, CaseRefereeReportWireDto, ChemfigExportRequestDto,
    CompileSiPdfRequestDto, CompileSiPdfResultDto, ConformerEnsembleDto, DeconvRegionRequestDto,
    DeconvResultDto, DetectImpuritiesRequestDto, DetectImpuritiesResultDto,
    EtkdgEnsembleRequestDto, Export2DFigureRequestDto, Export2DFigureResultDto,
    ExportChemfigResultDto, ExportNmreDataResultDto, ExportSiDocxRequestDto, ExportSiDocxResultDto,
    ExtractEicRequestDto, ExtractEicResultDto, Geometry3DMeasurementDto, HrmsMatchReportDto,
    JointAssignmentReportDto, MatchHrmsRequestDto, Measure3DGeometryRequestDto,
    MechanismCheckRequestDto, MechanismStepResultDto, MzmlSummaryDto, Nmr2FrameResponseDto,
    NmreDataExportRequestDto, NmreDataImportSummaryDto, Pick2DPeaksRequestDto,
    Pick2DPeaksResultDto, Process2DSpectrumRequestDto, Pseudo2DRequestDto, Pseudo2DResultDto,
    QnmrRequestDto, Render2DFrameRequestDto, RenderTlcSvgResultDto, Spectrum2DSummaryDto,
    TlcPlateInputDto,
};

// =============================================================================
// 1. 2D NMR Commands (7)
// =============================================================================

#[tauri::command(async)]
pub fn nmr_load_2d_spectrum(
    path: String,
    skip_auto_pick: Option<bool>,
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
) -> Result<Spectrum2DSummaryDto, String> {
    if let Ok(mut engine) = state.engine.lock() {
        engine.keep_2d_state();
    }
    let summary =
        nmr_load_2d_spectrum_with_options_impl(&path, skip_auto_pick.unwrap_or(false), &v05)?;
    if let Ok(mut engine) = state.engine.lock() {
        attach_2d_summary_to_engine(&mut engine, &summary);
    }
    Ok(summary)
}

#[tauri::command(async)]
pub fn nmr_process_2d_spectrum(
    recipe: Process2DSpectrumRequestDto,
    v05: State<'_, V05SessionState>,
) -> Result<Spectrum2DSummaryDto, String> {
    nmr_process_2d_spectrum_impl(&recipe, &v05)
}

#[tauri::command(async)]
pub fn nmr_set_2d_linear_prediction(
    enabled: bool,
    order: usize,
    points: usize,
    v05: State<'_, V05SessionState>,
) -> Result<Spectrum2DSummaryDto, String> {
    nmr_set_2d_linear_prediction_impl(enabled, order, points, &v05)
}

/// Lock-free 120 Hz `NMR2` contour tile frame read via `DesktopState::snapshots` (falling back
/// to `V05SessionState` if no snapshot is published yet).
#[tauri::command]
pub fn nmr_render_2d_frame_nmr2(
    req: Render2DFrameRequestDto,
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
) -> Result<Nmr2FrameResponseDto, String> {
    if let Some(res) = state.snapshots.render_nmr2_frame(&req) {
        return res;
    }
    nmr_render_2d_frame_nmr2_impl(&req, &v05)
}

#[tauri::command]
pub fn nmr_pick_2d_peaks(
    req: Pick2DPeaksRequestDto,
    v05: State<'_, V05SessionState>,
) -> Result<Pick2DPeaksResultDto, String> {
    nmr_pick_2d_peaks_impl(&req, &v05)
}

/// Top of the peak nearest to a place of the open 2D spectrum.
#[tauri::command]
pub fn nmr_2d_peak_at(
    f2_ppm: f64,
    f1_ppm: f64,
    f2_reach: f64,
    f1_reach: f64,
    v05: State<'_, V05SessionState>,
) -> Result<(f64, f64, f64), String> {
    bondsmith_engine::v05_engine::nmr_2d_peak_at_impl(f2_ppm, f1_ppm, f2_reach, f1_reach, &v05)
}

/// Peaks of the open 2D spectrum as they were left by hand; they are saved with the study.
#[tauri::command]
pub fn nmr_set_2d_markers(
    dataset_id: String,
    markers: Vec<bondsmith_engine::v05_dto::CrossPeak2DDto>,
    state: State<'_, DesktopState>,
) -> Result<(), String> {
    state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?
        .set_2d_markers(&dataset_id, markers)
}

#[tauri::command]
pub fn nmr_clear_2d_peaks(
    v05: State<'_, V05SessionState>,
) -> Result<Spectrum2DSummaryDto, String> {
    nmr_clear_2d_peaks_impl(&v05)
}

#[tauri::command(async)]
pub fn nmr_auto_assign_2d(
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
    req: AutoAssign2DRequestDto,
) -> Result<JointAssignmentReportDto, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    nmr_auto_assign_2d_impl(&engine, &v05, &req)
}

#[tauri::command(async)]
pub fn nmr_export_2d_figure(
    req: Export2DFigureRequestDto,
    v05: State<'_, V05SessionState>,
) -> Result<Export2DFigureResultDto, String> {
    nmr_export_2d_figure_impl(&req, &v05)
}

// =============================================================================
// 2. 1D Advanced NMR & Batch Commands (5)
// =============================================================================

#[tauri::command(async)]
pub fn nmr_deconvolve_region(
    req: DeconvRegionRequestDto,
    state: State<'_, DesktopState>,
) -> Result<DeconvResultDto, String> {
    let fallback = if req.ppm_axis.is_none() || req.spectrum.is_none() {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        extract_active_1d_arrays(&engine)
    } else {
        None
    };
    nmr_deconvolve_region_impl(&req, fallback.as_ref())
}

#[tauri::command]
pub fn nmr_detect_impurities(
    req: DetectImpuritiesRequestDto,
    state: State<'_, DesktopState>,
) -> Result<DetectImpuritiesResultDto, String> {
    let fallback = if req.peaks.is_none() || req.solvent.is_none() || req.nucleus.is_none() {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        extract_active_1d_impurity_context(&engine)
    } else {
        None
    };
    nmr_detect_impurities_impl(&req, fallback.as_ref())
}

#[tauri::command]
pub fn nmr_compute_qnmr(
    mut req: QnmrRequestDto,
    state: State<'_, DesktopState>,
) -> Result<QnmrResult, String> {
    if (req.d1_s.is_none() || req.aq_s.is_none())
        && let Ok(engine) = state.engine.lock()
        && let Some(ref bruker) = engine.bruker
    {
        if req.d1_s.is_none() {
            req.d1_s = bruker.exp.acq_params.d1_s;
        }
        if req.aq_s.is_none() {
            req.aq_s = bruker.exp.acq_params.aq_s;
        }
    }
    nmr_compute_qnmr_impl(&req)
}

#[tauri::command(async)]
pub fn nmr_fit_pseudo2d(req: Pseudo2DRequestDto) -> Result<Pseudo2DResultDto, String> {
    nmr_fit_pseudo2d_impl(&req)
}

#[tauri::command(async)]
pub fn nmr_batch_process_folder(
    req: BatchNmrRequestDto,
    state: State<'_, DesktopState>,
) -> Result<BatchNmrSummaryDto, String> {
    let study_compounds: Vec<(String, String)> = state
        .engine
        .lock()
        .ok()
        .map(|engine| {
            engine
                .slots
                .iter()
                .map(|s| (s.id.clone(), s.label.clone()))
                .collect()
        })
        .unwrap_or_default();
    let (summary, attachments) = nmr_batch_process_folder_with_records(&req, &study_compounds)?;
    if let Ok(mut engine) = state.engine.lock() {
        attach_batch_records_to_engine(&mut engine, &req, &summary.root_folder, attachments);
    }
    Ok(summary)
}

// =============================================================================
// 3. LC-MS / HRMS `.mzML` Commands (3)
// =============================================================================

#[tauri::command(async)]
pub fn ms_load_mzml(
    path: String,
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
) -> Result<MzmlSummaryDto, String> {
    let summary = ms_load_mzml_impl(&path, &v05)?;
    if let Ok(mut engine) = state.engine.lock() {
        attach_mzml_summary_to_engine(&mut engine, &summary);
    }
    Ok(summary)
}

#[tauri::command]
pub fn ms_extract_eic(
    req: ExtractEicRequestDto,
    v05: State<'_, V05SessionState>,
) -> Result<ExtractEicResultDto, String> {
    ms_extract_eic_impl(&req, &v05)
}

#[tauri::command]
pub fn ms_match_hrms_envelope(
    req: MatchHrmsRequestDto,
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
) -> Result<HrmsMatchReportDto, String> {
    let canvas_fallback = if req.theoretical_peaks.as_ref().is_none_or(Vec::is_empty)
        && req.formula.as_deref().map(str::trim).is_none_or(str::is_empty)
    {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        let adduct = req.adduct.as_deref().unwrap_or("M+H");
        engine.simulate_isotope(adduct, Some(10_000.0)).map(|pat| {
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
    ms_match_hrms_envelope_impl(&req, canvas_fallback.as_ref(), &v05)
}

// =============================================================================
// 4. 3D Conformers, Biopolymers, Mechanisms, TLC & Publishing Commands (10)
// =============================================================================

#[tauri::command(async)]
pub fn chem_generate_etkdg_ensemble(
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
    req: EtkdgEnsembleRequestDto,
) -> Result<ConformerEnsembleDto, String> {
    let (resolved_smiles, cache_key, secondary_compound_key, source_scene) = {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        resolve_etkdg_target_from_engine(&mut engine, &req)?
    };
    chem_generate_etkdg_ensemble_with_scene_and_alias_impl(
        &resolved_smiles,
        &cache_key,
        secondary_compound_key.as_deref(),
        source_scene.as_ref(),
        &req,
        &v05,
    )
}

#[tauri::command]
pub fn chem_measure_3d_geometry(
    v05: State<'_, V05SessionState>,
    req: Measure3DGeometryRequestDto,
) -> Result<Geometry3DMeasurementDto, String> {
    chem_measure_3d_geometry_impl(&req, &v05)
}

#[tauri::command]
pub fn chem_build_helm_biopolymer(
    state: State<'_, DesktopState>,
    req: BuildHelmRequestDto,
) -> Result<BiopolymerBuildDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    chem_build_helm_biopolymer_impl(Some(&mut engine), &req)
}

#[tauri::command]
pub fn chem_check_mechanism_step(
    state: State<'_, DesktopState>,
    req: MechanismCheckRequestDto,
) -> Result<MechanismStepResultDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    chem_check_mechanism_step_impl(&mut engine, &req)
}

#[tauri::command(async)]
pub fn chem_render_tlc_svg(plate: TlcPlateInputDto) -> Result<RenderTlcSvgResultDto, String> {
    chem_render_tlc_svg_impl(&plate)
}

#[tauri::command(async)]
pub fn chem_export_chemfig(
    app: AppHandle,
    state: State<'_, DesktopState>,
    req: ChemfigExportRequestDto,
) -> Result<ExportChemfigResultDto, String> {
    let scene = match req.scene_override.clone() {
        Some(s) => s,
        None => {
            let engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            engine.scene.clone()
        }
    };
    let res = chem_export_chemfig_impl(&scene, &req)?;
    if req.copy_to_clipboard == Some(true) {
        let (tx, rx) = mpsc::sync_channel::<Result<(), String>>(1);
        let text_clone = res.latex.clone();
        let clip_ok = match app.run_on_main_thread(move || {
            let r = chem_clipboard::copy_smiles_text(&text_clone)
                .map_err(|e| format!("clipboard copy failed: {e}"));
            let _ = tx.send(r);
        }) {
            Ok(()) => rx.recv().ok().is_some_and(|r| r.is_ok()),
            Err(_) => false,
        };
        if clip_ok && let Ok(mut engine) = state.engine.lock() {
            engine.record_os_text_copy();
        }
    }
    Ok(res)
}

#[tauri::command(async)]
pub fn chem_export_nmredata(
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
    req: NmreDataExportRequestDto,
) -> Result<ExportNmreDataResultDto, String> {
    let engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    chem_export_nmredata_impl(&engine, &v05, &req)
}

#[tauri::command(async)]
pub fn chem_import_nmredata(
    sdf_text: String,
    state: State<'_, DesktopState>,
) -> Result<NmreDataImportSummaryDto, String> {
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    chem_import_nmredata_into_engine_impl(&sdf_text, Some(&mut engine))
}

#[tauri::command(async)]
pub fn chem_compile_si_pdf(
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
    req: CompileSiPdfRequestDto,
) -> Result<CompileSiPdfResultDto, String> {
    let snapshot = {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        StudyExportSnapshot::capture(&engine)
    };
    chem_compile_si_pdf_impl(&req, Some(&snapshot), Some(&v05))
}

#[tauri::command(async)]
pub fn chem_export_si_docx(
    state: State<'_, DesktopState>,
    req: ExportSiDocxRequestDto,
) -> Result<ExportSiDocxResultDto, String> {
    let snapshot = {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        StudyExportSnapshot::capture(&engine)
    };
    chem_export_si_docx_impl(&req, Some(&snapshot))
}

// =============================================================================
// 5. AI CASE Referee Command (1)
// =============================================================================

#[tauri::command(async)]
pub fn ai_rank_regioisomers_case(
    req: CaseRefereeRequest,
) -> Result<CaseRefereeReportWireDto, String> {
    ai_rank_regioisomers_case_impl(&req)
}

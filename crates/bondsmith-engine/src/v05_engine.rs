//! Pure-Rust v0.5->v1.2 engine implementations (2D NMR, qNMR, pseudo-2D, batch, mzML, 3D, HELM, mechanism, TLC, SI PDF/DOCX, NMReData, CLI, Audit).
//!
//! Connects BondSmith Desktop to all core Rust engines (`spectra-io`, `nmr-dsp`, `chem-model`,
//! `chem-render`, `chem-rdkit-bridge`, and `bondsmith-ai`) through a dedicated [`V05SessionState`]
//! unified directly with [`crate::backend::EngineCore`] (zero merge conflicts with
//! `backend.rs`).
//!
//! All 25 commands match `apps/desktop/src/ipc/client.ts` 1:1 on command names, argument names,
//! and JSON schemas, enforce strict input bounds, reject `..` path traversal, use symlink-safe
//! atomic writes, contain zero `unsafe`, and never panic on malformed input.

use std::collections::{BTreeMap, VecDeque};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::Instant;

#[cfg(feature = "ai")]
use bondsmith_ai::case_referee::{CaseRefereeRequest, referee_candidates};
use chem_layout::FontRegistry;
use chem_model::helm::build_biopolymer;
use chem_model::mechanism::{MechanismArrow, apply_mechanism_step};
use chem_model::naming::scene_from_smiles;
use chem_model::nmredata::{
    NmreDataAssignment, NmreDataCorrelation2D, NmreDataCoupling, NmreDataExperiment2D,
    NmreDataNucleus, NmreDataPeak1D, NmreDataRecord, NmreDataSpectrum1D, NmreDataSpectrum2D,
    export_nmredata_sdf, export_nmredata_sdf_multi, import_nmredata_sdf,
    verify_nmredata_provenance,
};
use chem_model::si_docx::{CompoundExperimentalEntry, generate_experimental_docx};
use chem_model::tlc::render_tlc_svg;
use chem_model::{
    AtomId, ChemTargetId, Compound, DEFAULT_STYLE_ID, DspRecipe, JournalStyle, SceneGraph,
    SpectralTargetId, SpectrumMeta, SpectrumRecord, is_valid_sha256_hex,
};
use chem_rdkit_bridge::conformer_etkdg::{
    Atom3DCoord, Conformer3DEntry, ConformerEnsemble, DEFAULT_NOE_CUTOFF_ANGSTROM,
    InterprotonNoeDistance, boltzmann_average_r6, boltzmann_weights_at_temperature,
    classify_noe_intensity, compute_boltzmann_noe_distances, generate_conformer_ensemble,
    measure_angle_deg, measure_dihedral, measure_distance_angstrom,
};
use chem_rdkit_bridge::isotope::simulate_isotope_pattern;
use chem_rdkit_bridge::mass::{Composition, element_symbol};
use chem_render::chemfig::{ChemfigOptions, export_chemfig, export_tikz_standalone};
use chem_render::si_pdf::{
    SiCompoundEntry, SiJournalPreset, SiPdfOptions, SupportingInfoDocument,
    compile_supporting_info_pdf_with_options,
};
use chem_render::spectrum::{SpectrumExportSpec, SpectrumInsetSpec};
use chem_render::spectrum2d::{
    ContourLevelPlot, CrossPeakLabel, Spectrum2DExportSpec, render_spectrum_2d_pdf,
    render_spectrum_2d_svg,
};
use nmr_dsp::assign2d::{
    CarbonSignalObs1D, CrossPeakObs2D, Experiment2DKind, JointNmrDataset, NoeDistance3D,
    NoeIntensityClass as AssignNoeClass, ProtonSignalObs1D, solve_joint_1d_2d_assignment,
};
use nmr_dsp::contour2d::{
    ContourConfig2D, CrossPeakConfig2D, DEFAULT_MAX_SEGMENTS, MAX_CONTOUR_LEVELS, TilePyramid2D,
    encode_nmr2, pick_cross_peaks_2d,
};
use nmr_dsp::deconv::{
    DeconvConfig, MAX_DECONV_PEAKS, deconvolve_region, subtract_components_in_windows,
};
use nmr_dsp::digital_filter::analyze_digital_filter;
use nmr_dsp::heteronuclei::normalize_nucleus;
use nmr_dsp::impurities::{
    DEFAULT_EXCLUSION_MIN_CONFIDENCE, detect_trace_impurities, impurity_exclusion_windows,
    impurity_exclusion_windows_with_options,
};
use nmr_dsp::multiplet::{MultipletConfig, Peak1D, pick_peaks_1d};
use nmr_dsp::pipeline2d::{
    AxisParams2D, DspRecipe2D, Pipeline2D, Processed2D, QuadMode2D, RawMatrix2D,
};
use nmr_dsp::predict::{PredictBondOrder, PredictMolecule};
use nmr_dsp::pseudo2d::{
    fit_dosy_stejskal_tanner, fit_reaction_kinetics, fit_t1_inversion_recovery, fit_t2_cpmg,
};
use nmr_dsp::qnmr::{QnmrInput, QnmrResult, compute_qnmr_purity_with_input};
use nmr_dsp::{
    Apodization, AutoPhaseConfig, BaselineMethod, DspRecipe1D, FftCache, PhaseParams, Pipeline1D,
    apply_apodization, apply_first_point_scale, apply_post_fft_group_delay_phase, auto_phase,
    phase_real, remove_dc_offset, subtract_baseline_in_place,
};
use sha2::{Digest as _, Sha256};
use spectra_io::bruker2d::{
    Bruker2D, Experiment2DType, FnMode2D, Processed2DMatrix, classify_experiment_2d,
    is_2d_experiment_dir,
};
use spectra_io::jcamp::JcampSpectrum1D;
use spectra_io::jeol_jdf::JeolJdf1D;
use spectra_io::magritek::Magritek1D;
use spectra_io::mzml::{
    EicTolerance, MAX_MZML_BYTES, MsSpectrum, MzmlRun, Polarity, SpectrumRepresentation,
    match_hrms_isotope_envelope,
};
use spectra_io::nmrpipe2d::NmrPipe2D;
use spectra_io::varian::Varian1D;
use spectra_io::varian2d::{Varian2D, VarianQuadrature};
use spectra_io::{Bruker1D, Complex64, find_file_case_insensitive, resolve_group_delay};
use uuid::Uuid;

use crate::backend::{
    CompoundSpectrumKind, CompoundSpectrumRecord, EngineCore, LoadedBrukerSession,
    derive_folder_name,
};
use crate::draw_ops;
use crate::multi_spectra_import::{DetectedVendorFormat, ImportedSpectrum1D};
use crate::v04_dto::{
    clean_live_smiles, element_atomic_number, imported_spectrum_to_bruker_compat, parse_esi_adduct,
    scene_to_predict_molecule, symlink_safe_atomic_write,
};
#[cfg(feature = "ai")]
use crate::v05_dto::CaseRefereeReportWireDto;
use crate::v05_dto::{
    AutoAssign2DRequestDto, BatchNmrExperimentDto, BatchNmrItemDto, BatchNmrRequestDto,
    BatchNmrSampleGroupDto, BatchNmrSummaryDto, BatchPeakDto, BiopolymerBuildDto,
    BuildHelmRequestDto, ChemfigExportRequestDto,
    CompileSiPdfRequestDto, CompileSiPdfResultDto,
    ConformerEnsembleDto, CrossPeak2DDto, DeconvRegionRequestDto, DeconvResultDto,
    DetectImpuritiesRequestDto, DetectImpuritiesResultDto, DspRecipe2DDto, EtkdgEnsembleRequestDto,
    Export2DFigureRequestDto, Export2DFigureResultDto, ExportChemfigResultDto,
    ExportNmreDataResultDto, ExportSiDocxRequestDto, ExportSiDocxResultDto, ExtractEicRequestDto,
    ExtractEicResultDto, FulmerImpurityHitDto, Geometry3DMeasurementDto, HrmsMatchReportDto,
    JointAssignmentReportDto, MAX_1D_IPC_POINTS, MAX_BATCH_NMR_FOLDERS, MAX_ETKDG_CONFS,
    MAX_IPC_PEAKS, MAX_NMREDATA_SDF_BYTES, MatchHrmsRequestDto, Measure3DGeometryRequestDto,
    MechanismCheckRequestDto, MechanismStepResultDto, MzmlSummaryDto, Nmr2FrameResponseDto,
    NmreDataExportRequestDto, NmreDataImportSummaryDto, Pick2DPeaksRequestDto,
    Pick2DPeaksResultDto, Process2DSpectrumRequestDto, Projection1DTrackDto, Pseudo2DRequestDto,
    Pseudo2DResultDto, QnmrRequestDto, Render2DFrameRequestDto, RenderTlcSvgResultDto,
    Spectrum2DSummaryDto, TlcPlateInputDto, adapt_conformer_ensemble, adapt_cross_peak_2d,
    adapt_deconv_result, adapt_hrms_match_report, adapt_impurity_match,
    adapt_joint_assignment_report, adapt_mechanism_step_result, adapt_nmredata_import,
    decimate_projection, encode_base64, experiment_2d_type_label, parse_biopolymer_kind,
    parse_ctfile_version, parse_experiment_2d_kind, parse_line_shape_model, parse_nmredata_level,
    parse_render_experiment_2d, parse_rgba_or_default, parse_si_docx_journal, parse_si_pdf_journal,
    rdkit_noe_class_str, relative_display_under, solvent_canonical_label,
    validate_existing_input_path, validate_output_file_path,
};

const MAX_CONFORMER_CACHE_ENTRIES: usize = 16;
const MAX_BATCH_SCAN_DEPTH: usize = 4;
const MAX_BATCH_VISITED_DIRS: usize = 512;
const MAX_SMILES_BYTES: usize = 8_192;
const MAX_PROJECTION_POINTS: usize = 1_024;
#[cfg(feature = "ai")]
const MAX_CASE_CANDIDATES: usize = 64;
const MAX_SI_COMPOUNDS: usize = 256;
const MAX_MECHANISM_ARROWS: usize = 64;
const MAX_SERIES_POINTS: usize = 16_384;
const DEFAULT_POS_CONTOUR_RGBA: u32 = 0x0072_B2FF;
const DEFAULT_NEG_CONTOUR_RGBA: u32 = 0xD55E_00FF;

// =============================================================================
// Standalone v0.5 Session State
// =============================================================================

/// Loaded 2D NMR dataset cached inside [`V05SessionState`] for interactive contouring,
/// cross-peak picking, joint 1D+2D assignment, and SVG/PDF figure export.
#[derive(Debug, Clone)]
pub struct Loaded2DSession {
    pub dataset_id: String,
    pub source_path: PathBuf,
    pub format: String,
    pub title: String,
    pub folder_name: Option<String>,
    pub raw_2d_blob: Option<Vec<u8>>,
    pub raw_2d_ext: Option<String>,
    pub experiment_type: String,
    pub pulprog: String,
    pub f2_nucleus: String,
    pub f1_nucleus: String,
    pub f2_freq_mhz: f64,
    pub f1_freq_mhz: f64,
    pub solvent: Option<String>,
    pub raw: Option<RawMatrix2D>,
    pub recipe: DspRecipe2D,
    pub processed: Arc<Processed2D>,
    pub pyramid: Arc<TilePyramid2D>,
    pub cross_peaks: Vec<CrossPeak2DDto>,
    pub warnings: Vec<String>,
}

/// What a user has done to a 2D spectrum: all that cannot be had again from the raw data.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct State2D {
    pub recipe: DspRecipe2D,
    pub cross_peaks: Vec<CrossPeak2DDto>,
    /// The peaks were changed by hand, so they are not to be picked again on opening.
    #[serde(default)]
    pub edited: bool,
}

/// Maximum size of a single packaged raw 2D blob (`64 MiB`).
pub const MAX_PACKAGED_2D_BLOB_BYTES: usize = 64 * 1024 * 1024;

/// Maximum `.mzML` file size (64 MiB) whose raw bytes are retained in memory on
/// [`LoadedMzmlSession`] so downstream PDA homogeneity analysis works even if the temporary
/// input file is cleaned up (e.g. WASM `InputFile::drop`).
const MAX_CACHED_MZML_RAW_BYTES: usize = 64 * 1024 * 1024;

/// Loaded `.mzML` LC-MS / HRMS run cached inside [`V05SessionState`].
#[derive(Debug, Clone)]
pub struct LoadedMzmlSession {
    pub source_path: PathBuf,
    pub run: Arc<MzmlRun>,
    pub streaming_indexed: bool,
    pub total_spectrum_count: usize,
    pub pda_available: bool,
    pub pda_matrix: Option<Arc<spectra_io::pda::PdaMatrix>>,
    pub raw_mzml_bytes: Option<Arc<Vec<u8>>>,
}

/// Cached 3D conformer ensemble together with its verified conformer heavy-atom index ->
/// canvas `SceneAtom.id.0` table and heavy-graph fingerprint (when generated from a canvas scene).
#[derive(Debug, Clone)]
pub struct CachedConformerEnsemble {
    pub ensemble: ConformerEnsemble,
    pub heavy_atom_ids: Option<Vec<u64>>,
    pub scene_fingerprint: Option<u64>,
}

/// Internal mutable state held under [`V05SessionState::inner`].
#[derive(Debug, Default)]
pub struct V05SessionInner {
    pub pipeline_2d: Pipeline2D,
    pub active_2d: Option<Loaded2DSession>,
    pub active_mzml: Option<LoadedMzmlSession>,
    /// Bounded per-study/per-compound 3D conformer ensemble cache (max 16 entries).
    pub conformer_cache: BTreeMap<String, CachedConformerEnsemble>,
    conformer_cache_order: VecDeque<String>,
    pub latest_conformer_key: Option<String>,
}

impl V05SessionInner {
    pub fn store_conformer_ensemble(&mut self, key: String, ensemble: ConformerEnsemble) {
        self.store_conformer_ensemble_mapped(key, ensemble, None, None);
    }

    pub fn store_conformer_ensemble_mapped(
        &mut self,
        key: String,
        ensemble: ConformerEnsemble,
        heavy_atom_ids: Option<Vec<u64>>,
        scene_fingerprint: Option<u64>,
    ) {
        if !self.conformer_cache.contains_key(&key) {
            while self.conformer_cache.len() >= MAX_CONFORMER_CACHE_ENTRIES {
                if let Some(evicted) = self.conformer_cache_order.pop_front() {
                    self.conformer_cache.remove(&evicted);
                } else {
                    break;
                }
            }
            self.conformer_cache_order.push_back(key.clone());
        }
        self.latest_conformer_key = Some(key.clone());
        self.conformer_cache.insert(
            key,
            CachedConformerEnsemble {
                ensemble,
                heavy_atom_ids,
                scene_fingerprint,
            },
        );
    }

    #[must_use]
    pub fn latest_conformer_ensemble(&self) -> Option<&ConformerEnsemble> {
        let key = self.latest_conformer_key.as_ref()?;
        self.conformer_cache.get(key).map(|c| &c.ensemble)
    }

    /// Clears all study-scoped 2D NMR, LC-MS, and 3D conformer caches when switching or opening
    /// a different study so stale spectra or conformers never contaminate the newly opened study.
    pub fn clear_study_session(&mut self) {
        self.active_2d = None;
        self.active_mzml = None;
        self.conformer_cache.clear();
        self.conformer_cache_order.clear();
        self.latest_conformer_key = None;
    }
}

/// Standalone Tauri managed state for BondSmith v0.5->v1.0 engines.
///
/// Unified with [`crate::backend::EngineCore`] via shared `Arc<Mutex<V05SessionInner>>` and read-only [`crate::snapshots::ViewportSnapshots`].
#[derive(Debug, Clone, Default)]
pub struct V05SessionState {
    pub inner: Arc<Mutex<V05SessionInner>>,
    pub snapshots: Option<Arc<crate::snapshots::ViewportSnapshots>>,
}

impl V05SessionState {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates a `V05SessionState` linked to shared read-only [`crate::snapshots::ViewportSnapshots`].
    #[must_use]
    pub fn with_snapshots(snapshots: Arc<crate::snapshots::ViewportSnapshots>) -> Self {
        Self {
            inner: Arc::new(Mutex::new(V05SessionInner::default())),
            snapshots: Some(snapshots),
        }
    }

    /// Publishes the currently active 2D NMR session (if any) to the lock-free snapshot slot.
    pub fn sync_nmr2_snapshot(&self, session: Option<Arc<Loaded2DSession>>) {
        if let Some(ref snaps) = self.snapshots {
            match session {
                Some(s) => snaps.publish_nmr2(s),
                None => snaps.clear_nmr2(),
            }
        }
    }

    /// Resets study-scoped 2D NMR, LC-MS, and 3D conformer caches (preserving FFT plans).
    pub fn clear_study_session(&self) {
        if let Ok(mut guard) = self.inner.lock() {
            guard.clear_study_session();
        }
        self.sync_nmr2_snapshot(None);
    }
}

// =============================================================================
// Pure-Rust Implementation Backing Functions (Unit-Testable Without Tauri Runtime)
// =============================================================================

#[derive(Debug, Clone)]
pub struct Active1DArrays {
    ppm_axis: Vec<f64>,
    real: Vec<f64>,
    sf_mhz: f64,
}

#[derive(Debug, Clone)]
pub struct Active1DImpurityContext {
    peaks: Vec<Peak1D>,
    solvent: String,
    nucleus: String,
}

#[derive(Debug, Clone)]
pub struct SlotExportSnapshot {
    id: String,
    label: String,
    scene: SceneGraph,
    style: JournalStyle,
    formula: String,
    hrms_calcd: Option<f64>,
    compound: Compound,
    active_1d: Option<SpectrumExportSpec>,
}

#[derive(Debug, Clone)]
pub struct StudyExportSnapshot {
    document_name: String,
    active_slot: usize,
    slots: Vec<SlotExportSnapshot>,
}

fn spectrum_record_metadata_only(
    session: &LoadedBrukerSession,
    multiplets: &[chem_model::MultipletRecord],
) -> SpectrumRecord {
    let acq = &session.exp.acqus;
    let raw_sha256 = if is_valid_sha256_hex(&session.exp.digests.fid_sha256) {
        session.exp.digests.fid_sha256.clone()
    } else {
        String::new()
    };
    SpectrumRecord {
        meta: SpectrumMeta {
            id: session.spectrum_id.clone(),
            nucleus: acq.nuc1.clone(),
            spectrometer_mhz: session.processed.sf_mhz,
            solvent: (!acq.solvent.trim().is_empty()).then(|| acq.solvent.clone()),
            pulse_program: (!acq.pulprog.trim().is_empty()).then(|| acq.pulprog.clone()),
            vendor: "bruker".to_owned(),
            raw_ref: session.public_source_path(),
            raw_sha256,
            folder_name: session.folder_name.clone(),
            title: session.title.clone(),
            raw_blob_key: None,
        },
        recipe: DspRecipe::default(),
        multiplets: multiplets.to_vec(),
        manual_peaks: Vec::new(),
        raw_files: BTreeMap::new(),
    }
}

fn spectrum_export_spec_from_bruker(
    b: &LoadedBrukerSession,
    persisted_view: Option<&chem_model::study::SpectrumViewState>,
) -> SpectrumExportSpec {
    let n = b.processed.real.len();
    let ppm_axis: Vec<f64> = (0..n)
        .map(|k| b.processed.offset_ppm - (k as f64 / n.max(1) as f64) * b.processed.sw_ppm)
        .collect();
    let ppm_max = b.processed.offset_ppm;
    let ppm_min = b.processed.offset_ppm - b.processed.sw_ppm;
    let solvent = b.exp.acqus.solvent.trim().trim_matches(['<', '>']);
    let nuc = normalize_nucleus(&b.exp.acqus.nuc1);
    let mut all_insets: Vec<SpectrumInsetSpec> = Vec::new();
    if let Some(view) = persisted_view {
        for w in &view.inset_windows {
            if w.ppm_high.is_finite()
                && w.ppm_low.is_finite()
                && (w.ppm_high - w.ppm_low).abs() > 1e-4
            {
                let hi = w.ppm_high.max(w.ppm_low);
                let lo = w.ppm_high.min(w.ppm_low);
                all_insets.push(SpectrumInsetSpec {
                    ppm_min: lo,
                    ppm_max: hi,
                    title: Some(format!("{hi:.2}\u{2013}{lo:.2} ppm")),
                    box_norm: None,
                });
            }
        }
    }
    let zoom_inset = (!all_insets.is_empty()).then(|| all_insets.remove(0));
    SpectrumExportSpec {
        title: b.name.clone(),
        nucleus: if nuc.is_empty() { "1H".to_owned() } else { nuc },
        spectrometer_mhz: b.processed.sf_mhz,
        solvent: (!solvent.is_empty()).then(|| solvent.to_owned()),
        ppm_axis,
        intensity: b.processed.real.to_vec(),
        ppm_min,
        ppm_max,
        zoom_inset,
        extra_insets: all_insets,
        ..SpectrumExportSpec::default()
    }
}

pub fn compound_from_slot(engine: &EngineCore, slot_index: usize) -> Result<Compound, String> {
    let slot = engine
        .slots
        .get(slot_index)
        .ok_or_else(|| format!("compound slot index {slot_index} out of bounds"))?;
    let is_active = slot_index == engine.active_slot;
    let (scene, label, bruker_opt, multiplets, assignments, persisted_opt, extra_spectra) =
        if is_active {
            (
                engine.scene.clone(),
                engine.properties.label.clone(),
                engine.bruker.as_ref(),
                &engine.multiplets,
                &engine.assignments,
                engine.persisted_spectrum.as_ref(),
                &engine.extra_spectra,
            )
        } else {
            (
                slot.scene.clone(),
                slot.label.clone(),
                slot.bruker.as_ref(),
                &slot.multiplets,
                &slot.assignments,
                slot.persisted_spectrum.as_ref(),
                &slot.extra_spectra,
            )
        };

    let mut compound = Compound::new(&slot.id, &label, scene);
    if is_active && !engine.properties.smiles.is_empty() {
        compound.meta.smiles = clean_live_smiles(&engine.properties.smiles).map(str::to_owned);
        compound.meta.inchi_key = Some(engine.properties.inchi_key.clone());
        compound.meta.molecular_weight = Some(engine.properties.ciaaw_mw);
        compound.meta.exact_mass = Some(engine.properties.codata_exact_mass);
    } else if let Some(ref cached) = slot.cached_rdkit_props
        && !cached.smiles.is_empty()
    {
        compound.meta.smiles = clean_live_smiles(&cached.smiles).map(str::to_owned);
        compound.meta.inchi_key = Some(cached.inchi_key.clone());
        compound.meta.molecular_weight = Some(cached.ciaaw_mw);
        compound.meta.exact_mass = Some(cached.codata_exact_mass);
    }
    let flat = draw_ops::flatten_superatoms(&compound.structure);
    if !flat.atoms.is_empty() {
        compound.meta.formula = Some(draw_ops::composition_of(&flat).0.hill_formula());
    }
    compound.assignments = assignments.clone();
    compound.meta.characterization = slot.characterization.clone();
    compound.meta.salt_forms = slot.salt_forms.clone();
    compound.meta.spectrum_views = slot.spectrum_views.clone();

    for extra in extra_spectra {
        if let Some(ref session) = extra.live_1d {
            let rec = spectrum_record_metadata_only(session, &extra.multiplets);
            compound.spectra.insert(rec.meta.id.clone(), rec);
        } else if let Some(ref persisted) = extra.persisted {
            let mut rec = persisted.clone();
            if !extra.multiplets.is_empty() {
                rec.multiplets = extra.multiplets.clone();
            }
            compound.spectra.insert(rec.meta.id.clone(), rec);
        }
    }
    if let Some(session) = bruker_opt {
        let rec = spectrum_record_metadata_only(session, multiplets);
        compound.spectra.insert(rec.meta.id.clone(), rec);
    } else if let Some(persisted) = persisted_opt {
        let mut rec = persisted.clone();
        rec.multiplets = multiplets.clone();
        compound.spectra.insert(rec.meta.id.clone(), rec);
    }

    Ok(compound)
}

impl StudyExportSnapshot {
    pub fn capture(engine: &EngineCore) -> Self {
        let style = engine.active_style();
        let mut slots = Vec::with_capacity(engine.slots.len());
        for idx in 0..engine.slots.len() {
            let is_active = idx == engine.active_slot;
            let slot = &engine.slots[idx];
            let scene = if is_active {
                engine.scene.clone()
            } else {
                slot.scene.clone()
            };
            let label = if is_active {
                engine.properties.label.clone()
            } else {
                slot.label.clone()
            };
            let compound = compound_from_slot(engine, idx)
                .unwrap_or_else(|_| Compound::new(&slot.id, &label, scene.clone()));
            let formula = compound
                .meta
                .formula
                .clone()
                .filter(|f| !f.trim().is_empty() && f.trim() != "—")
                .unwrap_or_default();
            let hrms_calcd = if is_active && engine.properties.esi_m_plus_h > 0.0 {
                Some(engine.properties.esi_m_plus_h)
            } else {
                compound.meta.exact_mass.map(|m| m + 1.007_276_466_621)
            };
            let active_1d = if is_active {
                engine.bruker.as_ref().map(|b| {
                    let view = slot.spectrum_views.get(&b.spectrum_id);
                    spectrum_export_spec_from_bruker(b, view)
                })
            } else {
                slot.bruker.as_ref().map(|b| {
                    let view = slot.spectrum_views.get(&b.spectrum_id);
                    spectrum_export_spec_from_bruker(b, view)
                })
            };
            slots.push(SlotExportSnapshot {
                id: slot.id.clone(),
                label,
                scene,
                style: style.clone(),
                formula,
                hrms_calcd,
                compound,
                active_1d,
            });
        }
        Self {
            document_name: engine.document_name(),
            active_slot: engine.active_slot,
            slots,
        }
    }

    fn active(&self) -> Option<&SlotExportSnapshot> {
        self.slots.get(self.active_slot)
    }

    #[must_use]
    pub fn document_name_ref(&self) -> &str {
        &self.document_name
    }
}

pub fn extract_active_1d_arrays(engine: &EngineCore) -> Option<Active1DArrays> {
    let b = engine.bruker.as_ref()?;
    let n = b.processed.real.len();
    if n == 0 {
        return None;
    }
    let ppm_axis: Vec<f64> = (0..n)
        .map(|k| b.processed.offset_ppm - (k as f64 / n as f64) * b.processed.sw_ppm)
        .collect();
    Some(Active1DArrays {
        ppm_axis,
        real: b.processed.real.to_vec(),
        sf_mhz: b.processed.sf_mhz,
    })
}

pub fn extract_active_1d_impurity_context(engine: &EngineCore) -> Option<Active1DImpurityContext> {
    let b = engine.bruker.as_ref()?;
    let solvent = b
        .exp
        .acqus
        .solvent
        .trim()
        .trim_matches(['<', '>'])
        .to_owned();
    let nuc = normalize_nucleus(&b.exp.acqus.nuc1);
    let nucleus = if nuc.is_empty() { "1H".to_owned() } else { nuc };
    let cfg = MultipletConfig {
        exclude_solvent_and_ref: false,
        nucleus: Some(nucleus.clone()),
        pulprog: Some(b.exp.acqus.pulprog.clone()),
        ..MultipletConfig::default()
    };
    let peaks = pick_peaks_1d(
        &b.processed.real,
        b.processed.offset_ppm,
        b.processed.sw_hz,
        b.processed.sf_mhz,
        &solvent,
        &cfg,
    );
    Some(Active1DImpurityContext {
        peaks,
        solvent,
        nucleus,
    })
}

// -----------------------------------------------------------------------------
// 2D NMR Helpers & Implementations
// -----------------------------------------------------------------------------

fn effective_noise_sigma(processed: &Processed2D) -> f64 {
    if processed.noise_sigma.is_finite() && processed.noise_sigma > 1e-12 {
        return processed.noise_sigma;
    }
    let max_abs = processed
        .real
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    if max_abs > 0.0 {
        (max_abs * 1e-3).max(1e-6)
    } else {
        1e-6
    }
}

fn axis_bounds(axis: &[f64]) -> (f64, f64) {
    match (axis.first(), axis.last()) {
        (Some(&a), Some(&b)) => (a.min(b), a.max(b)),
        _ => (0.0, 0.0),
    }
}

fn compute_matrix_noise_sigma(data: &[f64]) -> f64 {
    if data.is_empty() {
        return 0.0;
    }
    const MAX_SAMPLES: usize = 1 << 18;
    let stride = data.len().div_ceil(MAX_SAMPLES) | 1;
    let mut sample: Vec<f64> = data
        .iter()
        .copied()
        .step_by(stride)
        .filter(|v| v.is_finite())
        .collect();
    if sample.is_empty() {
        return 0.0;
    }
    let mid = sample.len() / 2;
    let med = *sample.select_nth_unstable_by(mid, f64::total_cmp).1;
    for v in &mut sample {
        *v = (*v - med).abs();
    }
    let mad = *sample.select_nth_unstable_by(mid, f64::total_cmp).1;
    1.4826 * mad
}

fn processed_2d_from_matrix(matrix: Processed2DMatrix) -> Result<Processed2D, String> {
    let rows = matrix.rows_f1;
    let cols = matrix.cols_f2;
    if rows == 0 || cols == 0 || rows.checked_mul(cols) != Some(matrix.data.len()) {
        return Err("2D processed matrix has invalid dimensions".to_owned());
    }
    if matrix.f2_ppm_axis.len() != cols || matrix.f1_ppm_axis.len() != rows {
        return Err("2D processed matrix axis lengths do not match dimensions".to_owned());
    }
    if !matrix.data.iter().all(|v| v.is_finite()) {
        return Err("2D processed matrix contains non-finite intensity values".to_owned());
    }

    let mut f2_sky_proj = vec![0.0_f64; cols];
    let mut f2_sum_proj = vec![0.0_f64; cols];
    let mut f1_sky_proj = vec![0.0_f64; rows];
    let mut f1_sum_proj = vec![0.0_f64; rows];

    for r in 0..rows {
        let row = &matrix.data[r * cols..(r + 1) * cols];
        let mut r_sky = 0.0_f64;
        let mut r_sum = 0.0_f64;
        for (c, &v) in row.iter().enumerate() {
            let av = v.abs();
            if av > r_sky {
                r_sky = av;
            }
            r_sum += v;
            if av > f2_sky_proj[c] {
                f2_sky_proj[c] = av;
            }
            f2_sum_proj[c] += v;
        }
        f1_sky_proj[r] = r_sky;
        f1_sum_proj[r] = r_sum;
    }

    let noise_sigma = compute_matrix_noise_sigma(&matrix.data);
    let mut hasher = Sha256::new();
    hasher.update((rows as u64).to_le_bytes());
    hasher.update((cols as u64).to_le_bytes());
    for &v in matrix.data.iter().take(4096) {
        hasher.update(v.to_le_bytes());
    }
    let recipe_hash: [u8; 32] = hasher.finalize().into();

    Ok(Processed2D {
        rows_f1: rows,
        cols_f2: cols,
        real: matrix.data,
        f2_ppm_axis: matrix.f2_ppm_axis,
        f1_ppm_axis: matrix.f1_ppm_axis,
        f2_sky_proj,
        f1_sky_proj,
        f2_sum_proj,
        f1_sum_proj,
        noise_sigma,
        is_phase_edited: matrix.is_phase_edited,
        recipe_hash,
        f1_folding_warnings: Vec::new(),
    })
}

fn bruker_fn_mode_to_quad(mode: FnMode2D) -> QuadMode2D {
    match mode {
        FnMode2D::TPPI => QuadMode2D::Tppi,
        FnMode2D::States => QuadMode2D::States,
        FnMode2D::StatesTppi => QuadMode2D::StatesTppi,
        FnMode2D::EchoAntiecho => QuadMode2D::EchoAntiecho,
        FnMode2D::QF | FnMode2D::QSEQ | FnMode2D::Undefined => QuadMode2D::MagnitudeQF,
    }
}

#[inline]
fn path_is_dir(p: &Path) -> bool {
    fs::metadata(p).is_ok_and(|m| m.is_dir())
}

#[inline]
fn path_is_file(p: &Path) -> bool {
    fs::metadata(p).is_ok_and(|m| m.is_file())
}

fn find_bruker_2d_dir(path: &Path) -> Option<PathBuf> {
    let start = if path_is_dir(path) {
        Some(path)
    } else {
        path.parent()
    };
    let mut cur = start;
    for _ in 0..=3 {
        let p = cur?;
        if path_is_dir(p) && is_2d_experiment_dir(p) {
            return Some(p.to_path_buf());
        }
        cur = p.parent();
    }
    None
}

fn find_varian_dir_for_2d(path: &Path) -> Option<PathBuf> {
    let dir = if path_is_dir(path) {
        path
    } else {
        path.parent()?
    };
    if path_is_dir(dir)
        && find_file_case_insensitive(dir, "procpar").is_some()
        && find_file_case_insensitive(dir, "fid").is_some()
    {
        return Some(dir.to_path_buf());
    }
    None
}

fn is_homonuclear_experiment(exp_type: &str, f2_nuc: &str, f1_nuc: &str) -> bool {
    matches!(exp_type, "COSY" | "NOESY" | "ROESY" | "TOCSY")
        || (!f2_nuc.is_empty() && f2_nuc.eq_ignore_ascii_case(f1_nuc))
}

fn pick_default_2d_peaks(
    processed: &Processed2D,
    exp_type: &str,
    f2_nuc: &str,
    f1_nuc: &str,
) -> Vec<CrossPeak2DDto> {
    let sigma = effective_noise_sigma(processed);
    let homonuclear = is_homonuclear_experiment(exp_type, f2_nuc, f1_nuc);
    let cfg = CrossPeakConfig2D {
        noise_sigma: sigma,
        min_snr: 8.0,
        include_negative: processed.is_phase_edited,
        exclude_diagonal_ppm: homonuclear.then_some(0.15),
        max_peaks: 250,
    };
    pick_cross_peaks_2d(
        &processed.real,
        processed.rows_f1,
        processed.cols_f2,
        &processed.f2_ppm_axis,
        &processed.f1_ppm_axis,
        &cfg,
    )
    .map(|peaks| {
        peaks
            .iter()
            .enumerate()
            .map(|(i, p)| adapt_cross_peak_2d(i, p))
            .collect()
    })
    .unwrap_or_default()
}

/// Reads a Bruker `pdata/<n>/title` file if present, returning cleaned single-line text.
fn read_bruker_2d_title(dir: &Path) -> Option<String> {
    let candidates = [
        dir.join("pdata").join("1").join("title"),
        dir.join("title"),
    ];
    for p in candidates {
        if let Ok(meta) = fs::symlink_metadata(&p)
            && !meta.file_type().is_symlink()
            && meta.is_file()
            && meta.len() <= 64 * 1024
            && let Ok(bytes) = fs::read(&p)
        {
            let decoded = String::from_utf8_lossy(&bytes);
            let lines: Vec<&str> = decoded
                .lines()
                .map(str::trim)
                .filter(|l| !l.is_empty())
                .collect();
            if !lines.is_empty() {
                return Some(lines.join(" · "));
            }
        }
    }
    None
}

/// Packages a 2D NMR dataset source (directory, `.zip`, or `.ft2`) into an in-memory blob
/// (`(bytes, ext)`) capped at [`MAX_PACKAGED_2D_BLOB_BYTES`] (`64 MiB`) for portable `.chemz`
/// persistence.
#[must_use]
pub fn package_2d_source_blob(path: &Path) -> Option<(Vec<u8>, String)> {
    use std::io::{Read as _, Write as _};

    let meta = fs::symlink_metadata(path).ok()?;
    if meta.file_type().is_symlink() {
        return None;
    }
    if meta.is_file() {
        if meta.len() as usize > MAX_PACKAGED_2D_BLOB_BYTES {
            return None;
        }
        let ext = path
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase)
            .filter(|e| !e.is_empty())
            .unwrap_or_else(|| "ft2".to_owned());
        let mut buf = Vec::with_capacity(meta.len() as usize);
        fs::File::open(path)
            .ok()?
            .take(MAX_PACKAGED_2D_BLOB_BYTES as u64 + 1)
            .read_to_end(&mut buf)
            .ok()?;
        if buf.is_empty() || buf.len() > MAX_PACKAGED_2D_BLOB_BYTES {
            return None;
        }
        return Some((buf, ext));
    }
    if !meta.is_dir() {
        return None;
    }

    let mut entries: Vec<(String, PathBuf)> = Vec::new();
    let root_wanted = [
        "ser", "fid", "acqus", "acqu2s", "acqu", "acqu2", "procs", "proc2s", "title", "nuslist",
        "vclist", "vdlist", "fq1list", "procpar", "text", "log", "pulseprogram",
    ];
    if let Ok(rd) = fs::read_dir(path) {
        let mut names: Vec<(String, PathBuf)> = rd
            .filter_map(Result::ok)
            .filter_map(|e| {
                let p = e.path();
                let m = fs::symlink_metadata(&p).ok()?;
                if m.file_type().is_symlink() || !m.is_file() {
                    return None;
                }
                let fname = e.file_name().to_str()?.to_owned();
                if root_wanted.iter().any(|w| fname.eq_ignore_ascii_case(w)) {
                    Some((fname, p))
                } else {
                    None
                }
            })
            .collect();
        names.sort_by(|a, b| a.0.cmp(&b.0));
        entries.extend(names);
    }

    let pdata_wanted = ["2rr", "2ri", "2ir", "2ii", "procs", "proc2s", "title", "outd"];
    if let Some(pdata_dir) = find_file_case_insensitive(path, "pdata")
        .or_else(|| {
            let p = path.join("pdata");
            p.is_dir().then_some(p)
        })
        .filter(|p| {
            fs::symlink_metadata(p)
                .map(|m| !m.file_type().is_symlink() && m.is_dir())
                .unwrap_or(false)
        })
        && let Ok(p_rd) = fs::read_dir(&pdata_dir)
    {
        let mut procnos: Vec<(String, PathBuf)> = p_rd
            .filter_map(Result::ok)
            .filter_map(|e| {
                let p = e.path();
                let m = fs::symlink_metadata(&p).ok()?;
                if m.file_type().is_symlink() || !m.is_dir() {
                    return None;
                }
                let n = e.file_name().to_str()?.to_owned();
                n.chars().all(|c| c.is_ascii_digit()).then_some((n, p))
            })
            .collect();
        procnos.sort_by(|a, b| a.0.cmp(&b.0));
        // Prioritize procno "1", then any remaining procno up to budget.
        for (procno, proc_dir) in procnos.into_iter().take(2) {
            if let Ok(sub_rd) = fs::read_dir(&proc_dir) {
                let mut sub_files: Vec<(String, PathBuf)> = sub_rd
                    .filter_map(Result::ok)
                    .filter_map(|e| {
                        let p = e.path();
                        let m = fs::symlink_metadata(&p).ok()?;
                        if m.file_type().is_symlink() || !m.is_file() {
                            return None;
                        }
                        let fname = e.file_name().to_str()?.to_owned();
                        if pdata_wanted.iter().any(|w| fname.eq_ignore_ascii_case(w)) {
                            Some((format!("pdata/{procno}/{fname}"), p))
                        } else {
                            None
                        }
                    })
                    .collect();
                sub_files.sort_by(|a, b| a.0.cmp(&b.0));
                entries.extend(sub_files);
            }
        }
    }

    if entries.is_empty() {
        return None;
    }

    let cursor = std::io::Cursor::new(Vec::new());
    let mut writer = zip::ZipWriter::new(cursor);
    let opts = zip::write::SimpleFileOptions::default()
        .compression_method(zip::CompressionMethod::Deflated)
        .last_modified_time(zip::DateTime::default());
    let mut total_uncompressed = 0usize;
    for (rel, full_path) in entries {
        let Ok(file_meta) = fs::symlink_metadata(&full_path) else {
            continue;
        };
        if file_meta.file_type().is_symlink() || !file_meta.is_file() {
            continue;
        }
        let len = file_meta.len() as usize;
        if total_uncompressed.saturating_add(len) > MAX_PACKAGED_2D_BLOB_BYTES {
            return None;
        }
        let Ok(bytes) = fs::read(&full_path) else {
            continue;
        };
        total_uncompressed = total_uncompressed.saturating_add(bytes.len());
        if total_uncompressed > MAX_PACKAGED_2D_BLOB_BYTES {
            return None;
        }
        writer.start_file(&rel, opts).ok()?;
        writer.write_all(&bytes).ok()?;
    }
    let finished = writer.finish().ok()?.into_inner();
    if finished.is_empty() || finished.len() > MAX_PACKAGED_2D_BLOB_BYTES {
        return None;
    }
    Some((finished, "zip".to_owned()))
}

pub fn build_2d_summary(session: &Loaded2DSession, elapsed_ms: f64) -> Spectrum2DSummaryDto {
    let (f2_min_ppm, f2_max_ppm) = axis_bounds(&session.processed.f2_ppm_axis);
    let (f1_min_ppm, f1_max_ppm) = axis_bounds(&session.processed.f1_ppm_axis);
    let eff_sigma = effective_noise_sigma(&session.processed);
    let (f2_ppm, f2_sky) = decimate_projection(
        &session.processed.f2_ppm_axis,
        &session.processed.f2_sky_proj,
        MAX_PROJECTION_POINTS,
    );
    let (f1_ppm, f1_sky) = decimate_projection(
        &session.processed.f1_ppm_axis,
        &session.processed.f1_sky_proj,
        MAX_PROJECTION_POINTS,
    );

    let f2_projection = (!f2_ppm.is_empty()).then(|| Projection1DTrackDto {
        ppm_points: f2_ppm,
        intensities: f2_sky,
        label: Some(format!("{} F2 sky", session.f2_nucleus)),
    });
    let f1_projection = (!f1_ppm.is_empty()).then(|| Projection1DTrackDto {
        ppm_points: f1_ppm,
        intensities: f1_sky,
        label: Some(format!("{} F1 sky", session.f1_nucleus)),
    });

    Spectrum2DSummaryDto {
        id: session.dataset_id.clone(),
        loaded_path: session.source_path.to_string_lossy().into_owned(),
        name: session.title.clone(),
        folder_name: session.folder_name.clone(),
        title: (!session.title.trim().is_empty()).then(|| session.title.clone()),
        experiment: session.experiment_type.clone(),
        vendor: session.format.clone(),
        f2_nucleus: session.f2_nucleus.clone(),
        f1_nucleus: session.f1_nucleus.clone(),
        f2_mhz: session.f2_freq_mhz,
        f1_mhz: session.f1_freq_mhz,
        pulprog: session.pulprog.clone(),
        solvent: session.solvent.clone().unwrap_or_default(),
        rows_f1: session.processed.rows_f1,
        cols_f2: session.processed.cols_f2,
        f2_min_ppm,
        f2_max_ppm,
        f1_min_ppm,
        f1_max_ppm,
        noise_sigma: session.processed.noise_sigma,
        is_phase_edited: session.processed.is_phase_edited,
        base_level: 5.0 * eff_sigma,
        has_raw_fid: session.raw.is_some(),
        mip_levels: session.pyramid.num_levels(),
        f2_projection,
        f1_projection,
        cross_peaks: session.cross_peaks.clone(),
        recipe: DspRecipe2DDto::from(&session.recipe),
        f1_lp_enabled: session.recipe.f1_lp_enabled,
        f1_lp_order: session.recipe.f1_lp_order,
        f1_lp_points: session.recipe.f1_lp_points,
        warnings: session.warnings.clone(),
        elapsed_ms,
    }
}

/// Wraps an angle in degrees into the half-open interval `(-180.0, 180.0]`.
fn wrap_deg_half_open(deg: f64) -> f64 {
    let mut wrapped = deg.rem_euclid(360.0);
    if wrapped > 180.0 {
        wrapped -= 360.0;
    }
    if wrapped == 0.0 { 0.0 } else { wrapped }
}

/// Attaches a loaded 2D NMR dataset summary onto the active compound in [`EngineCore`] so
/// `list_compound_spectra` and `select_compound_spectrum` see it immediately.
pub fn attach_2d_summary_to_engine(engine: &mut EngineCore, summary: &Spectrum2DSummaryDto) {
    let nucleus = if summary.f1_nucleus.is_empty()
        || summary.f1_nucleus.eq_ignore_ascii_case(&summary.f2_nucleus)
    {
        summary.f2_nucleus.clone()
    } else {
        format!("{}-{}", summary.f2_nucleus, summary.f1_nucleus)
    };
    let loaded_path = summary.loaded_path.trim();
    let existing_id = (!loaded_path.is_empty()).then(|| {
        engine
            .extra_spectra
            .iter()
            .find(|r| {
                r.kind == CompoundSpectrumKind::Nmr2D
                    && r.source_path.as_deref() == Some(loaded_path)
                    // An archive holds many spectra under one path.
                    && (summary.folder_name.is_none() || r.folder_name == summary.folder_name)
            })
            .map(|r| r.id.clone())
    }).flatten();
    let id = existing_id.unwrap_or_else(|| summary.id.clone());
    let (raw_2d_blob, raw_2d_ext, session_folder_name) = engine
        .v05
        .inner
        .lock()
        .ok()
        .and_then(|g| {
            g.active_2d.as_ref().and_then(|s| {
                (s.dataset_id == summary.id).then(|| {
                    (
                        s.raw_2d_blob.clone(),
                        s.raw_2d_ext.clone(),
                        s.folder_name.clone(),
                    )
                })
            })
        })
        .unwrap_or((None, None, None));
    let folder_name = summary
        .folder_name
        .clone()
        .or(session_folder_name)
        .or_else(|| (!loaded_path.is_empty()).then_some(loaded_path).and_then(derive_folder_name));
    let title = summary
        .title
        .clone()
        .or_else(|| (!summary.name.trim().is_empty()).then(|| summary.name.clone()));
    let record = CompoundSpectrumRecord {
        id: id.clone(),
        name: summary.name.clone(),
        folder_name,
        title,
        kind: CompoundSpectrumKind::Nmr2D,
        nucleus,
        experiment: Some(summary.experiment.clone()),
        spectrometer_mhz: summary.f2_mhz,
        solvent: (!summary.solvent.trim().is_empty()).then(|| summary.solvent.clone()),
        pulprog: (!summary.pulprog.trim().is_empty()).then(|| summary.pulprog.clone()),
        vendor: summary.vendor.clone(),
        source_path: (!loaded_path.is_empty()).then(|| loaded_path.to_owned()),
        persisted: None,
        multiplets: Vec::new(),
        manual_peaks: Vec::new(),
        live_1d: None,
        raw_2d_blob,
        raw_2d_ext,
        raw_blob_key: None,
    };
    let _ = engine.attach_compound_spectrum(record);
    engine.set_loaded_2d(&id);
    engine.active_extra_spectrum_id = Some(id);
}

/// Attaches a loaded LC-MS / HRMS `.mzML` run summary onto the active compound in [`EngineCore`]
/// so `list_compound_spectra` and `select_compound_spectrum` see it immediately.
pub fn attach_mzml_summary_to_engine(engine: &mut EngineCore, summary: &MzmlSummaryDto) {
    let loaded_path = summary.loaded_path.trim();
    let existing_id = (!loaded_path.is_empty())
        .then(|| {
            engine
                .extra_spectra
                .iter()
                .find(|r| {
                    r.kind == CompoundSpectrumKind::LcMs
                        && r.source_path.as_deref() == Some(loaded_path)
                })
                .map(|r| r.id.clone())
        })
        .flatten();
    let id = existing_id.unwrap_or_else(|| summary.id.clone());
    let record = CompoundSpectrumRecord {
        id: id.clone(),
        name: summary.name.clone(),
        folder_name: (!loaded_path.is_empty())
            .then_some(loaded_path)
            .and_then(derive_folder_name),
        title: (!summary.name.trim().is_empty()).then(|| summary.name.clone()),
        kind: CompoundSpectrumKind::LcMs,
        nucleus: "LC-MS".to_owned(),
        experiment: Some("LC-MS".to_owned()),
        spectrometer_mhz: 0.0,
        solvent: None,
        pulprog: None,
        vendor: "mzml".to_owned(),
        source_path: (!loaded_path.is_empty()).then(|| loaded_path.to_owned()),
        persisted: None,
        multiplets: Vec::new(),
        manual_peaks: Vec::new(),
        live_1d: None,
        raw_2d_blob: None,
        raw_2d_ext: None,
        raw_blob_key: None,
    };
    let _ = engine.attach_compound_spectrum(record);
    engine.active_extra_spectrum_id = Some(id);
}

fn load_bruker_2d_into_session(
    b2d: Bruker2D,
    source_path: PathBuf,
    title_override: Option<String>,
    skip_auto_pick: bool,
    v05: &V05SessionState,
    started: Instant,
) -> Result<Spectrum2DSummaryDto, String> {
    let f2_sf = if b2d.acqus.bf1 > 0.0 {
        b2d.acqus.bf1
    } else {
        b2d.acqus.sfo1
    };
    let f1_sf = if b2d.acqu2s.bf1 > 0.0 {
        b2d.acqu2s.bf1
    } else {
        b2d.acqu2s.sfo1
    };
    let f2_nuc = {
        let n = normalize_nucleus(&b2d.acqus.nuc1);
        if n.is_empty() { "1H".to_owned() } else { n }
    };
    let f1_nuc = {
        let n = normalize_nucleus(&b2d.acqu2s.nuc1);
        if n.is_empty() {
            if b2d.experiment_type.is_homonuclear() {
                f2_nuc.clone()
            } else {
                "13C".to_owned()
            }
        } else {
            n
        }
    };
    let solvent = {
        let s = b2d.acqus.solvent.trim().trim_matches(['<', '>']);
        (!s.is_empty()).then(|| s.to_owned())
    };
    let pulprog = b2d.acqus.pulprog.trim().trim_matches(['<', '>']).to_owned();
    let (raw, recipe) = if b2d.ser.is_some() {
        let (mut raw_mat, mut rec) = RawMatrix2D::from_bruker2d(&b2d)
            .map_err(|e| format!("Bruker 2D raw matrix build failed: {e}"))?;
        let f2_carrier_ppm = {
            let c = b2d.acqus.carrier_ppm();
            if c.is_finite() { c } else { b2d.acqus.o1p }
        };
        let f1_carrier_ppm = if b2d.acqu2s.sfo1.is_finite()
            && b2d.acqu2s.sfo1 > 0.0
            && b2d.acqu2s.bf1.is_finite()
            && b2d.acqu2s.bf1 > 0.0
            && f1_sf.is_finite()
            && f1_sf > 0.0
        {
            ((b2d.acqu2s.sfo1 - b2d.acqu2s.bf1) * 1e6) / f1_sf
        } else {
            b2d.acqu2s.o1 / f1_sf
        };
        raw_mat.f2 = AxisParams2D::new(b2d.acqus.sw_hz, f2_sf, f2_carrier_ppm);
        raw_mat.f1 = AxisParams2D {
            reversed: raw_mat.f1.reversed,
            ..AxisParams2D::new(b2d.acqu2s.sw_hz, f1_sf, f1_carrier_ppm)
        };
        if let Some(row0) = b2d.ser.as_ref().and_then(|ser| ser.row(0)) {
            let effective_grpdly = analyze_digital_filter(&b2d.acqus, row0).effective_grpdly;
            if effective_grpdly.is_finite() {
                rec.group_delay_f2 = effective_grpdly;
                if b2d.procs.is_none() {
                    rec.f2_ph0_deg = wrap_deg_half_open(
                        -180.0 * effective_grpdly.max(0.0) + raw_mat.quad_f1.bruker_f2_ph0_offset(),
                    );
                }
            }
        }
        if b2d.experiment_type == Experiment2DType::HMBC {
            rec.magnitude_mode = true;
        }
        // TopSpin has left no phase to go by, and what the receiver added is not written anywhere.
        // A few degrees are within what can be told from the peaks.
        let off = |a: f64, b: f64| nmr_dsp::angle_diff_deg(a, b).abs();
        let mut guard = v05.inner.lock().map_err(|_| "v05 session lock poisoned".to_owned())?;
        let pipeline = &mut guard.pipeline_2d;
        if b2d.procs.is_none()
            && let Ok(Some(deg)) = pipeline.estimate_f2_phase(&raw_mat, &rec)
            && off(deg, rec.f2_ph0_deg) > 10.0
        {
            rec.f2_ph0_deg = deg;
        }
        if b2d.proc2s.is_none()
            && let Ok(Some((ph0, ph1))) = pipeline.estimate_f1_phase(&raw_mat, &rec)
        {
            let now = rec.effective_f1_phase(raw_mat.f1.sw_hz);
            if off(ph0, now.0) > 5.0 || off(ph0 + ph1, now.0 + now.1) > 5.0 {
                (rec.f1_ph0_deg, rec.f1_ph1_deg, rec.f1_phase_explicit) = (ph0, ph1, true);
            }
        }
        drop(guard);
        (Some(raw_mat), rec)
    } else {
        let quad = bruker_fn_mode_to_quad(b2d.fn_mode);
        let effective_grpdly = resolve_group_delay(&b2d.acqus).0;
        let f2_ph0_deg = if effective_grpdly.is_finite() && effective_grpdly > 0.0 {
            wrap_deg_half_open(-180.0 * effective_grpdly)
        } else {
            0.0
        };
        let rec = DspRecipe2D {
            magnitude_mode: matches!(quad, QuadMode2D::MagnitudeQF)
                || b2d.experiment_type == Experiment2DType::HMBC,
            group_delay_f2: effective_grpdly,
            f2_ph0_deg,
            fn_type: b2d.fn_type,
            nus_schedule: b2d.nus_schedule.clone(),
            in0_s: b2d.in0_s,
            initial_delay_half_dwell: b2d.initial_delay_half_dwell,
            ..DspRecipe2D::default()
        };
        (None, rec)
    };

    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let processed: Arc<Processed2D> = if let Some(mat) = b2d.processed {
        Arc::new(processed_2d_from_matrix(mat)?)
    } else if let Some(ref raw_mat) = raw {
        guard
            .pipeline_2d
            .process(raw_mat, &recipe)
            .map_err(|e| format!("2D Bruker processing failed: {e}"))?
    } else {
        return Err("Bruker 2D dataset contains neither ser nor 2rr data".to_owned());
    };
    let pyramid = Arc::new(
        TilePyramid2D::build(&processed.real, processed.rows_f1, processed.cols_f2)
            .map_err(|e| format!("2D tile pyramid build failed: {e}"))?,
    );
    let exp_label = experiment_2d_type_label(b2d.experiment_type).to_owned();
    let cross_peaks = if skip_auto_pick {
        Vec::new()
    } else {
        pick_default_2d_peaks(&processed, &exp_label, &f2_nuc, &f1_nuc)
    };
    let bruker_title = read_bruker_2d_title(&source_path);
    let folder_name = derive_folder_name(&source_path.to_string_lossy());
    let packaged = package_2d_source_blob(&source_path);
    let title = title_override
        .filter(|t| !t.trim().is_empty())
        .or(bruker_title)
        .or_else(|| folder_name.clone())
        .unwrap_or_else(|| {
            source_path
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("Bruker 2D")
                .to_owned()
        });
    let session = Loaded2DSession {
        dataset_id: format!("nmr2d_{}", Uuid::now_v7().simple()),
        source_path,
        format: "bruker_2d".to_owned(),
        title,
        folder_name,
        raw_2d_blob: packaged.as_ref().map(|(b, _)| b.clone()),
        raw_2d_ext: packaged.map(|(_, e)| e),
        experiment_type: exp_label,
        pulprog,
        f2_nucleus: f2_nuc,
        f1_nucleus: f1_nuc,
        f2_freq_mhz: f2_sf,
        f1_freq_mhz: f1_sf,
        solvent,
        raw,
        recipe,
        processed,
        pyramid,
        cross_peaks,
        warnings: b2d.warnings,
    };
    let summary = build_2d_summary(&session, started.elapsed().as_secs_f64() * 1000.0);
    let snap = Arc::new(session.clone());
    guard.active_2d = Some(session);
    drop(guard);
    v05.sync_nmr2_snapshot(Some(snap));
    Ok(summary)
}

fn load_varian_2d_into_session(
    v2d: Varian2D,
    source_path: PathBuf,
    title_override: Option<String>,
    skip_auto_pick: bool,
    v05: &V05SessionState,
    started: Instant,
) -> Result<Spectrum2DSummaryDto, String> {
    let partial_warning = v2d.is_partial().then(|| {
        format!(
            "partial Varian 2D acquisition: {}/{} rows acquired",
            v2d.acquired_rows, v2d.rows_f1
        )
    });
    let (rows, cols, data, quad, f2_reversed) = match v2d.quadrature {
        VarianQuadrature::States | VarianQuadrature::EchoAntiecho => {
            let st = v2d
                .to_states()
                .map_err(|e| format!("Varian 2D hypercomplex recombination failed: {e}"))?;
            (st.rows_f1, st.cols_f2, st.data, QuadMode2D::States, false)
        }
        VarianQuadrature::Tppi => (
            v2d.rows_f1,
            v2d.cols_f2,
            v2d.bruker_sign_data(),
            QuadMode2D::Tppi,
            false,
        ),
        VarianQuadrature::SinglePhase | VarianQuadrature::Other => {
            // Pass unconjugated `v2d.data` and reverse F2 via `f2.reversed = true` so
            // complex F1 `t1` modulation is not inverted by time-domain conjugation.
            (
                v2d.rows_f1,
                v2d.cols_f2,
                v2d.data,
                QuadMode2D::MagnitudeQF,
                true,
            )
        }
    };
    let f2_nuc = {
        let n = normalize_nucleus(&v2d.f2.nucleus);
        if n.is_empty() { "1H".to_owned() } else { n }
    };
    let f1_nuc = {
        let n = normalize_nucleus(&v2d.f1.nucleus);
        if n.is_empty() { "13C".to_owned() } else { n }
    };
    let pulprog = v2d.params.seqfil.trim().to_owned();
    let exp_type = classify_experiment_2d(&v2d.params.seqfil, &f2_nuc, &f1_nuc);
    let exp_label = experiment_2d_type_label(exp_type).to_owned();
    let mut f2_axis = AxisParams2D::new(v2d.f2.sw_hz, v2d.f2.ref_mhz, v2d.f2.carrier_ppm());
    f2_axis.reversed = f2_reversed;
    let raw = RawMatrix2D {
        rows,
        cols,
        data,
        quad_f1: quad,
        f2: f2_axis,
        f1: AxisParams2D::new(v2d.f1.sw_hz, v2d.f1.ref_mhz, v2d.f1.carrier_ppm()),
        pulprog: pulprog.clone(),
    };
    let recipe = DspRecipe2D {
        magnitude_mode: matches!(quad, QuadMode2D::MagnitudeQF)
            || exp_type == Experiment2DType::HMBC,
        ..DspRecipe2D::default()
    };
    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let processed = guard
        .pipeline_2d
        .process(&raw, &recipe)
        .map_err(|e| format!("2D Varian processing failed: {e}"))?;
    let pyramid = Arc::new(
        TilePyramid2D::build(&processed.real, processed.rows_f1, processed.cols_f2)
            .map_err(|e| format!("2D tile pyramid build failed: {e}"))?,
    );
    let cross_peaks = if skip_auto_pick {
        Vec::new()
    } else {
        pick_default_2d_peaks(&processed, &exp_label, &f2_nuc, &f1_nuc)
    };
    let folder_name = derive_folder_name(&source_path.to_string_lossy());
    let packaged = package_2d_source_blob(&source_path);
    let title = title_override
        .filter(|t| !t.trim().is_empty())
        .or_else(|| folder_name.clone())
        .unwrap_or_else(|| {
            source_path
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("Varian 2D")
                .to_owned()
        });
    let session = Loaded2DSession {
        dataset_id: format!("nmr2d_{}", Uuid::now_v7().simple()),
        source_path,
        format: "varian_2d".to_owned(),
        title,
        folder_name,
        raw_2d_blob: packaged.as_ref().map(|(b, _)| b.clone()),
        raw_2d_ext: packaged.map(|(_, e)| e),
        experiment_type: exp_label,
        pulprog,
        f2_nucleus: f2_nuc,
        f1_nucleus: f1_nuc,
        f2_freq_mhz: v2d.f2.ref_mhz,
        f1_freq_mhz: v2d.f1.ref_mhz,
        solvent: v2d.params.solvent.clone(),
        raw: Some(raw),
        recipe,
        processed,
        pyramid,
        cross_peaks,
        warnings: partial_warning.into_iter().collect(),
    };
    let summary = build_2d_summary(&session, started.elapsed().as_secs_f64() * 1000.0);
    let snap = Arc::new(session.clone());
    guard.active_2d = Some(session);
    drop(guard);
    v05.sync_nmr2_snapshot(Some(snap));
    Ok(summary)
}

fn load_nmrpipe_2d_into_session(
    pipe: NmrPipe2D,
    source_path: PathBuf,
    title_override: Option<String>,
    skip_auto_pick: bool,
    v05: &V05SessionState,
    started: Instant,
) -> Result<Spectrum2DSummaryDto, String> {
    let f2_nuc = {
        let n = normalize_nucleus(&pipe.header.f2.label);
        if n.is_empty() { "1H".to_owned() } else { n }
    };
    let f1_nuc = {
        let n = normalize_nucleus(&pipe.header.f1.label);
        if n.is_empty() { "13C".to_owned() } else { n }
    };
    let exp_label = if f2_nuc.eq_ignore_ascii_case(&f1_nuc) {
        "COSY".to_owned()
    } else {
        "HSQC".to_owned()
    };
    let processed = Arc::new(processed_2d_from_matrix(pipe.matrix)?);
    let pyramid = Arc::new(
        TilePyramid2D::build(&processed.real, processed.rows_f1, processed.cols_f2)
            .map_err(|e| format!("2D tile pyramid build failed: {e}"))?,
    );
    let cross_peaks = if skip_auto_pick {
        Vec::new()
    } else {
        pick_default_2d_peaks(&processed, &exp_label, &f2_nuc, &f1_nuc)
    };
    let folder_name = derive_folder_name(&source_path.to_string_lossy());
    let packaged = package_2d_source_blob(&source_path);
    let title = title_override
        .filter(|t| !t.trim().is_empty())
        .or_else(|| folder_name.clone())
        .unwrap_or_else(|| {
            source_path
                .file_stem()
                .or_else(|| source_path.file_name())
                .and_then(|n| n.to_str())
                .unwrap_or("NMRPipe 2D")
                .to_owned()
        });
    let session = Loaded2DSession {
        dataset_id: format!("nmr2d_{}", Uuid::now_v7().simple()),
        source_path,
        format: "nmrpipe_2d".to_owned(),
        title,
        folder_name,
        raw_2d_blob: packaged.as_ref().map(|(b, _)| b.clone()),
        raw_2d_ext: packaged.map(|(_, e)| e),
        experiment_type: exp_label,
        pulprog: String::new(),
        f2_nucleus: f2_nuc,
        f1_nucleus: f1_nuc,
        f2_freq_mhz: pipe.header.f2.obs_mhz,
        f1_freq_mhz: pipe.header.f1.obs_mhz,
        solvent: None,
        raw: None,
        recipe: DspRecipe2D::default(),
        processed,
        pyramid,
        cross_peaks,
        warnings: Vec::new(),
    };
    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let summary = build_2d_summary(&session, started.elapsed().as_secs_f64() * 1000.0);
    let snap = Arc::new(session.clone());
    guard.active_2d = Some(session);
    drop(guard);
    v05.sync_nmr2_snapshot(Some(snap));
    Ok(summary)
}

pub fn nmr_load_2d_spectrum_impl(
    raw_path: &str,
    v05: &V05SessionState,
) -> Result<Spectrum2DSummaryDto, String> {
    nmr_load_2d_spectrum_with_options_impl(raw_path, false, v05)
}

pub fn nmr_load_2d_spectrum_with_options_impl(
    raw_path: &str,
    skip_auto_pick: bool,
    v05: &V05SessionState,
) -> Result<Spectrum2DSummaryDto, String> {
    let started = Instant::now();
    let path = validate_existing_input_path(raw_path)?;

    // 0. ZIP archive containing Bruker 2D, Varian 2D, or NMRPipe 2D dataset (Issue #19).
    if path_is_file(&path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"))
    {
        let imported = crate::multi_spectra_import::load_multi_vendor_2d(&path)?;
        return match imported {
            crate::multi_spectra_import::ImportedSpectrum2D::Bruker { title, dataset, .. } => {
                load_bruker_2d_into_session(
                    *dataset,
                    path,
                    Some(title),
                    skip_auto_pick,
                    v05,
                    started,
                )
            }
            crate::multi_spectra_import::ImportedSpectrum2D::Varian { title, dataset, .. } => {
                load_varian_2d_into_session(
                    *dataset,
                    path,
                    Some(title),
                    skip_auto_pick,
                    v05,
                    started,
                )
            }
            crate::multi_spectra_import::ImportedSpectrum2D::NmrPipe { title, dataset, .. } => {
                load_nmrpipe_2d_into_session(
                    *dataset,
                    path,
                    Some(title),
                    skip_auto_pick,
                    v05,
                    started,
                )
            }
        };
    }

    // 1. Auto-detect Bruker 2D directory (or a file inside one).
    if let Some(bruker_dir) = find_bruker_2d_dir(&path) {
        let b2d = Bruker2D::read(&bruker_dir)
            .map_err(|e| format!("Bruker 2D read failed ({}): {e}", bruker_dir.display()))?;
        return load_bruker_2d_into_session(
            b2d,
            bruker_dir,
            None,
            skip_auto_pick,
            v05,
            started,
        );
    }

    // 2. Auto-detect Varian / Agilent 2D directory.
    if let Some(varian_dir) = find_varian_dir_for_2d(&path) {
        let v2d = Varian2D::read(&varian_dir)
            .map_err(|e| format!("Varian 2D read failed ({}): {e}", varian_dir.display()))?;
        return load_varian_2d_into_session(
            v2d,
            varian_dir,
            None,
            skip_auto_pick,
            v05,
            started,
        );
    }

    // 3. Auto-detect NMRPipe 2D file (`.ft2`, `.ft1`, `.fid`, etc.).
    if path_is_file(&path) {
        let pipe = NmrPipe2D::read(&path)
            .map_err(|e| format!("NMRPipe 2D read failed ({}): {e}", path.display()))?;
        return load_nmrpipe_2d_into_session(pipe, path, None, skip_auto_pick, v05, started);
    }

    Err(format!(
        "could not detect a Bruker 2D dir, Varian 2D dir, or NMRPipe 2D file at `{}`",
        path.display()
    ))
}

/// Top of the peak at a place of the open 2D spectrum: climbs to the highest point within the given
/// distance. Returns `(f2, f1, intensity)`, or the place itself when there is only noise.
pub fn nmr_2d_peak_at_impl(
    f2_ppm: f64,
    f1_ppm: f64,
    f2_reach: f64,
    f1_reach: f64,
    v05: &V05SessionState,
) -> Result<(f64, f64, f64), String> {
    if ![f2_ppm, f1_ppm, f2_reach, f1_reach].iter().all(|v| v.is_finite()) {
        return Err("place in the 2D spectrum must be finite".to_owned());
    }
    let guard = v05.inner.lock().map_err(|_| "v05 session lock poisoned".to_owned())?;
    let p = &guard.active_2d.as_ref().ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?.processed;
    let (rows, cols) = (p.rows_f1, p.cols_f2);
    if rows == 0 || cols == 0 {
        return Err("the 2D spectrum is empty".to_owned());
    }
    // Both axes run from high to low ppm.
    let nearest = |axis: &[f64], at: f64| {
        let k = axis.partition_point(|v| *v > at).min(axis.len() - 1);
        if k > 0 && (axis[k - 1] - at).abs() < (axis[k] - at).abs() { k - 1 } else { k }
    };
    let value = |r: usize, c: usize| p.real[r * cols + c];
    let (mut r, mut c) = (nearest(&p.f1_ppm_axis, f1_ppm), nearest(&p.f2_ppm_axis, f2_ppm));
    loop {
        let sign = value(r, c).signum();
        let mut best = (r, c);
        for rr in r.saturating_sub(1)..=(r + 1).min(rows - 1) {
            for cc in c.saturating_sub(1)..=(c + 1).min(cols - 1) {
                if (p.f1_ppm_axis[rr] - f1_ppm).abs() <= f1_reach.abs()
                    && (p.f2_ppm_axis[cc] - f2_ppm).abs() <= f2_reach.abs()
                    && value(rr, cc) * sign > value(best.0, best.1) * sign
                {
                    best = (rr, cc);
                }
            }
        }
        if best == (r, c) {
            break;
        }
        (r, c) = best;
    }
    let top = value(r, c);
    if !(top.abs() > 4.0 * effective_noise_sigma(p)) {
        return Ok((f2_ppm, f1_ppm, top));
    }
    // A parabola through the neighbours finds the top between two points.
    let between = |axis: &[f64], k: usize, low: f64, high: f64| {
        let bend = low - 2.0 * top + high;
        let shift = if bend.abs() > 1e-12 { (0.5 * (low - high) / bend).clamp(-0.5, 0.5) } else { 0.0 };
        let step = if shift < 0.0 { axis[k] - axis[k - 1] } else { axis[k + 1] - axis[k] };
        axis[k] + shift * step
    };
    let f2 = if c > 0 && c + 1 < cols { between(&p.f2_ppm_axis, c, value(r, c - 1), value(r, c + 1)) } else { p.f2_ppm_axis[c] };
    let f1 = if r > 0 && r + 1 < rows { between(&p.f1_ppm_axis, r, value(r - 1, c), value(r + 1, c)) } else { p.f1_ppm_axis[r] };
    Ok((f2, f1, top))
}

/// Clears all cross-peak markers on the active 2D NMR session and returns the updated summary.
pub fn nmr_clear_2d_peaks_impl(v05: &V05SessionState) -> Result<Spectrum2DSummaryDto, String> {
    let started = Instant::now();
    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let session = guard
        .active_2d
        .as_mut()
        .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
    session.cross_peaks.clear();
    Ok(build_2d_summary(
        session,
        started.elapsed().as_secs_f64() * 1000.0,
    ))
}

pub fn nmr_process_2d_spectrum_impl(
    recipe_patch: &Process2DSpectrumRequestDto,
    v05: &V05SessionState,
) -> Result<Spectrum2DSummaryDto, String> {
    let started = Instant::now();
    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;

    let (raw, recipe, exp_type, f2_nuc, f1_nuc) = {
        let session = guard
            .active_2d
            .as_ref()
            .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
        let raw = session.raw.clone().ok_or_else(|| {
            "loaded 2D spectrum contains only processed frequency-domain data (no raw FID/ser to reprocess)"
                .to_owned()
        })?;
        let merged = recipe_patch.apply_to(&session.recipe);
        (
            raw,
            merged,
            session.experiment_type.clone(),
            session.f2_nucleus.clone(),
            session.f1_nucleus.clone(),
        )
    };

    let processed = guard
        .pipeline_2d
        .process(&raw, &recipe)
        .map_err(|e| format!("2D processing failed: {e}"))?;
    let pyramid = Arc::new(
        TilePyramid2D::build(&processed.real, processed.rows_f1, processed.cols_f2)
            .map_err(|e| format!("2D tile pyramid build failed: {e}"))?,
    );
    let cross_peaks = pick_default_2d_peaks(&processed, &exp_type, &f2_nuc, &f1_nuc);

    let session = guard
        .active_2d
        .as_mut()
        .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
    session.recipe = recipe;
    session.processed = processed;
    session.pyramid = pyramid;
    session.cross_peaks = cross_peaks;
    let summary = build_2d_summary(
        session,
        started.elapsed().as_secs_f64() * 1000.0,
    );
    let snap = Arc::new(session.clone());
    drop(guard);
    v05.sync_nmr2_snapshot(Some(snap));
    Ok(summary)
}

/// Bring the active 2D spectrum back to a state it was in, processing it again if need be.
pub fn nmr_restore_2d_state(
    state: &State2D,
    v05: &V05SessionState,
) -> Result<Spectrum2DSummaryDto, String> {
    let started = Instant::now();
    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let inner = &mut *guard;
    let session = inner
        .active_2d
        .as_mut()
        .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
    if let Some(raw) = session.raw.as_ref().filter(|_| session.recipe != state.recipe) {
        let processed = inner
            .pipeline_2d
            .process(raw, &state.recipe)
            .map_err(|e| format!("2D processing failed: {e}"))?;
        session.pyramid = Arc::new(
            TilePyramid2D::build(&processed.real, processed.rows_f1, processed.cols_f2)
                .map_err(|e| format!("2D tile pyramid build failed: {e}"))?,
        );
        session.processed = processed;
        session.recipe = state.recipe.clone();
    }
    let sound = |p: &&CrossPeak2DDto| {
        [p.f2_ppm, p.f1_ppm, p.intensity, p.volume, p.snr].iter().all(|v| v.is_finite())
    };
    session.cross_peaks = state.cross_peaks.iter().filter(sound).take(10_000).cloned().collect();
    let summary = build_2d_summary(session, started.elapsed().as_secs_f64() * 1000.0);
    let snap = Arc::new(session.clone());
    drop(guard);
    v05.sync_nmr2_snapshot(Some(snap));
    Ok(summary)
}

/// Configures F1 Burg AR Linear Prediction on the active 2D NMR spectrum and reprocesses it.
///
/// Returns an error if no 2D spectrum is loaded or if the loaded 2D spectrum is already
/// frequency-domain processed (`2rr`/`.ft2`) with no raw time-domain `ser`/FID matrix.
pub fn nmr_set_2d_linear_prediction_impl(
    enabled: bool,
    order: usize,
    points: usize,
    v05: &V05SessionState,
) -> Result<Spectrum2DSummaryDto, String> {
    let started = Instant::now();
    let eff_order = if order == 0 {
        nmr_dsp::DEFAULT_LP_ORDER
    } else {
        order.clamp(1, nmr_dsp::MAX_LP_2D_ORDER)
    };
    let eff_points = if enabled {
        points.min(nmr_dsp::MAX_LP_2D_F1_POINTS)
    } else {
        0
    };

    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let (raw, mut recipe, exp_type, f2_nuc, f1_nuc) = {
        let session = guard
            .active_2d
            .as_ref()
            .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
        let raw = session.raw.clone().ok_or_else(|| {
            "2D linear prediction requires raw time-domain 2D data (ser/FID); loaded dataset is frequency-domain processed"
                .to_owned()
        })?;
        (
            raw,
            session.recipe.clone(),
            session.experiment_type.clone(),
            session.f2_nucleus.clone(),
            session.f1_nucleus.clone(),
        )
    };
    recipe.f1_lp_enabled = enabled;
    recipe.f1_lp_order = eff_order;
    recipe.f1_lp_points = eff_points;

    let processed = guard
        .pipeline_2d
        .process(&raw, &recipe)
        .map_err(|e| format!("2D linear prediction processing failed: {e}"))?;
    let pyramid = Arc::new(
        TilePyramid2D::build(&processed.real, processed.rows_f1, processed.cols_f2)
            .map_err(|e| format!("2D tile pyramid build failed: {e}"))?,
    );
    let cross_peaks = pick_default_2d_peaks(&processed, &exp_type, &f2_nuc, &f1_nuc);

    let session = guard
        .active_2d
        .as_mut()
        .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
    session.recipe = recipe;
    session.processed = processed;
    session.pyramid = pyramid;
    session.cross_peaks = cross_peaks;

    let summary = build_2d_summary(session, started.elapsed().as_secs_f64() * 1000.0);
    let snap = Arc::new(session.clone());
    drop(guard);
    v05.sync_nmr2_snapshot(Some(snap));
    Ok(summary)
}

/// Restores a 2D NMR dataset from an embedded `.chemz` raw binary blob (`.zip` or `.ft2`) into
/// `v05` using a private temporary directory that is deleted immediately after loading, without
/// exposing the temp path in `loaded_path`.
pub fn nmr_load_2d_from_blob_impl(
    blob: &[u8],
    ext: &str,
    folder_name: Option<String>,
    title: Option<String>,
    skip_auto_pick: bool,
    v05: &V05SessionState,
) -> Result<Spectrum2DSummaryDto, String> {
    if blob.is_empty() {
        return Err("embedded 2D raw blob is empty".to_owned());
    }
    if blob.len() > MAX_PACKAGED_2D_BLOB_BYTES {
        return Err(format!(
            "embedded 2D raw blob exceeds {} MiB limit",
            MAX_PACKAGED_2D_BLOB_BYTES / (1024 * 1024)
        ));
    }
    let clean_ext = ext
        .trim()
        .trim_start_matches('.')
        .to_ascii_lowercase();
    let safe_ext = match clean_ext.as_str() {
        "zip" | "ft2" | "dat" => clean_ext.as_str(),
        _ => "zip",
    };

    let tmp_dir = std::env::temp_dir().join(format!(
        "bondsmith-chemz-2d-{}-{}",
        std::process::id(),
        Uuid::now_v7().simple()
    ));
    #[allow(unused_mut)]
    let mut dir_builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt as _;
        dir_builder.mode(0o700);
    }
    dir_builder
        .create(&tmp_dir)
        .map_err(|e| format!("failed to create temp 2D dir: {e}"))?;
    let tmp_file = tmp_dir.join(format!("embedded_2d.{safe_ext}"));
    let write_res = fs::write(&tmp_file, blob);
    if let Err(e) = write_res {
        let _ = fs::remove_dir_all(&tmp_dir);
        return Err(format!("failed to stage embedded 2D blob: {e}"));
    }

    let load_res = nmr_load_2d_spectrum_with_options_impl(
        &tmp_file.to_string_lossy(),
        skip_auto_pick,
        v05,
    );
    let _ = fs::remove_dir_all(&tmp_dir);

    let mut summary = load_res?;
    // Sanitize temp path & restore clean folder_name/title/blob on active_2d session.
    summary.loaded_path.clear();
    if let Some(ref f) = folder_name {
        summary.folder_name = Some(f.clone());
    }
    if let Some(ref t) = title
        && !t.trim().is_empty()
    {
        summary.title = Some(t.clone());
        summary.name = t.clone();
    }
    if let Ok(mut guard) = v05.inner.lock()
        && let Some(ref mut sess) = guard.active_2d
    {
        sess.source_path = PathBuf::new();
        sess.folder_name = summary.folder_name.clone();
        if let Some(ref t) = summary.title {
            sess.title = t.clone();
        }
        sess.raw_2d_blob = Some(blob.to_vec());
        sess.raw_2d_ext = Some(safe_ext.to_owned());
        let snap = Arc::new(sess.clone());
        drop(guard);
        v05.sync_nmr2_snapshot(Some(snap));
    }
    Ok(summary)
}

#[derive(Debug, Default)]
struct ContourOverrides {
    base_level: Option<f64>,
    level_factor: Option<f64>,
    num_levels: Option<usize>,
    include_negative: Option<bool>,
    f2_min_ppm: Option<f64>,
    f2_max_ppm: Option<f64>,
    f1_min_ppm: Option<f64>,
    f1_max_ppm: Option<f64>,
    max_segments: Option<usize>,
}

fn build_contour_config_for_session(
    session: &Loaded2DSession,
    ov: &ContourOverrides,
) -> Result<ContourConfig2D, String> {
    let eff_sigma = effective_noise_sigma(&session.processed);
    let (full_f2_min, full_f2_max) = axis_bounds(&session.processed.f2_ppm_axis);
    let (full_f1_min, full_f1_max) = axis_bounds(&session.processed.f1_ppm_axis);

    let base = ov.base_level.unwrap_or(5.0 * eff_sigma);
    if !base.is_finite() || base <= 0.0 {
        return Err(format!("base_level must be finite and > 0 (got {base})"));
    }
    let levels = ov.num_levels.unwrap_or(16).clamp(1, MAX_CONTOUR_LEVELS);
    // Without a given step the levels are spread from the floor to just under the strongest peak,
    // so no peak is left with an empty middle.
    let factor = ov.level_factor.unwrap_or_else(|| {
        let top = 0.85 * session.processed.f2_sky_proj.iter().copied().fold(0.0, f64::max);
        #[allow(clippy::cast_precision_loss)]
        let steps = levels.saturating_sub(1).max(1) as f64;
        let spread = (top / base).powf(1.0 / steps);
        if spread.is_finite() { spread.max(1.08) } else { 1.4 }
    });
    if !factor.is_finite() || factor <= 1.0 {
        return Err(format!(
            "level_factor must be finite and > 1.0 (got {factor})"
        ));
    }
    let f2_lo = ov.f2_min_ppm.unwrap_or(full_f2_min);
    let f2_hi = ov.f2_max_ppm.unwrap_or(full_f2_max);
    let f1_lo = ov.f1_min_ppm.unwrap_or(full_f1_min);
    let f1_hi = ov.f1_max_ppm.unwrap_or(full_f1_max);
    if ![f2_lo, f2_hi, f1_lo, f1_hi].iter().all(|v| v.is_finite()) {
        return Err("viewport ppm bounds must be finite".to_owned());
    }
    let max_segs = ov
        .max_segments
        .unwrap_or(DEFAULT_MAX_SEGMENTS)
        .clamp(1_000, 500_000);

    Ok(ContourConfig2D {
        base_level: base,
        level_factor: factor,
        num_levels: levels,
        include_negative: ov
            .include_negative
            .unwrap_or(session.processed.is_phase_edited),
        f2_min_ppm: f2_lo.min(f2_hi),
        f2_max_ppm: f2_lo.max(f2_hi),
        f1_min_ppm: f1_lo.min(f1_hi),
        f1_max_ppm: f1_lo.max(f1_hi),
        max_segments: max_segs,
    })
}

/// Lock-free 2D `NMR2` frame renderer operating directly on an immutable [`Loaded2DSession`].
pub fn render_2d_frame_from_session(
    session: &Loaded2DSession,
    req: &Render2DFrameRequestDto,
) -> Result<Nmr2FrameResponseDto, String> {
    let started = Instant::now();

    let cfg = build_contour_config_for_session(
        session,
        &ContourOverrides {
            base_level: req.base_level,
            level_factor: req.level_factor,
            num_levels: req.num_levels,
            include_negative: req.include_negative,
            f2_min_ppm: req.f2_min_ppm,
            f2_max_ppm: req.f2_max_ppm,
            f1_min_ppm: req.f1_min_ppm,
            f1_max_ppm: req.f1_max_ppm,
            max_segments: req.max_segments,
        },
    )?;

    let (frame, stats) = session
        .pyramid
        .extract_contours(
            &session.processed.real,
            &session.processed.f2_ppm_axis,
            &session.processed.f1_ppm_axis,
            &cfg,
        )
        .map_err(|e| format!("2D contour extraction failed: {e}"))?;

    let nmr2_bytes = encode_nmr2(&frame).map_err(|e| format!("NMR2 encoding failed: {e}"))?;
    let total_segments = frame.total_segments();
    let has_negative = frame.levels.iter().any(|l| !l.is_positive);
    let mip_level = stats.mip_level;

    Ok(Nmr2FrameResponseDto {
        dataset_id: session.dataset_id.clone(),
        nmr2_base64: encode_base64(&nmr2_bytes),
        byte_length: nmr2_bytes.len(),
        level_count: frame.levels.len(),
        total_segments,
        has_negative,
        f2_min_ppm: frame.f2_min,
        f2_max_ppm: frame.f2_max,
        f1_min_ppm: frame.f1_min,
        f1_max_ppm: frame.f1_max,
        base_level: cfg.base_level,
        mip_level,
        stats: stats.into(),
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}


pub fn nmr_render_2d_frame_nmr2_impl(
    req: &Render2DFrameRequestDto,
    v05: &V05SessionState,
) -> Result<Nmr2FrameResponseDto, String> {
    if let Some(ref snaps) = v05.snapshots
        && let Some(res) = snaps.render_nmr2_frame(req)
    {
        return res;
    }
    let guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let session = guard
        .active_2d
        .as_ref()
        .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
    render_2d_frame_from_session(session, req)
}

pub fn nmr_pick_2d_peaks_impl(
    req: &Pick2DPeaksRequestDto,
    v05: &V05SessionState,
) -> Result<Pick2DPeaksResultDto, String> {
    let started = Instant::now();
    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let session = guard
        .active_2d
        .as_mut()
        .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;

    let sigma = req
        .noise_sigma
        .unwrap_or_else(|| effective_noise_sigma(&session.processed));
    if !sigma.is_finite() || sigma <= 0.0 {
        return Err(format!("noise_sigma must be finite and > 0 (got {sigma})"));
    }
    let min_snr = req.min_snr.unwrap_or(8.0);
    if !min_snr.is_finite() || min_snr < 0.0 {
        return Err(format!("min_snr must be finite and >= 0 (got {min_snr})"));
    }
    let homonuclear = is_homonuclear_experiment(
        &session.experiment_type,
        &session.f2_nucleus,
        &session.f1_nucleus,
    );
    let exclude_diagonal_ppm = req
        .exclude_diagonal_ppm
        .or_else(|| homonuclear.then_some(0.15));
    let max_peaks = req.max_peaks.unwrap_or(250).clamp(1, 2_000);

    let cfg = CrossPeakConfig2D {
        noise_sigma: sigma,
        min_snr,
        include_negative: req
            .include_negative
            .unwrap_or(session.processed.is_phase_edited),
        exclude_diagonal_ppm,
        max_peaks,
    };
    let raw_peaks = pick_cross_peaks_2d(
        &session.processed.real,
        session.processed.rows_f1,
        session.processed.cols_f2,
        &session.processed.f2_ppm_axis,
        &session.processed.f1_ppm_axis,
        &cfg,
    )
    .map_err(|e| format!("2D peak picking failed: {e}"))?;

    let peaks: Vec<CrossPeak2DDto> = raw_peaks
        .iter()
        .enumerate()
        .map(|(i, p)| adapt_cross_peak_2d(i, p))
        .collect();
    let positive_count = peaks.iter().filter(|p| !p.is_negative).count();
    let negative_count = peaks.len().saturating_sub(positive_count);
    let experiment = session.experiment_type.clone();
    session.cross_peaks = peaks.clone();
    Ok(Pick2DPeaksResultDto {
        experiment,
        peaks,
        positive_count,
        negative_count,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

pub fn nmr_auto_assign_2d_impl(
    engine: &EngineCore,
    v05: &V05SessionState,
    req: &AutoAssign2DRequestDto,
) -> Result<JointAssignmentReportDto, String> {
    let started = Instant::now();
    let (target_scene, target_compound_id) = match req
        .compound_id
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(wanted) if wanted != engine.active_compound_id() => {
            let slot = engine
                .slots
                .iter()
                .find(|s| s.id == wanted)
                .ok_or_else(|| format!("compound `{wanted}` not found in active study"))?;
            (&slot.scene, slot.id.as_str())
        }
        _ => (&engine.scene, engine.active_compound_id()),
    };

    if target_scene.atoms.is_empty() {
        return Err(
            "canvas is empty: draw or load a molecule before running 2D assignment".to_owned(),
        );
    }

    let predict_mol = scene_to_predict_molecule(target_scene);

    let active_1d_nuc = engine
        .bruker
        .as_ref()
        .map(|b| normalize_nucleus(&b.exp.acqus.nuc1))
        .unwrap_or_default();
    let active_1d_is_dept = engine.bruker.as_ref().is_some_and(|b| {
        b.exp
            .acqus
            .pulprog
            .to_ascii_lowercase()
            .contains("dept")
    });

    let proton_1d: Vec<ProtonSignalObs1D> = match &req.proton_1d {
        Some(list) => list.iter().map(Into::into).collect(),
        None if active_1d_nuc == "1H" => engine
            .multiplets
            .iter()
            .enumerate()
            .map(|(i, m)| ProtonSignalObs1D {
                id: m.label.clone().unwrap_or_else(|| format!("H{}", i + 1)),
                ppm: m.ppm_center,
                integral_h: m.n_h,
                multiplicity: (!m.multiplicity.trim().is_empty()).then(|| m.multiplicity.clone()),
            })
            .collect(),
        None => Vec::new(),
    };

    let carbon_1d: Vec<CarbonSignalObs1D> = match &req.carbon_1d {
        Some(list) => list.iter().map(Into::into).collect(),
        None if active_1d_nuc == "13C" => engine
            .multiplets
            .iter()
            .enumerate()
            .map(|(i, m)| CarbonSignalObs1D {
                id: m.label.clone().unwrap_or_else(|| format!("C{}", i + 1)),
                ppm: m.ppm_center,
                h_count_hint: None,
                is_ch2: active_1d_is_dept.then_some(m.raw_area < 0.0),
            })
            .collect(),
        None => Vec::new(),
    };

    let guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;

    let mut hsqc_multiplicity_edited = req.hsqc_multiplicity_edited.unwrap_or(false);
    let cross_peaks_2d: Vec<CrossPeakObs2D> = match &req.cross_peaks_2d {
        Some(list) => {
            if list.len() > 4_000 {
                return Err("cross_peaks_2d exceeds maximum of 4000 peaks".to_owned());
            }
            let mut out = Vec::with_capacity(list.len());
            for item in list {
                out.push(CrossPeakObs2D::try_from(item)?);
            }
            out
        }
        None => match guard.active_2d.as_ref() {
            Some(s) => {
                if s.processed.is_phase_edited {
                    hsqc_multiplicity_edited = true;
                }
                let kind_name = req
                    .experiment_kind_override
                    .as_deref()
                    .unwrap_or(s.experiment_type.as_str());
                let default_kind = parse_experiment_2d_kind(kind_name, None, Some("medium"))
                    .unwrap_or(Experiment2DKind::Hsqc { is_ch2: None });
                s.cross_peaks
                    .iter()
                    .map(|pk| {
                        let is_neg = pk.is_negative;
                        let kind = match default_kind {
                            Experiment2DKind::Hsqc { .. } => Experiment2DKind::Hsqc {
                                is_ch2: s.processed.is_phase_edited.then_some(is_neg),
                            },
                            Experiment2DKind::Noesy { .. } => Experiment2DKind::Noesy {
                                intensity_class: if pk.snr >= 40.0 {
                                    AssignNoeClass::Strong
                                } else if pk.snr >= 15.0 {
                                    AssignNoeClass::Medium
                                } else {
                                    AssignNoeClass::Weak
                                },
                            },
                            Experiment2DKind::Roesy { .. } => Experiment2DKind::Roesy {
                                intensity_class: if pk.snr >= 40.0 {
                                    AssignNoeClass::Strong
                                } else if pk.snr >= 15.0 {
                                    AssignNoeClass::Medium
                                } else {
                                    AssignNoeClass::Weak
                                },
                            },
                            other => other,
                        };
                        CrossPeakObs2D {
                            id: pk.id.clone(),
                            kind,
                            f2_ppm: pk.f2_ppm,
                            f1_ppm: pk.f1_ppm,
                            intensity: pk.intensity.abs(),
                            is_negative: is_neg,
                        }
                    })
                    .collect()
            }
            None => Vec::new(),
        },
    };

    let noe_distances_3d: Vec<NoeDistance3D> = match &req.noe_distances_3d {
        Some(list) => list.iter().map(Into::into).collect(),
        None => {
            let key = format!("compound:{target_compound_id}");
            let target_fp = predict_molecule_heavy_fingerprint(&predict_mol);
            guard
                .conformer_cache
                .get(&key)
                .filter(|cached| cached.scene_fingerprint == Some(target_fp))
                .and_then(|cached| {
                    let heavy_ids = cached.heavy_atom_ids.as_deref()?;
                    // Pass a wide finite cutoff (100 A) so multi-proton averaging and assign2d's
                    // 5.0-5.2 A weak-NOE window and >5.5 A hard-contradiction check see all pairs.
                    let raw_noes = compute_boltzmann_noe_distances(&cached.ensemble, 100.0);
                    Some(aggregate_heavy_noe_distances(&raw_noes, heavy_ids))
                })
                .unwrap_or_default()
        }
    };
    drop(guard);

    if proton_1d.is_empty() && carbon_1d.is_empty() && cross_peaks_2d.is_empty() {
        return Err(
            "no 1D or 2D NMR peaks provided or loaded in session for joint assignment".to_owned(),
        );
    }

    let dataset = JointNmrDataset {
        proton_1d,
        carbon_1d,
        cross_peaks_2d,
        noe_distances_3d,
        hsqc_multiplicity_edited,
    };

    let report = solve_joint_1d_2d_assignment(&predict_mol, &dataset);
    Ok(adapt_joint_assignment_report(
        report,
        started.elapsed().as_secs_f64() * 1000.0,
    ))
}

struct Export2DSpecOptions<'a> {
    title: Option<&'a str>,
    experiment_override: Option<&'a str>,
    width_pt: f64,
    height_pt: f64,
    pos_rgba: u32,
    neg_rgba: u32,
    gradient: bool,
    include_projections: bool,
    include_cross_peaks: bool,
}

/// Colour of a level at `t`, from 0 for the lowest to 1 for the highest, as on the screen.
fn gradient_rgba(color: u32, t: f64) -> u32 {
    let (to, k) = if t < 0.5 { (255.0, 0.62 * (1.0 - t * 2.0)) } else { (0.0, 0.6 * (t * 2.0 - 1.0)) };
    let [r, g, b, a] = color.to_be_bytes();
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let mix = |v: u8| (f64::from(v) + (to - f64::from(v)) * k).round() as u8;
    u32::from_be_bytes([mix(r), mix(g), mix(b), a])
}

fn build_2d_export_spec_from_session(
    session: &Loaded2DSession,
    contour_cfg: &ContourConfig2D,
    opts: &Export2DSpecOptions<'_>,
) -> Result<Spectrum2DExportSpec, String> {
    let (frame, _) = session
        .pyramid
        .extract_contours(
            &session.processed.real,
            &session.processed.f2_ppm_axis,
            &session.processed.f1_ppm_axis,
            contour_cfg,
        )
        .map_err(|e| format!("2D contour extraction for export failed: {e}"))?;

    let (lo, hi) = frame.levels.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), l| {
        (lo.min(l.level_value.abs()), hi.max(l.level_value.abs()))
    });
    let levels: Vec<ContourLevelPlot> = frame
        .levels
        .into_iter()
        .map(|l| ContourLevelPlot {
            is_positive: l.is_positive,
            rgba: (opts.gradient && hi > lo && lo > 0.0).then(|| {
                let color = if l.is_positive { opts.pos_rgba } else { opts.neg_rgba };
                gradient_rgba(color, (l.level_value.abs() / lo).ln() / (hi / lo).ln())
            }),
            segments: l.segments,
        })
        .collect();

    let f2_projection = opts.include_projections.then(|| {
        let (xs, ys) = decimate_projection(
            &session.processed.f2_ppm_axis,
            &session.processed.f2_sky_proj,
            MAX_PROJECTION_POINTS,
        );
        xs.into_iter().zip(ys).collect()
    });
    let f1_projection = opts.include_projections.then(|| {
        let (xs, ys) = decimate_projection(
            &session.processed.f1_ppm_axis,
            &session.processed.f1_sky_proj,
            MAX_PROJECTION_POINTS,
        );
        xs.into_iter().zip(ys).collect()
    });
    let cross_peaks = if opts.include_cross_peaks {
        session
            .cross_peaks
            .iter()
            .take(120)
            .map(|pk| CrossPeakLabel {
                f2_ppm: pk.f2_ppm,
                f1_ppm: pk.f1_ppm,
                label: pk
                    .label
                    .clone()
                    .unwrap_or_else(|| format!("{:.2}/{:.1}", pk.f2_ppm, pk.f1_ppm)),
            })
            .collect()
    } else {
        Vec::new()
    };

    let exp_name = opts
        .experiment_override
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or(session.experiment_type.as_str());

    Ok(Spectrum2DExportSpec {
        title: opts
            .title
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .unwrap_or(&session.title)
            .to_owned(),
        experiment_type: parse_render_experiment_2d(exp_name),
        f2_nucleus: session.f2_nucleus.clone(),
        f1_nucleus: session.f1_nucleus.clone(),
        f2_freq_mhz: if session.f2_freq_mhz > 0.0 {
            session.f2_freq_mhz
        } else {
            500.0
        },
        f1_freq_mhz: if session.f1_freq_mhz > 0.0 {
            session.f1_freq_mhz
        } else {
            125.77
        },
        solvent: session.solvent.clone(),
        f2_min_ppm: contour_cfg.f2_min_ppm,
        f2_max_ppm: contour_cfg.f2_max_ppm,
        f1_min_ppm: contour_cfg.f1_min_ppm,
        f1_max_ppm: contour_cfg.f1_max_ppm,
        width_pt: opts.width_pt,
        height_pt: opts.height_pt,
        positive_color_rgba: opts.pos_rgba,
        negative_color_rgba: opts.neg_rgba,
        levels,
        f2_projection,
        f1_projection,
        cross_peaks,
    })
}

pub fn nmr_export_2d_figure_impl(
    req: &Export2DFigureRequestDto,
    v05: &V05SessionState,
) -> Result<Export2DFigureResultDto, String> {
    let started = Instant::now();
    let fmt = req.format.trim().to_ascii_lowercase();
    if !matches!(fmt.as_str(), "svg" | "pdf") {
        return Err(format!(
            "unsupported 2D export format `{}` (expected \"svg\" or \"pdf\")",
            req.format
        ));
    }
    let out_path = match req.path.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(raw) => Some(validate_output_file_path(raw, &[fmt.as_str()], &fmt)?),
        None => None,
    };

    let width_pt = req.width_pt.unwrap_or(520.0);
    let height_pt = req.height_pt.unwrap_or(420.0);
    if !(160.0..=20_000.0).contains(&width_pt) || !(140.0..=20_000.0).contains(&height_pt) {
        return Err(format!(
            "invalid 2D figure dimensions {width_pt}x{height_pt} pt"
        ));
    }

    let spec = {
        let guard = v05
            .inner
            .lock()
            .map_err(|_| "v05 session lock poisoned".to_owned())?;
        let session = guard
            .active_2d
            .as_ref()
            .ok_or_else(|| "no 2D NMR spectrum loaded".to_owned())?;
        let contour_cfg = build_contour_config_for_session(
            session,
            &ContourOverrides {
                base_level: req.base_level,
                level_factor: req.level_factor,
                num_levels: req.num_levels,
                include_negative: req.include_negative,
                f2_min_ppm: req.f2_min_ppm,
                f2_max_ppm: req.f2_max_ppm,
                f1_min_ppm: req.f1_min_ppm,
                f1_max_ppm: req.f1_max_ppm,
                max_segments: Some(DEFAULT_MAX_SEGMENTS),
            },
        )?;
        let pos_rgba =
            parse_rgba_or_default(req.positive_color.as_deref(), DEFAULT_POS_CONTOUR_RGBA);
        let neg_rgba =
            parse_rgba_or_default(req.negative_color.as_deref(), DEFAULT_NEG_CONTOUR_RGBA);
        build_2d_export_spec_from_session(
            session,
            &contour_cfg,
            &Export2DSpecOptions {
                title: req.title.as_deref(),
                experiment_override: req.experiment.as_deref(),
                width_pt,
                height_pt,
                pos_rgba,
                neg_rgba,
                gradient: req.gradient.unwrap_or(false),
                include_projections: req.include_projections.unwrap_or(true),
                include_cross_peaks: req.include_cross_peak_labels.unwrap_or(true),
            },
        )?
    };

    let (svg, bytes) = if fmt == "svg" {
        let rendered =
            render_spectrum_2d_svg(&spec).map_err(|e| format!("2D SVG render failed: {e}"))?;
        let bytes = rendered.as_bytes().to_vec();
        (Some(rendered), bytes)
    } else {
        let bytes =
            render_spectrum_2d_pdf(&spec).map_err(|e| format!("2D PDF render failed: {e}"))?;
        (None, bytes)
    };

    let saved_path = if let Some(ref p) = out_path {
        symlink_safe_atomic_write(p, &bytes)?;
        Some(p.to_string_lossy().into_owned())
    } else {
        None
    };

    let message = match &saved_path {
        Some(p) => format!(
            "Exported 2D NMR {} ({} bytes) to {p}",
            fmt.to_ascii_uppercase(),
            bytes.len()
        ),
        None => format!(
            "Rendered 2D NMR {} ({} bytes)",
            fmt.to_ascii_uppercase(),
            bytes.len()
        ),
    };

    Ok(Export2DFigureResultDto {
        ok: true,
        message,
        path: saved_path,
        format: fmt,
        svg,
        bytes_base64: Some(encode_base64(&bytes)),
        bytes_written: bytes.len(),
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// -----------------------------------------------------------------------------
// 1D Advanced NMR & Batch Implementations
// -----------------------------------------------------------------------------

pub fn nmr_deconvolve_region_impl(
    req: &DeconvRegionRequestDto,
    fallback: Option<&Active1DArrays>,
) -> Result<DeconvResultDto, String> {
    let started = Instant::now();
    if !req.ppm_high.is_finite() || !req.ppm_low.is_finite() {
        return Err("deconvolution region ppm bounds must be finite".to_owned());
    }
    let (ppm_axis, spectrum, default_sfo1): (&[f64], &[f64], f64) =
        match (req.ppm_axis.as_deref(), req.spectrum.as_deref()) {
            (Some(x), Some(y)) => (x, y, 0.0),
            (None, None) => {
                let fb = fallback.ok_or_else(|| {
                    "no 1D spectrum provided in request or loaded in active session".to_owned()
                })?;
                (&fb.ppm_axis, &fb.real, fb.sf_mhz)
            }
            _ => {
                return Err(
                    "both `ppm_axis` and `spectrum` must be provided together (or both omitted to use active 1D)"
                        .to_owned(),
                );
            }
        };

    if ppm_axis.is_empty() || spectrum.is_empty() {
        return Err("input 1D spectrum arrays must not be empty".to_owned());
    }
    if ppm_axis.len() != spectrum.len() {
        return Err(format!(
            "ppm_axis length ({}) does not match spectrum length ({})",
            ppm_axis.len(),
            spectrum.len()
        ));
    }
    if ppm_axis.len() > MAX_1D_IPC_POINTS {
        return Err(format!(
            "1D spectrum length {} exceeds safety limit of {MAX_1D_IPC_POINTS}",
            ppm_axis.len()
        ));
    }

    let model = parse_line_shape_model(req.model.as_deref())?;
    let max_peaks = req.max_peaks.unwrap_or(12).clamp(1, MAX_DECONV_PEAKS);
    let min_snr = req.min_snr.unwrap_or(5.0);
    if !min_snr.is_finite() || min_snr <= 0.0 {
        return Err(format!("min_snr must be finite and > 0 (got {min_snr})"));
    }
    let max_iterations = req.max_iterations.unwrap_or(60).clamp(1, 500);
    let sfo1_mhz = req.sfo1_mhz.unwrap_or(default_sfo1);
    if !sfo1_mhz.is_finite() || sfo1_mhz < 0.0 {
        return Err(format!(
            "sfo1_mhz must be finite and >= 0 (got {sfo1_mhz})"
        ));
    }

    let cfg = DeconvConfig {
        model,
        max_peaks,
        min_snr,
        max_iterations,
        sfo1_mhz,
    };
    let result = deconvolve_region(ppm_axis, spectrum, (req.ppm_low, req.ppm_high), &cfg);
    let (lo, hi) = (req.ppm_low.min(req.ppm_high), req.ppm_low.max(req.ppm_high));
    let (region_ppm_axis, region_spec): (Vec<f64>, Vec<f64>) = ppm_axis
        .iter()
        .zip(spectrum)
        .filter_map(|(&x, &y)| (x.is_finite() && x >= lo && x <= hi).then_some((x, y)))
        .unzip();
    let subtraction = req
        .subtract_windows
        .as_deref()
        .filter(|w| !w.is_empty())
        .map(|windows| {
            let pairs: Vec<(f64, f64)> = windows.iter().map(|&[a, b]| (a, b)).collect();
            subtract_components_in_windows(
                &region_ppm_axis,
                &region_spec,
                &result.components,
                &pairs,
            )
        });
    Ok(adapt_deconv_result(
        result,
        region_ppm_axis,
        subtraction,
        started.elapsed().as_secs_f64() * 1000.0,
    ))
}

pub fn nmr_detect_impurities_impl(
    req: &DetectImpuritiesRequestDto,
    fallback: Option<&Active1DImpurityContext>,
) -> Result<DetectImpuritiesResultDto, String> {
    let started = Instant::now();
    let solvent = req
        .solvent
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .or_else(|| {
            fallback
                .map(|f| f.solvent.clone())
                .filter(|s| !s.is_empty())
        })
        .unwrap_or_else(|| "CDCl3".to_owned());

    let nucleus = req
        .nucleus
        .as_deref()
        .map(normalize_nucleus)
        .filter(|s| !s.is_empty())
        .or_else(|| fallback.map(|f| f.nucleus.clone()))
        .unwrap_or_else(|| "1H".to_owned());

    let default_tol = if nucleus.eq_ignore_ascii_case("13C") {
        0.50
    } else {
        0.05
    };
    let tol = req.tolerance_ppm.unwrap_or(default_tol);
    if !tol.is_finite() || tol <= 0.0 || tol > 10.0 {
        return Err(format!(
            "tolerance_ppm must be finite and in (0, 10] (got {tol})"
        ));
    }

    let peaks: Vec<Peak1D> = match &req.peaks {
        Some(list) => {
            if list.len() > MAX_IPC_PEAKS {
                return Err(format!(
                    "peaks length {} exceeds safety limit of {MAX_IPC_PEAKS}",
                    list.len()
                ));
            }
            list.iter()
                .enumerate()
                .map(|(i, p)| Peak1D {
                    index: p.index.unwrap_or(i),
                    ppm: p.ppm,
                    hz_unrounded: p.ppm * 500.0,
                    intensity: p.intensity,
                    snr: p.snr.unwrap_or(20.0),
                })
                .collect()
        }
        None => fallback
            .map(|f| f.peaks.clone())
            .ok_or_else(|| "no 1D peaks supplied and no active 1D spectrum loaded".to_owned())?,
    };

    let mut raw_matches = detect_trace_impurities(&peaks, &solvent, &nucleus, tol);
    if let Some(min_conf) = req.min_confidence {
        if !min_conf.is_finite() || !(0.0..=1.0).contains(&min_conf) {
            return Err(format!(
                "min_confidence must be finite and within 0.0..=1.0 (got {min_conf})"
            ));
        }
        raw_matches.retain(|m| m.confidence >= min_conf);
    }

    let exclusion_windows: Vec<[f64; 2]> = match req.min_confidence {
        Some(min_conf) => impurity_exclusion_windows_with_options(&raw_matches, min_conf, None),
        None => impurity_exclusion_windows(&raw_matches),
    }
    .into_iter()
    .map(|(lo, hi)| [lo, hi])
    .collect();

    let canonical_solvent = nmr_dsp::parse_solvent(&solvent)
        .map(|s| solvent_canonical_label(s).to_owned())
        .unwrap_or(solvent);
    let matches = raw_matches.iter().map(adapt_impurity_match).collect();

    Ok(DetectImpuritiesResultDto {
        solvent: canonical_solvent,
        nucleus,
        matches,
        exclusion_windows,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

pub fn nmr_compute_qnmr_impl(req: &QnmrRequestDto) -> Result<QnmrResult, String> {
    if req.analyte.signals.is_empty() {
        return Err("qNMR requires at least one analyte signal".to_owned());
    }
    if req.analyte.signals.len() > 256 {
        return Err("qNMR signal count exceeds safety limit of 256".to_owned());
    }
    let input = QnmrInput {
        mode: req.mode.clone(),
        analyte: req.analyte.clone(),
        d1_s: req.d1_s,
        aq_s: req.aq_s,
        estimated_t1_s: req.estimated_t1_s,
        flip_angle_deg: req.flip_angle_deg,
    };
    compute_qnmr_purity_with_input(&input).map_err(|e| format!("qNMR failed: {e}"))
}

pub fn nmr_fit_pseudo2d_impl(req: &Pseudo2DRequestDto) -> Result<Pseudo2DResultDto, String> {
    match req {
        Pseudo2DRequestDto::T1 {
            delays_s,
            intensities,
        } => {
            if delays_s.len() > MAX_SERIES_POINTS || intensities.len() > MAX_SERIES_POINTS {
                return Err(format!(
                    "T1 series exceeds safety limit of {MAX_SERIES_POINTS} points"
                ));
            }
            fit_t1_inversion_recovery(delays_s, intensities)
                .map(Into::into)
                .map_err(|e| format!("T1 fit failed: {e}"))
        }
        Pseudo2DRequestDto::T2 {
            echo_times_s,
            intensities,
        } => {
            if echo_times_s.len() > MAX_SERIES_POINTS || intensities.len() > MAX_SERIES_POINTS {
                return Err(format!(
                    "T2 series exceeds safety limit of {MAX_SERIES_POINTS} points"
                ));
            }
            fit_t2_cpmg(echo_times_s, intensities)
                .map(Into::into)
                .map_err(|e| format!("T2 fit failed: {e}"))
        }
        Pseudo2DRequestDto::Dosy {
            grad_strengths_t_per_m,
            intensities,
            params,
        } => {
            if grad_strengths_t_per_m.len() > MAX_SERIES_POINTS
                || intensities.len() > MAX_SERIES_POINTS
            {
                return Err(format!(
                    "DOSY series exceeds safety limit of {MAX_SERIES_POINTS} points"
                ));
            }
            fit_dosy_stejskal_tanner(grad_strengths_t_per_m, intensities, *params)
                .map(Into::into)
                .map_err(|e| format!("DOSY fit failed: {e}"))
        }
        Pseudo2DRequestDto::Kinetics {
            times_s,
            reactant_areas,
            product_areas,
        } => {
            if times_s.len() > MAX_SERIES_POINTS
                || reactant_areas.len() > MAX_SERIES_POINTS
                || product_areas.len() > MAX_SERIES_POINTS
            {
                return Err(format!(
                    "kinetics series exceeds safety limit of {MAX_SERIES_POINTS} points"
                ));
            }
            fit_reaction_kinetics(times_s, reactant_areas, product_areas)
                .map(Into::into)
                .map_err(|e| format!("kinetics fit failed: {e}"))
        }
    }
}

#[derive(Debug, Clone)]
enum BatchTarget {
    Bruker1D(PathBuf),
    Bruker2D(PathBuf),
    Varian1D(PathBuf),
    Varian2D(PathBuf),
    JeolJdf(PathBuf),
    Magritek1D(PathBuf),
    JcampDx(PathBuf),
}

fn is_bruker_1d_dir(dir: &Path) -> bool {
    if !path_is_dir(dir) || is_2d_experiment_dir(dir) {
        return false;
    }
    if find_file_case_insensitive(dir, "acqus").is_none() {
        return false;
    }
    if find_file_case_insensitive(dir, "fid").is_some() {
        return true;
    }
    let pdata = dir.join("pdata");
    if let Ok(rd) = fs::read_dir(pdata) {
        for entry in rd.filter_map(Result::ok) {
            let p = entry.path();
            if path_is_dir(&p)
                && find_file_case_insensitive(&p, "1r").is_some()
                && find_file_case_insensitive(&p, "procs").is_some()
            {
                return true;
            }
        }
    }
    false
}

fn is_varian_dir(dir: &Path) -> bool {
    path_is_dir(dir)
        && find_file_case_insensitive(dir, "procpar").is_some()
        && find_file_case_insensitive(dir, "fid").is_some()
}

fn is_varian_2d_dir(dir: &Path) -> bool {
    if !is_varian_dir(dir) {
        return false;
    }
    let Some(procpar_path) = find_file_case_insensitive(dir, "procpar") else {
        return false;
    };
    let Ok(meta) = fs::metadata(&procpar_path) else {
        return false;
    };
    if meta.len() > spectra_io::varian::MAX_PROCPAR_BYTES as u64 {
        return false;
    }
    let Ok(text) = fs::read_to_string(&procpar_path) else {
        return false;
    };
    let Ok(params) = spectra_io::varian::parse_procpar(&text) else {
        return false;
    };
    params
        .raw
        .get("ni")
        .and_then(|vals| vals.first())
        .and_then(|s| s.parse::<f64>().ok())
        .is_some_and(|ni| ni.is_finite() && ni >= 2.0)
}

fn is_magritek_dir(dir: &Path) -> bool {
    path_is_dir(dir) && find_file_case_insensitive(dir, "acqu.par").is_some()
}

fn scan_batch_targets(
    dir: &Path,
    depth: usize,
    max_targets: usize,
    visited_dirs: &mut usize,
    out: &mut Vec<BatchTarget>,
    truncated: &mut bool,
) {
    if depth > MAX_BATCH_SCAN_DEPTH || *visited_dirs >= MAX_BATCH_VISITED_DIRS {
        return;
    }
    if out.len() >= max_targets {
        *truncated = true;
        return;
    }
    if fs::symlink_metadata(dir).is_ok_and(|m| m.file_type().is_symlink()) {
        return;
    }
    *visited_dirs += 1;

    if is_2d_experiment_dir(dir) {
        out.push(BatchTarget::Bruker2D(dir.to_path_buf()));
        return;
    }
    if is_bruker_1d_dir(dir) {
        out.push(BatchTarget::Bruker1D(dir.to_path_buf()));
        return;
    }
    if is_varian_2d_dir(dir) {
        out.push(BatchTarget::Varian2D(dir.to_path_buf()));
        return;
    }
    if is_varian_dir(dir) {
        out.push(BatchTarget::Varian1D(dir.to_path_buf()));
        return;
    }
    if is_magritek_dir(dir) {
        out.push(BatchTarget::Magritek1D(dir.to_path_buf()));
        return;
    }

    let Ok(rd) = fs::read_dir(dir) else {
        return;
    };
    let mut entries: Vec<PathBuf> = rd
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| !n.starts_with('.') && n != "__MACOSX" && n != "pdata")
        })
        .collect();
    entries.sort();

    let mut subdirs = Vec::new();
    for entry in entries {
        if fs::symlink_metadata(&entry).is_ok_and(|m| m.file_type().is_symlink()) {
            continue;
        }
        let entry_meta = fs::metadata(&entry).ok();
        if entry_meta.as_ref().is_some_and(|m| m.is_dir()) {
            subdirs.push(entry);
        } else if entry_meta.as_ref().is_some_and(|m| m.is_file()) {
            let ext = entry
                .extension()
                .and_then(|e| e.to_str())
                .map(str::to_ascii_lowercase);
            match ext.as_deref() {
                Some("jdf") => {
                    if out.len() >= max_targets {
                        *truncated = true;
                        return;
                    }
                    out.push(BatchTarget::JeolJdf(entry));
                }
                Some("jdx" | "dx" | "jcamp") => {
                    if out.len() >= max_targets {
                        *truncated = true;
                        return;
                    }
                    out.push(BatchTarget::JcampDx(entry));
                }
                _ => {}
            }
        }
    }

    for sub in subdirs {
        if out.len() >= max_targets {
            *truncated = true;
            return;
        }
        scan_batch_targets(&sub, depth + 1, max_targets, visited_dirs, out, truncated);
    }
}

fn process_raw_fid_in_memory(
    fid: &[Complex64],
    sw_hz: f64,
    sf_mhz: f64,
    offset_ppm: f64,
    solvent: &str,
    digital_filter_pts: Option<f64>,
    auto_phase_and_baseline: bool,
) -> Result<Vec<f64>, String> {
    if fid.len() < 8 {
        return Err("FID has fewer than 8 complex points".to_owned());
    }
    if !sw_hz.is_finite() || sw_hz <= 0.0 {
        return Err(format!("invalid sweep width {sw_hz} Hz"));
    }
    let eff_sf = if sf_mhz.is_finite() && sf_mhz > 0.0 {
        sf_mhz
    } else {
        500.0
    };
    let mut work = fid.to_vec();
    let _ = remove_dc_offset(&mut work, true);
    apply_apodization(&mut work, sw_hz, Apodization::Em { lb_hz: 0.3 });
    apply_first_point_scale(&mut work, 0.5);

    let si = work
        .len()
        .saturating_mul(2)
        .clamp(64, 262_144)
        .next_power_of_two();
    let mut fft = FftCache::new();
    let mut spec = fft.bruker_spectrum(&work, si);
    if let Some(gd) = digital_filter_pts
        && gd.is_finite()
        && gd > 0.0
    {
        apply_post_fft_group_delay_phase(&mut spec, gd);
    }
    if auto_phase_and_baseline {
        let ap_cfg = AutoPhaseConfig {
            pulprog: String::new(),
            solvent: solvent.to_owned(),
            temp_k: Some(298.15),
            offset_ppm,
            sw_hz,
            sf_mhz: eff_sf,
            pivot_frac: 0.0,
            force_method: None,
            water_mask_ppm: None,
        };
        let ap = auto_phase(&spec, &ap_cfg);
        let mut real = phase_real(&spec, ap.params);
        subtract_baseline_in_place(
            &mut real,
            BaselineMethod::ArPls {
                lambda: None,
                ratio: 1e-3,
                max_iter: 20,
            },
        );
        Ok(real)
    } else {
        Ok(spec.iter().map(|z| z.re).collect())
    }
}

fn pick_peaks_from_nonuniform_or_uniform(
    ppm_axis: &[f64],
    real: &[f64],
    sf_mhz: f64,
    solvent: &str,
    nucleus: &str,
) -> Vec<Peak1D> {
    let n = ppm_axis.len().min(real.len());
    if n < 3 {
        return Vec::new();
    }
    let hi = ppm_axis[0].max(ppm_axis[n - 1]);
    let lo = ppm_axis[0].min(ppm_axis[n - 1]);
    let sw_ppm = (hi - lo).abs();
    let eff_sf = if sf_mhz.is_finite() && sf_mhz > 0.0 {
        sf_mhz
    } else if nucleus.eq_ignore_ascii_case("13C") {
        125.77
    } else {
        500.0
    };
    let sw_hz = sw_ppm * eff_sf;
    if sw_hz > 0.0 && ppm_axis[0] > ppm_axis[n - 1] {
        let cfg = MultipletConfig {
            exclude_solvent_and_ref: false,
            nucleus: Some(nucleus.to_owned()),
            ..MultipletConfig::default()
        };
        let picked = pick_peaks_1d(&real[..n], hi, sw_hz, eff_sf, solvent, &cfg);
        if !picked.is_empty() {
            return picked;
        }
    }
    let mut sorted_abs: Vec<f64> = real[..n]
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .map(f64::abs)
        .collect();
    if sorted_abs.is_empty() {
        return Vec::new();
    }
    let mid = sorted_abs.len() / 2;
    let med = *sorted_abs.select_nth_unstable_by(mid, f64::total_cmp).1;
    let sigma = (1.4826 * med).max(1e-12);
    let max_val = real[..n]
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0_f64, f64::max);
    let floor = (sigma * 6.0).max(max_val * 0.02);

    let mut out = Vec::new();
    for i in 1..(n - 1) {
        let v = real[i];
        if v.is_finite() && v > floor && v >= real[i - 1] && v > real[i + 1] {
            out.push(Peak1D {
                index: i,
                ppm: ppm_axis[i],
                hz_unrounded: ppm_axis[i] * eff_sf,
                intensity: v,
                snr: v / sigma,
            });
        }
    }
    out
}

struct BatchProcessed1D {
    vendor: &'static str,
    name: String,
    nucleus: String,
    spectrometer_mhz: f64,
    solvent: Option<String>,
    pulse_program: Option<String>,
    experiment_2d_type: Option<Experiment2DType>,
    ppm_axis: Vec<f64>,
    real: Vec<f64>,
    live_session: Option<LoadedBrukerSession>,
}

struct BatchLiveSessionInput<'a> {
    spectrum_id: &'a str,
    path: &'a Path,
    vendor: DetectedVendorFormat,
    title: &'a str,
    nucleus: &'a str,
    spectrometer_mhz: f64,
    solvent: Option<String>,
    pulse_program: Option<String>,
    ppm_axis: &'a [f64],
    real: &'a [f64],
}

fn build_batch_live_session_from_arrays(
    input: BatchLiveSessionInput<'_>,
    pipeline: &mut Pipeline1D,
) -> Option<LoadedBrukerSession> {
    if input.ppm_axis.len() < 2 || input.ppm_axis.len() != input.real.len() {
        return None;
    }
    let sf = if input.spectrometer_mhz.is_finite() && input.spectrometer_mhz > 0.0 {
        input.spectrometer_mhz
    } else if input.nucleus.eq_ignore_ascii_case("13C") {
        125.77
    } else {
        500.0
    };
    let hi = input.ppm_axis[0].max(input.ppm_axis[input.ppm_axis.len() - 1]);
    let lo = input.ppm_axis[0].min(input.ppm_axis[input.ppm_axis.len() - 1]);
    let imported = ImportedSpectrum1D {
        vendor: input.vendor,
        title: input.title.to_owned(),
        nucleus: input.nucleus.to_owned(),
        spectrometer_mhz: sf,
        solvent: input.solvent,
        ppm_axis: input.ppm_axis.to_vec(),
        intensities: input.real.to_vec(),
        is_frequency_domain: true,
        raw_fid_re: None,
        raw_fid_im: None,
        sweep_width_hz: Some((hi - lo).abs() * sf),
        o1p_ppm: Some(0.5 * (hi + lo)),
        pulprog: input.pulse_program,
        te_kelvin: Some(298.15),
        source_label: format!("Batch · {}", input.title),
    };
    let (exp, is_processed_only) = imported_spectrum_to_bruker_compat(&imported, input.path).ok()?;
    let mut recipe = DspRecipe1D::for_experiment(&exp);
    if is_processed_only {
        recipe.baseline = BaselineMethod::None;
        recipe.auto_reference = false;
    }
    let processed = pipeline.process_bruker(&exp, &recipe).ok()?;
    let last_arpls_log10_lambda = if processed.baseline.lambda > 0.0 {
        processed.baseline.lambda.log10().clamp(3.0, 9.0)
    } else {
        6.0
    };
    Some(LoadedBrukerSession {
        path: input.path.to_path_buf(),
        from_archive: false,
        name: input.title.to_owned(),
        folder_name: derive_folder_name(&input.path.to_string_lossy()),
        title: (!input.title.trim().is_empty()).then(|| input.title.to_owned()),
        spectrum_id: input.spectrum_id.to_owned(),
        exp,
        recipe,
        processed,
        last_arpls_log10_lambda,
        zf_factor: 1,
        manual_baseline_knots_ppm: Vec::new(),
        raw_files: BTreeMap::new(),
        temp_dir: None,
    })
}

fn process_batch_target(
    target: &BatchTarget,
    spectrum_id: &str,
    auto_phase_and_baseline: bool,
    auto_reference_solvent: bool,
    pipeline: &mut Pipeline1D,
) -> Result<BatchProcessed1D, String> {
    match target {
        BatchTarget::Bruker1D(dir) => {
            let exp = Bruker1D::read_fast(dir).map_err(|e| format!("Bruker 1D read: {e}"))?;
            let mut recipe = DspRecipe1D::for_experiment(&exp);
            if !auto_phase_and_baseline {
                recipe.manual_phase = Some(PhaseParams::default());
                recipe.baseline = BaselineMethod::None;
            }
            if !auto_reference_solvent {
                recipe.auto_reference = false;
            }
            let proc1d = pipeline
                .process_bruker(&exp, &recipe)
                .map_err(|e| format!("Bruker 1D DSP: {e}"))?;
            let n = proc1d.real.len();
            let ppm_axis: Vec<f64> = (0..n)
                .map(|k| proc1d.offset_ppm - (k as f64 / n.max(1) as f64) * proc1d.sw_ppm)
                .collect();
            let real = proc1d.real.to_vec();
            let nuc = normalize_nucleus(&exp.acqus.nuc1);
            let solv = exp.acqus.solvent.trim().trim_matches(['<', '>']).to_owned();
            let pulprog = exp.acqus.pulprog.trim().to_owned();
            let name = dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("Bruker 1D")
                .to_owned();
            let sf_mhz = proc1d.sf_mhz;
            let last_arpls_log10_lambda = if proc1d.baseline.lambda > 0.0 {
                proc1d.baseline.lambda.log10().clamp(3.0, 9.0)
            } else {
                6.0
            };
            let live_session = Some(LoadedBrukerSession {
                path: dir.clone(),
                from_archive: false,
                name: name.clone(),
                folder_name: derive_folder_name(&dir.to_string_lossy()),
                title: None,
                spectrum_id: spectrum_id.to_owned(),
                exp,
                recipe,
                processed: proc1d,
                last_arpls_log10_lambda,
                zf_factor: 2,
                manual_baseline_knots_ppm: Vec::new(),
                raw_files: BTreeMap::new(),
                temp_dir: None,
            });
            Ok(BatchProcessed1D {
                vendor: "bruker",
                name,
                nucleus: if nuc.is_empty() { "1H".to_owned() } else { nuc },
                spectrometer_mhz: sf_mhz,
                solvent: (!solv.is_empty()).then_some(solv),
                pulse_program: (!pulprog.is_empty()).then_some(pulprog),
                experiment_2d_type: None,
                ppm_axis,
                real,
                live_session,
            })
        }
        BatchTarget::Bruker2D(dir) => {
            let b2d = Bruker2D::read(dir).map_err(|e| format!("Bruker 2D read: {e}"))?;
            let exp_type = b2d.experiment_type;
            let f2_nuc = normalize_nucleus(&b2d.acqus.nuc1);
            let f1_nuc = normalize_nucleus(&b2d.acqu2s.nuc1);
            let nuc = format!(
                "{}-{} ({:?})",
                if f2_nuc.is_empty() { "1H" } else { &f2_nuc },
                if f1_nuc.is_empty() { "13C" } else { &f1_nuc },
                exp_type
            );
            let solv = b2d
                .acqus
                .solvent
                .trim()
                .trim_matches(['<', '>'])
                .to_owned();
            let pulprog = b2d.acqus.pulprog.trim().to_owned();
            let name = dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("Bruker 2D")
                .to_owned();
            let sf_mhz = b2d.acqus.sfo1.max(b2d.acqus.bf1);
            let sw_ppm = if b2d.acqus.sw_ppm.is_finite() && b2d.acqus.sw_ppm > 0.0 {
                b2d.acqus.sw_ppm
            } else if sf_mhz > 0.0 && b2d.acqus.sw_hz > 0.0 {
                b2d.acqus.sw_hz / sf_mhz
            } else {
                12.0
            };
            let o1p = if sf_mhz > 0.0 {
                b2d.acqus.o1 / sf_mhz
            } else {
                5.0
            };
            let ppm_hi = o1p + 0.5 * sw_ppm;
            let ppm_lo = o1p - 0.5 * sw_ppm;
            let total_pts = b2d.acqus.td.saturating_mul(b2d.acqu2s.td.max(1));
            Ok(BatchProcessed1D {
                vendor: "bruker_2d",
                name,
                nucleus: nuc,
                spectrometer_mhz: sf_mhz,
                solvent: (!solv.is_empty()).then_some(solv),
                pulse_program: (!pulprog.is_empty()).then_some(pulprog),
                experiment_2d_type: Some(exp_type),
                ppm_axis: vec![ppm_hi, ppm_lo],
                real: vec![total_pts as f64, 0.0],
                live_session: None,
            })
        }
        BatchTarget::Varian2D(dir) => {
            let v2d = Varian2D::read(dir).map_err(|e| format!("Varian 2D read: {e}"))?;
            let f2_nuc = {
                let n = normalize_nucleus(&v2d.f2.nucleus);
                if n.is_empty() { "1H".to_owned() } else { n }
            };
            let f1_nuc = {
                let n = normalize_nucleus(&v2d.f1.nucleus);
                if n.is_empty() { "13C".to_owned() } else { n }
            };
            let pulprog = v2d.params.seqfil.trim().to_owned();
            let exp_type = classify_experiment_2d(&pulprog, &f2_nuc, &f1_nuc);
            let nuc = format!("{f2_nuc}-{f1_nuc} ({exp_type:?})");
            let name = dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("Varian 2D")
                .to_owned();
            let sf_mhz = v2d.f2.ref_mhz;
            let sw_ppm = v2d.f2.sw_ppm();
            let ppm_hi = v2d.f2.left_ppm;
            let ppm_lo = v2d.f2.left_ppm - sw_ppm;
            let total_pts = v2d.rows_f1.saturating_mul(v2d.cols_f2.max(1));
            Ok(BatchProcessed1D {
                vendor: "varian_2d",
                name,
                nucleus: nuc,
                spectrometer_mhz: sf_mhz,
                solvent: v2d.params.solvent.clone(),
                pulse_program: (!pulprog.is_empty()).then_some(pulprog),
                experiment_2d_type: Some(exp_type),
                ppm_axis: vec![ppm_hi, ppm_lo],
                real: vec![total_pts as f64, 0.0],
                live_session: None,
            })
        }
        BatchTarget::Varian1D(dir) => {
            let v1d = Varian1D::read(dir).map_err(|e| format!("Varian 1D read: {e}"))?;
            let compat = v1d
                .to_bruker_compat()
                .map_err(|e| format!("Varian 1D compat: {e}"))?;
            let mut recipe = DspRecipe1D::for_experiment(&compat);
            if !auto_phase_and_baseline {
                recipe.manual_phase = Some(PhaseParams::default());
                recipe.baseline = BaselineMethod::None;
            }
            if !auto_reference_solvent {
                recipe.auto_reference = false;
            }
            let proc1d = pipeline
                .process_bruker(&compat, &recipe)
                .map_err(|e| format!("Varian 1D DSP: {e}"))?;
            let n = proc1d.real.len();
            let ppm_axis: Vec<f64> = (0..n)
                .map(|k| proc1d.offset_ppm - (k as f64 / n.max(1) as f64) * proc1d.sw_ppm)
                .collect();
            let real = proc1d.real.to_vec();
            let nuc = normalize_nucleus(&v1d.nucleus);
            let pulprog = v1d.params.seqfil.trim().to_owned();
            let name = dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("Varian 1D")
                .to_owned();
            let sf_mhz = proc1d.sf_mhz;
            let last_arpls_log10_lambda = if proc1d.baseline.lambda > 0.0 {
                proc1d.baseline.lambda.log10().clamp(3.0, 9.0)
            } else {
                6.0
            };
            let live_session = Some(LoadedBrukerSession {
                path: dir.clone(),
                from_archive: false,
                name: name.clone(),
                folder_name: derive_folder_name(&dir.to_string_lossy()),
                title: None,
                spectrum_id: spectrum_id.to_owned(),
                exp: compat,
                recipe,
                processed: proc1d,
                last_arpls_log10_lambda,
                zf_factor: 2,
                manual_baseline_knots_ppm: Vec::new(),
                raw_files: BTreeMap::new(),
                temp_dir: None,
            });
            Ok(BatchProcessed1D {
                vendor: "varian",
                name,
                nucleus: if nuc.is_empty() { "1H".to_owned() } else { nuc },
                spectrometer_mhz: sf_mhz,
                solvent: v1d.solvent,
                pulse_program: (!pulprog.is_empty()).then_some(pulprog),
                experiment_2d_type: None,
                ppm_axis,
                real,
                live_session,
            })
        }
        BatchTarget::JeolJdf(path) => {
            let jdf = JeolJdf1D::read(path).map_err(|e| format!("JEOL .jdf read: {e}"))?;
            let nuc = normalize_nucleus(&jdf.nucleus);
            let nucleus = if nuc.is_empty() { "1H".to_owned() } else { nuc };
            let (ppm_axis, real) = if let Some(spec) = jdf.spectrum {
                (jdf.ppm_axis, spec.real)
            } else if let Some(fid) = jdf.fid {
                let sw_ppm = jdf.sw_hz / jdf.sfo1_mhz;
                let carrier = jdf.carrier_ppm.unwrap_or(5.0);
                let offset_ppm = carrier + 0.5 * sw_ppm;
                let real = process_raw_fid_in_memory(
                    &fid,
                    jdf.sw_hz,
                    jdf.sfo1_mhz,
                    offset_ppm,
                    jdf.solvent.as_deref().unwrap_or(""),
                    jdf.digital_filter_points,
                    auto_phase_and_baseline,
                )?;
                let n = real.len();
                let ppm_axis: Vec<f64> = (0..n)
                    .map(|k| offset_ppm - sw_ppm * (k as f64 / n.max(1) as f64))
                    .collect();
                (ppm_axis, real)
            } else {
                return Err("JEOL .jdf contains neither spectrum nor FID".to_owned());
            };
            let title = if jdf.header.title.trim().is_empty() {
                path.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("JEOL 1D")
                    .to_owned()
            } else {
                jdf.header.title
            };
            let live_session = build_batch_live_session_from_arrays(
                BatchLiveSessionInput {
                    spectrum_id,
                    path,
                    vendor: DetectedVendorFormat::JeolJdf,
                    title: &title,
                    nucleus: &nucleus,
                    spectrometer_mhz: jdf.sfo1_mhz,
                    solvent: jdf.solvent.clone(),
                    pulse_program: None,
                    ppm_axis: &ppm_axis,
                    real: &real,
                },
                pipeline,
            );
            Ok(BatchProcessed1D {
                vendor: "jeol",
                name: title,
                nucleus,
                spectrometer_mhz: jdf.sfo1_mhz,
                solvent: jdf.solvent,
                pulse_program: None,
                experiment_2d_type: None,
                ppm_axis,
                real,
                live_session,
            })
        }
        BatchTarget::Magritek1D(dir) => {
            let mag = Magritek1D::read(dir).map_err(|e| format!("Magritek 1D read: {e}"))?;
            let nuc = normalize_nucleus(&mag.nucleus);
            let nucleus = if nuc.is_empty() { "1H".to_owned() } else { nuc };
            let (ppm_axis, real) = if let Some(spec) = mag.spectrum {
                (spec.ppm_axis, spec.real)
            } else if let Some(ref fid) = mag.fid {
                let sw_ppm = mag.sw_hz / mag.sfo1_mhz;
                let left_ppm = mag
                    .params
                    .lowest_frequency_hz
                    .map(|lo| (lo + mag.sw_hz) / mag.sfo1_mhz)
                    .unwrap_or(10.0);
                let real = process_raw_fid_in_memory(
                    fid,
                    mag.sw_hz,
                    mag.sfo1_mhz,
                    left_ppm,
                    mag.solvent.as_deref().unwrap_or(""),
                    None,
                    auto_phase_and_baseline,
                )?;
                let n = real.len();
                let ppm_axis: Vec<f64> = (0..n)
                    .map(|k| left_ppm - sw_ppm * (k as f64 / n.max(1) as f64))
                    .collect();
                (ppm_axis, real)
            } else {
                return Err("Magritek folder contains neither spectrum nor FID".to_owned());
            };
            let name = dir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("Magritek 1D")
                .to_owned();
            let live_session = build_batch_live_session_from_arrays(
                BatchLiveSessionInput {
                    spectrum_id,
                    path: dir,
                    vendor: DetectedVendorFormat::MagritekSpinsolve,
                    title: &name,
                    nucleus: &nucleus,
                    spectrometer_mhz: mag.sfo1_mhz,
                    solvent: mag.solvent.clone(),
                    pulse_program: None,
                    ppm_axis: &ppm_axis,
                    real: &real,
                },
                pipeline,
            );
            Ok(BatchProcessed1D {
                vendor: "magritek",
                name,
                nucleus,
                spectrometer_mhz: mag.sfo1_mhz,
                solvent: mag.solvent,
                pulse_program: None,
                experiment_2d_type: None,
                ppm_axis,
                real,
                live_session,
            })
        }
        BatchTarget::JcampDx(path) => {
            let jcamp = JcampSpectrum1D::read(path).map_err(|e| format!("JCAMP-DX read: {e}"))?;
            let nuc = normalize_nucleus(&jcamp.nucleus);
            let nucleus = if nuc.is_empty() { "1H".to_owned() } else { nuc };
            let sf_mhz = if jcamp.observe_freq_mhz.is_finite() && jcamp.observe_freq_mhz > 0.0 {
                jcamp.observe_freq_mhz
            } else if nucleus == "13C" {
                125.77
            } else {
                400.0
            };
            let (mut ppm_axis, mut real) = if jcamp.is_fid {
                let im = jcamp.imag.unwrap_or_else(|| vec![0.0; jcamp.real.len()]);
                let fid: Vec<Complex64> = jcamp
                    .real
                    .iter()
                    .zip(im)
                    .map(|(&r, i)| Complex64::new(r, i))
                    .collect();
                let dt = if jcamp.ppm_axis.len() >= 2 {
                    (jcamp.ppm_axis[1] - jcamp.ppm_axis[0]).abs()
                } else {
                    1.0 / (sf_mhz * 12.0)
                };
                let sw_hz = if dt > 0.0 { 1.0 / dt } else { sf_mhz * 12.0 };
                let sw_ppm = sw_hz / sf_mhz;
                let offset_ppm = 5.0 + 0.5 * sw_ppm;
                let real = process_raw_fid_in_memory(
                    &fid,
                    sw_hz,
                    sf_mhz,
                    offset_ppm,
                    jcamp.solvent.as_deref().unwrap_or(""),
                    None,
                    auto_phase_and_baseline,
                )?;
                let n = real.len();
                let ppm_axis: Vec<f64> = (0..n)
                    .map(|k| offset_ppm - sw_ppm * (k as f64 / n.max(1) as f64))
                    .collect();
                (ppm_axis, real)
            } else {
                (jcamp.ppm_axis, jcamp.real)
            };
            if ppm_axis.len() >= 2 && ppm_axis[0] < ppm_axis[ppm_axis.len() - 1] {
                ppm_axis.reverse();
                real.reverse();
            }
            let title = if jcamp.title.trim().is_empty() {
                path.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("JCAMP-DX")
                    .to_owned()
            } else {
                jcamp.title
            };
            let live_session = build_batch_live_session_from_arrays(
                BatchLiveSessionInput {
                    spectrum_id,
                    path,
                    vendor: DetectedVendorFormat::JcampDx,
                    title: &title,
                    nucleus: &nucleus,
                    spectrometer_mhz: sf_mhz,
                    solvent: jcamp.solvent.clone(),
                    pulse_program: None,
                    ppm_axis: &ppm_axis,
                    real: &real,
                },
                pipeline,
            );
            Ok(BatchProcessed1D {
                vendor: "jcamp_dx",
                name: title,
                nucleus,
                spectrometer_mhz: sf_mhz,
                solvent: jcamp.solvent,
                pulse_program: None,
                experiment_2d_type: None,
                ppm_axis,
                real,
                live_session,
            })
        }
    }
}

fn infer_batch_experiment_kind(
    nucleus: &str,
    pulprog: Option<&str>,
    exp_2d_type: Option<Experiment2DType>,
) -> &'static str {
    if let Some(et) = exp_2d_type {
        match et {
            Experiment2DType::COSY => return "COSY",
            Experiment2DType::TOCSY => return "TOCSY",
            Experiment2DType::HSQC | Experiment2DType::MultiplicityEditedHSQC => return "HSQC",
            Experiment2DType::HMBC => return "HMBC",
            Experiment2DType::NOESY => return "NOESY",
            Experiment2DType::ROESY => return "ROESY",
            Experiment2DType::DOSY => return "DOSY",
            Experiment2DType::Pseudo2D => return "Pseudo2D",
            Experiment2DType::Unknown2D => {}
        }
    }
    if let Some(pp) = pulprog {
        let low = pp.to_ascii_lowercase();
        if low.contains("dept") {
            return "DEPT";
        }
        if low.contains("hmbc") {
            return "HMBC";
        }
        if low.contains("hsqc") || low.contains("hmqc") {
            return "HSQC";
        }
        if low.contains("cosy") {
            return "COSY";
        }
        if low.contains("tocsy") {
            return "TOCSY";
        }
        if low.contains("roesy") {
            return "ROESY";
        }
        if low.contains("noesy") {
            return "NOESY";
        }
    }
    match nucleus.to_ascii_uppercase().as_str() {
        "13C" => "13C",
        "19F" => "19F",
        "31P" => "31P",
        _ => "1H",
    }
}

fn is_lock_solvent_residual(solvent: &str, short_name: &str) -> bool {
    let sn = short_name.trim().to_ascii_lowercase();
    if let Some(solv) = nmr_dsp::parse_solvent(solvent) {
        return match solv {
            nmr_dsp::Solvent::CdCl3 => sn == "chcl3" || sn == "chloroform",
            nmr_dsp::Solvent::DmsoD6 => sn == "dmso" || sn == "dimethyl sulfoxide",
            nmr_dsp::Solvent::D2O => sn == "h2o" || sn == "hdo" || sn == "water",
            nmr_dsp::Solvent::Cd3Od => sn == "meoh" || sn == "methanol",
            nmr_dsp::Solvent::Cd3Cn => sn == "mecn" || sn == "acetonitrile",
            nmr_dsp::Solvent::C6D6 => sn == "benzene",
            nmr_dsp::Solvent::AcetoneD6 => sn == "acetone",
            nmr_dsp::Solvent::ThfD8 => sn == "thf",
            nmr_dsp::Solvent::DmfD7 => sn == "dmf",
            nmr_dsp::Solvent::TolueneD8 => sn == "toluene",
            nmr_dsp::Solvent::PyridineD5 => sn == "pyridine",
            nmr_dsp::Solvent::Cd2Cl2 => sn == "dcm" || sn == "ch2cl2" || sn == "dichloromethane",
        };
    }
    let s = solvent.trim().to_ascii_lowercase();
    (s.contains("cdcl3") && (sn == "chcl3" || sn == "chloroform"))
        || (s.contains("dmso") && sn == "dmso")
        || ((s == "d2o" || s.contains("d2o")) && (sn == "h2o" || sn == "hdo" || sn == "water"))
}

fn match_sample_to_compound(
    sample_code: &str,
    study_compounds: &[(String, String)],
) -> (Option<String>, Option<f64>, &'static str) {
    let norm = sample_code.trim().to_ascii_lowercase();
    if norm.is_empty() || study_compounds.is_empty() {
        return (None, None, "unmatched");
    }
    for (id, label) in study_compounds {
        let l = label.trim().to_ascii_lowercase();
        if id.eq_ignore_ascii_case(&norm) || l == norm {
            return (Some(id.clone()), Some(0.99), "auto");
        }
    }
    for (id, label) in study_compounds {
        let l = label.trim().to_ascii_lowercase();
        if !l.is_empty() && (norm.contains(&l) || l.contains(&norm)) {
            return (Some(id.clone()), Some(0.88), "auto");
        }
    }
    (None, None, "unmatched")
}

#[derive(Debug)]
pub struct BatchAttachment {
    group_id: String,
    matched_compound_id: Option<String>,
    record: CompoundSpectrumRecord,
}

/// Derives a deterministic, path-scoped `"batch_<12 hex>"` spectrum ID so sequential batch
/// imports from distinct folders or shifted directory orders never collide or clobber prior runs.
fn batch_spectrum_id_for_path(path: &Path) -> String {
    let canon = fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    let mut hasher = Sha256::new();
    hasher.update(canon.to_string_lossy().as_bytes());
    let digest = hasher.finalize();
    let mut hex = String::with_capacity(12);
    for b in &digest[..6] {
        use std::fmt::Write as _;
        let _ = write!(&mut hex, "{b:02x}");
    }
    format!("batch_{hex}")
}

pub fn attach_batch_records_to_engine(
    engine: &mut EngineCore,
    req: &BatchNmrRequestDto,
    root_folder: &str,
    attachments: Vec<BatchAttachment>,
) {
    let root_path = Path::new(root_folder);
    let mut pruned_any = false;
    // When an explicit `sample_ids` or `experiment_ids` selection is supplied (e.g., modal Import
    // after Scan), prune prior batch-attached spectra from the same root folder so deselected
    // samples/experiments do not linger in `extra_spectra`, and clear any dangling
    // `active_extra_spectrum_id`.
    if req.sample_ids.is_some() || req.experiment_ids.is_some() {
        let is_from_root = |r: &CompoundSpectrumRecord| {
            r.id.starts_with("batch_")
                && r.source_path
                    .as_deref()
                    .is_some_and(|p| Path::new(p).starts_with(root_path))
        };
        let before_active = engine.extra_spectra.len();
        engine.extra_spectra.retain(|r| !is_from_root(r));
        if engine.extra_spectra.len() != before_active {
            pruned_any = true;
            if let Some(ref aid) = engine.active_extra_spectrum_id
                && !engine.extra_spectra.iter().any(|r| r.id == *aid)
            {
                engine.active_extra_spectrum_id = None;
            }
        }
        for slot in &mut engine.slots {
            let before_slot = slot.extra_spectra.len();
            slot.extra_spectra.retain(|r| !is_from_root(r));
            if slot.extra_spectra.len() != before_slot {
                pruned_any = true;
                if let Some(ref aid) = slot.active_extra_spectrum_id
                    && !slot.extra_spectra.iter().any(|r| r.id == *aid)
                {
                    slot.active_extra_spectrum_id = None;
                }
            }
        }
    }

    let mut attached_any = false;
    for mut att in attachments {
        let target_cid = att
            .matched_compound_id
            .as_deref()
            .filter(|cid| engine.slots.iter().any(|s| s.id == *cid))
            .map(str::to_owned);
        let is_active_target = target_cid
            .as_deref()
            .is_none_or(|cid| cid == engine.active_compound_id());

        // Skip re-attaching if the target slot's active 1D `bruker` session already holds this
        // batch spectrum (e.g., user selected it via `select_compound_spectrum`, moving it from
        // `extra_spectra` into `bruker`), avoiding duplicates.
        if att.record.kind == CompoundSpectrumKind::Nmr1D {
            let active_bruker_opt = if is_active_target {
                engine.bruker.as_ref()
            } else {
                target_cid
                    .as_deref()
                    .and_then(|cid| engine.slots.iter().find(|s| s.id == cid))
                    .and_then(|s| s.bruker.as_ref())
            };
            if let Some(sess) = active_bruker_opt {
                let id_matches = sess.spectrum_id == att.record.id;
                let path_matches = !sess.from_archive
                    && att
                        .record
                        .source_path
                        .as_deref()
                        .is_some_and(|src| sess.path.to_string_lossy() == src);
                if id_matches || path_matches {
                    continue;
                }
            }
        }

        // Deduplicate against already-attached spectra sharing the same source_path on the target slot.
        if let Some(ref src) = att.record.source_path {
            let existing_id = if is_active_target {
                engine
                    .extra_spectra
                    .iter()
                    .find(|r| r.kind == att.record.kind && r.source_path.as_deref() == Some(src))
                    .map(|r| r.id.clone())
            } else if let Some(ref cid) = target_cid {
                engine
                    .slots
                    .iter()
                    .find(|s| s.id == *cid)
                    .and_then(|s| {
                        s.extra_spectra
                            .iter()
                            .find(|r| {
                                r.kind == att.record.kind && r.source_path.as_deref() == Some(src)
                            })
                            .map(|r| r.id.clone())
                    })
            } else {
                None
            };
            if let Some(eid) = existing_id {
                att.record.id = eid.clone();
                if let Some(ref mut sess) = att.record.live_1d {
                    sess.spectrum_id = eid;
                }
            }
        }
        if engine
            .attach_compound_spectrum_for(target_cid.as_deref(), att.record)
            .is_ok()
        {
            attached_any = true;
        }
    }
    if pruned_any && !attached_any {
        engine.mark_dirty();
    }
}

pub fn nmr_batch_process_folder_impl(
    req: &BatchNmrRequestDto,
    study_compounds: &[(String, String)],
) -> Result<BatchNmrSummaryDto, String> {
    nmr_batch_process_folder_with_records(req, study_compounds).map(|(summary, _)| summary)
}

pub fn nmr_batch_process_folder_into_engine_impl(
    req: &BatchNmrRequestDto,
    engine: &mut EngineCore,
) -> Result<BatchNmrSummaryDto, String> {
    let study_compounds: Vec<(String, String)> = engine
        .slots
        .iter()
        .map(|s| (s.id.clone(), s.label.clone()))
        .collect();
    let (mut summary, mut attachments) =
        nmr_batch_process_folder_with_records(req, &study_compounds)?;
    if req.dry_run {
        return Ok(summary);
    }

    let mut created_for_group: BTreeMap<String, String> = BTreeMap::new();
    for sample in &mut summary.samples {
        if sample.matched_compound_id.as_deref() == Some("__create_new__") {
            let created_state = engine.new_compound();
            let new_cid = created_state.active_id.clone();
            let desired_label = sample.sample_code.trim();
            if !desired_label.is_empty() {
                let _ = engine.rename_compound(&new_cid, desired_label);
            }
            created_for_group.insert(sample.id.clone(), new_cid.clone());
            sample.matched_compound_id = Some(new_cid);
            sample.match_source = "manual".to_owned();
        }
    }
    for att in &mut attachments {
        if att.matched_compound_id.as_deref() == Some("__create_new__")
            && let Some(new_cid) = created_for_group.get(&att.group_id)
        {
            att.matched_compound_id = Some(new_cid.clone());
        }
    }

    attach_batch_records_to_engine(engine, req, &summary.root_folder, attachments);
    summary.matched_compounds = summary
        .samples
        .iter()
        .filter(|s| s.matched_compound_id.is_some())
        .count();
    Ok(summary)
}

pub fn nmr_batch_process_folder_with_records(
    req: &BatchNmrRequestDto,
    study_compounds: &[(String, String)],
) -> Result<(BatchNmrSummaryDto, Vec<BatchAttachment>), String> {
    let started = Instant::now();
    let root = validate_existing_input_path(&req.root_folder)?;
    if !path_is_dir(&root) {
        return Err(format!(
            "batch root path is not a directory: `{}`",
            root.display()
        ));
    }

    let max_folders = req
        .max_folders
        .unwrap_or(MAX_BATCH_NMR_FOLDERS)
        .clamp(1, MAX_BATCH_NMR_FOLDERS);
    let auto_phase_and_baseline = req.auto_phase_and_baseline.unwrap_or(true);
    let auto_reference_solvent = req.auto_reference_solvent.unwrap_or(true);
    let detect_impurities = req.screen_fulmer_impurities.unwrap_or(true);
    let max_peaks = req.max_peaks_per_spectrum.unwrap_or(20).clamp(1, 100);
    let default_solvent = req
        .default_solvent
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("CDCl3");

    let mut targets = Vec::new();
    let mut visited_dirs = 0usize;
    let mut truncated_at_limit = false;
    scan_batch_targets(
        &root,
        0,
        max_folders,
        &mut visited_dirs,
        &mut targets,
        &mut truncated_at_limit,
    );

    let mut pipeline = Pipeline1D::new();
    let mut items_with_sample: Vec<(String, BatchNmrItemDto)> = Vec::with_capacity(targets.len());
    let mut records_by_sample: BTreeMap<String, Vec<CompoundSpectrumRecord>> = BTreeMap::new();

    // Group processed items by sample folder for `BatchNmrModal` UI parity.
    struct SampleAcc {
        folder_path: String,
        solvent: String,
        frequency_mhz: Option<f64>,
        experiments: Vec<BatchNmrExperimentDto>,
        impurities: Vec<FulmerImpurityHitDto>,
        has_error: bool,
    }
    let mut grouped: BTreeMap<String, SampleAcc> = BTreeMap::new();

    for (idx, target) in targets.iter().enumerate() {
        let target_path = match target {
            BatchTarget::Bruker1D(p)
            | BatchTarget::Bruker2D(p)
            | BatchTarget::Varian1D(p)
            | BatchTarget::Varian2D(p)
            | BatchTarget::JeolJdf(p)
            | BatchTarget::Magritek1D(p)
            | BatchTarget::JcampDx(p) => p,
        };
        let rel = relative_display_under(&root, target_path);
        let id = batch_spectrum_id_for_path(target_path);
        let sample_code = rel
            .split('/')
            .next()
            .filter(|s| !s.is_empty())
            .map(|s| s.rsplit_once('.').map_or(s, |(stem, _)| stem))
            .unwrap_or("sample")
            .to_owned();
        let expno = target_path
            .file_name()
            .and_then(|s| s.to_str())
            .filter(|s| s.chars().all(|c| c.is_ascii_digit()))
            .map(str::to_owned)
            .unwrap_or_else(|| format!("{}", (idx + 1) * 10));

        match process_batch_target(
            target,
            &id,
            auto_phase_and_baseline,
            auto_reference_solvent,
            &mut pipeline,
        ) {
            Ok(spec) => {
                let is_2d_target =
                    matches!(target, BatchTarget::Bruker2D(_) | BatchTarget::Varian2D(_));
                let (ppm_min, ppm_max) = axis_bounds(&spec.ppm_axis);
                let eff_solvent = spec.solvent.as_deref().unwrap_or(default_solvent);
                let mut picked = if is_2d_target {
                    Vec::new()
                } else {
                    pick_peaks_from_nonuniform_or_uniform(
                        &spec.ppm_axis,
                        &spec.real,
                        spec.spectrometer_mhz,
                        eff_solvent,
                        &spec.nucleus,
                    )
                };
                let impurities: Vec<crate::v05_dto::ImpurityMatchDto> =
                    if !is_2d_target && detect_impurities && !picked.is_empty() {
                        let tol = req.impurity_tolerance_ppm.unwrap_or_else(|| {
                            if spec.nucleus.eq_ignore_ascii_case("13C") {
                                0.50
                            } else {
                                0.05
                            }
                        });
                        detect_trace_impurities(&picked, eff_solvent, &spec.nucleus, tol)
                            .iter()
                            .map(adapt_impurity_match)
                            .collect()
                    } else {
                        Vec::new()
                    };
                picked.sort_by(|a, b| b.intensity.abs().total_cmp(&a.intensity.abs()));
                let top_peaks: Vec<BatchPeakDto> = picked
                    .into_iter()
                    .take(max_peaks)
                    .map(|p| BatchPeakDto {
                        ppm: p.ppm,
                        intensity: p.intensity,
                        snr: p.snr,
                    })
                    .collect();

                let exp_kind = infer_batch_experiment_kind(
                    &spec.nucleus,
                    spec.pulse_program.as_deref(),
                    spec.experiment_2d_type,
                );
                let acc = grouped.entry(sample_code.clone()).or_insert_with(|| SampleAcc {
                    folder_path: target_path
                        .parent()
                        .unwrap_or(target_path)
                        .to_string_lossy()
                        .into_owned(),
                    solvent: eff_solvent.to_owned(),
                    frequency_mhz: (spec.spectrometer_mhz > 0.0).then_some(spec.spectrometer_mhz),
                    experiments: Vec::new(),
                    impurities: Vec::new(),
                    has_error: false,
                });
                let path_str = target_path.to_string_lossy().into_owned();
                acc.experiments.push(BatchNmrExperimentDto {
                    id: id.clone(),
                    kind: exp_kind.to_owned(),
                    expno,
                    pulse_program: spec.pulse_program.clone(),
                    path: Some(path_str.clone()),
                    enabled: true,
                });
                for imp in &impurities {
                    if !imp.confidence.is_finite()
                        || imp.confidence < DEFAULT_EXCLUSION_MIN_CONFIDENCE
                    {
                        continue;
                    }
                    if is_lock_solvent_residual(eff_solvent, &imp.short_name) {
                        continue;
                    }
                    if !acc.impurities.iter().any(|h| h.name == imp.short_name) {
                        acc.impurities.push(FulmerImpurityHitDto {
                            name: imp.short_name.clone(),
                            percent_label: None,
                            shifts_ppm: imp.matched_peaks.iter().map(|p| p.observed_ppm).collect(),
                            severity: if imp.multi_signal_confirmed && imp.confidence >= 0.85 {
                                "moderate".to_owned()
                            } else {
                                "trace".to_owned()
                            },
                        });
                    }
                }

                records_by_sample
                    .entry(sample_code.clone())
                    .or_default()
                    .push(CompoundSpectrumRecord {
                        id: id.clone(),
                        name: spec.name.clone(),
                        folder_name: derive_folder_name(&path_str),
                        title: (!spec.name.trim().is_empty()).then(|| spec.name.clone()),
                        kind: if is_2d_target {
                            CompoundSpectrumKind::Nmr2D
                        } else {
                            CompoundSpectrumKind::Nmr1D
                        },
                        nucleus: spec.nucleus.clone(),
                        experiment: is_2d_target.then(|| exp_kind.to_owned()),
                        spectrometer_mhz: spec.spectrometer_mhz,
                        solvent: spec.solvent.clone(),
                        pulprog: spec.pulse_program.clone(),
                        vendor: spec.vendor.to_owned(),
                        source_path: Some(path_str),
                        persisted: None,
                        multiplets: Vec::new(),
                        manual_peaks: Vec::new(),
                        live_1d: spec.live_session,
                        raw_2d_blob: None,
                        raw_2d_ext: None,
                        raw_blob_key: None,
                    });

                items_with_sample.push((
                    sample_code,
                    BatchNmrItemDto {
                        id,
                        name: spec.name,
                        relative_path: rel,
                        vendor: spec.vendor.to_owned(),
                        nucleus: spec.nucleus,
                        spectrometer_mhz: spec.spectrometer_mhz,
                        solvent: spec.solvent,
                        pulse_program: spec.pulse_program,
                        num_points: spec.real.len(),
                        ppm_min,
                        ppm_max,
                        top_peaks,
                        impurities,
                        status: "ok".to_owned(),
                        error: None,
                    },
                ));
            }
            Err(err) => {
                let vendor = match target {
                    BatchTarget::Bruker1D(_) => "bruker",
                    BatchTarget::Bruker2D(_) => "bruker_2d",
                    BatchTarget::Varian1D(_) => "varian",
                    BatchTarget::Varian2D(_) => "varian_2d",
                    BatchTarget::JeolJdf(_) => "jeol",
                    BatchTarget::Magritek1D(_) => "magritek",
                    BatchTarget::JcampDx(_) => "jcamp_dx",
                };
                let acc = grouped.entry(sample_code.clone()).or_insert_with(|| SampleAcc {
                    folder_path: target_path
                        .parent()
                        .unwrap_or(target_path)
                        .to_string_lossy()
                        .into_owned(),
                    solvent: default_solvent.to_owned(),
                    frequency_mhz: None,
                    experiments: Vec::new(),
                    impurities: Vec::new(),
                    has_error: true,
                });
                acc.has_error = true;
                items_with_sample.push((
                    sample_code,
                    BatchNmrItemDto {
                        id,
                        name: target_path
                            .file_name()
                            .and_then(|s| s.to_str())
                            .unwrap_or("Unknown")
                            .to_owned(),
                        relative_path: rel,
                        vendor: vendor.to_owned(),
                        nucleus: String::new(),
                        spectrometer_mhz: 0.0,
                        solvent: None,
                        pulse_program: None,
                        num_points: 0,
                        ppm_min: 0.0,
                        ppm_max: 0.0,
                        top_peaks: Vec::new(),
                        impurities: Vec::new(),
                        status: "error".to_owned(),
                        error: Some(err),
                    },
                ));
            }
        }
    }

    // Honor optional `req.sample_ids` and `req.experiment_ids` filters and explicit
    // `req.compound_assignments` while preserving deterministic group numbering.
    let sample_filter: Option<std::collections::BTreeSet<String>> = req.sample_ids.as_ref().map(|ids| {
        ids.iter()
            .map(|s| s.trim().to_ascii_lowercase())
            .filter(|s| !s.is_empty())
            .collect()
    });
    let experiment_filter: Option<std::collections::BTreeSet<String>> =
        req.experiment_ids.as_ref().map(|ids| {
            ids.iter()
                .map(|s| s.trim().to_ascii_lowercase())
                .filter(|s| !s.is_empty())
                .collect()
        });
    let lookup_assignment = |group_id: &str, sample_code: &str| -> Option<String> {
        let map = req.compound_assignments.as_ref()?;
        if let Some(v) = map.get(group_id).or_else(|| map.get(sample_code)) {
            return Some(v.trim().to_owned());
        }
        let gid_lc = group_id.to_ascii_lowercase();
        let sc_lc = sample_code.to_ascii_lowercase();
        map.iter()
            .find(|(k, _)| {
                let kl = k.trim().to_ascii_lowercase();
                kl == gid_lc || kl == sc_lc
            })
            .map(|(_, v)| v.trim().to_owned())
    };

    let mut samples = Vec::with_capacity(grouped.len());
    let mut retained_sample_codes: std::collections::BTreeSet<String> =
        std::collections::BTreeSet::new();
    let mut attachments: Vec<BatchAttachment> = Vec::new();
    for (idx, (sample_code, mut acc)) in grouped.into_iter().enumerate() {
        let group_id = format!("grp-{}-{}", idx + 1, sample_code);
        if let Some(ref filter) = sample_filter {
            let matches_id = filter.contains(&group_id.to_ascii_lowercase());
            let matches_code = filter.contains(&sample_code.to_ascii_lowercase());
            if !matches_id && !matches_code {
                continue;
            }
        }
        if let Some(ref ef) = experiment_filter {
            acc.experiments
                .retain(|e| ef.contains(&e.id.to_ascii_lowercase()));
            if acc.experiments.is_empty() && !acc.has_error {
                continue;
            }
        }
        retained_sample_codes.insert(sample_code.clone());
        let (matched_compound_id, match_confidence, match_source) =
            if let Some(assigned) = lookup_assignment(&group_id, &sample_code) {
                if assigned.is_empty() {
                    (None, None, "unmatched")
                } else {
                    (Some(assigned), Some(1.0), "manual")
                }
            } else {
                match_sample_to_compound(&sample_code, study_compounds)
            };
        if let Some(recs) = records_by_sample.remove(&sample_code) {
            for record in recs {
                if let Some(ref ef) = experiment_filter
                    && !ef.contains(&record.id.to_ascii_lowercase())
                {
                    continue;
                }
                attachments.push(BatchAttachment {
                    group_id: group_id.clone(),
                    matched_compound_id: matched_compound_id.clone(),
                    record,
                });
            }
        }
        samples.push(BatchNmrSampleGroupDto {
            id: group_id,
            sample_code,
            folder_path: acc.folder_path,
            solvent: acc.solvent,
            frequency_mhz: acc.frequency_mhz,
            experiments: acc.experiments,
            matched_compound_id,
            match_confidence,
            match_source: match_source.to_owned(),
            impurities: acc.impurities,
            status: if acc.has_error {
                "warning".to_owned()
            } else if req.dry_run {
                "ready".to_owned()
            } else {
                "imported".to_owned()
            },
            selected: true,
        });
    }

    let items: Vec<BatchNmrItemDto> = items_with_sample
        .into_iter()
        .filter(|(code, item)| {
            retained_sample_codes.contains(code)
                && experiment_filter
                    .as_ref()
                    .is_none_or(|ef| ef.contains(&item.id.to_ascii_lowercase()))
        })
        .map(|(_, item)| item)
        .collect();
    let processed_count = items.iter().filter(|i| i.status == "ok").count();
    let failed_count = items.iter().filter(|i| i.status != "ok").count();
    let scanned_count = if sample_filter.is_some() || experiment_filter.is_some() {
        items.len()
    } else {
        targets.len()
    };

    let imported_samples = samples.len();
    let imported_experiments: usize = samples.iter().map(|s| s.experiments.len()).sum();
    let matched_compounds = samples
        .iter()
        .filter(|s| s.matched_compound_id.is_some())
        .count();
    let impurities_flagged: usize = samples.iter().map(|s| s.impurities.len()).sum();
    let root_str = root.to_string_lossy().into_owned();
    let message = format!(
        "Processed {imported_samples} sample group(s) ({processed_count}/{scanned_count} experiments) from {root_str}"
    );

    Ok((
        BatchNmrSummaryDto {
            ok: true,
            root_folder: root_str,
            samples,
            imported_samples,
            imported_experiments,
            matched_compounds,
            impurities_flagged,
            scanned_count,
            processed_count,
            failed_count,
            truncated_at_limit,
            items,
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            message,
        },
        attachments,
    ))
}

// -----------------------------------------------------------------------------
// LC-MS / HRMS `.mzML` Implementations
// -----------------------------------------------------------------------------

#[cfg(not(target_arch = "wasm32"))]
fn sha256_file_streaming(path: &Path) -> Result<String, String> {
    use std::io::Read as _;
    let mut file = fs::File::open(path)
        .map_err(|e| format!("cannot open mzML file `{}` for hashing: {e}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buf = vec![0u8; 64 * 1024];
    loop {
        let n = file
            .read(&mut buf)
            .map_err(|e| format!("failed reading mzML file `{}`: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    let digest = hasher.finalize();
    let mut out = String::with_capacity(64);
    for b in digest {
        use std::fmt::Write as _;
        let _ = write!(&mut out, "{b:02x}");
    }
    Ok(out)
}

fn build_uv_and_chiral_from_chromatograms(
    chromatograms: &[spectra_io::mzml::ChromatogramTrace],
) -> (
    Vec<crate::v05_dto::UvDadTraceDto>,
    Option<crate::v05_dto::ChiralEeSummaryDto>,
) {
    let peak_cfg = spectra_io::mzml::PeakIntegrationConfig::default();
    let uv_dad_traces: Vec<crate::v05_dto::UvDadTraceDto> = chromatograms
        .iter()
        .filter(|c| {
            c.kind == spectra_io::mzml::ChromatogramKind::UvAbsorbance
                || c.wavelength_nm.is_some()
        })
        .map(|c| {
            let peaks = c
                .integrate_peaks(&peak_cfg)
                .into_iter()
                .map(|p| spectra_io::mzml::ChromatogramPeak {
                    rt_start_min: p.rt_start_min,
                    rt_end_min: p.rt_end_min,
                    apex_rt_min: p.apex_rt_min,
                    apex_intensity: p.raw_apex_intensity,
                    area: p.area,
                    fwhm_min: p.fwhm_min,
                })
                .collect();
            crate::v05_dto::UvDadTraceDto {
                id: c.id.clone(),
                wavelength_nm: c.wavelength_nm,
                rt_min: c.rt_min.clone(),
                absorbance_mau: c.intensities.clone(),
                peaks,
            }
        })
        .collect();

    // Do NOT auto-run chiral %ee on arbitrary non-chiral UV-DAD traces (comparing a trace
    // against itself produces meaningless pseudo-racemate metrics). Leave `chiral_ee: None`
    // until the user explicitly triggers certified chiral analysis.
    (uv_dad_traces, None)
}

#[cfg(not(target_arch = "wasm32"))]
fn ms_load_mzml_streaming_large(
    path: &Path,
    started: Instant,
    v05: &V05SessionState,
) -> Result<MzmlSummaryDto, String> {
    let mut reader = spectra_io::indexed_mzml::IndexedMzmlReader::open(path)
        .map_err(|e| format!("streaming indexed mzML open failed ({}): {e}", path.display()))?;
    let sha256 = sha256_file_streaming(path)?;
    let pda_matrix = reader
        .extract_pda_matrix()
        .ok()
        .filter(|m| !m.is_empty())
        .map(Arc::new);
    let pda_available = pda_matrix.is_some();

    let chrom_ids: Vec<String> = reader
        .list_chromatogram_ids()
        .into_iter()
        .map(str::to_owned)
        .collect();
    let mut chromatograms = Vec::with_capacity(chrom_ids.len());
    for cid in &chrom_ids {
        if let Ok(trace) = reader.read_chromatogram_by_id(cid) {
            chromatograms.push(trace);
        }
    }

    let mut ms1_count = 0usize;
    let mut ms2_count = 0usize;
    let mut total_ms_spectra = 0usize;
    let mut mz_min = f64::INFINITY;
    let mut mz_max = f64::NEG_INFINITY;
    let mut polarity = Polarity::Unknown;
    let mut tic_rt = Vec::new();
    let mut tic_int = Vec::new();
    let mut bpc_rt = Vec::new();
    let mut bpc_int = Vec::new();
    let mut best_tic = f64::NEG_INFINITY;
    let mut apex_spectrum: Option<MsSpectrum> = None;

    for item in reader.stream_spectra_in_rt_range(-1.0e9, 1.0e9) {
        let spec = item.map_err(|e| {
            format!("streaming indexed mzML spectrum decode failed ({}): {e}", path.display())
        })?;
        total_ms_spectra += 1;
        if spec.ms_level == 1 {
            ms1_count += 1;
            if spec.retention_time_min.is_finite() {
                tic_rt.push(spec.retention_time_min);
                tic_int.push(spec.tic);
                bpc_rt.push(spec.retention_time_min);
                bpc_int.push(spec.base_peak_intensity.unwrap_or(0.0));
            }
            if spec.tic > best_tic {
                best_tic = spec.tic;
                apex_spectrum = Some(spec.clone());
            }
        } else if spec.ms_level == 2 {
            ms2_count += 1;
        }
        if polarity == Polarity::Unknown && spec.polarity != Polarity::Unknown {
            polarity = spec.polarity;
        }
        for &m in &spec.mz {
            if m.is_finite() {
                if m < mz_min {
                    mz_min = m;
                }
                if m > mz_max {
                    mz_max = m;
                }
            }
        }
        if apex_spectrum.is_none() {
            apex_spectrum = Some(spec);
        }
    }

    if !mz_min.is_finite() || !mz_max.is_finite() {
        mz_min = 0.0;
        mz_max = 0.0;
    }

    let existing_tic = chromatograms
        .iter()
        .find(|c| c.kind == spectra_io::mzml::ChromatogramKind::Tic)
        .cloned();
    let tic_synthesized = existing_tic.is_none();
    let tic = existing_tic.unwrap_or_else(|| {
        spectra_io::mzml::ChromatogramTrace::from_points(
            "TIC".to_owned(),
            spectra_io::mzml::ChromatogramKind::Tic,
            tic_rt,
            tic_int,
            None,
        )
    });
    let existing_bpc = chromatograms
        .iter()
        .find(|c| c.kind == spectra_io::mzml::ChromatogramKind::Bpc)
        .cloned();
    let bpc_synthesized = existing_bpc.is_none();
    let bpc = existing_bpc.unwrap_or_else(|| {
        spectra_io::mzml::ChromatogramTrace::from_points(
            "BPC".to_owned(),
            spectra_io::mzml::ChromatogramKind::Bpc,
            bpc_rt,
            bpc_int,
            None,
        )
    });

    let rt_min_start = tic.rt_min.first().copied().unwrap_or(0.0);
    let rt_min_end = tic.rt_min.last().copied().unwrap_or(0.0);
    let apex_spectrum = apex_spectrum.unwrap_or_else(|| MsSpectrum {
        id: "empty".to_owned(),
        index: 0,
        ms_level: 1,
        retention_time_min: 0.0,
        polarity,
        representation: SpectrumRepresentation::Unknown,
        tic: 0.0,
        base_peak_mz: None,
        base_peak_intensity: None,
        precursor_mz: None,
        mz: Vec::new(),
        intensities: Vec::new(),
    });

    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("lcms.mzML")
        .to_owned();
    let run_id = reader.run_id().to_owned();
    let id = if run_id.trim().is_empty() {
        format!("mzml_{}", Uuid::now_v7().simple())
    } else {
        run_id.clone()
    };

    let (uv_dad_traces, chiral_ee) = build_uv_and_chiral_from_chromatograms(&chromatograms);

    let run = Arc::new(MzmlRun {
        run_id,
        start_time_stamp: reader.start_time_stamp().map(str::to_owned),
        sha256: sha256.clone(),
        spectra: vec![apex_spectrum.clone()],
        chromatograms,
        tic: tic.clone(),
        bpc: bpc.clone(),
        tic_synthesized,
        bpc_synthesized,
    });

    let summary = MzmlSummaryDto {
        id,
        loaded_path: path.to_string_lossy().into_owned(),
        name,
        sha256,
        spectrum_count: total_ms_spectra,
        ms1_count,
        ms2_count,
        polarity,
        rt_min_start,
        rt_min_end,
        mz_min,
        mz_max,
        tic,
        bpc,
        apex_spectrum,
        ms_numpress_decoded: true,
        streaming_indexed: true,
        pda_available,
        uv_dad_traces,
        chiral_ee,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    };

    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    guard.active_mzml = Some(LoadedMzmlSession {
        source_path: path.to_path_buf(),
        run,
        streaming_indexed: true,
        total_spectrum_count: total_ms_spectra,
        pda_available,
        pda_matrix,
        raw_mzml_bytes: None,
    });
    Ok(summary)
}

pub fn ms_load_mzml_impl(
    raw_path: &str,
    v05: &V05SessionState,
) -> Result<MzmlSummaryDto, String> {
    let started = Instant::now();
    let path = validate_existing_input_path(raw_path)?;
    if !path_is_file(&path) {
        return Err(format!("mzML path is not a file: `{}`", path.display()));
    }
    let meta = fs::metadata(&path)
        .map_err(|e| format!("cannot stat mzML file `{}`: {e}", path.display()))?;
    if meta.len() > MAX_MZML_BYTES as u64 {
        #[cfg(not(target_arch = "wasm32"))]
        {
            return ms_load_mzml_streaming_large(&path, started, v05);
        }
        #[cfg(target_arch = "wasm32")]
        return Err(format!(
            "mzML file size {} bytes exceeds maximum {} bytes",
            meta.len(),
            MAX_MZML_BYTES
        ));
    }

    let raw_mzml_bytes = if meta.len() <= MAX_CACHED_MZML_RAW_BYTES as u64 {
        fs::read(&path)
            .ok()
            .filter(|b| b.len() <= MAX_CACHED_MZML_RAW_BYTES)
            .map(Arc::new)
    } else {
        None
    };

    let run = Arc::new(if let Some(ref bytes) = raw_mzml_bytes {
        MzmlRun::parse_bytes(bytes)
            .map_err(|e| format!("mzML parse failed ({}): {e}", path.display()))?
    } else {
        MzmlRun::read(&path)
            .map_err(|e| format!("mzML parse failed ({}): {e}", path.display()))?
    });

    #[cfg(not(target_arch = "wasm32"))]
    let (streaming_indexed, pda_matrix) =
        match spectra_io::indexed_mzml::IndexedMzmlReader::open(&path) {
            Ok(mut reader) => {
                let is_idx = reader.is_indexed();
                let pda = reader
                    .extract_pda_matrix()
                    .ok()
                    .filter(|m| !m.is_empty())
                    .map(Arc::new);
                (is_idx, pda)
            }
            Err(_) => {
                let pda = raw_mzml_bytes
                    .as_deref()
                    .and_then(|bytes| spectra_io::pda::PdaMatrix::parse_mzml_bytes(bytes).ok())
                    .filter(|m| !m.is_empty())
                    .map(Arc::new);
                (false, pda)
            }
        };
    #[cfg(target_arch = "wasm32")]
    let (streaming_indexed, pda_matrix) = {
        let pda = raw_mzml_bytes
            .as_deref()
            .and_then(|bytes| spectra_io::pda::PdaMatrix::parse_mzml_bytes(bytes).ok())
            .or_else(|| {
                fs::read(&path)
                    .ok()
                    .and_then(|bytes| spectra_io::pda::PdaMatrix::parse_mzml_bytes(&bytes).ok())
            })
            .filter(|m| !m.is_empty())
            .map(Arc::new);
        (false, pda)
    };
    let pda_available = pda_matrix.is_some();

    let ms1_count = run.ms1_spectra().count();
    let ms2_count = run.ms2_spectra().count();
    let rt_min_start = run.tic.rt_min.first().copied().unwrap_or(0.0);
    let rt_min_end = run.tic.rt_min.last().copied().unwrap_or(0.0);

    let mut mz_min = f64::INFINITY;
    let mut mz_max = f64::NEG_INFINITY;
    let mut polarity = Polarity::Unknown;
    for spec in &run.spectra {
        if polarity == Polarity::Unknown && spec.polarity != Polarity::Unknown {
            polarity = spec.polarity;
        }
        for &m in &spec.mz {
            if m.is_finite() {
                if m < mz_min {
                    mz_min = m;
                }
                if m > mz_max {
                    mz_max = m;
                }
            }
        }
    }
    if !mz_min.is_finite() || !mz_max.is_finite() {
        mz_min = 0.0;
        mz_max = 0.0;
    }

    let apex_spectrum = run
        .tic
        .apex_rt_min
        .and_then(|rt| run.ms1_at_rt(rt))
        .or_else(|| run.ms1_spectra().next())
        .or_else(|| run.spectra.first())
        .cloned()
        .unwrap_or_else(|| MsSpectrum {
            id: "empty".to_owned(),
            index: 0,
            ms_level: 1,
            retention_time_min: 0.0,
            polarity,
            representation: SpectrumRepresentation::Unknown,
            tic: 0.0,
            base_peak_mz: None,
            base_peak_intensity: None,
            precursor_mz: None,
            mz: Vec::new(),
            intensities: Vec::new(),
        });

    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("lcms.mzML")
        .to_owned();
    let id = if run.run_id.trim().is_empty() {
        format!("mzml_{}", Uuid::now_v7().simple())
    } else {
        run.run_id.clone()
    };

    let (uv_dad_traces, chiral_ee) = build_uv_and_chiral_from_chromatograms(&run.chromatograms);

    let spectrum_count = run.spectra.len();
    let summary = MzmlSummaryDto {
        id,
        loaded_path: path.to_string_lossy().into_owned(),
        name,
        sha256: run.sha256.clone(),
        spectrum_count,
        ms1_count,
        ms2_count,
        polarity,
        rt_min_start,
        rt_min_end,
        mz_min,
        mz_max,
        tic: run.tic.clone(),
        bpc: run.bpc.clone(),
        apex_spectrum,
        ms_numpress_decoded: true,
        streaming_indexed,
        pda_available,
        uv_dad_traces,
        chiral_ee,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    };

    let mut guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    guard.active_mzml = Some(LoadedMzmlSession {
        source_path: path,
        run,
        streaming_indexed,
        total_spectrum_count: spectrum_count,
        pda_available,
        pda_matrix,
        raw_mzml_bytes,
    });
    Ok(summary)
}

pub fn ms_extract_eic_impl(
    req: &ExtractEicRequestDto,
    v05: &V05SessionState,
) -> Result<ExtractEicResultDto, String> {
    let started = Instant::now();
    if !req.target_mz.is_finite() || req.target_mz <= 0.0 {
        return Err(format!(
            "target_mz must be finite and positive (got {})",
            req.target_mz
        ));
    }
    let (tol, eff_ppm, eff_da) = match (req.tolerance_ppm, req.tolerance_da) {
        (Some(ppm), _) => {
            if !ppm.is_finite() || ppm <= 0.0 || ppm > 10_000.0 {
                return Err(format!(
                    "tolerance_ppm must be finite and in (0, 10000] (got {ppm})"
                ));
            }
            (EicTolerance::Ppm(ppm), Some(ppm), None)
        }
        (None, Some(da)) => {
            if !da.is_finite() || da <= 0.0 || da > 10.0 {
                return Err(format!(
                    "tolerance_da must be finite and in (0, 10] (got {da})"
                ));
            }
            (EicTolerance::Da(da), None, Some(da))
        }
        (None, None) => (EicTolerance::Ppm(10.0), Some(10.0), None),
    };

    let guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let loaded = guard
        .active_mzml
        .as_ref()
        .ok_or_else(|| "no .mzML LC-MS run loaded".to_owned())?;
    #[cfg(not(target_arch = "wasm32"))]
    let trace = if loaded.streaming_indexed && loaded.run.spectra.len() < loaded.total_spectrum_count {
        let mut reader = spectra_io::indexed_mzml::IndexedMzmlReader::open(&loaded.source_path)
            .map_err(|e| format!("streaming indexed mzML open failed: {e}"))?;
        reader
            .extract_eic_with_tolerance(req.target_mz, tol)
            .map_err(|e| format!("streaming EIC extraction failed: {e}"))?
    } else {
        loaded.run.extract_eic(req.target_mz, tol)
    };
    #[cfg(target_arch = "wasm32")]
    let trace = loaded.run.extract_eic(req.target_mz, tol);
    let main_peak = trace.main_peak();
    Ok(ExtractEicResultDto {
        trace,
        main_peak,
        target_mz: req.target_mz,
        tolerance_ppm: eff_ppm,
        tolerance_da: eff_da,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

/// Maximum count permitted for any single element in an HRMS formula (AR-V05-1 P2-8).
const MAX_FORMULA_ELEMENT_COUNT: u32 = 10_000;
const MAX_FORMULA_TOTAL_ATOMS: u32 = 40_000;

/// Parses a plain chemical formula (e.g. `"C13H18O2"`, `"C9H8O4"`) into a [`Composition`].
fn parse_simple_formula(raw: &str) -> Result<Composition, String> {
    let s = raw.trim().trim_end_matches(['+', '-']);
    if s.is_empty() {
        return Err("chemical formula must not be empty".to_owned());
    }
    if s.len() > 256 {
        return Err("chemical formula exceeds maximum length of 256 bytes".to_owned());
    }
    let bytes = s.as_bytes();
    let mut i = 0usize;
    let mut comp = Composition::new();
    let mut element_totals: BTreeMap<u8, u32> = BTreeMap::new();
    let mut total_atoms: u32 = 0;
    let mut any = false;
    while i < bytes.len() {
        let c = bytes[i];
        if c.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if !c.is_ascii_uppercase() {
            return Err(format!("invalid character `{}` in formula `{raw}`", c as char));
        }
        let start = i;
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_lowercase() {
            i += 1;
        }
        let sym = &s[start..i];
        let z = (1u8..=118u8)
            .find(|&z| element_symbol(z) == Some(sym))
            .ok_or_else(|| format!("unknown element `{sym}` in formula `{raw}`"))?;
        let count_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let count: u32 = if i > count_start {
            s[count_start..i]
                .parse::<u32>()
                .map_err(|_| format!("invalid count in formula `{raw}`"))?
        } else {
            1
        };
        if count > MAX_FORMULA_ELEMENT_COUNT {
            return Err(format!(
                "element count {count} for `{sym}` in formula `{raw}` exceeds maximum allowed ({MAX_FORMULA_ELEMENT_COUNT})"
            ));
        }
        if count > 0 {
            let elem_total = element_totals.entry(z).or_insert(0);
            let next_elem = elem_total
                .checked_add(count)
                .filter(|&v| v <= MAX_FORMULA_ELEMENT_COUNT)
                .ok_or_else(|| {
                    format!(
                        "cumulative element count for `{sym}` in formula `{raw}` exceeds maximum allowed ({MAX_FORMULA_ELEMENT_COUNT})"
                    )
                })?;
            let next_total = total_atoms
                .checked_add(count)
                .filter(|&v| v <= MAX_FORMULA_TOTAL_ATOMS)
                .ok_or_else(|| {
                    format!(
                        "total atom count in formula `{raw}` exceeds maximum allowed ({MAX_FORMULA_TOTAL_ATOMS})"
                    )
                })?;
            *elem_total = next_elem;
            total_atoms = next_total;
            comp.add(z, 0, count);
            any = true;
        }
    }
    if !any {
        return Err(format!("could not parse any elements from formula `{raw}`"));
    }
    Ok(comp)
}

/// Active-canvas theoretical isotope fallback for [`ms_match_hrms_envelope_impl`].
#[derive(Debug, Clone)]
pub struct HrmsCanvasFallback {
    pub formula: String,
    pub adduct: String,
    pub peaks: Vec<(f64, f64)>,
}

pub fn ms_match_hrms_envelope_impl(
    req: &MatchHrmsRequestDto,
    canvas_fallback: Option<&HrmsCanvasFallback>,
    v05: &V05SessionState,
) -> Result<HrmsMatchReportDto, String> {
    let started = Instant::now();
    let (theo_pairs, resolved_formula, resolved_adduct): (
        Vec<(f64, f64)>,
        Option<String>,
        Option<String>,
    ) = if let Some(ref explicit) = req.theoretical_peaks
        && !explicit.is_empty()
    {
        if explicit.len() > 128 {
            return Err("theoretical_peaks exceeds safety limit of 128 isotopologues".to_owned());
        }
        (
            explicit.iter().map(|p| p.as_pair()).collect(),
            req.formula.clone(),
            req.adduct.clone(),
        )
    } else if let Some(formula_str) = req
        .formula
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let comp = parse_simple_formula(formula_str)?;
        let adduct_str = req.adduct.as_deref().unwrap_or("M+H");
        let (iso_adduct, _) = parse_esi_adduct(adduct_str);
        let pat = simulate_isotope_pattern(&comp, iso_adduct, 10_000.0);
        let pairs: Vec<(f64, f64)> = pat
            .peaks
            .into_iter()
            .map(|p| (p.mz, p.relative_intensity))
            .collect();
        if pairs.is_empty() {
            return Err(format!(
                "failed to simulate theoretical isotope envelope for `{formula_str}`"
            ));
        }
        (pairs, Some(formula_str.to_owned()), Some(adduct_str.to_owned()))
    } else if let Some(fb) = canvas_fallback
        && !fb.peaks.is_empty()
    {
        (
            fb.peaks.clone(),
            Some(fb.formula.clone()),
            Some(fb.adduct.clone()),
        )
    } else {
        return Err(
            "theoretical_peaks, formula, or an active canvas molecule is required for HRMS matching"
                .to_owned(),
        );
    };

    let tol_ppm = req.tolerance_ppm.unwrap_or(5.0);
    if !tol_ppm.is_finite() || tol_ppm <= 0.0 || tol_ppm > 1_000.0 {
        return Err(format!(
            "tolerance_ppm must be finite and in (0, 1000] (got {tol_ppm})"
        ));
    }

    let guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let loaded = guard
        .active_mzml
        .as_ref()
        .ok_or_else(|| "no .mzML LC-MS run loaded".to_owned())?;

    #[cfg(not(target_arch = "wasm32"))]
    if loaded.streaming_indexed && loaded.run.spectra.len() < loaded.total_spectrum_count {
        let source_path = loaded.source_path.clone();
        let cached_apex = loaded.run.spectra.first().cloned();
        drop(guard);

        let mut reader = spectra_io::indexed_mzml::IndexedMzmlReader::open(&source_path)
            .map_err(|e| format!("streaming indexed mzML open failed: {e}"))?;

        if let Some([rt_a, rt_b]) = req.rt_window {
            if !rt_a.is_finite() || !rt_b.is_finite() {
                return Err("rt_window bounds must be finite".to_owned());
            }
            let lo = rt_a.min(rt_b);
            let hi = rt_a.max(rt_b);
            let bin_da = 0.002_f64;
            let mut bins: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
            let mut scan_count = 0usize;
            for item in reader.stream_spectra_in_rt_range(lo * 60.0, hi * 60.0) {
                let spec = item.map_err(|e| format!("streaming HRMS window decode failed: {e}"))?;
                if spec.ms_level != 1
                    || !spec.retention_time_min.is_finite()
                    || spec.retention_time_min < lo
                    || spec.retention_time_min > hi
                {
                    continue;
                }
                scan_count += 1;
                for (&mz, &inten) in spec.mz.iter().zip(&spec.intensities) {
                    if !mz.is_finite() || !inten.is_finite() || inten <= 0.0 {
                        continue;
                    }
                    let scaled = (mz / bin_da).round();
                    if !scaled.is_finite() || scaled.abs() > 1e15 {
                        continue;
                    }
                    #[allow(clippy::cast_possible_truncation)]
                    let bin_idx = scaled as i64;
                    let entry = bins.entry(bin_idx).or_insert((0.0, 0.0));
                    entry.0 += mz * inten;
                    entry.1 += inten;
                }
            }
            if scan_count == 0 || bins.is_empty() {
                return Err(format!(
                    "no MS1 peaks found in retention-time window [{rt_a:.3}, {rt_b:.3}] min"
                ));
            }
            let denom = scan_count as f64;
            let mut mz = Vec::with_capacity(bins.len());
            let mut intensities = Vec::with_capacity(bins.len());
            for (weighted_mz, inten_sum) in bins.into_values() {
                if inten_sum > 0.0 {
                    mz.push(weighted_mz / inten_sum);
                    intensities.push(inten_sum / denom);
                }
            }
            let synthetic = MsSpectrum {
                id: format!("avg_ms1_{lo:.3}_{hi:.3}min"),
                index: 0,
                ms_level: 1,
                retention_time_min: 0.5 * (lo + hi),
                polarity: Polarity::Unknown,
                representation: SpectrumRepresentation::Centroid,
                tic: intensities.iter().sum(),
                base_peak_mz: None,
                base_peak_intensity: None,
                precursor_mz: None,
                mz,
                intensities,
            };
            let report = match_hrms_isotope_envelope(&synthetic, &theo_pairs, tol_ppm);
            return Ok(adapt_hrms_match_report(
                synthetic.id,
                synthetic.retention_time_min,
                resolved_formula,
                resolved_adduct,
                report,
                started.elapsed().as_secs_f64() * 1000.0,
            ));
        }

        let streamed_spec: MsSpectrum = if let Some(idx) = req.scan_index {
            reader
                .read_spectrum_by_index(idx)
                .map_err(|e| format!("streaming spectrum index {idx} read failed: {e}"))?
        } else if let Some(rt) = req.rt_min {
            if !rt.is_finite() {
                return Err("rt_min must be finite".to_owned());
            }
            let mut best: Option<(f64, MsSpectrum)> = None;
            for item in reader.stream_spectra_in_rt_range((rt - 1.0) * 60.0, (rt + 1.0) * 60.0) {
                let spec = item.map_err(|e| format!("streaming HRMS scan decode failed: {e}"))?;
                if spec.ms_level != 1 || !spec.retention_time_min.is_finite() {
                    continue;
                }
                let dist = (spec.retention_time_min - rt).abs();
                if best.as_ref().is_none_or(|(d, _)| dist < *d) {
                    best = Some((dist, spec));
                }
            }
            if best.is_none() {
                for item in reader.stream_spectra_in_rt_range(-1.0e9, 1.0e9) {
                    let spec =
                        item.map_err(|e| format!("streaming HRMS scan decode failed: {e}"))?;
                    if spec.ms_level != 1 || !spec.retention_time_min.is_finite() {
                        continue;
                    }
                    let dist = (spec.retention_time_min - rt).abs();
                    if best.as_ref().is_none_or(|(d, _)| dist < *d) {
                        best = Some((dist, spec));
                    }
                }
            }
            best.map(|(_, s)| s)
                .ok_or_else(|| format!("no MS1 spectrum near retention time {rt} min"))?
        } else if let Some(apex) = cached_apex.filter(|s| !s.mz.is_empty()) {
            apex
        } else {
            let mut first_ms1 = None;
            for item in reader.stream_spectra_in_rt_range(-1.0e9, 1.0e9) {
                let spec = item.map_err(|e| format!("streaming HRMS scan decode failed: {e}"))?;
                if spec.ms_level == 1 {
                    first_ms1 = Some(spec);
                    break;
                }
            }
            first_ms1.ok_or_else(|| "loaded .mzML run contains no MS1 spectra".to_owned())?
        };

        let report = match_hrms_isotope_envelope(&streamed_spec, &theo_pairs, tol_ppm);
        return Ok(adapt_hrms_match_report(
            streamed_spec.id,
            streamed_spec.retention_time_min,
            resolved_formula,
            resolved_adduct,
            report,
            started.elapsed().as_secs_f64() * 1000.0,
        ));
    }

    if let Some([rt_a, rt_b]) = req.rt_window {
        if !rt_a.is_finite() || !rt_b.is_finite() {
            return Err("rt_window bounds must be finite".to_owned());
        }
        let avg_peaks = loaded.run.average_ms1_window(rt_a, rt_b, 0.002);
        if avg_peaks.is_empty() {
            return Err(format!(
                "no MS1 peaks found in retention-time window [{rt_a:.3}, {rt_b:.3}] min"
            ));
        }
        let (mz, intensities): (Vec<f64>, Vec<f64>) = avg_peaks.into_iter().unzip();
        let synthetic = MsSpectrum {
            id: format!("avg_ms1_{:.3}_{:.3}min", rt_a.min(rt_b), rt_a.max(rt_b)),
            index: 0,
            ms_level: 1,
            retention_time_min: 0.5 * (rt_a + rt_b),
            polarity: Polarity::Unknown,
            representation: SpectrumRepresentation::Centroid,
            tic: intensities.iter().sum(),
            base_peak_mz: None,
            base_peak_intensity: None,
            precursor_mz: None,
            mz,
            intensities,
        };
        let report = match_hrms_isotope_envelope(&synthetic, &theo_pairs, tol_ppm);
        return Ok(adapt_hrms_match_report(
            synthetic.id,
            synthetic.retention_time_min,
            resolved_formula,
            resolved_adduct,
            report,
            started.elapsed().as_secs_f64() * 1000.0,
        ));
    }

    let spec: &MsSpectrum = if let Some(rt) = req.rt_min {
        loaded
            .run
            .ms1_at_rt(rt)
            .ok_or_else(|| format!("no MS1 spectrum near retention time {rt} min"))?
    } else if let Some(idx) = req.scan_index {
        loaded
            .run
            .spectra
            .get(idx)
            .ok_or_else(|| format!("spectrum index {idx} out of range"))?
    } else if let Some(apex_rt) = loaded.run.tic.apex_rt_min {
        loaded
            .run
            .ms1_at_rt(apex_rt)
            .or_else(|| loaded.run.ms1_spectra().next())
            .ok_or_else(|| "loaded .mzML run contains no MS1 spectra".to_owned())?
    } else {
        loaded
            .run
            .ms1_spectra()
            .next()
            .ok_or_else(|| "loaded .mzML run contains no MS1 spectra".to_owned())?
    };

    let report = match_hrms_isotope_envelope(spec, &theo_pairs, tol_ppm);
    Ok(adapt_hrms_match_report(
        spec.id.clone(),
        spec.retention_time_min,
        resolved_formula,
        resolved_adduct,
        report,
        started.elapsed().as_secs_f64() * 1000.0,
    ))
}

// -----------------------------------------------------------------------------
// 3D Conformers, Biopolymers, Mechanisms, TLC & Publishing Implementations
// -----------------------------------------------------------------------------

fn fnv1a_u64_mix(mut h: u64, v: u64) -> u64 {
    for b in v.to_le_bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01B3);
    }
    h
}

/// Deterministic heavy-atom topology fingerprint of a [`PredictMolecule`] (atom IDs, atomic
/// numbers, attached H counts, and heavy-heavy bonds), used to verify cached conformer NOE
/// mappings still match the active canvas.
fn predict_molecule_heavy_fingerprint(mol: &PredictMolecule) -> u64 {
    let mut explicit_h_ids: std::collections::BTreeSet<u64> = std::collections::BTreeSet::new();
    for a in &mol.atoms {
        if element_atomic_number(&a.element) == 1 {
            explicit_h_ids.insert(a.id);
        }
    }
    let mut bonded_h_counts: BTreeMap<u64, u32> = BTreeMap::new();
    let mut heavy_bonds: Vec<(u64, u64)> = Vec::new();
    for b in &mol.bonds {
        let a_is_h = explicit_h_ids.contains(&b.begin);
        let b_is_h = explicit_h_ids.contains(&b.end);
        if a_is_h && !b_is_h {
            *bonded_h_counts.entry(b.end).or_insert(0) += 1;
        } else if b_is_h && !a_is_h {
            *bonded_h_counts.entry(b.begin).or_insert(0) += 1;
        } else if !a_is_h && !b_is_h {
            let pair = if b.begin <= b.end {
                (b.begin, b.end)
            } else {
                (b.end, b.begin)
            };
            heavy_bonds.push(pair);
        }
    }
    let mut heavy_atoms: Vec<(u64, u8, u32)> = mol
        .atoms
        .iter()
        .filter_map(|a| {
            let z = element_atomic_number(&a.element);
            if z <= 1 {
                return None;
            }
            let hs = u32::from(a.implicit_h)
                + u32::from(a.explicit_h_count)
                + bonded_h_counts.get(&a.id).copied().unwrap_or(0);
            Some((a.id, z, hs))
        })
        .collect();
    heavy_atoms.sort_unstable();
    heavy_bonds.sort_unstable();

    let mut h: u64 = 0xCBF2_9CE4_8422_2325;
    h = fnv1a_u64_mix(h, heavy_atoms.len() as u64);
    for (id, z, hs) in heavy_atoms {
        h = fnv1a_u64_mix(h, id);
        h = fnv1a_u64_mix(h, u64::from(z));
        h = fnv1a_u64_mix(h, u64::from(hs));
    }
    h = fnv1a_u64_mix(h, heavy_bonds.len() as u64);
    for (u, v) in heavy_bonds {
        h = fnv1a_u64_mix(h, u);
        h = fnv1a_u64_mix(h, v);
    }
    h
}

fn bond_orders_compatible(conf_order: u8, scene_order: PredictBondOrder, scene_both_arom: bool) -> bool {
    match scene_order {
        PredictBondOrder::Triple => conf_order == 3,
        PredictBondOrder::Aromatic => matches!(conf_order, 1 | 2 | 4),
        PredictBondOrder::Single => conf_order == 1 || (conf_order == 4 && scene_both_arom),
        PredictBondOrder::Double | PredictBondOrder::DoubleStereo(_) => {
            conf_order == 2 || (conf_order == 4 && scene_both_arom)
        }
    }
}

fn refine_wl_colors(initial: &[u64], adj: &[Vec<usize>], rounds: usize) -> Vec<u64> {
    let mut colors = initial.to_vec();
    for _ in 0..rounds {
        let mut next = Vec::with_capacity(colors.len());
        for (u, &cur) in colors.iter().enumerate() {
            let mut nbr_colors: Vec<u64> = adj[u].iter().map(|&v| colors[v]).collect();
            nbr_colors.sort_unstable();
            let mut h: u64 = 0xCBF2_9CE4_8422_2325;
            h = fnv1a_u64_mix(h, cur);
            h = fnv1a_u64_mix(h, nbr_colors.len() as u64);
            for nc in nbr_colors {
                h = fnv1a_u64_mix(h, nc);
            }
            next.push(h);
        }
        colors = next;
    }
    colors
}

/// Maps each conformer heavy-atom index `k` (`0..n_heavy`) to the exact canvas `SceneAtom.id.0`
/// via exact heavy-atom graph isomorphism (matching atomic number, attached hydrogen count,
/// heavy-atom degree, and compatible bond orders). Returns `None` whenever the canvas cannot be
/// matched unambiguously (e.g., superatoms, dummy atoms, atom count/topology mismatch, or search
/// budget exceeded) so callers safely skip cached NOEs instead of guessing `heavy_parent + 1`.
fn match_conformer_to_scene_heavy_ids(
    ensemble: &ConformerEnsemble,
    scene: &SceneGraph,
) -> Option<(Vec<u64>, u64)> {
    const MAX_GRAPH_MATCH_HEAVY_ATOMS: usize = 160;
    const MAX_BACKTRACK_STEPS: usize = 20_000;

    if !scene.superatoms.is_empty() || scene.atoms.is_empty() {
        return None;
    }
    if scene
        .atoms
        .iter()
        .any(|a| a.element.trim() == "*" || element_atomic_number(&a.element) == 0)
    {
        return None;
    }
    let conf = ensemble.conformers.first()?;
    let predict_mol = scene_to_predict_molecule(scene);

    // 1. Extract conformer heavy-atom graph; require contiguous heavy-atom indices `0..n_heavy`.
    let conf_heavy_atoms: Vec<&Atom3DCoord> =
        conf.atoms.iter().filter(|a| a.atomic_num > 1).collect();
    let n = conf_heavy_atoms.len();
    if n == 0 || n > MAX_GRAPH_MATCH_HEAVY_ATOMS {
        return None;
    }
    let mut conf_z = vec![0u8; n];
    let mut seen_idx = vec![false; n];
    let mut is_conf_h: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
    for a in &conf.atoms {
        if a.atomic_num == 1 {
            is_conf_h.insert(a.index);
        } else if a.atomic_num > 1 {
            if a.index >= n || seen_idx[a.index] {
                return None;
            }
            seen_idx[a.index] = true;
            conf_z[a.index] = a.atomic_num;
        } else {
            return None;
        }
    }
    if !seen_idx.iter().all(|&s| s) {
        return None;
    }

    let mut conf_h_count = vec![0u32; n];
    let mut conf_adj: Vec<Vec<(usize, u8)>> = vec![Vec::new(); n];
    let mut conf_heavy_bonds = 0usize;
    for b in &conf.bonds {
        let u_h = is_conf_h.contains(&b.begin_idx);
        let v_h = is_conf_h.contains(&b.end_idx);
        if u_h && !v_h && b.end_idx < n {
            conf_h_count[b.end_idx] += 1;
        } else if v_h && !u_h && b.begin_idx < n {
            conf_h_count[b.begin_idx] += 1;
        } else if !u_h && !v_h && b.begin_idx < n && b.end_idx < n && b.begin_idx != b.end_idx {
            conf_adj[b.begin_idx].push((b.end_idx, b.order));
            conf_adj[b.end_idx].push((b.begin_idx, b.order));
            conf_heavy_bonds += 1;
        }
    }

    // 2. Extract scene heavy-atom graph from `PredictMolecule`.
    let mut scene_h_ids: std::collections::BTreeSet<u64> = std::collections::BTreeSet::new();
    let mut scene_ids: Vec<u64> = Vec::with_capacity(n);
    let mut scene_z: Vec<u8> = Vec::with_capacity(n);
    let mut scene_arom: Vec<bool> = Vec::with_capacity(n);
    let mut scene_h_count: Vec<u32> = Vec::with_capacity(n);
    let mut scene_id_to_pos: BTreeMap<u64, usize> = BTreeMap::new();
    for a in &predict_mol.atoms {
        let z = element_atomic_number(&a.element);
        if z == 0 {
            return None;
        }
        if z == 1 {
            scene_h_ids.insert(a.id);
        } else {
            let pos = scene_ids.len();
            scene_id_to_pos.insert(a.id, pos);
            scene_ids.push(a.id);
            scene_z.push(z);
            scene_arom.push(a.is_aromatic);
            scene_h_count.push(u32::from(a.implicit_h) + u32::from(a.explicit_h_count));
        }
    }
    if scene_ids.len() != n {
        return None;
    }
    let mut scene_adj: Vec<Vec<(usize, PredictBondOrder)>> = vec![Vec::new(); n];
    let mut scene_heavy_bonds = 0usize;
    for b in &predict_mol.bonds {
        let u_h = scene_h_ids.contains(&b.begin);
        let v_h = scene_h_ids.contains(&b.end);
        if u_h && !v_h {
            if let Some(&pos) = scene_id_to_pos.get(&b.end) {
                scene_h_count[pos] += 1;
            }
        } else if v_h && !u_h {
            if let Some(&pos) = scene_id_to_pos.get(&b.begin) {
                scene_h_count[pos] += 1;
            }
        } else if !u_h && !v_h {
            let (&u, &v) = (scene_id_to_pos.get(&b.begin)?, scene_id_to_pos.get(&b.end)?);
            if u != v {
                scene_adj[u].push((v, b.order));
                scene_adj[v].push((u, b.order));
                scene_heavy_bonds += 1;
            }
        }
    }
    if conf_heavy_bonds != scene_heavy_bonds {
        return None;
    }

    // 3. 2-round Weisfeiler-Lehman color refinement to prune non-matching candidates instantly.
    let conf_plain_adj: Vec<Vec<usize>> = conf_adj
        .iter()
        .map(|nbrs| nbrs.iter().map(|&(v, _)| v).collect())
        .collect();
    let scene_plain_adj: Vec<Vec<usize>> = scene_adj
        .iter()
        .map(|nbrs| nbrs.iter().map(|&(v, _)| v).collect())
        .collect();
    let init_color = |z: u8, deg: usize, hs: u32| -> u64 {
        let mut h = 0xCBF2_9CE4_8422_2325_u64;
        h = fnv1a_u64_mix(h, u64::from(z));
        h = fnv1a_u64_mix(h, deg as u64);
        fnv1a_u64_mix(h, u64::from(hs))
    };
    let conf_init: Vec<u64> = (0..n)
        .map(|u| init_color(conf_z[u], conf_adj[u].len(), conf_h_count[u]))
        .collect();
    let scene_init: Vec<u64> = (0..n)
        .map(|u| init_color(scene_z[u], scene_adj[u].len(), scene_h_count[u]))
        .collect();
    let conf_colors = refine_wl_colors(&conf_init, &conf_plain_adj, 2);
    let scene_colors = refine_wl_colors(&scene_init, &scene_plain_adj, 2);

    let mut c_sorted = conf_colors.clone();
    let mut s_sorted = scene_colors.clone();
    c_sorted.sort_unstable();
    s_sorted.sort_unstable();
    if c_sorted != s_sorted {
        return None;
    }

    // 4. Build candidate lists and order variables by MRV (fewest candidates first).
    let mut candidates: Vec<Vec<usize>> = Vec::with_capacity(n);
    for u in 0..n {
        let cands: Vec<usize> = (0..n)
            .filter(|&s| {
                conf_colors[u] == scene_colors[s]
                    && conf_z[u] == scene_z[s]
                    && conf_h_count[u] == scene_h_count[s]
                    && conf_adj[u].len() == scene_adj[s].len()
            })
            .collect();
        if cands.is_empty() {
            return None;
        }
        candidates.push(cands);
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&u| (candidates[u].len(), std::cmp::Reverse(conf_adj[u].len()), u));

    let mut conf_to_scene: Vec<Option<usize>> = vec![None; n];
    let mut scene_used: Vec<bool> = vec![false; n];
    let mut steps = 0usize;

    #[allow(clippy::too_many_arguments)]
    fn backtrack(
        depth: usize,
        order: &[usize],
        candidates: &[Vec<usize>],
        conf_adj: &[Vec<(usize, u8)>],
        scene_adj: &[Vec<(usize, PredictBondOrder)>],
        scene_arom: &[bool],
        conf_to_scene: &mut [Option<usize>],
        scene_used: &mut [bool],
        steps: &mut usize,
    ) -> bool {
        if depth == order.len() {
            return true;
        }
        if *steps >= MAX_BACKTRACK_STEPS {
            return false;
        }
        let u = order[depth];
        for &s in &candidates[u] {
            if scene_used[s] {
                continue;
            }
            *steps += 1;
            if *steps >= MAX_BACKTRACK_STEPS {
                return false;
            }
            let mut ok = true;
            for &(u_nbr, c_ord) in &conf_adj[u] {
                if let Some(s_nbr) = conf_to_scene[u_nbr] {
                    let matched_edge = scene_adj[s].iter().any(|&(sn, s_ord)| {
                        sn == s_nbr
                            && bond_orders_compatible(
                                c_ord,
                                s_ord,
                                scene_arom[s] && scene_arom[s_nbr],
                            )
                    });
                    if !matched_edge {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            conf_to_scene[u] = Some(s);
            scene_used[s] = true;
            if backtrack(
                depth + 1,
                order,
                candidates,
                conf_adj,
                scene_adj,
                scene_arom,
                conf_to_scene,
                scene_used,
                steps,
            ) {
                return true;
            }
            conf_to_scene[u] = None;
            scene_used[s] = false;
        }
        false
    }

    if !backtrack(
        0,
        &order,
        &candidates,
        &conf_adj,
        &scene_adj,
        &scene_arom,
        &mut conf_to_scene,
        &mut scene_used,
        &mut steps,
    ) {
        return None;
    }

    let mapped_ids: Vec<u64> = conf_to_scene
        .into_iter()
        .map(|s_opt| scene_ids[s_opt.expect("complete bijection")])
        .collect();
    let fingerprint = predict_molecule_heavy_fingerprint(&predict_mol);
    Some((mapped_ids, fingerprint))
}

/// Aggregates multiple H···H Boltzmann `r_eff` contacts sharing the same heavy-atom pair
/// `(heavy_a, heavy_b)` via `((1 / n) * sum(r^-6))^(-1/6)` (AR-V05-2 P1-10) using the explicit
/// conformer heavy-atom index -> canvas `AtomId.0` table (AR-V05-2 P0-5).
fn aggregate_heavy_noe_distances(
    raw_noes: &[InterprotonNoeDistance],
    heavy_atom_ids: &[u64],
) -> Vec<NoeDistance3D> {
    let mut accum: BTreeMap<(u64, u64), (f64, usize)> = BTreeMap::new();
    for d in raw_noes {
        let (Some(hi), Some(hj)) = (d.heavy_parent_i, d.heavy_parent_j) else {
            continue;
        };
        let (Some(&id_a), Some(&id_b)) = (heavy_atom_ids.get(hi), heavy_atom_ids.get(hj)) else {
            continue;
        };
        if id_a == id_b || !d.r_eff_angstrom.is_finite() || d.r_eff_angstrom <= 1e-6 {
            continue;
        }
        let pair = if id_a < id_b {
            (id_a, id_b)
        } else {
            (id_b, id_a)
        };
        let entry = accum.entry(pair).or_insert((0.0, 0));
        entry.0 += d.r_eff_angstrom.powi(-6);
        entry.1 += 1;
    }
    accum
        .into_iter()
        .filter_map(|((atom_a, atom_b), (sum_inv6, n))| {
            if n == 0 || !sum_inv6.is_finite() || sum_inv6 <= 0.0 {
                return None;
            }
            let r_eff = ((1.0 / n as f64) * sum_inv6).powf(-1.0 / 6.0);
            r_eff.is_finite().then_some(NoeDistance3D {
                atom_a,
                atom_b,
                effective_dist_angstrom: r_eff,
            })
        })
        .collect()
}

pub fn chem_generate_etkdg_ensemble_impl(
    smiles: &str,
    cache_key: &str,
    req: &EtkdgEnsembleRequestDto,
    v05: &V05SessionState,
) -> Result<ConformerEnsembleDto, String> {
    chem_generate_etkdg_ensemble_with_scene_impl(smiles, cache_key, None, req, v05)
}

pub fn resolve_etkdg_target_from_engine(
    engine: &mut EngineCore,
    req: &EtkdgEnsembleRequestDto,
) -> Result<(String, String, Option<String>, Option<SceneGraph>), String> {
    let explicit_smiles = req
        .smiles
        .as_deref()
        .and_then(clean_live_smiles)
        .map(str::to_owned);
    if let Some(s) = explicit_smiles {
        let (compound_key, scene_opt) = if !engine.scene.atoms.is_empty() {
            (
                Some(format!("compound:{}", engine.active_compound_id())),
                Some(engine.scene.clone()),
            )
        } else {
            (None, None)
        };
        return Ok((s.clone(), format!("smiles:{s}"), compound_key, scene_opt));
    }

    if engine.scene.atoms.is_empty() {
        return Err("canvas is empty and no SMILES was provided".to_owned());
    }
    if clean_live_smiles(&engine.properties.smiles).is_none() {
        engine.refresh_properties(true);
    }
    let live = clean_live_smiles(&engine.properties.smiles)
        .map(str::to_owned)
        .or_else(|| {
            let flat = draw_ops::flatten_superatoms(&engine.scene);
            chem_model::naming::scene_to_smiles(&flat)
        })
        .ok_or_else(|| {
            "could not derive SMILES from active canvas; provide `smiles` explicitly".to_owned()
        })?;
    let cid = engine.active_compound_id().to_owned();
    Ok((live, format!("compound:{cid}"), None, Some(engine.scene.clone())))
}

/// Pure-Rust testable mirror of `chem_generate_etkdg_ensemble` that resolves `req.smiles`
/// (filtering UI placeholders via `clean_live_smiles`) and populates both `"smiles:{s}"` and
/// `"compound:{cid}"` when the conformer graph matches the active canvas scene.
pub fn chem_generate_etkdg_ensemble_for_engine_impl(
    engine: &mut EngineCore,
    v05: &V05SessionState,
    req: &EtkdgEnsembleRequestDto,
) -> Result<ConformerEnsembleDto, String> {
    let (resolved_smiles, cache_key, secondary_compound_key, source_scene) =
        resolve_etkdg_target_from_engine(engine, req)?;
    chem_generate_etkdg_ensemble_with_scene_and_alias_impl(
        &resolved_smiles,
        &cache_key,
        secondary_compound_key.as_deref(),
        source_scene.as_ref(),
        req,
        v05,
    )
}

pub fn chem_generate_etkdg_ensemble_with_scene_impl(
    smiles: &str,
    cache_key: &str,
    source_scene: Option<&SceneGraph>,
    req: &EtkdgEnsembleRequestDto,
    v05: &V05SessionState,
) -> Result<ConformerEnsembleDto, String> {
    chem_generate_etkdg_ensemble_with_scene_and_alias_impl(
        smiles,
        cache_key,
        None,
        source_scene,
        req,
        v05,
    )
}

pub fn chem_generate_etkdg_ensemble_with_scene_and_alias_impl(
    smiles: &str,
    cache_key: &str,
    secondary_compound_key: Option<&str>,
    source_scene: Option<&SceneGraph>,
    req: &EtkdgEnsembleRequestDto,
    v05: &V05SessionState,
) -> Result<ConformerEnsembleDto, String> {
    let started = Instant::now();
    let trimmed = smiles.trim();
    if trimmed.is_empty() {
        return Err("SMILES must not be empty".to_owned());
    }
    if trimmed.len() > MAX_SMILES_BYTES {
        return Err(format!(
            "SMILES exceeds maximum allowed length of {MAX_SMILES_BYTES} bytes"
        ));
    }
    let max_confs = req.max_confs.unwrap_or(10).clamp(1, MAX_ETKDG_CONFS);
    let seed = req.seed.unwrap_or(2026_0401);
    let noe_cutoff = req
        .noe_cutoff_angstrom
        .unwrap_or(DEFAULT_NOE_CUTOFF_ANGSTROM)
        .clamp(0.5, 15.0);

    let mut ensemble = generate_conformer_ensemble(trimmed, max_confs, seed)
        .map_err(|e| format!("3D conformer generation failed: {e}"))?;
    if let Some(temp_k) = req.temperature_k
        && temp_k.is_finite()
        && temp_k > 0.0
        && temp_k <= 2_000.0
    {
        ensemble.temperature_k = temp_k;
        let energies: Vec<f64> = ensemble.conformers.iter().map(|c| c.energy_kcal).collect();
        let weights = boltzmann_weights_at_temperature(&energies, temp_k);
        for (conf, w) in ensemble.conformers.iter_mut().zip(weights) {
            conf.boltzmann_weight = w;
        }
    }

    let noe_distances = if req.compute_noe_distances.unwrap_or(true) {
        compute_boltzmann_noe_distances(&ensemble, noe_cutoff)
    } else {
        Vec::new()
    };
    let dto = adapt_conformer_ensemble(
        &ensemble,
        noe_distances,
        started.elapsed().as_secs_f64() * 1000.0,
    );

    let (heavy_atom_ids, scene_fingerprint) = match source_scene
        .and_then(|scene| match_conformer_to_scene_heavy_ids(&ensemble, scene))
    {
        Some((ids, fp)) => (Some(ids), Some(fp)),
        None => (None, None),
    };

    if let Ok(mut guard) = v05.inner.lock() {
        if let Some(comp_key) = secondary_compound_key
            && comp_key != cache_key
            && heavy_atom_ids.is_some()
        {
            guard.store_conformer_ensemble_mapped(
                comp_key.to_owned(),
                ensemble.clone(),
                heavy_atom_ids.clone(),
                scene_fingerprint,
            );
        }
        guard.store_conformer_ensemble_mapped(
            cache_key.to_owned(),
            ensemble,
            heavy_atom_ids,
            scene_fingerprint,
        );
    }
    Ok(dto)
}

pub fn chem_measure_3d_geometry_impl(
    req: &Measure3DGeometryRequestDto,
    v05: &V05SessionState,
) -> Result<Geometry3DMeasurementDto, String> {
    let kind = match req.kind.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(k) => k.to_ascii_lowercase(),
        None => match req.atom_indices.len() {
            2 => "distance".to_owned(),
            3 => "angle".to_owned(),
            4 => "dihedral".to_owned(),
            other => {
                return Err(format!(
                    "cannot infer 3D geometry measurement kind from {other} atom_indices (expected 2, 3, or 4)"
                ));
            }
        },
    };
    let conf_idx = req.conformer_index.unwrap_or(0);

    let guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;

    let resolve_single_conf = || -> Result<Conformer3DEntry, String> {
        if let Some(ref pts) = req.atoms {
            if pts.len() > 2_000 {
                return Err("atoms count exceeds 2000 safety limit".to_owned());
            }
            return Ok(Conformer3DEntry {
                energy_kcal: 0.0,
                rel_energy_kcal: 0.0,
                boltzmann_weight: 1.0,
                force_field: "explicit".to_owned(),
                atoms: pts
                    .iter()
                    .enumerate()
                    .map(|(index, p)| Atom3DCoord {
                        index,
                        atomic_num: 6,
                        symbol: "C".to_owned(),
                        x: p.x,
                        y: p.y,
                        z: p.z,
                    })
                    .collect(),
                bonds: Vec::new(),
            });
        }
        if let Some(ref c) = req.conformer {
            if c.atoms.len() > 2_000 {
                return Err("conformer atom count exceeds 2000 safety limit".to_owned());
            }
            return Ok(Conformer3DEntry::from(c));
        }
        if let Some(ref ens) = req.ensemble {
            if ens.conformers.len() > MAX_ETKDG_CONFS {
                return Err(format!(
                    "ensemble conformer count exceeds {MAX_ETKDG_CONFS} safety limit"
                ));
            }
            return ens
                .conformers
                .get(conf_idx)
                .map(Conformer3DEntry::from)
                .ok_or_else(|| format!("conformer_index {conf_idx} out of range"));
        }
        let cached = guard
            .latest_conformer_ensemble()
            .ok_or_else(|| "no 3D conformer supplied or cached in session".to_owned())?;
        cached
            .conformers
            .get(conf_idx)
            .cloned()
            .ok_or_else(|| format!("cached conformer_index {conf_idx} out of range"))
    };

    match kind.as_str() {
        "distance" => {
            if req.atom_indices.len() != 2 {
                return Err("distance measurement requires exactly 2 atom_indices".to_owned());
            }
            let conf = resolve_single_conf()?;
            let d = measure_distance_angstrom(&conf, req.atom_indices[0], req.atom_indices[1])
                .ok_or_else(|| "could not measure distance for given atom_indices".to_owned())?;
            Ok(Geometry3DMeasurementDto {
                kind: "distance".to_owned(),
                atom_indices: req.atom_indices.clone(),
                value: d,
                unit: "angstrom".to_owned(),
                distance_angstrom: Some(d),
                angle_deg: None,
                dihedral_deg: None,
                conformation_class: None,
                intensity_class: None,
                noe_contacts: Vec::new(),
            })
        }
        "angle" => {
            if req.atom_indices.len() != 3 {
                return Err("angle measurement requires exactly 3 atom_indices".to_owned());
            }
            let conf = resolve_single_conf()?;
            let deg = measure_angle_deg(
                &conf,
                req.atom_indices[0],
                req.atom_indices[1],
                req.atom_indices[2],
            )
            .ok_or_else(|| "could not measure valence angle for given atom_indices".to_owned())?;
            Ok(Geometry3DMeasurementDto {
                kind: "angle".to_owned(),
                atom_indices: req.atom_indices.clone(),
                value: deg,
                unit: "deg".to_owned(),
                distance_angstrom: None,
                angle_deg: Some(deg),
                dihedral_deg: None,
                conformation_class: None,
                intensity_class: None,
                noe_contacts: Vec::new(),
            })
        }
        "dihedral" | "torsion" => {
            if req.atom_indices.len() != 4 {
                return Err("dihedral measurement requires exactly 4 atom_indices".to_owned());
            }
            let conf = resolve_single_conf()?;
            let meas = measure_dihedral(
                &conf,
                req.atom_indices[0],
                req.atom_indices[1],
                req.atom_indices[2],
                req.atom_indices[3],
            )
            .ok_or_else(|| "could not measure dihedral angle for given atom_indices".to_owned())?;
            Ok(Geometry3DMeasurementDto {
                kind: "dihedral".to_owned(),
                atom_indices: req.atom_indices.clone(),
                value: meas.dihedral_deg,
                unit: "deg".to_owned(),
                distance_angstrom: None,
                angle_deg: None,
                dihedral_deg: Some(meas.dihedral_deg),
                conformation_class: Some(meas.conformation_class),
                intensity_class: None,
                noe_contacts: Vec::new(),
            })
        }
        "boltzmann_noe" | "noe" => {
            let ensemble: ConformerEnsemble = if let Some(ref e) = req.ensemble {
                if e.conformers.len() > MAX_ETKDG_CONFS {
                    return Err(format!(
                        "ensemble conformer count exceeds {MAX_ETKDG_CONFS} safety limit"
                    ));
                }
                ConformerEnsemble::from(e)
            } else if let Some(ref c) = req.conformer {
                ConformerEnsemble {
                    smiles: String::new(),
                    method: "single_conformer".to_owned(),
                    temperature_k: 298.15,
                    conformers: vec![Conformer3DEntry::from(c)],
                }
            } else {
                guard
                    .latest_conformer_ensemble()
                    .cloned()
                    .ok_or_else(|| "no 3D conformer ensemble supplied or cached".to_owned())?
            };

            let cutoff = req
                .noe_cutoff_angstrom
                .unwrap_or(DEFAULT_NOE_CUTOFF_ANGSTROM)
                .clamp(0.5, 15.0);

            if req.atom_indices.len() == 2 {
                let (i, j) = (req.atom_indices[0], req.atom_indices[1]);
                let has_positive_weights = ensemble
                    .conformers
                    .iter()
                    .any(|c| c.boltzmann_weight.is_finite() && c.boltzmann_weight > 0.0);
                let dw: Vec<(f64, f64)> = ensemble
                    .conformers
                    .iter()
                    .filter_map(|c| {
                        let w = if has_positive_weights {
                            if c.boltzmann_weight.is_finite() && c.boltzmann_weight > 0.0 {
                                c.boltzmann_weight
                            } else {
                                return None;
                            }
                        } else {
                            1.0
                        };
                        let d = measure_distance_angstrom(c, i, j)?;
                        Some((d, w))
                    })
                    .collect();
                let r_eff = boltzmann_average_r6(&dw).ok_or_else(|| {
                    "could not compute Boltzmann r^-6 distance for given atom_indices".to_owned()
                })?;
                let cls = rdkit_noe_class_str(classify_noe_intensity(r_eff));
                return Ok(Geometry3DMeasurementDto {
                    kind: "boltzmann_noe".to_owned(),
                    atom_indices: req.atom_indices.clone(),
                    value: r_eff,
                    unit: "angstrom".to_owned(),
                    distance_angstrom: Some(r_eff),
                    angle_deg: None,
                    dihedral_deg: None,
                    conformation_class: None,
                    intensity_class: Some(cls.to_owned()),
                    noe_contacts: Vec::new(),
                });
            }

            let contacts: Vec<crate::v05_dto::InterprotonNoeDistanceDto> =
                compute_boltzmann_noe_distances(&ensemble, cutoff)
                    .into_iter()
                    .map(Into::into)
                    .collect();
            let first_val = contacts.first().map_or(0.0, |c| c.r_eff_angstrom);
            Ok(Geometry3DMeasurementDto {
                kind: "boltzmann_noe".to_owned(),
                atom_indices: Vec::new(),
                value: first_val,
                unit: "angstrom".to_owned(),
                distance_angstrom: contacts.first().map(|c| c.r_eff_angstrom),
                angle_deg: None,
                dihedral_deg: None,
                conformation_class: None,
                intensity_class: None,
                noe_contacts: contacts,
            })
        }
        other => Err(format!(
            "unsupported 3D geometry measurement kind `{other}` (expected distance, angle, dihedral, boltzmann_noe)"
        )),
    }
}

pub fn chem_build_helm_biopolymer_impl(
    engine: Option<&mut EngineCore>,
    req: &BuildHelmRequestDto,
) -> Result<BiopolymerBuildDto, String> {
    let started = Instant::now();
    let kind = parse_biopolymer_kind(&req.kind)?;
    let built = build_biopolymer(&req.sequence, kind, req.cyclic.unwrap_or(false))?;
    if req.insert_into_canvas == Some(true)
        && !built.scene.atoms.is_empty()
        && let Some(eng) = engine
    {
        let mut scene = built.scene.clone();
        scene.style_id = eng.active_style_id.clone();
        let label = format!("Insert biopolymer {}", built.normalized_sequence);
        eng.commit_external_scene(scene, &label)?;
        eng.refresh_properties(false);
    }
    Ok(BiopolymerBuildDto {
        result: built,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

pub fn chem_check_mechanism_step_impl(
    engine: &mut EngineCore,
    req: &MechanismCheckRequestDto,
) -> Result<MechanismStepResultDto, String> {
    if req.arrows.is_empty() {
        return Err("mechanism check requires at least one electron-pushing arrow".to_owned());
    }
    if req.arrows.len() > MAX_MECHANISM_ARROWS {
        return Err(format!(
            "mechanism arrow count {} exceeds safety limit of {MAX_MECHANISM_ARROWS}",
            req.arrows.len()
        ));
    }
    let mut core_arrows = Vec::with_capacity(req.arrows.len());
    for a in &req.arrows {
        core_arrows.push(MechanismArrow::try_from(a)?);
    }

    let scene = req.scene_override.as_ref().unwrap_or(&engine.scene);
    if scene.atoms.is_empty() {
        return Err("scene is empty: draw a molecule before checking mechanism arrows".to_owned());
    }

    let result = apply_mechanism_step(scene, &core_arrows)?;
    let mut applied = false;
    if req.apply_to_scene == Some(true) && req.scene_override.is_none() {
        engine.commit_external_scene(result.next_scene.clone(), "Apply mechanism step")?;
        applied = true;
    }
    adapt_mechanism_step_result(result, applied)
}

pub fn chem_render_tlc_svg_impl(plate: &TlcPlateInputDto) -> Result<RenderTlcSvgResultDto, String> {
    let out_path = match plate
        .output_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(raw) => Some(validate_output_file_path(raw, &["svg"], "svg")?),
        None => None,
    };
    let core = plate.to_core_plate()?;
    core.validate()
        .map_err(|e| format!("invalid TLC plate: {e}"))?;
    let svg = render_tlc_svg(&core);
    let output_path = if let Some(ref p) = out_path {
        symlink_safe_atomic_write(p, svg.as_bytes())?;
        Some(p.to_string_lossy().into_owned())
    } else {
        None
    };
    let spot_count = core.lanes.iter().map(|l| l.spots.len()).sum();
    Ok(RenderTlcSvgResultDto {
        svg,
        width_pt: core.width_pt,
        height_pt: core.height_pt,
        lane_count: core.lanes.len(),
        spot_count,
        output_path,
    })
}

pub fn chem_export_chemfig_impl(
    scene: &SceneGraph,
    req: &ChemfigExportRequestDto,
) -> Result<ExportChemfigResultDto, String> {
    let started = Instant::now();
    if scene.atoms.is_empty() && scene.arrows.is_empty() && scene.text_boxes.is_empty() {
        return Err("canvas is empty: nothing to export as LaTeX".to_owned());
    }
    scene
        .validate()
        .map_err(|e| format!("cannot export invalid scene: {e}"))?;

    let raw_fmt = req
        .format
        .as_deref()
        .unwrap_or("chemfig")
        .trim()
        .to_ascii_lowercase();
    let (format, standalone, latex) = match raw_fmt.as_str() {
        "" | "chemfig" => {
            let standalone = req.standalone.unwrap_or(false);
            let opts = ChemfigOptions {
                standalone,
                include_settings: req.include_settings.unwrap_or(true),
                include_colors: req.include_colors.unwrap_or(true),
            };
            (
                "chemfig".to_owned(),
                standalone,
                export_chemfig(scene, &opts),
            )
        }
        "tikz" | "tikz_standalone" | "tikzstandalone" => {
            ("tikz".to_owned(), true, export_tikz_standalone(scene))
        }
        other => {
            return Err(format!(
                "unsupported chemfig export format `{other}` (expected \"chemfig\" or \"tikz\")"
            ));
        }
    };

    let warnings: Vec<String> = latex
        .lines()
        .filter_map(|line| {
            let trimmed = line.trim();
            let note = trimmed.strip_prefix("% ")?;
            if note.starts_with("Requires in the preamble")
                || note.starts_with("\\usepackage")
                || note.starts_with("\\usetikzlibrary")
            {
                None
            } else {
                Some(note.to_owned())
            }
        })
        .collect();

    Ok(ExportChemfigResultDto {
        ok: true,
        latex,
        format,
        standalone,
        warnings,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

fn extract_nmredata_id(sdf: &str) -> String {
    let mut lines = sdf.lines();
    while let Some(line) = lines.next() {
        let trimmed = line.trim();
        if trimmed.eq_ignore_ascii_case(">  <NMREDATA_ID>")
            || trimmed.eq_ignore_ascii_case("> <NMREDATA_ID>")
        {
            if let Some(val) = lines.next() {
                return val.trim().to_owned();
            }
            break;
        }
    }
    String::new()
}

pub fn chem_export_nmredata_impl(
    engine: &EngineCore,
    v05: &V05SessionState,
    req: &NmreDataExportRequestDto,
) -> Result<ExportNmreDataResultDto, String> {
    let started = Instant::now();
    let out_path = match req.path.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(raw) => Some(validate_output_file_path(raw, &["sdf", "nmredata"], "sdf")?),
        None => None,
    };

    let mut record = if let Some(ref custom) = req.record_override {
        custom.clone()
    } else if let Some(wanted) = req
        .compound_id
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        && wanted != engine.active_compound_id()
    {
        let slot_idx = engine
            .slots
            .iter()
            .position(|s| s.id == wanted)
            .ok_or_else(|| format!("compound `{wanted}` not found in active study"))?;
        let compound = compound_from_slot(engine, slot_idx)?;
        NmreDataRecord::from_compound(&compound)
            .map_err(|e| format!("NMReData build failed: {e}"))?
    } else {
        if engine.scene.atoms.is_empty() {
            return Err(
                "canvas is empty: draw a molecule before exporting NMReData SDF".to_owned(),
            );
        }
        let title = req
            .title
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .unwrap_or(&engine.properties.label)
            .to_owned();
        let mut rec = NmreDataRecord::new(title, engine.scene.clone());
        rec.smiles = clean_live_smiles(&engine.properties.smiles).map(str::to_owned);
        if !engine.properties.formula.trim().is_empty() && engine.properties.formula.trim() != "—" {
            rec.formula = Some(engine.properties.formula.trim().to_owned());
        }

        let atom_idx_1based: BTreeMap<AtomId, usize> = engine
            .scene
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id, i + 1))
            .collect();

        if req.include_active_1d.unwrap_or(true)
            && let Some(ref b) = engine.bruker
        {
            let s = b.exp.acqus.solvent.trim().trim_matches(['<', '>']);
            if !s.is_empty() {
                rec.solvent = Some(s.to_owned());
            }
            let nuc = NmreDataNucleus::from_nucleus_label(&b.exp.acqus.nuc1)
                .unwrap_or(NmreDataNucleus::H1);
            let peaks: Vec<NmreDataPeak1D> = engine
                .multiplets
                .iter()
                .enumerate()
                .map(|(i, m)| NmreDataPeak1D {
                    shift_ppm: m.ppm_center,
                    shift_range_ppm: (m.ppm_high > m.ppm_low).then_some((m.ppm_high, m.ppm_low)),
                    label: Some(m.label.clone().unwrap_or_else(|| format!("M{}", i + 1))),
                    multiplicity: (!m.multiplicity.trim().is_empty())
                        .then(|| m.multiplicity.clone()),
                    couplings_hz: m
                        .j_hz
                        .iter()
                        .copied()
                        .filter(|j| j.is_finite() && *j >= 0.0)
                        .map(|j_hz| NmreDataCoupling {
                            j_hz,
                            partner_label: None,
                        })
                        .collect(),
                    integral: m.n_h,
                    intensity: None,
                })
                .collect();
            let pulprog = b.exp.acqus.pulprog.trim();
            rec.spectra_1d.insert(
                nuc,
                NmreDataSpectrum1D {
                    nucleus: nuc,
                    larmor_mhz: Some(b.processed.sf_mhz),
                    pulse_program: (!pulprog.is_empty()).then(|| pulprog.to_owned()),
                    spectrum_location: None,
                    peaks,
                },
            );

            let mult_by_id: BTreeMap<String, (f64, String)> = engine
                .multiplets
                .iter()
                .enumerate()
                .map(|(i, m)| {
                    let lbl = m.label.clone().unwrap_or_else(|| format!("M{}", i + 1));
                    (m.id.to_string(), (m.ppm_center, lbl))
                })
                .collect();
            for link in &engine.assignments {
                let SpectralTargetId::Multiplet { ref multiplet_id } = link.spectral_target else {
                    continue;
                };
                let Some(&(shift_ppm, ref lbl)) = mult_by_id.get(multiplet_id) else {
                    continue;
                };
                let indices: Vec<usize> = link
                    .targets
                    .iter()
                    .filter_map(|t| match t {
                        ChemTargetId::HeavyAtom { atom_id }
                        | ChemTargetId::AttachedHydrogens {
                            parent: atom_id, ..
                        } => atom_idx_1based.get(atom_id).copied(),
                        ChemTargetId::SuperatomSubAtom { .. } => None,
                    })
                    .collect();
                if !indices.is_empty() {
                    rec.assignments.push(NmreDataAssignment {
                        label: lbl.clone(),
                        shift_ppm,
                        atom_indices_1based: indices,
                        comment: None,
                    });
                }
            }
        }
        rec
    };

    if let Some(title) = req.title.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        record.title = title.to_owned();
    }
    let ctfile_ver = parse_ctfile_version(req.ctfile_version.as_deref())?;
    let nmredata_level = parse_nmredata_level(req.level)?;
    let validated_temp = if let Some(t) = req.temperature_k {
        if !t.is_finite() || t <= 0.0 || t > 1_000.0 {
            return Err(format!(
                "temperature_k must be finite and in (0, 1000] (got {t})"
            ));
        }
        Some(t)
    } else {
        None
    };

    record.ctfile_version = ctfile_ver;
    record.level = nmredata_level;
    if let Some(t) = validated_temp {
        record.temperature_k = Some(t);
    }
    if let Some(ref s) = req.solvent
        && !s.trim().is_empty()
    {
        record.solvent = Some(s.trim().to_owned());
    }

    if req.include_2d.unwrap_or(true)
        && let Ok(guard) = v05.inner.lock()
        && let Some(ref s2d) = guard.active_2d
    {
        if record.solvent.is_none() {
            record.solvent = s2d.solvent.clone();
        }
        let exp2d = match s2d.experiment_type.as_str() {
            "COSY" | "TOCSY" => Some(NmreDataExperiment2D::Cosy),
            "HSQC" | "MultiplicityEditedHSQC" => Some(NmreDataExperiment2D::Hsqc),
            "HMBC" => Some(NmreDataExperiment2D::Hmbc),
            "NOESY" | "ROESY" => Some(NmreDataExperiment2D::Noesy),
            _ => None,
        };
        if let Some(exp_kind) = exp2d
            && !s2d.cross_peaks.is_empty()
        {
            let correlations: Vec<NmreDataCorrelation2D> = s2d
                .cross_peaks
                .iter()
                .map(|pk| NmreDataCorrelation2D {
                    shift_f2_ppm: pk.f2_ppm,
                    shift_f1_ppm: pk.f1_ppm,
                    label_f2: None,
                    label_f1: None,
                    intensity: Some(pk.intensity),
                    comment: None,
                })
                .collect();
            record.spectra_2d.insert(
                exp_kind,
                NmreDataSpectrum2D {
                    experiment: exp_kind,
                    larmor_f2_mhz: (s2d.f2_freq_mhz > 0.0).then_some(s2d.f2_freq_mhz),
                    larmor_f1_mhz: (s2d.f1_freq_mhz > 0.0).then_some(s2d.f1_freq_mhz),
                    pulse_program: None,
                    spectrum_location: None,
                    correlations,
                },
            );
        }
    } else if req.include_2d == Some(false) {
        record.spectra_2d.clear();
    }

    // Export multi-compound NMReData SDF when `req.compound_ids` is supplied OR when exporting a
    // multi-compound study without a single-compound filter (`compound_id` / `record_override`).
    let requested_ids: Option<Vec<usize>> = if req.record_override.is_none()
        && let Some(ref ids) = req.compound_ids
        && !ids.is_empty()
    {
        let mut out = Vec::with_capacity(ids.len());
        for raw_id in ids {
            let wanted = raw_id.trim();
            if wanted.is_empty() {
                continue;
            }
            let pos = engine
                .slots
                .iter()
                .position(|s| s.id == wanted)
                .ok_or_else(|| format!("compound `{wanted}` not found in active study"))?;
            if !out.contains(&pos) {
                out.push(pos);
            }
        }
        if out.is_empty() {
            return Err("none of the requested compound_ids exist in active study".to_owned());
        }
        Some(out)
    } else {
        None
    };

    let single_target = req.record_override.is_some()
        || (requested_ids.is_none()
            && req
                .compound_id
                .as_deref()
                .is_some_and(|s| !s.trim().is_empty()));
    let (sdf_text, assignment_count) = if let Some(slot_indices) = requested_ids {
        let mut selected_records: Vec<NmreDataRecord> = Vec::with_capacity(slot_indices.len());
        let mut total_assignments = 0usize;
        for slot_idx in slot_indices {
            if slot_idx == engine.active_slot && req.compound_id.is_none() {
                total_assignments += record.assignments.len();
                selected_records.push(record.clone());
            } else {
                let cmpd = compound_from_slot(engine, slot_idx)?;
                let mut rec_i = NmreDataRecord::from_compound(&cmpd)
                    .map_err(|e| format!("NMReData build failed for `{}`: {e}", cmpd.meta.id))?;
                rec_i.ctfile_version = ctfile_ver;
                rec_i.level = nmredata_level;
                if let Some(t) = validated_temp {
                    rec_i.temperature_k = Some(t);
                }
                if let Some(ref s) = req.solvent
                    && !s.trim().is_empty()
                {
                    rec_i.solvent = Some(s.trim().to_owned());
                }
                total_assignments += rec_i.assignments.len();
                selected_records.push(rec_i);
            }
        }
        let text = if selected_records.len() > 1 {
            export_nmredata_sdf_multi(&selected_records)
                .map_err(|e| format!("multi-record NMReData export failed: {e}"))?
        } else {
            export_nmredata_sdf(&selected_records[0])
                .map_err(|e| format!("NMReData export failed: {e}"))?
        };
        (text, total_assignments)
    } else if !single_target && engine.slots.len() > 1 {
        let mut all_records: Vec<NmreDataRecord> = Vec::with_capacity(engine.slots.len());
        let mut total_assignments = 0usize;
        for slot_idx in 0..engine.slots.len() {
            if slot_idx == engine.active_slot {
                total_assignments += record.assignments.len();
                all_records.push(record.clone());
            } else if !engine.slots[slot_idx].scene.atoms.is_empty()
                && let Ok(cmpd) = compound_from_slot(engine, slot_idx)
                && let Ok(mut other) = NmreDataRecord::from_compound(&cmpd)
            {
                other.ctfile_version = ctfile_ver;
                other.level = nmredata_level;
                if let Some(t) = validated_temp {
                    other.temperature_k = Some(t);
                }
                if let Some(ref s) = req.solvent
                    && !s.trim().is_empty()
                {
                    other.solvent = Some(s.trim().to_owned());
                }
                total_assignments += other.assignments.len();
                all_records.push(other);
            }
        }
        let text = if all_records.len() > 1 {
            export_nmredata_sdf_multi(&all_records)
                .map_err(|e| format!("multi-record NMReData export failed: {e}"))?
        } else {
            export_nmredata_sdf(&record).map_err(|e| format!("NMReData export failed: {e}"))?
        };
        (text, total_assignments)
    } else {
        let text =
            export_nmredata_sdf(&record).map_err(|e| format!("NMReData export failed: {e}"))?;
        (text, record.assignments.len())
    };
    let provenance_id = extract_nmredata_id(&sdf_text);
    let version = if record.version.trim().is_empty() {
        chem_model::nmredata::NMREDATA_VERSION.to_owned()
    } else {
        record.version
    };

    let saved_path = if let Some(ref p) = out_path {
        symlink_safe_atomic_write(p, sdf_text.as_bytes())?;
        Some(p.to_string_lossy().into_owned())
    } else {
        None
    };

    Ok(ExportNmreDataResultDto {
        ok: true,
        sdf_text,
        version,
        provenance_id,
        assignment_count,
        path: saved_path,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

pub fn chem_import_nmredata_impl(sdf_text: &str) -> Result<NmreDataImportSummaryDto, String> {
    chem_import_nmredata_into_engine_impl(sdf_text, None)
}

pub fn chem_import_nmredata_into_engine_impl(
    sdf_text: &str,
    engine: Option<&mut EngineCore>,
) -> Result<NmreDataImportSummaryDto, String> {
    if sdf_text.trim().is_empty() {
        return Err("NMReData SDF text must not be empty".to_owned());
    }
    if sdf_text.len() > MAX_NMREDATA_SDF_BYTES {
        return Err(format!(
            "NMReData SDF exceeds safety limit of {MAX_NMREDATA_SDF_BYTES} bytes"
        ));
    }
    let record =
        import_nmredata_sdf(sdf_text).map_err(|e| format!("NMReData import failed: {e}"))?;
    let verified = verify_nmredata_provenance(sdf_text).unwrap_or(false);
    let imported_scene = record.structure.clone();
    let imported_title = record.title.trim().to_owned();
    let mut summary = adapt_nmredata_import(record, verified)?;

    if let Some(eng) = engine {
        if !imported_scene.atoms.is_empty() {
            let mut next_scene = imported_scene;
            eng.normalize_fragment_to_active_style(&mut next_scene);
            let commit_msg = if imported_title.is_empty() {
                "Imported NMReData structure".to_owned()
            } else {
                format!("Imported NMReData \"{imported_title}\"")
            };
            eng.commit_external_scene(next_scene, commit_msg)?;
            summary.scene_json = serde_json::to_value(&eng.scene)
                .map_err(|e| format!("serialize active NMReData scene: {e}"))?;
        }
        if !imported_title.is_empty() {
            eng.properties.label = imported_title.clone();
            if let Some(slot) = eng.slots.get_mut(eng.active_slot) {
                slot.label = imported_title;
            }
        }
        eng.refresh_properties(false);
        summary.study = Some(eng.study_state(summary.message.clone()));
    }
    Ok(summary)
}

fn style_for_si_preset(preset: SiJournalPreset) -> JournalStyle {
    let styles = crate::backend::load_canonical_styles();
    let key = match preset {
        SiJournalPreset::JacsAcs | SiJournalPreset::OrgLett => "acs_journal_14_4pt",
        SiJournalPreset::AngewWiley => "wiley_angewandte",
        SiJournalPreset::Rsc => "rsc_journal_12_2pt",
        SiJournalPreset::NatureChem => "nature_research",
    };
    styles
        .get(key)
        .or_else(|| styles.values().next())
        .cloned()
        .expect("embedded canonical journal styles must be non-empty")
}

fn count_pdf_pages(pdf_bytes: &[u8]) -> usize {
    let needle = b"/Type /Page";
    let mut count = 0usize;
    let mut pos = 0usize;
    while pos + needle.len() <= pdf_bytes.len() {
        if &pdf_bytes[pos..pos + needle.len()] == needle {
            let next = pdf_bytes.get(pos + needle.len()).copied();
            if next != Some(b's') {
                count += 1;
            }
            pos += needle.len();
        } else {
            pos += 1;
        }
    }
    count.max(1)
}

/// Resolves a sibling companion file path (e.g. `.docx` or `.nmredata.sdf`) without ever
/// overwriting an existing file or symlink: appends `-1`, `-2`, ... if the base sibling exists.
fn resolve_non_clobbering_companion_path(
    base_pdf: &Path,
    suffix: &str,
) -> Result<(PathBuf, Option<String>), String> {
    let parent = base_pdf.parent().unwrap_or_else(|| Path::new("."));
    let stem = base_pdf
        .file_stem()
        .and_then(|s| s.to_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("Supporting_Information");
    let initial = parent.join(format!("{stem}{suffix}"));
    if fs::symlink_metadata(&initial).is_err() {
        return Ok((initial, None));
    }
    for n in 1usize..=999 {
        let candidate = parent.join(format!("{stem}-{n}{suffix}"));
        if fs::symlink_metadata(&candidate).is_err() {
            let warn = format!(
                "Companion file `{}` already existed; wrote `{}` instead to avoid overwriting.",
                initial.display(),
                candidate.display()
            );
            return Ok((candidate, Some(warn)));
        }
    }
    Err(format!(
        "Companion file `{}` already exists (and -1..-999 are all occupied); skipped writing.",
        initial.display()
    ))
}

fn apply_si_zoom_inset_option(spec: &mut SpectrumExportSpec, include_zoom_insets: Option<bool>) {
    match include_zoom_insets {
        Some(false) => {
            spec.zoom_inset = None;
            spec.extra_insets.clear();
        }
        Some(true)
            if spec.zoom_inset.is_none()
                && spec.extra_insets.is_empty()
                && spec.ppm_axis.len() >= 4
                && spec.ppm_axis.len() == spec.intensity.len() =>
        {
            let full_lo = spec.ppm_min.min(spec.ppm_max);
            let full_hi = spec.ppm_min.max(spec.ppm_max);
            let full_span = (full_hi - full_lo).abs();
            if full_span.is_finite() && full_span > 0.2 {
                let best_center = spec
                    .ppm_axis
                    .iter()
                    .zip(&spec.intensity)
                    .filter(|&(p, y)| {
                        p.is_finite() && y.is_finite() && *p >= full_lo && *p <= full_hi
                    })
                    .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
                    .map(|(&p, _)| p);
                if let Some(center) = best_center {
                    let half_w = if spec.nucleus.eq_ignore_ascii_case("13C") {
                        10.0_f64.min(full_span * 0.18)
                    } else {
                        0.75_f64.min(full_span * 0.18)
                    };
                    let lo = (center - half_w).max(full_lo);
                    let hi = (center + half_w).min(full_hi);
                    if (hi - lo) > 0.05 && (hi - lo) < full_span * 0.9 {
                        spec.zoom_inset = Some(SpectrumInsetSpec {
                            ppm_min: lo,
                            ppm_max: hi,
                            title: Some(format!("{hi:.2}\u{2013}{lo:.2} ppm")),
                            box_norm: None,
                        });
                    }
                }
            }
        }
        _ => {}
    }
}

pub fn chem_compile_si_pdf_impl(
    req: &CompileSiPdfRequestDto,
    study_snapshot: Option<&StudyExportSnapshot>,
    v05: Option<&V05SessionState>,
) -> Result<CompileSiPdfResultDto, String> {
    let started = Instant::now();
    if req.manuscript_title.trim().is_empty() {
        return Err("manuscript_title must not be empty".to_owned());
    }
    let out_path = match req
        .output_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(raw) => Some(validate_output_file_path(raw, &["pdf"], "pdf")?),
        None => None,
    };
    let journal = parse_si_pdf_journal(req.journal_style.as_deref())?;
    let default_style = style_for_si_preset(journal);

    let active_2d_spec: Option<Spectrum2DExportSpec> = v05.and_then(|s| {
        let guard = s.inner.lock().ok()?;
        let session = guard.active_2d.as_ref()?;
        let cfg = build_contour_config_for_session(session, &ContourOverrides::default()).ok()?;
        build_2d_export_spec_from_session(
            session,
            &cfg,
            &Export2DSpecOptions {
                title: None,
                experiment_override: None,
                width_pt: 520.0,
                height_pt: 400.0,
                pos_rgba: DEFAULT_POS_CONTOUR_RGBA,
                neg_rgba: DEFAULT_NEG_CONTOUR_RGBA,
                gradient: false,
                include_projections: true,
                include_cross_peaks: true,
            },
        )
        .ok()
    });

    let mut warnings = Vec::new();
    let mut compounds = Vec::new();
    let mut selected_study_compounds: Vec<&SlotExportSnapshot> = Vec::new();

    if let Some(ref explicit_list) = req.compounds {
        if explicit_list.is_empty() {
            return Err("Supporting Information PDF requires at least one compound".to_owned());
        }
        if explicit_list.len() > MAX_SI_COMPOUNDS {
            return Err(format!(
                "compound count {} exceeds safety limit of {MAX_SI_COMPOUNDS}",
                explicit_list.len()
            ));
        }
        let active_canvas = study_snapshot.and_then(StudyExportSnapshot::active);
        for entry in explicit_list {
            let (scene, style, auto_formula) = if let Some(ref sc) = entry.scene_json {
                (sc.clone(), default_style.clone(), None)
            } else if let Some(smi) = entry
                .smiles
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
            {
                if smi.len() > MAX_SMILES_BYTES {
                    return Err(format!(
                        "compound `{}` SMILES exceeds maximum length",
                        entry.code
                    ));
                }
                let depicted = scene_from_smiles(
                    smi,
                    DEFAULT_STYLE_ID,
                    default_style.geometry.fixed_bond_length_pt,
                )
                .ok_or_else(|| {
                    format!(
                        "compound `{}`: failed to parse SMILES `{smi}`",
                        entry.code
                    )
                })?;
                let f = chem_model::stoich::calculate_scene_formula(&depicted.scene).formula;
                (depicted.scene, default_style.clone(), Some(f))
            } else if entry.use_active_canvas == Some(true)
                && let Some(canvas) = active_canvas
            {
                (
                    canvas.scene.clone(),
                    canvas.style.clone(),
                    (!canvas.formula.is_empty()).then(|| canvas.formula.clone()),
                )
            } else {
                (SceneGraph::default(), default_style.clone(), None)
            };

            let formula = entry
                .formula
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
                .or(auto_formula)
                .unwrap_or_default();

            let mut spectra_1d = Vec::new();
            if entry.include_active_1d_spectrum == Some(true)
                && let Some(canvas) = active_canvas
                && let Some(ref s1d) = canvas.active_1d
            {
                let mut spec = s1d.clone();
                apply_si_zoom_inset_option(&mut spec, req.include_zoom_insets);
                spectra_1d.push(spec);
            }
            let mut spectra_2d = Vec::new();
            if entry.include_active_2d_spectrum == Some(true)
                && let Some(ref s2d) = active_2d_spec
            {
                spectra_2d.push(s2d.clone());
            }

            compounds.push(SiCompoundEntry {
                code: entry.code.clone(),
                name: entry.name.clone(),
                scene,
                style,
                formula,
                hrms_calcd: entry.hrms_calcd,
                hrms_found: entry.hrms_found,
                mp_c: entry.mp_c.clone(),
                rf: entry.rf.clone(),
                ir_cm1: entry.ir_cm1.clone(),
                experimental_paragraph: entry.experimental_paragraph.clone().unwrap_or_default(),
                spectra_1d,
                spectra_2d,
            });
        }
    } else if let Some(snap) = study_snapshot {
        let indices: Vec<usize> = match req.compound_ids.as_deref() {
            Some(ids) if !ids.is_empty() => {
                let mut out = Vec::with_capacity(ids.len());
                for wanted in ids {
                    if let Some(pos) = snap.slots.iter().position(|s| s.id == *wanted) {
                        if !out.contains(&pos) {
                            out.push(pos);
                        }
                    } else {
                        warnings.push(format!("compound id `{wanted}` was not found and skipped"));
                    }
                }
                if out.is_empty() {
                    return Err(
                        "none of the requested compound_ids exist in the active study".to_owned(),
                    );
                }
                out
            }
            _ => (0..snap.slots.len()).collect(),
        };
        if indices.len() > MAX_SI_COMPOUNDS {
            return Err(format!(
                "compound count {} exceeds safety limit of {MAX_SI_COMPOUNDS}",
                indices.len()
            ));
        }
        for (ord, slot_idx) in indices.into_iter().enumerate() {
            let slot = &snap.slots[slot_idx];
            selected_study_compounds.push(slot);
            let mut spectra_1d = Vec::new();
            if let Some(ref s1d) = slot.active_1d {
                let mut spec = s1d.clone();
                apply_si_zoom_inset_option(&mut spec, req.include_zoom_insets);
                spectra_1d.push(spec);
            }
            let mut spectra_2d = Vec::new();
            if slot_idx == snap.active_slot
                && let Some(ref s2d) = active_2d_spec
            {
                spectra_2d.push(s2d.clone());
            }
            let ch = slot.compound.meta.characterization.as_ref();
            let hrms_calcd = ch.and_then(|c| c.hrms_calcd_mz).or(slot.hrms_calcd);
            let hrms_found = ch.and_then(|c| c.hrms_found_mz);
            let mp_c = ch.and_then(|c| c.mp_c.clone());
            let rf = ch.and_then(|c| c.rf.clone());
            let ir_cm1 = ch.and_then(|c| c.ir_cm1.clone());
            let mut para_parts: Vec<String> = Vec::new();
            if let Some(p) = ch
                .and_then(|c| c.experimental_paragraph.as_deref())
                .map(str::trim)
                .filter(|s| !s.is_empty())
            {
                para_parts.push(p.to_owned());
            }
            if let Some(rot) = ch
                .and_then(|c| c.optical_rotation.as_deref())
                .map(str::trim)
                .filter(|s| !s.is_empty())
            {
                para_parts.push(format!("[alpha]D {rot}"));
            }
            if let Some(ee) = ch.and_then(|c| c.ee_pct).filter(|v| v.is_finite()) {
                if let Some(er) = ch
                    .and_then(|c| c.er.as_deref())
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                {
                    para_parts.push(format!("ee = {ee:.1}% (er {er})"));
                } else {
                    para_parts.push(format!("ee = {ee:.1}%"));
                }
            }
            let experimental_paragraph = para_parts.join("; ");

            compounds.push(SiCompoundEntry {
                code: format!("S{}", ord + 1),
                name: slot.label.clone(),
                scene: slot.scene.clone(),
                style: default_style.clone(),
                formula: slot.formula.clone(),
                hrms_calcd,
                hrms_found,
                mp_c,
                rf,
                ir_cm1,
                experimental_paragraph,
                spectra_1d,
                spectra_2d,
            });
        }
    } else {
        return Err("Supporting Information PDF requires at least one compound".to_owned());
    }

    if compounds.is_empty() {
        return Err("Supporting Information PDF requires at least one compound".to_owned());
    }

    let compound_count = compounds.len();
    let doc = SupportingInfoDocument {
        manuscript_title: req.manuscript_title.clone(),
        authors: req.authors.into_vec(),
        journal,
        include_toc: req.include_toc.unwrap_or(true),
        include_hrms_summary_table: req.include_hrms_table.unwrap_or(true),
        compounds,
    };

    let mut fonts = FontRegistry::new();
    let pdf_options = SiPdfOptions {
        doi_url: req
            .doi_url
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned),
        ..SiPdfOptions::default()
    };
    let pdf_bytes = compile_supporting_info_pdf_with_options(&doc, &mut fonts, &pdf_options)
        .map_err(|e| format!("SI PDF compilation failed: {e}"))?;
    let page_count = count_pdf_pages(&pdf_bytes);

    let mut bundled_artifacts = Vec::new();
    let display_output_path = if let Some(ref p) = out_path {
        symlink_safe_atomic_write(p, &pdf_bytes)?;
        if req.include_experimental_docx == Some(true) && !selected_study_compounds.is_empty() {
            match resolve_non_clobbering_companion_path(p, ".docx") {
                Ok((docx_path, collision_warn)) => {
                    let docx_entries: Vec<CompoundExperimentalEntry> = selected_study_compounds
                        .iter()
                        .enumerate()
                        .map(|(ord, slot)| {
                            let lbl = if slot.label.trim().is_empty() {
                                format!("Compound {}", ord + 1)
                            } else {
                                slot.label.clone()
                            };
                            match NmreDataRecord::from_compound(&slot.compound) {
                                Ok(rec) => CompoundExperimentalEntry::from_nmredata(&rec, lbl),
                                Err(_) => {
                                    let mut fb =
                                        CompoundExperimentalEntry::new(lbl.clone(), lbl);
                                    fb.formula =
                                        (!slot.formula.is_empty()).then(|| slot.formula.clone());
                                    fb
                                }
                            }
                        })
                        .collect();
                    let docx_journal = parse_si_docx_journal(req.journal_style.as_deref())?;
                    let spec = chem_model::si_docx::ExperimentalDocxSpec {
                        title: req.manuscript_title.clone(),
                        subtitle: req.authors.to_subtitle(),
                        general_methods: None,
                        journal: docx_journal,
                        compounds: docx_entries,
                        include_hrms_summary_table: req.include_hrms_table.unwrap_or(true),
                    };
                    match generate_experimental_docx(&spec)
                        .and_then(|docx_bytes| symlink_safe_atomic_write(&docx_path, &docx_bytes))
                    {
                        Ok(()) => {
                            if let Some(w) = collision_warn {
                                warnings.push(w);
                            }
                            bundled_artifacts.push(docx_path.to_string_lossy().into_owned());
                        }
                        Err(err) => {
                            warnings.push(format!(
                                "Companion DOCX write failed ({}): {err}",
                                docx_path.display()
                            ));
                        }
                    }
                }
                Err(warn) => warnings.push(warn),
            }
        }
        if req.include_nmredata_sdf == Some(true) && !selected_study_compounds.is_empty() {
            let mut nmredata_records = Vec::with_capacity(selected_study_compounds.len());
            for slot in &selected_study_compounds {
                match NmreDataRecord::from_compound(&slot.compound) {
                    Ok(rec) => nmredata_records.push(rec),
                    Err(err) => warnings.push(format!(
                        "Companion NMReData skipped for `{}`: {err}",
                        slot.label
                    )),
                }
            }
            if !nmredata_records.is_empty() {
                match export_nmredata_sdf_multi(&nmredata_records) {
                    Ok(sdf) => match resolve_non_clobbering_companion_path(p, ".nmredata.sdf") {
                        Ok((sdf_path, collision_warn)) => {
                            match symlink_safe_atomic_write(&sdf_path, sdf.as_bytes()) {
                                Ok(()) => {
                                    if let Some(w) = collision_warn {
                                        warnings.push(w);
                                    }
                                    bundled_artifacts
                                        .push(sdf_path.to_string_lossy().into_owned());
                                }
                                Err(err) => {
                                    warnings.push(format!(
                                        "Companion NMReData SDF write failed ({}): {err}",
                                        sdf_path.display()
                                    ));
                                }
                            }
                        }
                        Err(warn) => warnings.push(warn),
                    },
                    Err(err) => warnings.push(format!(
                        "Companion multi-compound NMReData SDF build failed: {err}"
                    )),
                }
            }
        }
        p.to_string_lossy().into_owned()
    } else {
        "Supporting_Information.pdf".to_owned()
    };

    let summary = format!(
        "Compiled {compound_count} compound(s) into PDF 1.4 ({page_count} pages, {} bytes)",
        pdf_bytes.len()
    );

    Ok(CompileSiPdfResultDto {
        ok: true,
        kind: "pdf".to_owned(),
        output_path: display_output_path,
        summary,
        page_count,
        compound_count,
        bytes_base64: Some(encode_base64(&pdf_bytes)),
        bundled_artifacts,
        warnings,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

pub fn chem_export_si_docx_impl(
    req: &ExportSiDocxRequestDto,
    study_snapshot: Option<&StudyExportSnapshot>,
) -> Result<ExportSiDocxResultDto, String> {
    let started = Instant::now();
    let out_path = match req
        .output_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(raw) => Some(validate_output_file_path(raw, &["docx"], "docx")?),
        None => None,
    };

    let title = req
        .manuscript_title
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or_else(|| {
            study_snapshot
                .map(|s| s.document_name.as_str())
                .filter(|n| !n.trim().is_empty())
                .map_or_else(
                    || "Supporting Information — Experimental Section".to_owned(),
                    |doc| format!("{doc} — Supporting Information"),
                )
        });

    let subtitle = req
        .subtitle
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .or_else(|| req.authors.as_ref().and_then(|a| a.to_subtitle()));

    let mut warnings = Vec::new();
    let compounds: Vec<CompoundExperimentalEntry> = if let Some(ref explicit) = req.compounds {
        if explicit.is_empty() {
            return Err("SI DOCX export requires at least one compound entry".to_owned());
        }
        if explicit.len() > MAX_SI_COMPOUNDS {
            return Err(format!(
                "compound count {} exceeds safety limit of {MAX_SI_COMPOUNDS}",
                explicit.len()
            ));
        }
        explicit.iter().map(Into::into).collect()
    } else if let Some(snap) = study_snapshot {
        let selected_indices: Vec<usize> = match req.compound_ids.as_deref() {
            Some(ids) if !ids.is_empty() => {
                let mut indices = Vec::with_capacity(ids.len());
                for wanted in ids {
                    if let Some(pos) = snap.slots.iter().position(|s| s.id == *wanted) {
                        if !indices.contains(&pos) {
                            indices.push(pos);
                        }
                    } else {
                        warnings.push(format!("compound id `{wanted}` was not found and skipped"));
                    }
                }
                if indices.is_empty() {
                    return Err(
                        "none of the requested compound_ids exist in the active study".to_owned(),
                    );
                }
                indices
            }
            _ => (0..snap.slots.len()).collect(),
        };
        if selected_indices.len() > MAX_SI_COMPOUNDS {
            return Err(format!(
                "compound count {} exceeds safety limit of {MAX_SI_COMPOUNDS}",
                selected_indices.len()
            ));
        }
        selected_indices
            .into_iter()
            .enumerate()
            .map(|(ord, idx)| {
                let slot = &snap.slots[idx];
                let label = if slot.label.trim().is_empty() {
                    format!("Compound {}", ord + 1)
                } else {
                    slot.label.clone()
                };
                match NmreDataRecord::from_compound(&slot.compound) {
                    Ok(rec) => CompoundExperimentalEntry::from_nmredata(&rec, label),
                    Err(_) => {
                        let mut fb = CompoundExperimentalEntry::new(label.clone(), label);
                        fb.formula = (!slot.formula.is_empty()).then(|| slot.formula.clone());
                        fb
                    }
                }
            })
            .collect()
    } else {
        return Err("SI DOCX export requires at least one compound entry".to_owned());
    };

    let compound_count = compounds.len();
    let spec = req.build_core_spec(title, subtitle, compounds)?;
    let docx_bytes =
        generate_experimental_docx(&spec).map_err(|e| format!("SI DOCX generation failed: {e}"))?;

    let display_output_path = if let Some(ref p) = out_path {
        symlink_safe_atomic_write(p, &docx_bytes)?;
        p.to_string_lossy().into_owned()
    } else {
        "Supporting_Information_Experimental.docx".to_owned()
    };

    let summary = format!(
        "Exported Supporting Information DOCX ({} bytes, {compound_count} compound(s))",
        docx_bytes.len()
    );

    Ok(ExportSiDocxResultDto {
        ok: true,
        kind: "docx".to_owned(),
        output_path: display_output_path,
        summary,
        compound_count,
        bytes_base64: Some(encode_base64(&docx_bytes)),
        warnings,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// -----------------------------------------------------------------------------
// AI CASE Referee Implementation
// -----------------------------------------------------------------------------

#[cfg(feature = "ai")]
pub fn ai_rank_regioisomers_case_impl(
    req: &CaseRefereeRequest,
) -> Result<CaseRefereeReportWireDto, String> {
    if req.candidates.is_empty() {
        return Err("CASE referee requires at least one candidate structure".to_owned());
    }
    if req.candidates.len() > MAX_CASE_CANDIDATES {
        return Err(format!(
            "CASE candidate count {} exceeds safety limit of {MAX_CASE_CANDIDATES}",
            req.candidates.len()
        ));
    }
    if req.observed_1h_ppm.len() > 2_048
        || req.observed_13c_ppm.len() > 2_048
        || req.observed_hsqc.len() > 2_048
        || req.observed_hmbc.len() > 2_048
        || req.observed_noesy.len() > 2_048
    {
        return Err("CASE observed peak list exceeds 2048-entry safety limit".to_owned());
    }
    referee_candidates(req)
        .map(CaseRefereeReportWireDto::from)
        .map_err(|e| format!("CASE referee failed: {e}"))
}

// =============================================================================
// Comprehensive Unit & IPC Contract Parity Tests Covering All 25 v0.5 Commands
// =============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(feature = "ai")]
    use crate::v05_dto::CaseRefereeReportWireDto;
    use crate::v05_dto::{
        AuthorsInputDto, CrossPeakKindInputDto, CrossPeakObs2DDto, Peak1DInputDto,
        ProtonSignalObs1DDto, TheoreticalPeakInputDto, TlcLaneInputDto, TlcSpotInputDto,
        decode_base64,
    };
    #[cfg(feature = "ai")]
    use bondsmith_ai::case_referee::CaseCandidate;
    use chem_model::{BondId, BondOrder, SceneAtom, SceneBond};
    use nmr_dsp::contour2d::decode_nmr2;
    use nmr_dsp::pseudo2d::{DosyNucleus, DosyParams};
    use nmr_dsp::qnmr::{QnmrAnalyteInput, QnmrMode, QnmrSignal};
    use spectra_io::ByteOrder;
    use spectra_io::nmrpipe2d::{NmrPipeAxis, NmrPipeHeader};

    struct TempDir(PathBuf);
    impl TempDir {
        fn new(tag: &str) -> Self {
            let p = std::env::temp_dir()
                .join(format!("bondsmith-v05-test-{tag}-{}", Uuid::now_v7().simple()));
            fs::create_dir_all(&p).expect("create temp test dir");
            Self(p)
        }
        fn path(&self) -> &Path {
            &self.0
        }
    }
    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    fn write_synthetic_nmrpipe_2d(dir: &Path) -> PathBuf {
        let rows = 32usize;
        let cols = 32usize;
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
        let f2_ppm_axis = f2.ppm_axis(cols);
        let f1_ppm_axis = f1.ppm_axis(rows);
        let mut data = vec![0.0_f64; rows * cols];
        for r in 0..rows {
            for c in 0..cols {
                let d1 = ((r as f64 - 10.0).powi(2) + (c as f64 - 12.0).powi(2)) / 3.0;
                let d2 = ((r as f64 - 22.0).powi(2) + (c as f64 - 20.0).powi(2)) / 3.0;
                data[r * cols + c] = 100.0 * (-d1).exp() + 80.0 * (-d2).exp();
            }
        }
        let pipe = NmrPipe2D {
            header: NmrPipeHeader {
                byte_order: ByteOrder::Little,
                fd_size: cols,
                fd_spec_num: rows,
                fd_quad_flag: 1.0,
                transposed: false,
                f2,
                f1,
            },
            matrix: Processed2DMatrix {
                rows_f1: rows,
                cols_f2: cols,
                f2_ppm_axis,
                f1_ppm_axis,
                data,
                f2_nucleus: "1H".to_owned(),
                f1_nucleus: "13C".to_owned(),
                is_phase_edited: false,
            },
            imag: None,
        };
        let bytes = pipe.to_bytes().expect("serialize synthetic NMRPipe 2D");
        let path = dir.join("hsqc.ft2");
        fs::write(&path, bytes).expect("write hsqc.ft2");
        path
    }

    fn write_synthetic_mzml(dir: &Path) -> PathBuf {
        let encode_f64 = |vals: &[f64]| -> String {
            let mut raw = Vec::with_capacity(vals.len() * 8);
            for &v in vals {
                raw.extend_from_slice(&v.to_le_bytes());
            }
            encode_base64(&raw)
        };
        let mz = [181.0495, 182.0529, 183.0555];
        let s0_i = [1_000.0, 98.0, 12.0];
        let s1_i = [100_000.0, 9_850.0, 1_250.0];
        let s2_i = [2_000.0, 197.0, 25.0];
        let mz_b64 = encode_f64(&mz);
        let xml = format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="test_hrms_run" startTimeStamp="2026-12-24T10:00:00Z">
    <spectrumList count="3">
      <spectrum index="0" id="scan=1" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1.0" unitAccession="UO:0000031"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000514"/><binary>{mz_b64}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000515"/><binary>{i0}</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="1" id="scan=2" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="2.0" unitAccession="UO:0000031"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000514"/><binary>{mz_b64}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000515"/><binary>{i1}</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="2" id="scan=3" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="3.0" unitAccession="UO:0000031"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000514"/><binary>{mz_b64}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><cvParam accession="MS:1000515"/><binary>{i2}</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#,
            i0 = encode_f64(&s0_i),
            i1 = encode_f64(&s1_i),
            i2 = encode_f64(&s2_i),
        );
        let path = dir.join("aspirin_lcms.mzML");
        fs::write(&path, xml).expect("write synthetic mzML");
        path
    }

    #[test]
    fn suite_2d_nmr_load_contour_nmr2_pick_assign_and_export() {
        let tmp = TempDir::new("nmr2d");
        let ft2_path = write_synthetic_nmrpipe_2d(tmp.path());
        let v05 = V05SessionState::new();

        // 1. Load 2D NMRPipe & verify client.ts Spectrum2DLoadedDto JSON keys
        let summary =
            nmr_load_2d_spectrum_impl(ft2_path.to_str().unwrap(), &v05).expect("load 2D spectrum");
        assert_eq!(summary.vendor, "nmrpipe_2d");
        assert_eq!(summary.rows_f1, 32);
        assert_eq!(summary.cols_f2, 32);
        assert!(!summary.cross_peaks.is_empty());
        let summary_val = serde_json::to_value(&summary).unwrap();
        assert!(summary_val.get("loaded_path").is_some());
        assert!(summary_val.get("f2_mhz").is_some());
        assert!(summary_val.get("base_level").is_some());
        assert!(summary_val["f2_projection"].get("ppmPoints").is_some());

        // 2. Render NMR2 frame & verify snake_case nmr2_base64 / mip_level parity
        let frame_resp =
            nmr_render_2d_frame_nmr2_impl(&Render2DFrameRequestDto::default(), &v05)
                .expect("render NMR2 frame");
        assert!(frame_resp.total_segments > 0);
        let frame_val = serde_json::to_value(&frame_resp).unwrap();
        assert!(frame_val.get("nmr2_base64").is_some());
        assert!(frame_val.get("mip_level").is_some());
        let raw_bytes = decode_base64(&frame_resp.nmr2_base64).expect("decode nmr2 base64");
        let decoded = decode_nmr2(&raw_bytes).expect("decode NMR2 binary");
        assert_eq!(decoded.total_segments(), frame_resp.total_segments);

        // 3. Pick 2D cross-peaks (Pick2DPeaksResult wrapper)
        let picked = nmr_pick_2d_peaks_impl(
            &Pick2DPeaksRequestDto {
                min_snr: Some(5.0),
                max_peaks: Some(10),
                ..Pick2DPeaksRequestDto::default()
            },
            &v05,
        )
        .expect("pick 2D peaks");
        assert_eq!(picked.peaks.len(), 2);
        assert_eq!(picked.positive_count, 2);
        assert_eq!(picked.negative_count, 0);

        // 4. Joint 1D + 2D assignment on default aspirin canvas
        let engine = EngineCore::new();
        let report = nmr_auto_assign_2d_impl(
            &engine,
            &v05,
            &AutoAssign2DRequestDto {
                proton_1d: Some(vec![
                    ProtonSignalObs1DDto {
                        id: "H1".to_owned(),
                        ppm: 2.35,
                        integral_h: Some(3.0),
                        multiplicity: Some("s".to_owned()),
                    },
                    ProtonSignalObs1DDto {
                        id: "H2".to_owned(),
                        ppm: 8.10,
                        integral_h: Some(1.0),
                        multiplicity: Some("dd".to_owned()),
                    },
                ]),
                cross_peaks_2d: Some(vec![CrossPeakObs2DDto {
                    id: "HSQC_1".to_owned(),
                    kind: CrossPeakKindInputDto::Structured(Experiment2DKind::Hsqc {
                        is_ch2: Some(false),
                    }),
                    f2_ppm: 2.35,
                    f1_ppm: 21.0,
                    intensity: 100.0,
                    is_negative: false,
                    is_ch2: None,
                    noe_intensity_class: None,
                }]),
                ..AutoAssign2DRequestDto::default()
            },
        )
        .expect("joint 2D assignment");
        assert!(!report.atom_assignments.is_empty());
        assert!(report.overall_score > 0.0);

        // 5. Export 2D SVG (with path) and PDF 1.4 (with path and in-memory)
        let svg_out = tmp.path().join("hsqc.svg");
        let svg_rcpt = nmr_export_2d_figure_impl(
            &Export2DFigureRequestDto {
                format: "svg".to_owned(),
                path: Some(svg_out.to_string_lossy().into_owned()),
                title: Some("Synthetic HSQC".to_owned()),
                experiment: Some("HSQC".to_owned()),
                transparent_bg: Some(false),
                width_pt: Some(480.0),
                height_pt: Some(360.0),
                positive_color: Some("#0072B2".to_owned()),
                negative_color: Some("#D55E00".to_owned()),
                gradient: Some(true),
                base_level: None,
                level_factor: None,
                num_levels: Some(8),
                include_negative: Some(false),
                f2_min_ppm: None,
                f2_max_ppm: None,
                f1_min_ppm: None,
                f1_max_ppm: None,
                include_projections: Some(true),
                include_cross_peak_labels: Some(true),
            },
            &v05,
        )
        .expect("export 2D SVG");
        assert!(svg_rcpt.ok);
        assert!(svg_rcpt.svg.as_deref().unwrap_or("").contains("<svg"));
        assert!(fs::read_to_string(&svg_out).unwrap().contains("<svg"));

        let pdf_out = tmp.path().join("hsqc.pdf");
        let pdf_rcpt = nmr_export_2d_figure_impl(
            &Export2DFigureRequestDto {
                format: "pdf".to_owned(),
                path: Some(pdf_out.to_string_lossy().into_owned()),
                title: Some("Synthetic HSQC PDF".to_owned()),
                experiment: None,
                transparent_bg: None,
                width_pt: None,
                height_pt: None,
                positive_color: None,
                negative_color: None,
                gradient: None,
                base_level: None,
                level_factor: None,
                num_levels: Some(6),
                include_negative: Some(false),
                f2_min_ppm: None,
                f2_max_ppm: None,
                f1_min_ppm: None,
                f1_max_ppm: None,
                include_projections: Some(true),
                include_cross_peak_labels: Some(true),
            },
            &v05,
        )
        .expect("export 2D PDF");
        assert!(pdf_rcpt.ok);
        assert!(fs::read(&pdf_out).unwrap().starts_with(b"%PDF-1.4"));

        // The levels reach from the floor to just under the strongest peak.
        let guard = v05.inner.lock().unwrap();
        let session = guard.active_2d.as_ref().unwrap();
        let cfg = build_contour_config_for_session(
            session,
            &ContourOverrides { num_levels: Some(8), ..ContourOverrides::default() },
        )
        .unwrap();
        let strongest = session.processed.f2_sky_proj.iter().copied().fold(0.0, f64::max);
        let top = cfg.base_level * cfg.level_factor.powi(7);
        assert!((top / strongest - 0.85).abs() < 0.01, "{top} of {strongest}");
        drop(guard);

        // 6. Processed-only dataset reports clean error on raw reprocessing
        assert!(nmr_process_2d_spectrum_impl(&Process2DSpectrumRequestDto::default(), &v05).is_err());
    }

    #[test]
    fn suite_1d_deconv_impurities_qnmr_pseudo2d_and_batch() {
        // 7. Deconvolution on synthetic overlapping Lorentzian doublet
        let n = 400usize;
        let ppm: Vec<f64> = (0..n).map(|i| 8.0 - i as f64 * 0.005).collect();
        let lorentz = |x: f64, x0: f64, a: f64, g: f64| a / (1.0 + ((x - x0) / g).powi(2));
        let spec: Vec<f64> = ppm
            .iter()
            .map(|&x| lorentz(x, 7.20, 100.0, 0.025) + lorentz(x, 7.12, 80.0, 0.025))
            .collect();
        let dec = nmr_deconvolve_region_impl(
            &DeconvRegionRequestDto {
                ppm_axis: Some(ppm),
                spectrum: Some(spec),
                ppm_high: 7.5,
                ppm_low: 6.8,
                model: Some("lorentzian".to_owned()),
                max_peaks: Some(6),
                min_snr: Some(5.0),
                max_iterations: Some(80),
                sfo1_mhz: Some(500.0),
                subtract_windows: None,
            },
            None,
        )
        .expect("deconvolve 1D region");
        assert_eq!(dec.components.len(), 2);
        assert!(!dec.ppm_axis.is_empty());
        assert!(dec.r_squared > 0.99);

        // 8. Fulmer trace impurities (EtOAc triplet in CDCl3: 4.12, 2.05, 1.26)
        let imps = nmr_detect_impurities_impl(
            &DetectImpuritiesRequestDto {
                peaks: Some(vec![
                    Peak1DInputDto {
                        ppm: 4.12,
                        intensity: 20.0,
                        snr: Some(40.0),
                        index: Some(0),
                    },
                    Peak1DInputDto {
                        ppm: 2.05,
                        intensity: 30.0,
                        snr: Some(60.0),
                        index: Some(1),
                    },
                    Peak1DInputDto {
                        ppm: 1.26,
                        intensity: 30.0,
                        snr: Some(60.0),
                        index: Some(2),
                    },
                ]),
                solvent: Some("CDCl3".to_owned()),
                nucleus: Some("1H".to_owned()),
                tolerance_ppm: Some(0.04),
                min_confidence: None,
            },
            None,
        )
        .expect("detect impurities");
        assert_eq!(imps.solvent, "CDCl3");
        assert!(
            imps.matches
                .iter()
                .any(|m| m.short_name == "EtOAc" && m.multi_signal_confirmed)
        );
        assert!(!imps.exclusion_windows.is_empty());

        // 9. qNMR internal standard purity
        let qres = nmr_compute_qnmr_impl(&QnmrRequestDto {
            mode: QnmrMode::InternalStandard {
                std_name: "1,3,5-Trimethoxybenzene".to_owned(),
                std_mass_mg: 10.0,
                std_mw: 168.192,
                std_purity_pct: 99.5,
                std_protons: 3.0,
                std_integral: 3.0,
            },
            analyte: QnmrAnalyteInput {
                analyte_name: "Test Compound".to_owned(),
                analyte_mass_mg: 10.708,
                analyte_mw: 180.159,
                signals: vec![
                    QnmrSignal {
                        label: "CH3".to_owned(),
                        ppm: 2.35,
                        num_protons: 3.0,
                        integral: 2.97,
                    },
                    QnmrSignal {
                        label: "ArH".to_owned(),
                        ppm: 8.10,
                        num_protons: 1.0,
                        integral: 0.99,
                    },
                ],
            },
            d1_s: None,
            aq_s: None,
            estimated_t1_s: None,
            flip_angle_deg: None,
        })
        .expect("compute qNMR");
        assert!((qres.mean_purity_pct - 98.5).abs() < 1.0);
        assert!(qres.rsd_pct.unwrap() < 0.5);

        // 10. Pseudo-2D T1 fit
        let t1_delays = vec![0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0];
        let t1_y: Vec<f64> = t1_delays
            .iter()
            .map(|&t| 100.0 * (1.0 - 2.0 * (-t / 1.5_f64).exp()))
            .collect();
        let t1_res = nmr_fit_pseudo2d_impl(&Pseudo2DRequestDto::T1 {
            delays_s: t1_delays,
            intensities: t1_y,
        })
        .expect("fit T1");
        match t1_res {
            Pseudo2DResultDto::T1(ref r) => {
                assert!((r.t1_s - 1.5).abs() < 1e-3);
                assert!(r.r_squared > 0.999);
            }
            other => panic!("expected T1 result, got {other:?}"),
        }
        let t1_json = serde_json::to_value(&t1_res).unwrap();
        assert_eq!(t1_json["kind"], "t1");
        assert!(t1_json.get("t1_s").is_some());

        // 11. Batch folder scan (JCAMP-DX file inside root)
        let tmp = TempDir::new("batch");
        let jdx = tmp.path().join("sample_1a.jdx");
        let jdx_text = "##TITLE= Batch Sample 1a\n\
            ##JCAMP-DX= 5.00\n\
            ##DATA TYPE= NMR SPECTRUM\n\
            ##.OBSERVE NUCLEUS= ^1H\n\
            ##.OBSERVE FREQUENCY= 500.0\n\
            ##.SOLVENT NAME= CDCl3\n\
            ##XUNITS= PPM\n\
            ##YUNITS= ARBITRARY UNITS\n\
            ##FIRSTX= 10.0\n\
            ##LASTX= 0.0\n\
            ##NPOINTS= 5\n\
            ##XYPOINTS= (XY..XY)\n\
            10.0, 1.0\n\
            7.26, 50.0\n\
            4.12, 30.0\n\
            2.05, 45.0\n\
            1.26, 45.0\n\
            ##END=\n";
        fs::write(&jdx, jdx_text).expect("write synthetic jdx");
        let batch = nmr_batch_process_folder_impl(
            &BatchNmrRequestDto {
                root_folder: tmp.path().to_string_lossy().into_owned(),
                auto_phase_and_baseline: Some(true),
                auto_reference_solvent: Some(true),
                screen_fulmer_impurities: Some(true),
                auto_link_2d_correlations: Some(false),
                sample_ids: None,
                max_folders: Some(16),
                impurity_tolerance_ppm: Some(0.05),
                max_peaks_per_spectrum: Some(10),
                default_solvent: Some("CDCl3".to_owned()),
                ..BatchNmrRequestDto::default()
            },
            &[("cmpd_001".to_owned(), "sample_1a".to_owned())],
        )
        .expect("batch scan");
        assert!(batch.ok);
        assert_eq!(batch.scanned_count, 1);
        assert_eq!(batch.processed_count, 1);
        assert_eq!(batch.failed_count, 0);
        assert_eq!(batch.items[0].vendor, "jcamp_dx");
        assert_eq!(batch.samples.len(), 1);
        assert_eq!(batch.samples[0].matched_compound_id.as_deref(), Some("cmpd_001"));
    }

    #[test]
    fn suite_lcms_mzml_load_eic_and_hrms_match() {
        let tmp = TempDir::new("mzml");
        let mzml_path = write_synthetic_mzml(tmp.path());
        let v05 = V05SessionState::new();

        let summary = ms_load_mzml_impl(mzml_path.to_str().unwrap(), &v05).expect("load mzML");
        assert_eq!(summary.ms1_count, 3);
        assert_eq!(summary.id, "test_hrms_run");
        assert_eq!(summary.spectrum_count, 3);
        assert_eq!(summary.apex_spectrum.id, "scan=2");

        let eic = ms_extract_eic_impl(
            &ExtractEicRequestDto {
                target_mz: 181.0495,
                tolerance_ppm: Some(10.0),
                tolerance_da: None,
                ms_level: Some(1),
                polarity: Some(Polarity::Positive),
            },
            &v05,
        )
        .expect("extract EIC");
        assert_eq!(eic.trace.apex_rt_min, Some(2.0));
        assert!(eic.trace.total_area > 0.0);
        assert!(eic.main_peak.is_some());

        // Match using canonical client.ts tuple array `[[mz, rel], ...]`
        let hrms = ms_match_hrms_envelope_impl(
            &MatchHrmsRequestDto {
                formula: Some("C9H8O4".to_owned()),
                adduct: Some("M+H".to_owned()),
                theoretical_peaks: Some(vec![
                    TheoreticalPeakInputDto::Tuple(181.0495, 100.0),
                    TheoreticalPeakInputDto::Tuple(182.0529, 9.85),
                    TheoreticalPeakInputDto::Tuple(183.0555, 1.25),
                ]),
                tolerance_ppm: Some(5.0),
                rt_min: Some(2.0),
                rt_window: None,
                scan_index: None,
            },
            None,
            &v05,
        )
        .expect("match HRMS envelope");
        assert!(hrms.passed);
        assert_eq!(hrms.matched_peaks, 3);
        assert!(hrms.isotope_cosine > 0.999);

        // Also match by formula alone (without explicit theoretical_peaks).
        let hrms_formula = ms_match_hrms_envelope_impl(
            &MatchHrmsRequestDto {
                formula: Some("C9H8O4".to_owned()),
                adduct: Some("M+H".to_owned()),
                theoretical_peaks: None,
                tolerance_ppm: Some(10.0),
                rt_min: Some(2.0),
                rt_window: None,
                scan_index: None,
            },
            None,
            &v05,
        )
        .expect("match HRMS from formula");
        assert!(hrms_formula.matched_peaks >= 2);
    }

    #[cfg(feature = "ai")]
    #[test]
    fn suite_3d_helm_mechanism_tlc_chemfig_nmredata_si_and_case() {
        let tmp = TempDir::new("chem_all");
        let v05 = V05SessionState::new();

        // 15-16. ETKDG 3D conformer ensemble + geometry measurement (inferred kind, client.ts format)
        let ens = chem_generate_etkdg_ensemble_impl(
            "CCCC",
            "compound:test",
            &EtkdgEnsembleRequestDto {
                smiles: Some("CCCC".to_owned()),
                max_confs: Some(3),
                seed: Some(42),
                temperature_k: Some(298.15),
                compute_noe_distances: Some(true),
                noe_cutoff_angstrom: Some(5.0),
            },
            &v05,
        )
        .expect("generate conformer ensemble");
        assert!(!ens.conformers.is_empty());

        let dist = chem_measure_3d_geometry_impl(
            &Measure3DGeometryRequestDto {
                kind: None, // inferred from 2 atom_indices (client.ts contract!)
                atom_indices: vec![0, 1],
                conformer_index: Some(0),
                ..Measure3DGeometryRequestDto::default()
            },
            &v05,
        )
        .expect("measure 3D distance");
        assert_eq!(dist.kind, "distance");
        assert_eq!(dist.unit, "angstrom");
        assert!(dist.value > 0.5 && dist.value < 2.5);
        assert_eq!(dist.distance_angstrom, Some(dist.value));

        let dih = chem_measure_3d_geometry_impl(
            &Measure3DGeometryRequestDto {
                kind: None, // inferred from 4 atom_indices
                atom_indices: vec![0, 1, 2, 3],
                conformer_index: Some(0),
                ..Measure3DGeometryRequestDto::default()
            },
            &v05,
        )
        .expect("measure 3D dihedral");
        assert_eq!(dih.kind, "dihedral");
        assert_eq!(dih.unit, "deg");
        assert!(dih.dihedral_deg.is_some());
        assert!(dih.conformation_class.is_some());

        // 17. HELM biopolymer builder
        let pep = chem_build_helm_biopolymer_impl(
            None,
            &BuildHelmRequestDto {
                sequence: "Ala-Gly-Ser".to_owned(),
                kind: "peptide".to_owned(),
                cyclic: Some(false),
                insert_into_canvas: Some(false),
            },
        )
        .expect("build HELM peptide");
        assert_eq!(pep.result.monomer_count, 3);
        assert!(pep.result.helm.contains("PEPTIDE1"));
        assert!(!pep.result.esi_envelope.is_empty());
        let pep_val = serde_json::to_value(&pep).unwrap();
        assert!(pep_val.get("scene").is_some());
        assert!(pep_val["beads"][0].get("position").is_some());

        // 18. Mechanism checker (SN2: HO- + CH3-Br -> CH3-OH + Br-)
        let mut sn2 = SceneGraph::new(DEFAULT_STYLE_ID);
        let mut o_nuc = SceneAtom::new(AtomId(1), "O", 0.0, 0.0);
        o_nuc.formal_charge = -1;
        o_nuc.implicit_h = 1;
        let mut c_elec = SceneAtom::new(AtomId(2), "C", 20.0, 0.0);
        c_elec.implicit_h = 3;
        let br_lg = SceneAtom::new(AtomId(3), "Br", 34.4, 0.0);
        sn2.atoms.extend([o_nuc, c_elec, br_lg]);
        sn2.bonds
            .push(SceneBond::new(BondId(1), AtomId(2), AtomId(3), BondOrder::Single));
        let mut engine = EngineCore::new();
        let mech = chem_check_mechanism_step_impl(
            &mut engine,
            &MechanismCheckRequestDto {
                arrows: vec![
                    MechanismArrowDto {
                        kind: "two_electron".to_owned(),
                        source: ElectronSourceDto::External(
                            ElectronSourceExternalDto::AtomLonePair("a_1".to_owned()),
                        ),
                        sink: ElectronSinkDto::External(ElectronSinkExternalDto::BondForm {
                            from: "a_1".to_owned(),
                            to: "a_2".to_owned(),
                        }),
                    },
                    MechanismArrowDto {
                        kind: "two_electron".to_owned(),
                        source: ElectronSourceDto::External(ElectronSourceExternalDto::BondPair(
                            "b_1".to_owned(),
                        )),
                        sink: ElectronSinkDto::External(ElectronSinkExternalDto::Atom(
                            "a_3".to_owned(),
                        )),
                    },
                ],
                scene_override: Some(sn2),
                apply_to_scene: Some(false),
            },
        )
        .expect("check SN2 mechanism");
        assert!(mech.ok && mech.valid);
        assert!(mech.charge_conserved);
        assert!(mech.next_scene.is_some());
        assert_eq!(mech.formed_bonds.len(), 1);
        assert_eq!(mech.cleaved_bonds, vec!["b_1".to_owned()]);

        // 19. TLC plate SVG (RenderTlcSvgResultDto wrapper)
        let plate = TlcPlateInputDto {
            title: Some("Rxn TLC".to_owned()),
            eluent: Some("30% EtOAc/Hexanes".to_owned()),
            stain: Some("uv254".to_owned()),
            width_pt: Some(160.0),
            height_pt: Some(200.0),
            show_rf_values: Some(true),
            lanes: vec![TlcLaneInputDto {
                id: Some("l1".to_owned()),
                label: "Rxn".to_owned(),
                spots: vec![TlcSpotInputDto {
                    rf: 0.45,
                    radius_pt: Some(4.0),
                    diameter: None,
                    shape: Some("round".to_owned()),
                    color_hex: Some("#2d2438".to_owned()),
                    label: Some("1a".to_owned()),
                    lane_index: None,
                }],
            }],
            spots: None,
            output_path: None,
        };
        let tlc_res = chem_render_tlc_svg_impl(&plate).expect("render TLC SVG");
        assert!(tlc_res.svg.contains("<svg") && tlc_res.svg.contains("0.45"));
        assert_eq!(tlc_res.lane_count, 1);
        assert_eq!(tlc_res.spot_count, 1);

        // 20. LaTeX chemfig + TikZ export (ExportChemfigResultDto wrapper)
        let chemfig_res =
            chem_export_chemfig_impl(&engine.scene, &ChemfigExportRequestDto::default())
                .expect("export chemfig");
        assert!(chemfig_res.ok);
        assert_eq!(chemfig_res.format, "chemfig");
        assert!(chemfig_res.latex.contains("\\chemfig"));
        let tikz_res = chem_export_chemfig_impl(
            &engine.scene,
            &ChemfigExportRequestDto {
                format: Some("tikz".to_owned()),
                ..ChemfigExportRequestDto::default()
            },
        )
        .expect("export tikz");
        assert_eq!(tikz_res.format, "tikz");
        assert!(tikz_res.latex.contains("tikzpicture"));

        // 21-22. NMReData v2.0 SDF export & import round-trip
        let exported_nmr = chem_export_nmredata_impl(
            &engine,
            &v05,
            &NmreDataExportRequestDto {
                title: Some("Aspirin".to_owned()),
                solvent: Some("CDCl3".to_owned()),
                ..NmreDataExportRequestDto::default()
            },
        )
        .expect("export NMReData SDF");
        assert!(exported_nmr.ok);
        assert!(exported_nmr.sdf_text.contains("NMREDATA_VERSION"));
        assert!(exported_nmr.provenance_id.starts_with("SHA256="));
        let imported =
            chem_import_nmredata_impl(&exported_nmr.sdf_text).expect("import NMReData SDF");
        assert!(imported.ok);
        assert_eq!(imported.title, "Aspirin");
        assert!(imported.provenance_verified);
        assert_eq!(imported.atom_count, engine.scene.atoms.len());

        // 23. SI PDF 1.4 compilation (explicit compounds & study-backed compound_ids)
        let si_pdf_path = tmp.path().join("supporting_info.pdf");
        let si_pdf_rcpt = chem_compile_si_pdf_impl(
            &CompileSiPdfRequestDto {
                output_path: Some(si_pdf_path.to_string_lossy().into_owned()),
                manuscript_title: "BondSmith Automated SI Compilation Test".to_owned(),
                authors: AuthorsInputDto::Single("J. Doe, A. Chemist".to_owned()),
                journal_style: Some("jacs_acs".to_owned()),
                compound_ids: None,
                include_toc: Some(true),
                include_hrms_table: Some(true),
                include_zoom_insets: Some(false),
                include_experimental_docx: Some(false),
                include_nmredata_sdf: Some(false),
                doi_url: None,
                compounds: Some(vec![SiPdfCompoundInputDto {
                    code: "1a".to_owned(),
                    name: "Aspirin".to_owned(),
                    smiles: Some("CC(=O)Oc1ccccc1C(=O)O".to_owned()),
                    scene_json: None,
                    use_active_canvas: None,
                    formula: Some("C9H8O4".to_owned()),
                    hrms_calcd: Some(181.0495),
                    hrms_found: Some(181.0496),
                    mp_c: Some("135–136".to_owned()),
                    rf: Some("0.32 (1:1 EtOAc/Hex)".to_owned()),
                    ir_cm1: Some("1754, 1688".to_owned()),
                    experimental_paragraph: Some(
                        "Prepared via acetylation of salicylic acid.".to_owned(),
                    ),
                    include_active_1d_spectrum: Some(false),
                    include_active_2d_spectrum: Some(false),
                }]),
            },
            None,
            None,
        )
        .expect("compile SI PDF");
        assert!(si_pdf_rcpt.ok);
        assert_eq!(si_pdf_rcpt.kind, "pdf");
        assert!(si_pdf_rcpt.page_count >= 1);
        assert!(fs::read(&si_pdf_path).unwrap().starts_with(b"%PDF-1.4"));

        // Study-backed SI PDF compilation matching client.ts SupportingInfoModal flow
        let snap = StudyExportSnapshot::capture(&engine);
        let study_pdf = chem_compile_si_pdf_impl(
            &CompileSiPdfRequestDto {
                manuscript_title: "Study SI".to_owned(),
                authors: AuthorsInputDto::Single("Dr. Test".to_owned()),
                journal_style: Some("org_lett".to_owned()),
                compound_ids: Some(vec![engine.active_compound_id().to_owned()]),
                ..CompileSiPdfRequestDto::default()
            },
            Some(&snap),
            None,
        )
        .expect("compile study-backed SI PDF");
        assert!(study_pdf.ok);
        assert_eq!(study_pdf.compound_count, 1);
        assert!(study_pdf.bytes_base64.is_some());

        // 24. SI DOCX export (explicit and study-backed)
        let si_docx_path = tmp.path().join("experimental.docx");
        let si_docx_rcpt = chem_export_si_docx_impl(
            &ExportSiDocxRequestDto {
                output_path: Some(si_docx_path.to_string_lossy().into_owned()),
                manuscript_title: Some("Supporting Information — Experimental".to_owned()),
                authors: Some(AuthorsInputDto::Single("J. Doe et al.".to_owned())),
                subtitle: None,
                general_methods: Some("NMR spectra recorded at 500 MHz.".to_owned()),
                journal_style: Some("jacs_acs".to_owned()),
                compound_ids: None,
                include_hrms_table: Some(true),
                compounds: Some(vec![DocxCompoundInputDto {
                    label: "1a".to_owned(),
                    name: "4-Methoxybiphenyl".to_owned(),
                    formula: Some("C13H12O".to_owned()),
                    appearance_and_yield: Some("white solid, 90%".to_owned()),
                    procedure: None,
                    melting_point: Some("88–90 °C".to_owned()),
                    rf: None,
                    ir: None,
                    optical_rotation: None,
                    nmr_1h: Some(DocxNmr1DInputDto {
                        frequency_mhz: 500.0,
                        solvent: "CDCl3".to_owned(),
                        proton_decoupled: false,
                        peaks: vec![DocxNmrPeakInputDto {
                            shift_ppm: 3.85,
                            shift_range_ppm: None,
                            multiplicity: Some("s".to_owned()),
                            j_hz: Vec::new(),
                            integral: Some(3.0),
                            assignment: Some("OCH3".to_owned()),
                        }],
                        raw_text: None,
                    }),
                    nmr_13c: None,
                    nmr_19f: None,
                    nmr_31p: None,
                    nmr_2d_summary: None,
                    hrms: Some(DocxHrmsInputDto {
                        method: "ESI-TOF".to_owned(),
                        formula: "C13H13O".to_owned(),
                        adduct: "[M + H]+".to_owned(),
                        calculated_mz: 185.0961,
                        found_mz: 185.0962,
                    }),
                }]),
            },
            None,
        )
        .expect("export SI DOCX");
        assert!(si_docx_rcpt.ok);
        assert_eq!(si_docx_rcpt.kind, "docx");
        assert!(fs::read(&si_docx_path).unwrap().starts_with(b"PK"));

        let study_docx = chem_export_si_docx_impl(
            &ExportSiDocxRequestDto {
                manuscript_title: Some("Study Experimental".to_owned()),
                journal_style: Some("rsc".to_owned()),
                ..ExportSiDocxRequestDto::default()
            },
            Some(&snap),
        )
        .expect("export study-backed SI DOCX");
        assert!(study_docx.ok);
        assert_eq!(study_docx.compound_count, 1);
        assert!(study_docx.bytes_base64.is_some());

        // 25. AI CASE Regioisomer Referee
        let case_report = ai_rank_regioisomers_case_impl(&CaseRefereeRequest {
            candidates: vec![
                CaseCandidate {
                    id: "para".to_owned(),
                    label: "4-bromoanisole".to_owned(),
                    smiles: "COc1ccc(Br)cc1".to_owned(),
                    noe_distances_3d: Vec::new(),
                },
                CaseCandidate {
                    id: "ortho".to_owned(),
                    label: "2-bromoanisole".to_owned(),
                    smiles: "COc1ccccc1Br".to_owned(),
                    noe_distances_3d: Vec::new(),
                },
            ],
            observed_1h_ppm: vec![7.38, 6.78, 3.78],
            observed_13c_ppm: vec![158.8, 132.3, 115.8, 112.9, 55.5],
            observed_hsqc: vec![
                (7.38, 132.3, false),
                (6.78, 115.8, false),
                (3.78, 55.5, false),
            ],
            observed_hmbc: vec![(3.78, 158.8)],
            observed_noesy: Vec::new(),
            observed_hrms_mh: Some(186.9753),
            hrms_tol_ppm: Some(5.0),
        })
        .expect("CASE referee");
        assert_eq!(case_report.winner_id, "para");
        assert!(!case_report.markdown_summary.is_empty());
    }

    #[test]
    fn bruker_2d_raw_load_and_reprocess_roundtrip() {
        let tmp = TempDir::new("bruker2d_raw");
        let exp_dir = tmp.path().join("hsqc_exp");
        fs::create_dir_all(&exp_dir).expect("mkdir bruker 2d");

        let td_f2 = 64usize;
        let td_f1 = 16usize;
        let sw_f2 = 5000.0_f64;
        let sf_f2 = 500.0_f64;
        let sw_f1 = 20_000.0_f64;
        let sf_f1 = 125.0_f64;

        let acqus = format!(
            "##TITLE= Synthetic Bruker 2D HSQC\n\
             ##$TD= {td_f2}\n\
             ##$DTYPA= 2\n\
             ##$BYTORDA= 0\n\
             ##$NC= 0\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {:.6}\n\
             ##$SFO1= {:.6}\n\
             ##$BF1= {:.6}\n\
             ##$O1= 2500.0\n\
             ##$O1P= 5.0\n\
             ##$DIGMOD= 0\n\
             ##$AQ_mod= 3\n\
             ##$NUC1= <1H>\n\
             ##$SOLVENT= <CDCl3>\n\
             ##$PULPROG= <hsqcetgpsisp2.2>\n\
             ##END=\n",
            sw_f2 / sf_f2,
            sw_f2,
            sf_f2,
            sf_f2
        );
        let acqu2s = format!(
            "##TITLE= F1 params\n\
             ##$TD= {td_f1}\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {:.6}\n\
             ##$SFO1= {:.6}\n\
             ##$BF1= {:.6}\n\
             ##$O1= 10000.0\n\
             ##$FnMODE= 4\n\
             ##$NUC1= <13C>\n\
             ##$PULPROG= <hsqcetgpsisp2.2>\n\
             ##END=\n",
            sw_f1 / sf_f1,
            sw_f1,
            sf_f1,
            sf_f1
        );
        fs::write(exp_dir.join("acqus"), acqus).expect("write acqus");
        fs::write(exp_dir.join("acqu2s"), acqu2s).expect("write acqu2s");

        let mut ser_bytes = Vec::with_capacity(td_f1 * 1024);
        let f2_hz = (7.0 - 5.0) * sf_f2;
        let f1_hz = (120.0 - 80.0) * sf_f1;
        for row in 0..td_f1 {
            let inc = row / 2;
            let is_sin = row % 2 == 1;
            let t1 = inc as f64 / sw_f1;
            let env1 = (-std::f64::consts::PI * 20.0 * t1).exp();
            let mod1 = if is_sin {
                (2.0 * std::f64::consts::PI * f1_hz * t1).sin()
            } else {
                (2.0 * std::f64::consts::PI * f1_hz * t1).cos()
            };
            let mut row_buf = Vec::with_capacity(1024);
            for k in 0..(td_f2 / 2) {
                let t2 = k as f64 / sw_f2;
                let amp = 1000.0 * env1 * mod1 * (-std::f64::consts::PI * 10.0 * t2).exp();
                let phase = 2.0 * std::f64::consts::PI * f2_hz * t2;
                let re = amp * phase.cos();
                let im = amp * phase.sin();
                row_buf.extend_from_slice(&re.to_le_bytes());
                row_buf.extend_from_slice(&im.to_le_bytes());
            }
            row_buf.resize(1024, 0u8);
            ser_bytes.extend_from_slice(&row_buf);
        }
        fs::write(exp_dir.join("ser"), ser_bytes).expect("write ser");

        let v05 = V05SessionState::new();
        let loaded = nmr_load_2d_spectrum_impl(exp_dir.to_str().unwrap(), &v05)
            .expect("load raw Bruker 2D");
        assert_eq!(loaded.vendor, "bruker_2d");
        assert!(loaded.has_raw_fid);
        assert_eq!(loaded.experiment, "HSQC");
        assert_eq!(loaded.pulprog, "hsqcetgpsisp2.2");
        assert_eq!(loaded.recipe.fcor_f1, Some(0.5));

        // Partial Process2DSpectrumRequest patch preserves fcor_f1 while updating ZF + t1 noise.
        let patch = Process2DSpectrumRequestDto {
            f2_zf_size: Some(128),
            f1_zf_size: Some(64),
            t1_noise_subtract: Some(true),
            ..Process2DSpectrumRequestDto::default()
        };
        let reprocessed =
            nmr_process_2d_spectrum_impl(&patch, &v05).expect("reprocess Bruker 2D");
        assert_eq!(reprocessed.cols_f2, 128);
        assert_eq!(reprocessed.rows_f1, 64);
        assert!(reprocessed.recipe.t1_noise_subtract);
        assert_eq!(reprocessed.recipe.fcor_f1, Some(0.5));
    }

    #[test]
    fn pseudo2d_t2_dosy_kinetics_and_3d_angle_noe() {
        let t2_t = vec![0.01, 0.05, 0.1, 0.2, 0.4, 0.8];
        let t2_y: Vec<f64> = t2_t
            .iter()
            .map(|&t| 80.0 * (-t / 0.25_f64).exp() + 2.0)
            .collect();
        match nmr_fit_pseudo2d_impl(&Pseudo2DRequestDto::T2 {
            echo_times_s: t2_t,
            intensities: t2_y,
        })
        .expect("T2 fit")
        {
            Pseudo2DResultDto::T2(r) => {
                assert!((r.t2_s - 0.25).abs() < 1e-3);
                assert!(r.r_squared > 0.999);
            }
            other => panic!("expected T2, got {other:?}"),
        }

        let grads = vec![0.02, 0.08, 0.16, 0.28, 0.40, 0.55];
        let delta_s = 0.002_f64;
        let big_delta_s = 0.05_f64;
        let gamma = 2.675_221_87e8_f64;
        let true_d = 1.2e-9_f64;
        let dosy_y: Vec<f64> = grads
            .iter()
            .map(|&g| {
                let b = (gamma * delta_s * g).powi(2) * (big_delta_s - delta_s / 3.0);
                100.0 * (-true_d * b).exp()
            })
            .collect();
        match nmr_fit_pseudo2d_impl(&Pseudo2DRequestDto::Dosy {
            grad_strengths_t_per_m: grads,
            intensities: dosy_y,
            params: DosyParams {
                nucleus: DosyNucleus::H1,
                delta_s,
                big_delta_s,
                eta_pa_s: Some(0.000_542),
                temp_k: Some(298.15),
            },
        })
        .expect("DOSY fit")
        {
            Pseudo2DResultDto::Dosy(r) => {
                assert!(((r.diffusion_m2_per_s - true_d) / true_d).abs() < 1e-3);
                assert!(r.hydrodynamic_radius_angstrom.unwrap() > 1.0);
                assert!(r.r_squared > 0.999);
            }
            other => panic!("expected Dosy, got {other:?}"),
        }

        let times = vec![0.0, 60.0, 120.0, 240.0, 480.0, 960.0];
        let k_true = 0.004_f64;
        let r_areas: Vec<f64> = times.iter().map(|&t| (-k_true * t).exp()).collect();
        let p_areas: Vec<f64> = r_areas.iter().map(|&r| 1.0 - r).collect();
        match nmr_fit_pseudo2d_impl(&Pseudo2DRequestDto::Kinetics {
            times_s: times,
            reactant_areas: r_areas,
            product_areas: p_areas,
        })
        .expect("kinetics fit")
        {
            Pseudo2DResultDto::Kinetics(r) => {
                assert!(((r.k_per_s - k_true) / k_true).abs() < 1e-3);
                assert!(r.r_squared > 0.999);
            }
            other => panic!("expected Kinetics, got {other:?}"),
        }

        let v05 = V05SessionState::new();
        let _ = chem_generate_etkdg_ensemble_impl(
            "CCC",
            "compound:propane",
            &EtkdgEnsembleRequestDto {
                smiles: Some("CCC".to_owned()),
                max_confs: Some(2),
                seed: Some(7),
                noe_cutoff_angstrom: Some(5.0),
                ..EtkdgEnsembleRequestDto::default()
            },
            &v05,
        )
        .expect("propane ensemble");
        let ang = chem_measure_3d_geometry_impl(
            &Measure3DGeometryRequestDto {
                kind: None,
                atom_indices: vec![0, 1, 2],
                conformer_index: Some(0),
                ..Measure3DGeometryRequestDto::default()
            },
            &v05,
        )
        .expect("C-C-C angle");
        assert!(ang.value > 95.0 && ang.value < 125.0);
        assert_eq!(ang.angle_deg, Some(ang.value));

        let noe = chem_measure_3d_geometry_impl(
            &Measure3DGeometryRequestDto {
                kind: Some("boltzmann_noe".to_owned()),
                atom_indices: Vec::new(),
                noe_cutoff_angstrom: Some(5.0),
                ..Measure3DGeometryRequestDto::default()
            },
            &v05,
        )
        .expect("Boltzmann NOE contacts");
        assert!(!noe.noe_contacts.is_empty());
    }

    #[cfg(feature = "ai")]
    #[test]
    fn adversarial_bounds_path_traversal_and_xxe_rejected() {
        let tmp = TempDir::new("adversarial");
        let v05 = V05SessionState::new();

        assert!(nmr_load_2d_spectrum_impl("../etc/passwd", &v05).is_err());
        assert!(ms_load_mzml_impl("/tmp/../etc/hosts", &v05).is_err());
        assert!(
            nmr_batch_process_folder_impl(
                &BatchNmrRequestDto {
                    root_folder: "/tmp/../etc".to_owned(),
                    ..BatchNmrRequestDto::default()
                },
                &[],
            )
            .is_err()
        );
        assert!(
            chem_export_si_docx_impl(
                &ExportSiDocxRequestDto {
                    output_path: Some("../escape.docx".to_owned()),
                    manuscript_title: Some("Bad".to_owned()),
                    compounds: Some(vec![DocxCompoundInputDto {
                        label: "1".to_owned(),
                        name: "Test".to_owned(),
                        formula: None,
                        appearance_and_yield: None,
                        procedure: None,
                        melting_point: None,
                        rf: None,
                        ir: None,
                        optical_rotation: None,
                        nmr_1h: None,
                        nmr_13c: None,
                        nmr_19f: None,
                        nmr_31p: None,
                        nmr_2d_summary: None,
                        hrms: None,
                    }]),
                    ..ExportSiDocxRequestDto::default()
                },
                None,
            )
            .is_err()
        );

        let xxe_path = tmp.path().join("xxe.mzML");
        fs::write(
            &xxe_path,
            "<?xml version=\"1.0\"?><!DOCTYPE foo [<!ENTITY xxe SYSTEM \"file:///etc/passwd\">]><mzML/>",
        )
        .unwrap();
        assert!(ms_load_mzml_impl(xxe_path.to_str().unwrap(), &v05).is_err());

        let bad_plate = TlcPlateInputDto {
            stain: Some("uv254".to_owned()),
            lanes: vec![TlcLaneInputDto {
                id: None,
                label: "Bad".to_owned(),
                spots: vec![TlcSpotInputDto {
                    rf: 1.5,
                    radius_pt: Some(4.0),
                    diameter: None,
                    shape: Some("round".to_owned()),
                    color_hex: Some("#000000".to_owned()),
                    label: None,
                    lane_index: None,
                }],
            }],
            ..TlcPlateInputDto::default()
        };
        assert!(chem_render_tlc_svg_impl(&bad_plate).is_err());

        assert!(chem_import_nmredata_impl("   ").is_err());

        assert!(
            ai_rank_regioisomers_case_impl(&CaseRefereeRequest {
                candidates: Vec::new(),
                observed_1h_ppm: Vec::new(),
                observed_13c_ppm: Vec::new(),
                observed_hsqc: Vec::new(),
                observed_hmbc: Vec::new(),
                observed_noesy: Vec::new(),
                observed_hrms_mh: None,
                hrms_tol_ppm: None,
            })
            .is_err()
        );
    }

    /// Exact JSON deserialization parity check for all 25 v0.5 commands using literal
    /// `apps/desktop/src/ipc/client.ts` request payloads.
    #[cfg(feature = "ai")]
    #[test]
    fn client_ts_request_payload_deserialization_parity() {
        let _: Process2DSpectrumRequestDto = serde_json::from_str(
            r#"{"spectrum_id":"spec2d_1","f2_apod":{"kind":"qsine","shift_deg":90.0},"f2_zf_size":1024,"magnitude_mode":false}"#,
        )
        .expect("Process2DSpectrumRequest");

        let _: Render2DFrameRequestDto = serde_json::from_str(
            r#"{"spectrum_id":"spec2d_1","experiment":"HSQC","base_level":0.12,"level_factor":1.45,"num_levels":6,"include_negative":true,"f2_min_ppm":0,"f2_max_ppm":10,"f1_min_ppm":0,"f1_max_ppm":160,"max_segments":50000}"#,
        )
        .expect("Render2DFrameRequest");

        let _: Pick2DPeaksRequestDto = serde_json::from_str(
            r#"{"spectrum_id":"spec2d_1","noise_sigma":0.02,"min_snr":5.0,"include_negative":true,"exclude_diagonal_ppm":0.15,"max_peaks":200}"#,
        )
        .expect("Pick2DPeaksRequest");

        let _: AutoAssign2DRequestDto = serde_json::from_str(
            r#"{"compound_id":"cmpd_001","proton_1d":[{"id":"H1","ppm":3.71,"integral_h":1.0,"multiplicity":"q"}],"carbon_1d":[{"id":"C1","ppm":45.1,"h_count_hint":1,"is_ch2":false}],"cross_peaks_2d":[{"id":"cp_1","kind":{"type":"hsqc","is_ch2":false},"f2_ppm":3.71,"f1_ppm":45.1,"intensity":0.86,"is_negative":false}],"noe_distances_3d":[{"atom_a":1,"atom_b":2,"effective_dist_angstrom":2.6}],"hsqc_multiplicity_edited":true}"#,
        )
        .expect("AutoAssign2DRequest");

        let _: Export2DFigureRequestDto = serde_json::from_str(
            r##"{"format":"svg","path":null,"title":"HSQC","experiment":"HSQC","transparent_bg":true,"width_pt":520,"height_pt":420,"include_projections":true,"include_cross_peak_labels":true,"positive_color":"#0072B2","negative_color":"#D55E00"}"##,
        )
        .expect("Export2DFigureRequest");

        let _: DeconvRegionRequestDto = serde_json::from_str(
            r#"{"ppm_high":7.4,"ppm_low":7.0,"model":"pseudo_voigt","max_peaks":8,"min_snr":5.0,"max_iterations":60,"sfo1_mhz":500.13,"subtract_windows":[[7.24,7.28]]}"#,
        )
        .expect("DeconvolveNmrRegionRequest");

        let _: DetectImpuritiesRequestDto = serde_json::from_str(
            r#"{"solvent":"CDCl3","nucleus":"1H","tolerance_ppm":0.05,"min_confidence":0.45}"#,
        )
        .expect("DetectNmrImpuritiesRequest");

        let _: QnmrRequestDto = serde_json::from_str(
            r#"{"mode":{"kind":"internal_standard","std_name":"TMB","std_mass_mg":10.0,"std_mw":168.19,"std_purity_pct":99.8,"std_protons":3,"std_integral":3.0},"analyte":{"analyte_name":"Ibuprofen","analyte_mass_mg":10.5,"analyte_mw":206.285,"signals":[{"label":"Ar-H","ppm":7.22,"num_protons":2,"integral":1.96}]}}"#,
        )
        .expect("ComputeQnmrRequest");

        let _: Pseudo2DRequestDto = serde_json::from_str(
            r#"{"kind":"dosy","grad_strengths_t_per_m":[0.05,0.2,0.4],"intensities":[1.0,0.6,0.2],"params":{"nucleus":"1H","delta_s":0.002,"big_delta_s":0.05,"eta_pa_s":0.00054,"temp_k":298.15}}"#,
        )
        .expect("FitPseudo2DRequest");

        let _: BatchNmrRequestDto = serde_json::from_str(
            r#"{"root_folder":"/tmp/nmr","auto_phase_and_baseline":true,"auto_reference_solvent":true,"screen_fulmer_impurities":true,"auto_link_2d_correlations":true,"sample_ids":["1a"]}"#,
        )
        .expect("BatchProcessNmrFolderRequest");

        let _: ExtractEicRequestDto = serde_json::from_str(
            r#"{"target_mz":207.1381,"tolerance_ppm":5.0,"tolerance_da":null,"ms_level":1,"polarity":"Positive"}"#,
        )
        .expect("ExtractEicRequest");

        let _: MatchHrmsRequestDto = serde_json::from_str(
            r#"{"formula":"C13H18O2","adduct":"M+H","theoretical_peaks":[[207.13796,100.0],[208.14131,14.3]],"tolerance_ppm":5.0,"rt_min":4.28,"scan_index":null}"#,
        )
        .expect("MatchHrmsEnvelopeRequest");

        let _: EtkdgEnsembleRequestDto = serde_json::from_str(
            r#"{"smiles":"CCCC","max_confs":5,"seed":42,"temperature_k":298.15,"compute_noe_distances":true,"noe_cutoff_angstrom":5.0}"#,
        )
        .expect("GenerateEtkdgEnsembleRequest");

        let _: Measure3DGeometryRequestDto = serde_json::from_str(
            r#"{"conformer_index":0,"atom_indices":[0,1,2],"atoms":[{"x":0,"y":0,"z":0},{"x":1,"y":0,"z":0},{"x":1,"y":1,"z":0}]}"#,
        )
        .expect("Measure3DGeometryRequest");

        let _: BuildHelmRequestDto = serde_json::from_str(
            r#"{"sequence":"Ala-Gly-Ser","kind":"peptide","cyclic":false,"insert_into_canvas":false}"#,
        )
        .expect("BuildHelmBiopolymerRequest");

        let _: MechanismCheckRequestDto = serde_json::from_str(
            r#"{"arrows":[{"kind":"two_electron","source":{"atom_lone_pair":"a_1"},"sink":{"bond_form":{"from":"a_1","to":"a_2"}}}],"apply_to_scene":false}"#,
        )
        .expect("CheckMechanismStepRequest");

        let _: TlcPlateInputDto = serde_json::from_str(
            r##"{"title":"Rxn","eluent":"30% EtOAc/Hex","stain":"cam","width_pt":140,"height_pt":180,"show_rf_values":true,"lanes":[{"id":"l1","label":"SM"}],"spots":[{"rf":0.42,"laneIndex":0,"diameter":8,"shape":"oval","color":"#2d2438"}]}"##,
        )
        .expect("TlcPlateDto");

        let _: ChemfigExportRequestDto = serde_json::from_str(
            r#"{"standalone":true,"include_settings":true,"include_colors":true,"format":"chemfig","copy_to_clipboard":false}"#,
        )
        .expect("ExportChemfigRequest");

        let _: NmreDataExportRequestDto = serde_json::from_str(
            r#"{"compound_id":"cmpd_001","level":0,"ctfile_version":"V2000","solvent":"CDCl3","temperature_k":298.15,"include_2d":true,"path":null}"#,
        )
        .expect("ExportNmreDataRequest");

        let _: CompileSiPdfRequestDto = serde_json::from_str(
            r#"{"manuscript_title":"Test","authors":"A. Smith, B. Lee","journal_style":"jacs_acs","compound_ids":["cmpd_001"],"include_toc":true,"include_hrms_table":true,"include_zoom_insets":true,"include_experimental_docx":false,"include_nmredata_sdf":false,"output_path":null}"#,
        )
        .expect("CompileSiPdfRequest");

        let _: ExportSiDocxRequestDto = serde_json::from_str(
            r#"{"manuscript_title":"Test","authors":["A. Smith"],"journal_style":"org_lett","compound_ids":["cmpd_001"],"general_methods":"Standard","include_hrms_table":true,"output_path":null}"#,
        )
        .expect("ExportSiDocxRequest");

        let _: CaseRefereeRequest = serde_json::from_str(
            r#"{"candidates":[{"id":"c1","label":"para","smiles":"COc1ccc(Br)cc1"}],"observed_1h_ppm":[7.38],"observed_13c_ppm":[158.8],"observed_hsqc":[[7.38,132.3,false]],"observed_hmbc":[[3.78,158.8]],"observed_noesy":[],"observed_hrms_mh":186.9753,"hrms_tol_ppm":5.0}"#,
        )
        .expect("CaseRefereeRequest");
    }

    #[test]
    fn w3_p0_2_p1_7_bruker_2d_digital_filter_f2_ph0_and_carriers() {
        let tmp = TempDir::new("w3_bruker_2d_df");
        let sf_f2 = 500.0_f64;
        let sf_f1 = 125.0_f64;
        let sw_f2 = 5000.0_f64;
        let sw_f1 = 20_000.0_f64;
        let td_f2 = 256usize;
        let td_f1 = 16usize;

        // 1. DIGMOD=1 with GRPDLY=67.5, SFO1/BF1 giving true carriers (F2=5.0 ppm, F1=80.0 ppm)
        //    while O1P / O1 hold deliberately different stale values (9.0 / 0.0).
        let exp_dir = tmp.path().join("digmod1");
        fs::create_dir_all(&exp_dir).unwrap();
        let sfo1_f2 = sf_f2 + 5.0 * sf_f2 * 1e-6;
        let sfo1_f1 = sf_f1 + 80.0 * sf_f1 * 1e-6;
        let acqus = format!(
            "##TITLE= Bruker 2D GRPDLY\n\
             ##$TD= {td_f2}\n\
             ##$DTYPA= 2\n\
             ##$BYTORDA= 0\n\
             ##$NC= 0\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {:.6}\n\
             ##$SFO1= {:.9}\n\
             ##$BF1= {:.9}\n\
             ##$O1= 2500.0\n\
             ##$O1P= 9.0\n\
             ##$DIGMOD= 1\n\
             ##$GRPDLY= 67.5\n\
             ##$AQ_mod= 3\n\
             ##$NUC1= <1H>\n\
             ##$SOLVENT= <CDCl3>\n\
             ##$PULPROG= <hsqcetgpsisp2.2>\n\
             ##END=\n",
            sw_f2 / sf_f2,
            sw_f2,
            sfo1_f2,
            sf_f2,
        );
        let acqu2s = format!(
            "##TITLE= F1\n\
             ##$TD= {td_f1}\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {:.6}\n\
             ##$SFO1= {:.9}\n\
             ##$BF1= {:.9}\n\
             ##$O1= 0.0\n\
             ##$FnMODE= 4\n\
             ##$NUC1= <13C>\n\
             ##$PULPROG= <hsqcetgpsisp2.2>\n\
             ##END=\n",
            sw_f1 / sf_f1,
            sw_f1,
            sfo1_f1,
            sf_f1,
        );
        fs::write(exp_dir.join("acqus"), &acqus).unwrap();
        fs::write(exp_dir.join("acqu2s"), &acqu2s).unwrap();

        let row_bytes = ((td_f2 * 8).div_ceil(1024)) * 1024;
        let mut ser = Vec::with_capacity(td_f1 * row_bytes);
        for _row in 0..td_f1 {
            let mut buf = Vec::with_capacity(row_bytes);
            for k in 0..(td_f2 / 2) {
                let d = k as f64 - 67.5;
                let amp = if d >= 0.0 {
                    1000.0 * (-0.03 * d).exp()
                } else {
                    1000.0 * (0.25 * d).exp()
                };
                buf.extend_from_slice(&amp.to_le_bytes());
                buf.extend_from_slice(&0.0_f64.to_le_bytes());
            }
            buf.resize(row_bytes, 0u8);
            ser.extend_from_slice(&buf);
        }
        fs::write(exp_dir.join("ser"), &ser).unwrap();

        let v05 = V05SessionState::new();
        let loaded = nmr_load_2d_spectrum_impl(exp_dir.to_str().unwrap(), &v05)
            .expect("load DIGMOD=1 Bruker 2D");
        assert!((loaded.recipe.group_delay_f2 - 67.5).abs() < 1e-9);
        // -180.0 * 67.5 = -12150 deg -> rem_euclid(360) = 90 deg -> wait: -12150 = -34*360 + 90 -> +90.0 deg!
        let expected_ph0 = wrap_deg_half_open(-180.0 * 67.5);
        assert!(expected_ph0 > -180.0 && expected_ph0 <= 180.0);
        assert!(
            (loaded.recipe.f2_ph0_deg - expected_ph0).abs() < 1e-9,
            "got f2_ph0_deg={}, expected {expected_ph0}",
            loaded.recipe.f2_ph0_deg
        );

        let guard = v05.inner.lock().unwrap();
        let raw = guard.active_2d.as_ref().unwrap().raw.as_ref().unwrap();
        assert!(
            (raw.f2.carrier_ppm - 5.0).abs() < 1e-6,
            "F2 carrier must come from acqus.carrier_ppm() = 5.0, got {}",
            raw.f2.carrier_ppm
        );
        assert!(
            (raw.f1.carrier_ppm - 80.0).abs() < 1e-6,
            "F1 carrier must come from (sfo1-bf1)*1e6/f1_sf = 80.0, got {}",
            raw.f1.carrier_ppm
        );
        drop(guard);

        // 2. DIGMOD=3 (baseopt) already shifted (impulse at k=0): effective_grpdly == 0, f2_ph0 == 0.
        let baseopt_shifted = tmp.path().join("baseopt_shifted");
        fs::create_dir_all(&baseopt_shifted).unwrap();
        fs::write(
            baseopt_shifted.join("acqus"),
            acqus.replace("##$DIGMOD= 1", "##$DIGMOD= 3"),
        )
        .unwrap();
        fs::write(baseopt_shifted.join("acqu2s"), &acqu2s).unwrap();
        let mut ser_shifted = Vec::with_capacity(td_f1 * row_bytes);
        for _row in 0..td_f1 {
            let mut buf = Vec::with_capacity(row_bytes);
            for k in 0..(td_f2 / 2) {
                let amp = 1000.0 * (-0.03 * k as f64).exp();
                buf.extend_from_slice(&amp.to_le_bytes());
                buf.extend_from_slice(&0.0_f64.to_le_bytes());
            }
            buf.resize(row_bytes, 0u8);
            ser_shifted.extend_from_slice(&buf);
        }
        fs::write(baseopt_shifted.join("ser"), &ser_shifted).unwrap();

        let loaded_shifted = nmr_load_2d_spectrum_impl(baseopt_shifted.to_str().unwrap(), &v05)
            .expect("load already-shifted baseopt Bruker 2D");
        assert_eq!(loaded_shifted.recipe.group_delay_f2, 0.0);
        assert_eq!(loaded_shifted.recipe.f2_ph0_deg, 0.0);

        // 3. DIGMOD=3 (baseopt) NOT yet shifted (impulse delayed at k=67.5): keeps effective_grpdly!
        let baseopt_unshifted = tmp.path().join("baseopt_unshifted");
        fs::create_dir_all(&baseopt_unshifted).unwrap();
        fs::write(
            baseopt_unshifted.join("acqus"),
            acqus.replace("##$DIGMOD= 1", "##$DIGMOD= 3"),
        )
        .unwrap();
        fs::write(baseopt_unshifted.join("acqu2s"), &acqu2s).unwrap();
        fs::write(baseopt_unshifted.join("ser"), &ser).unwrap();
        let loaded_unshifted =
            nmr_load_2d_spectrum_impl(baseopt_unshifted.to_str().unwrap(), &v05)
                .expect("load unshifted baseopt Bruker 2D");
        assert!((loaded_unshifted.recipe.group_delay_f2 - 67.5).abs() < 1e-9);
        assert!((loaded_unshifted.recipe.f2_ph0_deg - expected_ph0).abs() < 1e-9);
    }

    #[test]
    fn w3_p1_6_varian_2d_single_phase_uses_unconjugated_data_and_f2_reversed() {
        let tmp = TempDir::new("w3_varian_2d_qf");
        let vdir = tmp.path().join("cosy_qf.fid");
        fs::create_dir_all(&vdir).unwrap();

        let ni = 16usize;
        let cols = 32usize;
        let np = cols * 2;
        let sfrq = 500.0_f64;
        let sw_f2 = 5000.0_f64; // 10 ppm around carrier 5.0 ppm -> [10.0, 0.0]
        let sw_f1 = 5000.0_f64;

        let procpar = format!(
            "sfrq 1 1 1e9 0 0 2 1 1 1 1\n1 {sfrq}\n0\n\
             sw 1 1 1e9 0 0 2 1 1 1 1\n1 {sw_f2}\n0\n\
             sw1 1 1 1e9 0 0 2 1 1 1 1\n1 {sw_f1}\n0\n\
             rfl 1 1 1e9 0 0 2 1 1 1 1\n1 0\n0\n\
             rfp 1 1 1e9 0 0 2 1 1 1 1\n1 0\n0\n\
             rfl1 1 1 1e9 0 0 2 1 1 1 1\n1 0\n0\n\
             rfp1 1 1 1e9 0 0 2 1 1 1 1\n1 0\n0\n\
             np 1 1 1e9 0 0 2 1 1 1 1\n1 {np}\n0\n\
             ni 1 1 1e9 0 0 2 1 1 1 1\n1 {ni}\n0\n\
             phase 1 1 1e9 0 0 2 1 1 1 1\n1 1\n0\n\
             tn 2 2 0 0 0 2 1 1 1 1\n1 \"H1\"\n0\n\
             dn 2 2 0 0 0 2 1 1 1 1\n1 \"H1\"\n0\n\
             seqfil 2 2 0 0 0 2 1 1 1 1\n1 \"gcosy\"\n0\n\
             solvent 2 2 0 0 0 2 1 1 1 1\n1 \"CDCl3\"\n0\n"
        );
        fs::write(vdir.join("procpar"), procpar).unwrap();

        // Varian single-phase 2D FID: F2 rotates as exp(-i*w2*t2) for high ppm, while F1
        // rotates as exp(+i*w1*t1) for high ppm. With rfl=rfp=0 and reffrq=sfrq, carrier is
        // 0.0 ppm (axis spans [+5.0, -5.0]). Place an asymmetric peak at (+2.5 ppm F2, +1.5 ppm F1)
        // so both axes' signs and orientation are verified unambiguously.
        let f2_hz = 2.5 * sfrq;
        let f1_hz = 1.5 * sfrq;
        let tbytes = (np * 4) as i32;
        let bbytes = 28 + tbytes;
        let mut fid_bytes = Vec::with_capacity(32 + ni * bbytes as usize);
        // 32-byte Varian file header (big-endian): nblocks, ntraces, np, ebytes, tbytes, bbytes, vers_id, status, nbheaders
        fid_bytes.extend_from_slice(&(ni as i32).to_be_bytes());
        fid_bytes.extend_from_slice(&1i32.to_be_bytes());
        fid_bytes.extend_from_slice(&(np as i32).to_be_bytes());
        fid_bytes.extend_from_slice(&4i32.to_be_bytes());
        fid_bytes.extend_from_slice(&tbytes.to_be_bytes());
        fid_bytes.extend_from_slice(&bbytes.to_be_bytes());
        fid_bytes.extend_from_slice(&0i16.to_be_bytes());
        fid_bytes.extend_from_slice(&(0x0001i16 | 0x0008i16 | 0x0010i16).to_be_bytes()); // S_DATA | S_FLOAT | S_COMPLEX
        fid_bytes.extend_from_slice(&1i32.to_be_bytes());

        for r in 0..ni {
            // 28-byte block header
            fid_bytes.extend_from_slice(&0i16.to_be_bytes()); // scale
            fid_bytes.extend_from_slice(&(0x0001i16 | 0x0008i16 | 0x0010i16).to_be_bytes()); // status
            fid_bytes.extend_from_slice(&((r + 1) as i16).to_be_bytes()); // index
            fid_bytes.extend_from_slice(&0i16.to_be_bytes()); // mode
            fid_bytes.extend_from_slice(&1i32.to_be_bytes()); // ctcount
            fid_bytes.extend_from_slice(&0f32.to_be_bytes());
            fid_bytes.extend_from_slice(&0f32.to_be_bytes());
            fid_bytes.extend_from_slice(&0f32.to_be_bytes());
            fid_bytes.extend_from_slice(&0f32.to_be_bytes());

            let t1 = r as f64 / sw_f1;
            let phase1 = 2.0 * std::f64::consts::PI * f1_hz * t1;
            for k in 0..cols {
                let t2 = k as f64 / sw_f2;
                let phase2 = -2.0 * std::f64::consts::PI * f2_hz * t2;
                let amp = 100.0 * (-20.0 * t1).exp() * (-20.0 * t2).exp();
                let z = Complex64::from_polar(amp, phase1 + phase2);
                fid_bytes.extend_from_slice(&(z.re as f32).to_be_bytes());
                fid_bytes.extend_from_slice(&(z.im as f32).to_be_bytes());
            }
        }
        fs::write(vdir.join("fid"), fid_bytes).unwrap();

        let direct_v2d = Varian2D::read(&vdir).expect("Varian2D::read");
        assert_eq!(direct_v2d.quadrature, VarianQuadrature::SinglePhase);

        let v05 = V05SessionState::new();
        let loaded = nmr_load_2d_spectrum_impl(vdir.to_str().unwrap(), &v05)
            .expect("load Varian 2D SinglePhase");
        assert!(loaded.recipe.magnitude_mode);

        let guard = v05.inner.lock().unwrap();
        let sess = guard.active_2d.as_ref().unwrap();
        let raw = sess.raw.as_ref().unwrap();
        assert_eq!(raw.quad_f1, QuadMode2D::MagnitudeQF);
        assert!(
            raw.f2.reversed,
            "Varian 2D SinglePhase/QF must set f2.reversed = true"
        );
        assert_eq!(
            raw.data, direct_v2d.data,
            "Varian 2D SinglePhase/QF must pass unconjugated v2d.data"
        );

        // Locate global maximum in processed 2D matrix: must sit at ~+2.5 ppm F2 and ~+1.5 ppm F1!
        let proc2d = &sess.processed;
        let (max_idx, _) = proc2d
            .real
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap();
        let max_r = max_idx / proc2d.cols_f2;
        let max_c = max_idx % proc2d.cols_f2;
        let peak_f2 = proc2d.f2_ppm_axis[max_c];
        let peak_f1 = proc2d.f1_ppm_axis[max_r];
        assert!(
            (peak_f2 - 2.5).abs() < 0.4,
            "expected F2 peak near +2.5 ppm (unmirrored), got {peak_f2}"
        );
        assert!(
            (peak_f1 - 1.5).abs() < 0.6,
            "expected F1 peak near +1.5 ppm (unmirrored!), got {peak_f1}"
        );
    }

    #[test]
    fn w3_p0_5_p1_9_p1_10_conformer_mapping_vt_boltzmann_and_noe_aggregation() {
        // P1-9: Custom temperature_k recomputes Boltzmann weights BEFORE NOE averaging.
        let v05 = V05SessionState::new();
        let cold = chem_generate_etkdg_ensemble_impl(
            "CCCCC",
            "smiles:pentane_cold",
            &EtkdgEnsembleRequestDto {
                smiles: Some("CCCCC".to_owned()),
                max_confs: Some(8),
                seed: Some(42),
                temperature_k: Some(100.0),
                compute_noe_distances: Some(true),
                noe_cutoff_angstrom: Some(5.0),
            },
            &v05,
        )
        .expect("cold pentane ensemble");
        let hot = chem_generate_etkdg_ensemble_impl(
            "CCCCC",
            "smiles:pentane_hot",
            &EtkdgEnsembleRequestDto {
                smiles: Some("CCCCC".to_owned()),
                max_confs: Some(8),
                seed: Some(42),
                temperature_k: Some(1000.0),
                compute_noe_distances: Some(true),
                noe_cutoff_angstrom: Some(5.0),
            },
            &v05,
        )
        .expect("hot pentane ensemble");

        assert!((cold.temperature_k - 100.0).abs() < 1e-9);
        assert!((hot.temperature_k - 1000.0).abs() < 1e-9);
        let cold_energies: Vec<f64> = cold.conformers.iter().map(|c| c.energy_kcal).collect();
        let expected_cold_w = boltzmann_weights_at_temperature(&cold_energies, 100.0);
        let expected_hot_w = boltzmann_weights_at_temperature(&cold_energies, 1000.0);
        for (c, ew) in cold.conformers.iter().zip(&expected_cold_w) {
            assert!((c.boltzmann_weight - ew).abs() < 1e-9);
        }
        for (c, ew) in hot.conformers.iter().zip(&expected_hot_w) {
            assert!((c.boltzmann_weight - ew).abs() < 1e-9);
        }
        if cold.conformers.len() >= 2
            && (cold.conformers.last().unwrap().energy_kcal - cold.conformers[0].energy_kcal)
                > 1e-3
        {
            assert!(
                cold.conformers[0].boltzmann_weight > hot.conformers[0].boltzmann_weight,
                "lowest-energy conformer must have higher Boltzmann population at 100 K ({}) than at 1000 K ({})",
                cold.conformers[0].boltzmann_weight,
                hot.conformers[0].boltzmann_weight
            );
        }

        // P0-5: Build a propan-1-ol canvas scene with non-sequential, reversed AtomIds
        // (O=410, C1=305, C2=250, C3=100), while SMILES is "CCCO" (C3=0, C2=1, C1=2, O=3).
        let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
        scene
            .atoms
            .push(chem_model::SceneAtom::new(AtomId(410), "O", 43.2, 0.0));
        scene
            .atoms
            .push(chem_model::SceneAtom::new(AtomId(305), "C", 28.8, 0.0));
        scene
            .atoms
            .push(chem_model::SceneAtom::new(AtomId(250), "C", 14.4, 0.0));
        scene
            .atoms
            .push(chem_model::SceneAtom::new(AtomId(100), "C", 0.0, 0.0));
        scene.bonds.push(chem_model::SceneBond::new(
            chem_model::BondId(1),
            AtomId(410),
            AtomId(305),
            chem_model::BondOrder::Single,
        ));
        scene.bonds.push(chem_model::SceneBond::new(
            chem_model::BondId(2),
            AtomId(305),
            AtomId(250),
            chem_model::BondOrder::Single,
        ));
        scene.bonds.push(chem_model::SceneBond::new(
            chem_model::BondId(3),
            AtomId(250),
            AtomId(100),
            chem_model::BondOrder::Single,
        ));
        draw_ops::recompute_implicit_h(&mut scene);

        let _ = chem_generate_etkdg_ensemble_with_scene_impl(
            "CCCO",
            "compound:cmpd_propanol",
            Some(&scene),
            &EtkdgEnsembleRequestDto {
                max_confs: Some(2),
                seed: Some(7),
                ..EtkdgEnsembleRequestDto::default()
            },
            &v05,
        )
        .expect("generate mapped propanol ensemble");

        let guard = v05.inner.lock().unwrap();
        let cached = guard
            .conformer_cache
            .get("compound:cmpd_propanol")
            .expect("cached propanol");
        let heavy_ids = cached
            .heavy_atom_ids
            .as_ref()
            .expect("heavy_atom_ids must be computed");
        assert_eq!(
            heavy_ids.as_slice(),
            &[100, 250, 305, 410],
            "conformer indices [C3, C2, C1, O] must map to exact non-sequential scene AtomIds"
        );
        drop(guard);

        // Mismatched scene (wrong atom count / dummy atom) must yield heavy_atom_ids = None!
        let mut mismatched_scene = scene.clone();
        mismatched_scene
            .atoms
            .push(chem_model::SceneAtom::new(AtomId(999), "*", 60.0, 0.0));
        let _ = chem_generate_etkdg_ensemble_with_scene_impl(
            "CCCO",
            "compound:cmpd_mismatch",
            Some(&mismatched_scene),
            &EtkdgEnsembleRequestDto {
                max_confs: Some(1),
                seed: Some(7),
                ..EtkdgEnsembleRequestDto::default()
            },
            &v05,
        )
        .expect("generate mismatched ensemble");
        assert!(
            v05.inner
                .lock()
                .unwrap()
                .conformer_cache
                .get("compound:cmpd_mismatch")
                .unwrap()
                .heavy_atom_ids
                .is_none(),
            "unmappable scene must set heavy_atom_ids = None instead of blind heavy_parent + 1"
        );

        // P1-10: Multiple H···H pairs sharing `(heavy_a, heavy_b)` aggregate via ((1/n)*sum(r^-6))^(-1/6).
        let mk_noe = |hi: usize, hj: usize, r: f64| InterprotonNoeDistance {
            atom_i: 10,
            atom_j: 11,
            heavy_parent_i: Some(hi),
            heavy_parent_j: Some(hj),
            r_eff_angstrom: r,
            min_distance_angstrom: r,
            max_distance_angstrom: r,
            relative_intensity: (2.0 / r).powi(6),
            intensity_class: classify_noe_intensity(r),
            bond_separation: Some(3),
        };
        let raw_noes = vec![
            mk_noe(0, 1, 2.0),
            mk_noe(1, 0, 3.0), // reversed order -> same canonical pair (100, 250)
            mk_noe(0, 1, 4.0),
            mk_noe(0, 0, 1.8), // same heavy atom -> skipped
        ];
        let agg = aggregate_heavy_noe_distances(&raw_noes, &[100, 250, 305, 410]);
        assert_eq!(agg.len(), 1);
        assert_eq!(agg[0].atom_a, 100);
        assert_eq!(agg[0].atom_b, 250);
        let expected_r = ((1.0 / 3.0) * (2.0_f64.powi(-6) + 3.0_f64.powi(-6) + 4.0_f64.powi(-6)))
            .powf(-1.0 / 6.0);
        assert!(
            (agg[0].effective_dist_angstrom - expected_r).abs() < 1e-12,
            "got {}, expected {expected_r}",
            agg[0].effective_dist_angstrom
        );
    }

    #[test]
    fn w3_p0_5_p1_6_2d_and_batch_attach_to_engine_and_sample_ids_filter() {
        let tmp = TempDir::new("w3_attach_batch");
        let mut engine = EngineCore::new();
        let v05 = V05SessionState::new();

        // 1. Load 2D spectrum and attach -> visible in list_compound_spectra + selectable.
        let ft2 = write_synthetic_nmrpipe_2d(tmp.path());
        let summary_2d =
            nmr_load_2d_spectrum_impl(ft2.to_str().unwrap(), &v05).expect("load 2D ft2");
        attach_2d_summary_to_engine(&mut engine, &summary_2d);
        let specs = engine
            .list_compound_spectra(None)
            .expect("list_compound_spectra after 2D attach");
        assert!(
            specs
                .iter()
                .any(|s| s.id == summary_2d.id && s.dimension == "2d" && s.active),
            "2D spectrum must appear active in list_compound_spectra"
        );
        let sel_2d = engine
            .select_compound_spectrum(&summary_2d.id)
            .expect("select attached 2D spectrum");
        assert_eq!(sel_2d.dimension, "2d");
        assert_eq!(
            sel_2d.source_path.as_deref(),
            Some(summary_2d.loaded_path.as_str())
        );

        // 2. Batch folder with 2 samples -> test full scan + `sample_ids` filter + select_compound_spectrum.
        let batch_dir = tmp.path().join("batch_root");
        fs::create_dir_all(&batch_dir).unwrap();
        let make_jdx = |title: &str, shift: f64| {
            format!(
                "##TITLE= {title}\n\
                 ##JCAMP-DX= 5.00\n\
                 ##DATA TYPE= NMR SPECTRUM\n\
                 ##.OBSERVE NUCLEUS= ^1H\n\
                 ##.OBSERVE FREQUENCY= 500.0\n\
                 ##.SOLVENT NAME= CDCl3\n\
                 ##XUNITS= PPM\n\
                 ##YUNITS= ARBITRARY UNITS\n\
                 ##FIRSTX= 10.0\n\
                 ##LASTX= 0.0\n\
                 ##NPOINTS= 4\n\
                 ##XYPOINTS= (XY..XY)\n\
                 10.0, 1.0\n\
                 {shift:.2}, 80.0\n\
                 2.00, 20.0\n\
                 0.0, 1.0\n\
                 ##END=\n"
            )
        };
        fs::write(batch_dir.join("sample_alpha.jdx"), make_jdx("Alpha", 7.26)).unwrap();
        fs::write(batch_dir.join("sample_beta.jdx"), make_jdx("Beta", 3.65)).unwrap();

        let full = nmr_batch_process_folder_into_engine_impl(
            &BatchNmrRequestDto {
                root_folder: batch_dir.to_string_lossy().into_owned(),
                auto_phase_and_baseline: Some(true),
                auto_reference_solvent: Some(true),
                screen_fulmer_impurities: Some(false),
                auto_link_2d_correlations: Some(false),
                sample_ids: None,
                max_folders: Some(16),
                impurity_tolerance_ppm: None,
                max_peaks_per_spectrum: Some(5),
                default_solvent: Some("CDCl3".to_owned()),
                ..BatchNmrRequestDto::default()
            },
            &mut engine,
        )
        .expect("full batch import");
        assert_eq!(full.samples.len(), 2);
        let beta_group_id = full
            .samples
            .iter()
            .find(|s| s.sample_code == "sample_beta")
            .unwrap()
            .id
            .clone();

        // Filter to ONLY sample_beta via its generated group ID (`grp-2-sample_beta`)!
        let filtered = nmr_batch_process_folder_into_engine_impl(
            &BatchNmrRequestDto {
                root_folder: batch_dir.to_string_lossy().into_owned(),
                auto_phase_and_baseline: Some(true),
                auto_reference_solvent: Some(true),
                screen_fulmer_impurities: Some(false),
                auto_link_2d_correlations: Some(false),
                sample_ids: Some(vec![beta_group_id]),
                max_folders: Some(16),
                impurity_tolerance_ppm: None,
                max_peaks_per_spectrum: Some(5),
                default_solvent: Some("CDCl3".to_owned()),
                ..BatchNmrRequestDto::default()
            },
            &mut engine,
        )
        .expect("filtered batch import");
        assert_eq!(filtered.samples.len(), 1);
        assert_eq!(filtered.samples[0].sample_code, "sample_beta");
        assert_eq!(filtered.items.len(), 1);
        assert_eq!(filtered.processed_count, 1);

        let after_specs = engine
            .list_compound_spectra(None)
            .expect("list after filtered batch");
        assert!(
            after_specs.iter().any(|s| s.name == "Beta" && s.dimension == "1d"),
            "selected batch spectrum Beta must be attached"
        );
        assert!(
            !after_specs.iter().any(|s| s.name == "Alpha"),
            "deselected batch spectrum Alpha must not linger"
        );
        let beta_id = after_specs
            .iter()
            .find(|s| s.name == "Beta")
            .unwrap()
            .id
            .clone();
        let sel_beta = engine
            .select_compound_spectrum(&beta_id)
            .expect("select attached batch 1D spectrum");
        assert_eq!(sel_beta.dimension, "1d");
        assert!(
            sel_beta.spectra_1d.is_some(),
            "selecting attached batch 1D spectrum must return live SpectraLoadedDto"
        );
    }

    #[test]
    fn w3_p2_1_p2_8_p1_7_p1_8_si_non_clobber_hrms_cap_nmredata_import_and_deconv_subtraction() {
        let tmp = TempDir::new("w3_misc");

        // AR-V05-1 P2-8: HRMS formula element count cap & checked_add reject huge counts instantly.
        assert!(parse_simple_formula("C4294967295").is_err());
        assert!(parse_simple_formula("C10001H2").is_err());
        assert!(parse_simple_formula("C6000C6000").is_err());
        assert!(parse_simple_formula("C13H18O2").is_ok());

        // AR-V05-1 P2-1: SI PDF companion .docx / .nmredata.sdf must NOT overwrite existing files.
        let pdf_path = tmp.path().join("manuscript_si.pdf");
        let existing_docx = tmp.path().join("manuscript_si.docx");
        let existing_sdf = tmp.path().join("manuscript_si.nmredata.sdf");
        fs::write(&existing_docx, b"DO NOT OVERWRITE DOCX").unwrap();
        fs::write(&existing_sdf, b"DO NOT OVERWRITE SDF").unwrap();

        let engine = EngineCore::new();
        let snap = StudyExportSnapshot::capture(&engine);
        let si_res = chem_compile_si_pdf_impl(
            &CompileSiPdfRequestDto {
                manuscript_title: "W3 Non-Clobber Test".to_owned(),
                authors: AuthorsInputDto::Single("A. Chemist".to_owned()),
                journal_style: Some("jacs_acs".to_owned()),
                include_experimental_docx: Some(true),
                include_nmredata_sdf: Some(true),
                output_path: Some(pdf_path.to_string_lossy().into_owned()),
                ..CompileSiPdfRequestDto::default()
            },
            Some(&snap),
            None,
        )
        .expect("compile SI PDF with existing siblings");
        assert_eq!(
            fs::read(&existing_docx).unwrap(),
            b"DO NOT OVERWRITE DOCX",
            "existing sibling .docx must NOT be overwritten"
        );
        assert_eq!(
            fs::read(&existing_sdf).unwrap(),
            b"DO NOT OVERWRITE SDF",
            "existing sibling .nmredata.sdf must NOT be overwritten"
        );
        assert!(
            si_res
                .bundled_artifacts
                .iter()
                .any(|p| p.ends_with("manuscript_si-1.docx")),
            "expected non-clobbering -1.docx companion in {:?}",
            si_res.bundled_artifacts
        );
        assert!(
            si_res
                .bundled_artifacts
                .iter()
                .any(|p| p.ends_with("manuscript_si-1.nmredata.sdf")),
            "expected non-clobbering -1.nmredata.sdf companion in {:?}",
            si_res.bundled_artifacts
        );
        assert!(si_res.warnings.len() >= 2);

        // P1-7: `chem_import_nmredata_into_engine_impl` updates active compound scene + returns `study: Some(...)`.
        let v05 = V05SessionState::new();
        let exported = chem_export_nmredata_impl(
            &engine,
            &v05,
            &NmreDataExportRequestDto {
                title: Some("Imported Aspirin NMReData".to_owned()),
                solvent: Some("CDCl3".to_owned()),
                ..NmreDataExportRequestDto::default()
            },
        )
        .expect("export NMReData");
        let mut target_engine = EngineCore::new();
        target_engine.new_compound(); // switch to blank compound 2
        assert!(target_engine.scene.atoms.is_empty());
        let imported =
            chem_import_nmredata_into_engine_impl(&exported.sdf_text, Some(&mut target_engine))
                .expect("import NMReData into engine");
        assert!(imported.ok);
        assert!(imported.study.is_some(), "study must be returned");
        assert_eq!(target_engine.scene.atoms.len(), imported.atom_count);
        assert!(target_engine.scene.atoms.len() >= 10);
        assert_eq!(
            imported.study.as_ref().unwrap().properties.label,
            "Imported Aspirin NMReData"
        );

        // P1-8: `nmr_deconvolve_region_impl` computes and returns `subtraction` when `subtract_windows` is set.
        let n = 400usize;
        let ppm_axis: Vec<f64> = (0..n)
            .map(|i| 7.60 - (i as f64 / (n - 1) as f64) * 0.60)
            .collect();
        let lorentz = |x: f64, c: f64, a: f64, g: f64| a / (1.0 + ((x - c) / g).powi(2));
        let spectrum: Vec<f64> = ppm_axis
            .iter()
            .map(|&x| lorentz(x, 7.42, 100.0, 0.012) + lorentz(x, 7.26, 80.0, 0.008))
            .collect();
        let deconv = nmr_deconvolve_region_impl(
            &DeconvRegionRequestDto {
                ppm_axis: Some(ppm_axis),
                spectrum: Some(spectrum),
                ppm_high: 7.55,
                ppm_low: 7.10,
                model: Some("lorentzian".to_owned()),
                max_peaks: Some(4),
                min_snr: Some(5.0),
                max_iterations: Some(80),
                sfo1_mhz: Some(500.0),
                subtract_windows: Some(vec![[7.22, 7.30]]),
            },
            None,
        )
        .expect("deconvolve with subtract_windows");
        let sub = deconv
            .subtraction
            .as_ref()
            .expect("subtraction must be populated when subtract_windows is provided");
        assert_eq!(sub.subtracted_components.len(), 1);
        assert!((sub.subtracted_components[0].center_ppm - 7.26).abs() < 0.02);
        assert_eq!(sub.retained_components.len(), 1);
        assert!((sub.retained_components[0].center_ppm - 7.42).abs() < 0.02);
        assert_eq!(sub.cleaned_spectrum.len(), deconv.ppm_axis.len());
    }

    #[test]
    fn w4_red16_p1_2_batch_path_scoped_ids_no_clobber_and_pruning_active_extra_dedup() {
        let tmp = TempDir::new("w4_batch_noclub");
        let dir_a = tmp.path().join("batch_A");
        let dir_b = tmp.path().join("batch_B");
        fs::create_dir_all(&dir_a).unwrap();
        fs::create_dir_all(&dir_b).unwrap();

        let make_jdx = |title: &str, shift: f64| {
            format!(
                "##TITLE= {title}\n\
                 ##JCAMP-DX= 5.00\n\
                 ##DATA TYPE= NMR SPECTRUM\n\
                 ##.OBSERVE NUCLEUS= ^1H\n\
                 ##.OBSERVE FREQUENCY= 500.0\n\
                 ##.SOLVENT NAME= CDCl3\n\
                 ##XUNITS= PPM\n\
                 ##YUNITS= ARBITRARY UNITS\n\
                 ##FIRSTX= 10.0\n\
                 ##LASTX= 0.0\n\
                 ##NPOINTS= 4\n\
                 ##XYPOINTS= (XY..XY)\n\
                 10.0, 1.0\n\
                 {shift:.2}, 80.0\n\
                 2.00, 20.0\n\
                 0.0, 1.0\n\
                 ##END=\n"
            )
        };
        fs::write(dir_a.join("run1.jdx"), make_jdx("BatchA Run1", 7.20)).unwrap();
        fs::write(dir_b.join("run1.jdx"), make_jdx("BatchB Run1", 3.80)).unwrap();

        let mut engine = EngineCore::new();
        let req_for = |root: &Path, sample_ids: Option<Vec<String>>| BatchNmrRequestDto {
            root_folder: root.to_string_lossy().into_owned(),
            auto_phase_and_baseline: Some(true),
            auto_reference_solvent: Some(true),
            screen_fulmer_impurities: Some(false),
            auto_link_2d_correlations: Some(false),
            sample_ids,
            max_folders: Some(16),
            impurity_tolerance_ppm: None,
            max_peaks_per_spectrum: Some(5),
            default_solvent: Some("CDCl3".to_owned()),
            ..BatchNmrRequestDto::default()
        };

        nmr_batch_process_folder_into_engine_impl(&req_for(&dir_a, None), &mut engine)
            .expect("import batch A");
        nmr_batch_process_folder_into_engine_impl(&req_for(&dir_b, None), &mut engine)
            .expect("import batch B");

        let specs = engine.list_compound_spectra(None).unwrap();
        assert_eq!(
            specs.len(),
            2,
            "sequential batch imports from distinct folders must never clobber prior batch spectra"
        );
        assert!(specs.iter().any(|s| s.name == "BatchA Run1"));
        assert!(specs.iter().any(|s| s.name == "BatchB Run1"));
        assert_ne!(specs[0].id, specs[1].id);
        assert!(specs[0].id.starts_with("batch_"));
        assert!(specs[1].id.starts_with("batch_"));

        // Select BatchA Run1 (moving it into `engine.bruker`), then re-import dir_a: must NOT
        // create a duplicate entry in `extra_spectra`!
        let batch_a_id = specs.iter().find(|s| s.name == "BatchA Run1").unwrap().id.clone();
        engine
            .select_compound_spectrum(&batch_a_id)
            .expect("select BatchA into active bruker");
        nmr_batch_process_folder_into_engine_impl(&req_for(&dir_a, None), &mut engine)
            .expect("re-import batch A while active in bruker");
        let after_reimport = engine.list_compound_spectra(None).unwrap();
        assert_eq!(
            after_reimport
                .iter()
                .filter(|s| s.name == "BatchA Run1")
                .count(),
            1,
            "re-importing an active batch 1D spectrum must not duplicate it in extra_spectra"
        );

        // Pruning all samples from dir_b clears dangling active_extra_spectrum_id and marks dirty.
        let batch_b_id = after_reimport
            .iter()
            .find(|s| s.name == "BatchB Run1")
            .unwrap()
            .id
            .clone();
        engine.active_extra_spectrum_id = Some(batch_b_id);
        engine.mark_clean();
        assert!(!engine.is_dirty());
        nmr_batch_process_folder_into_engine_impl(&req_for(&dir_b, Some(Vec::new())), &mut engine)
            .expect("prune all samples from dir_b");
        assert!(
            engine.active_extra_spectrum_id.is_none(),
            "pruning active extra batch spectrum must clear active_extra_spectrum_id"
        );
        assert!(
            engine.is_dirty(),
            "pruning all samples must still call engine.mark_dirty()"
        );
    }

    #[test]
    fn w4_red16_p1_3_etkdg_with_explicit_smiles_populates_compound_cache_for_assign_2d() {
        let mut engine = EngineCore::new();
        let v05 = V05SessionState::new();
        let active_smiles = engine.properties.smiles.clone();
        assert!(!active_smiles.is_empty());

        // Exact live desktop UI payload passes `smiles: Some(active_smiles)`.
        let ens = chem_generate_etkdg_ensemble_for_engine_impl(
            &mut engine,
            &v05,
            &EtkdgEnsembleRequestDto {
                smiles: Some(active_smiles.clone()),
                max_confs: Some(2),
                seed: Some(42),
                temperature_k: Some(298.15),
                compute_noe_distances: Some(true),
                noe_cutoff_angstrom: Some(5.0),
            },
        )
        .expect("ETKDG with explicit canvas SMILES");
        assert!(!ens.conformers.is_empty());

        {
            let guard = v05.inner.lock().unwrap();
            let comp_entry = guard
                .conformer_cache
                .get("compound:cmpd_001")
                .expect("compound:cmpd_001 cache MUST be populated when req.smiles matches canvas");
            assert!(
                comp_entry.heavy_atom_ids.is_some() && comp_entry.scene_fingerprint.is_some(),
                "compound:cmpd_001 cache entry must include verified graph-isomorphism heavy_atom_ids"
            );
            assert!(guard.conformer_cache.contains_key(&format!("smiles:{active_smiles}")));
        }

        // Placeholder SMILES (`\u{2014}`) must fall back to active canvas instead of failing.
        let placeholder_ens = chem_generate_etkdg_ensemble_for_engine_impl(
            &mut engine,
            &v05,
            &EtkdgEnsembleRequestDto {
                smiles: Some("\u{2014}".to_owned()),
                max_confs: Some(1),
                seed: Some(7),
                temperature_k: None,
                compute_noe_distances: Some(false),
                noe_cutoff_angstrom: None,
            },
        )
        .expect("placeholder SMILES falls back to active canvas");
        assert!(!placeholder_ens.conformers.is_empty());

        // Unrelated explicit SMILES (`CCO`) must NOT clobber `compound:cmpd_001`.
        let before_fp = v05
            .inner
            .lock()
            .unwrap()
            .conformer_cache
            .get("compound:cmpd_001")
            .unwrap()
            .scene_fingerprint;
        chem_generate_etkdg_ensemble_for_engine_impl(
            &mut engine,
            &v05,
            &EtkdgEnsembleRequestDto {
                smiles: Some("CCO".to_owned()),
                max_confs: Some(1),
                seed: Some(9),
                temperature_k: None,
                compute_noe_distances: Some(false),
                noe_cutoff_angstrom: None,
            },
        )
        .expect("unrelated SMILES");
        let guard = v05.inner.lock().unwrap();
        assert!(guard.conformer_cache.contains_key("smiles:CCO"));
        assert_eq!(
            guard
                .conformer_cache
                .get("compound:cmpd_001")
                .unwrap()
                .scene_fingerprint,
            before_fp
        );
    }

    #[test]
    fn w4_red16_p1_4_p1_5_noe_over_5a_and_zero_boltzmann_weight_handling() {
        // 1. P1-5: zero Boltzmann weight in a populated ensemble must be skipped, NOT turned into 1.0!
        let v05 = V05SessionState::new();
        let make_two_atom_conf = |dist: f64, weight: f64| crate::v05_dto::Conformer3DEntryDto {
            energy_kcal: 0.0,
            rel_energy_kcal: 0.0,
            boltzmann_weight: weight,
            force_field: "synthetic".to_owned(),
            atoms: vec![
                crate::v05_dto::Atom3DCoordDto {
                    index: 0,
                    atomic_num: 1,
                    symbol: "H".to_owned(),
                    x: 0.0,
                    y: 0.0,
                    z: 0.0,
                },
                crate::v05_dto::Atom3DCoordDto {
                    index: 1,
                    atomic_num: 1,
                    symbol: "H".to_owned(),
                    x: dist,
                    y: 0.0,
                    z: 0.0,
                },
            ],
            bonds: Vec::new(),
        };
        let ens_dto = crate::v05_dto::ConformerEnsembleInputDto {
            smiles: "[H][H]".to_owned(),
            method: "synthetic".to_owned(),
            temperature_k: 298.15,
            conformers: vec![
                make_two_atom_conf(2.0, 1.0),
                make_two_atom_conf(6.0, 0.0),
            ],
        };
        let measured = chem_measure_3d_geometry_impl(
            &Measure3DGeometryRequestDto {
                kind: Some("boltzmann_noe".to_owned()),
                atom_indices: vec![0, 1],
                conformer_index: None,
                atoms: None,
                conformer: None,
                ensemble: Some(ens_dto),
                noe_cutoff_angstrom: None,
            },
            &v05,
        )
        .expect("measure boltzmann_noe with zero-weight conformer");
        assert!(
            (measured.value - 2.0).abs() < 1e-6,
            "zero-weight conformer must be skipped (expected 2.0 A, got {})",
            measured.value
        );

        // When ALL weights are 0.0, fall back to uniform weighting.
        let uniform_ens = crate::v05_dto::ConformerEnsembleInputDto {
            smiles: "[H][H]".to_owned(),
            method: "synthetic".to_owned(),
            temperature_k: 298.15,
            conformers: vec![
                make_two_atom_conf(2.0, 0.0),
                make_two_atom_conf(4.0, 0.0),
            ],
        };
        let uniform_measured = chem_measure_3d_geometry_impl(
            &Measure3DGeometryRequestDto {
                kind: Some("boltzmann_noe".to_owned()),
                atom_indices: vec![0, 1],
                conformer_index: None,
                atoms: None,
                conformer: None,
                ensemble: Some(uniform_ens),
                noe_cutoff_angstrom: None,
            },
            &v05,
        )
        .expect("uniform fallback when all weights are zero");
        let expected_uniform = (0.5 * (2.0_f64.powi(-6) + 4.0_f64.powi(-6))).powf(-1.0 / 6.0);
        assert!((uniform_measured.value - expected_uniform).abs() < 1e-6);

        // 2. P1-4: `nmr_auto_assign_2d_impl` passes 100.0 A cutoff so distances > 5.0 A (such as
        // 5.1 A weak NOEs and 7.0 A hard contradictions) are preserved for assign2d!
        let mut engine = EngineCore::new();
        let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
        let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c1.implicit_h = 1;
        let mut c2 = SceneAtom::new(AtomId(2), "C", 20.0, 0.0);
        c2.implicit_h = 1;
        let mut o3 = SceneAtom::new(AtomId(3), "O", 35.0, 0.0);
        o3.implicit_h = 1;
        scene.atoms.extend([c1, c2, o3]);
        scene
            .bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
        scene
            .bonds
            .push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));
        engine.scene = scene.clone();

        let predict_mol = scene_to_predict_molecule(&scene);
        let fp = predict_molecule_heavy_fingerprint(&predict_mol);
        // Place H(parent C1=idx 0) at x=0 and H(parent C2=idx 1) at x=7.0 A (> 5.5 A contradiction).
        let conf_far = Conformer3DEntry {
            energy_kcal: 0.0,
            rel_energy_kcal: 0.0,
            boltzmann_weight: 1.0,
            force_field: "synthetic".to_owned(),
            atoms: vec![
                Atom3DCoord { index: 0, atomic_num: 6, symbol: "C".into(), x: 0.0, y: 1.0, z: 0.0 },
                Atom3DCoord { index: 1, atomic_num: 6, symbol: "C".into(), x: 7.0, y: 1.0, z: 0.0 },
                Atom3DCoord { index: 2, atomic_num: 8, symbol: "O".into(), x: 8.5, y: 1.0, z: 0.0 },
                Atom3DCoord { index: 3, atomic_num: 1, symbol: "H".into(), x: 0.0, y: 0.0, z: 0.0 },
                Atom3DCoord { index: 4, atomic_num: 1, symbol: "H".into(), x: 7.0, y: 0.0, z: 0.0 },
            ],
            bonds: vec![
                chem_rdkit_bridge::conformer_etkdg::Bond3DEdge { begin_idx: 0, end_idx: 1, order: 1 },
                chem_rdkit_bridge::conformer_etkdg::Bond3DEdge { begin_idx: 1, end_idx: 2, order: 1 },
                chem_rdkit_bridge::conformer_etkdg::Bond3DEdge { begin_idx: 0, end_idx: 3, order: 1 },
                chem_rdkit_bridge::conformer_etkdg::Bond3DEdge { begin_idx: 1, end_idx: 4, order: 1 },
            ],
        };
        let ens_far = ConformerEnsemble {
            smiles: "CCO".to_owned(),
            method: "synthetic".to_owned(),
            temperature_k: 298.15,
            conformers: vec![conf_far],
        };
        let v05_noe = V05SessionState::new();
        v05_noe.inner.lock().unwrap().store_conformer_ensemble_mapped(
            "compound:cmpd_001".to_owned(),
            ens_far,
            Some(vec![1, 2, 3]),
            Some(fp),
        );

        let pred_report = nmr_dsp::predict::predict_nmr_1d(&predict_mol);
        let h1_shift = pred_report
            .proton_shifts
            .iter()
            .find(|s| s.atom_id == 1)
            .map(|s| s.shift_ppm)
            .unwrap_or(1.2);
        let h2_shift = pred_report
            .proton_shifts
            .iter()
            .find(|s| s.atom_id == 2)
            .map(|s| s.shift_ppm)
            .unwrap_or(3.6);

        let report = nmr_auto_assign_2d_impl(
            &engine,
            &v05_noe,
            &AutoAssign2DRequestDto {
                compound_id: None,
                proton_1d: Some(vec![
                    ProtonSignalObs1DDto {
                        id: "H1".into(),
                        ppm: h1_shift,
                        integral_h: Some(1.0),
                        multiplicity: None,
                    },
                    ProtonSignalObs1DDto {
                        id: "H2".into(),
                        ppm: h2_shift,
                        integral_h: Some(1.0),
                        multiplicity: None,
                    },
                ]),
                carbon_1d: Some(Vec::new()),
                cross_peaks_2d: Some(vec![CrossPeakObs2DDto {
                    id: "noe_far".into(),
                    kind: CrossPeakKindInputDto::Structured(Experiment2DKind::Noesy {
                        intensity_class: AssignNoeClass::Strong,
                    }),
                    f2_ppm: h1_shift,
                    f1_ppm: h2_shift,
                    intensity: 100.0,
                    is_negative: false,
                    is_ch2: None,
                    noe_intensity_class: Some("strong".to_owned()),
                }]),
                noe_distances_3d: None,
                hsqc_multiplicity_edited: Some(false),
                experiment_kind_override: None,
            },
        )
        .expect("joint 2D assign with 7.0 A NOE");
        assert!(
            !report.contradictions.is_empty(),
            "7.0 A NOE contact must trigger a hard contradiction instead of being dropped at 5.0 A"
        );
    }

    #[cfg(feature = "ai")]
    #[test]
    fn w4_red16_p1_6_ai_rank_regioisomers_case_wire_json_emits_proton_1d_and_carbon_1d() {
        let report = ai_rank_regioisomers_case_impl(&CaseRefereeRequest {
            candidates: vec![
                CaseCandidate {
                    id: "para".to_owned(),
                    label: "4-bromoanisole".to_owned(),
                    smiles: "COc1ccc(Br)cc1".to_owned(),
                    noe_distances_3d: Vec::new(),
                },
                CaseCandidate {
                    id: "ortho".to_owned(),
                    label: "2-bromoanisole".to_owned(),
                    smiles: "COc1ccccc1Br".to_owned(),
                    noe_distances_3d: Vec::new(),
                },
            ],
            observed_1h_ppm: vec![7.38, 6.78, 3.78],
            observed_13c_ppm: vec![158.8, 132.3, 115.8, 112.9, 55.5],
            observed_hsqc: Vec::new(),
            observed_hmbc: Vec::new(),
            observed_noesy: Vec::new(),
            observed_hrms_mh: Some(186.9753),
            hrms_tol_ppm: Some(5.0),
        })
        .expect("CASE referee wire report");
        let serialized = serde_json::to_string(&report).expect("serialize wire report");
        assert!(
            serialized.contains("\"proton_1d\"") && serialized.contains("\"carbon_1d\""),
            "CASE wire JSON must serialize proton_1d and carbon_1d: {serialized}"
        );
        assert!(
            !serialized.contains("\"proton1_d\"") && !serialized.contains("\"carbon1_d\""),
            "CASE wire JSON must never emit malformed proton1_d/carbon1_d"
        );
    }

    #[test]
    fn w4_red15_p1_10_attach_mzml_summary_to_engine() {
        let tmp = TempDir::new("w4_mzml_attach");
        let mzml_path = write_synthetic_mzml(tmp.path());
        let v05 = V05SessionState::new();
        let summary =
            ms_load_mzml_impl(mzml_path.to_str().unwrap(), &v05).expect("load synthetic mzml");

        let mut engine = EngineCore::new();
        attach_mzml_summary_to_engine(&mut engine, &summary);
        let listed = engine.list_compound_spectra(None).unwrap();
        assert!(
            listed.iter().any(|s| s.id == summary.id && s.dimension == "lcms" && s.active),
            "attached LC-MS run must appear active in list_compound_spectra"
        );
        let sel = engine
            .select_compound_spectrum(&summary.id)
            .expect("select attached LC-MS");
        assert_eq!(sel.dimension, "lcms");
    }

    #[test]
    fn w5_vfy09_p1_3_tlc_render_svg_writes_output_path_and_rejects_invalid_paths() {
        let tmp = TempDir::new("w5_tlc_output_path");
        let base_plate = TlcPlateInputDto {
            title: Some("Suzuki Coupling TLC".to_owned()),
            eluent: Some("25% EtOAc/Hexanes".to_owned()),
            stain: Some("uv254".to_owned()),
            width_pt: Some(150.0),
            height_pt: Some(190.0),
            show_rf_values: Some(true),
            lanes: vec![TlcLaneInputDto {
                id: Some("l1".to_owned()),
                label: "Rxn".to_owned(),
                spots: vec![TlcSpotInputDto {
                    rf: 0.42,
                    radius_pt: Some(4.0),
                    diameter: None,
                    shape: Some("round".to_owned()),
                    color_hex: Some("#2d2438".to_owned()),
                    label: Some("1a".to_owned()),
                    lane_index: None,
                }],
            }],
            spots: None,
            output_path: None,
        };

        // 1. Without output_path: in-memory only and `output_path` omitted on wire JSON.
        let mem_res = chem_render_tlc_svg_impl(&base_plate).expect("in-memory TLC SVG");
        assert!(mem_res.output_path.is_none());
        let mem_json = serde_json::to_string(&mem_res).expect("serialize response");
        assert!(
            !mem_json.contains("\"output_path\""),
            "output_path must be skipped when None: {mem_json}"
        );

        // 2. With valid `.svg` output_path: atomically written to disk and returned in response.
        let out_svg = tmp.path().join("plate.svg");
        let mut with_path = base_plate.clone();
        with_path.output_path = Some(out_svg.to_string_lossy().into_owned());
        let disk_res = chem_render_tlc_svg_impl(&with_path).expect("write TLC SVG to disk");
        assert_eq!(
            disk_res.output_path.as_deref(),
            Some(out_svg.to_string_lossy().as_ref())
        );
        let written = std::fs::read_to_string(&out_svg).expect("read written TLC SVG");
        assert_eq!(written, disk_res.svg);
        assert!(written.contains("<svg") && written.contains("0.42"));

        // 3. camelCase JSON alias `outputPath` deserializes into `output_path`.
        let parsed: TlcPlateInputDto = serde_json::from_str(
            r#"{"lanes":[{"label":"SM"}],"outputPath":"/tmp/tlc_alias.svg"}"#,
        )
        .expect("deserialize camelCase outputPath");
        assert_eq!(parsed.output_path.as_deref(), Some("/tmp/tlc_alias.svg"));

        // 4. Reject non-`.svg` extensions, curdir `"."`, trailing slashes, and `..` traversal.
        for bad in [
            tmp.path().join("plate.png").to_string_lossy().into_owned(),
            tmp.path().join("plate.exe").to_string_lossy().into_owned(),
            ".".to_owned(),
            "./".to_owned(),
            "sub/.".to_owned(),
            format!("{}/", tmp.path().display()),
            "../escape.svg".to_owned(),
        ] {
            let mut bad_req = base_plate.clone();
            bad_req.output_path = Some(bad.clone());
            assert!(
                chem_render_tlc_svg_impl(&bad_req).is_err(),
                "chem_render_tlc_svg_impl must reject invalid output_path `{bad}`"
            );
        }

        // 5. Reject symlink target on Unix without modifying the target file.
        #[cfg(unix)]
        {
            use std::os::unix::fs::symlink;
            let victim = tmp.path().join("victim.svg");
            std::fs::write(&victim, b"DO_NOT_OVERWRITE").unwrap();
            let link = tmp.path().join("link.svg");
            symlink(&victim, &link).unwrap();
            let mut sym_req = base_plate;
            sym_req.output_path = Some(link.to_string_lossy().into_owned());
            assert!(
                chem_render_tlc_svg_impl(&sym_req).is_err(),
                "chem_render_tlc_svg_impl must refuse symlink output_path"
            );
            assert_eq!(std::fs::read(&victim).unwrap(), b"DO_NOT_OVERWRITE");
        }
    }

    #[test]
    fn w5_vfy07_p2_spectrum_record_metadata_only_uses_public_source_path() {
        let tmp = TempDir::new("w5_metadata_public_source");
        let spec_path = tmp.path().join("sample_1h.jdx");
        let imported = ImportedSpectrum1D {
            vendor: DetectedVendorFormat::JcampDx,
            title: "Sample 1H".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".to_owned()),
            ppm_axis: (0..256).map(|k| 10.0 - (k as f64 / 255.0) * 10.0).collect(),
            intensities: (0..256)
                .map(|k| {
                    let ppm = 10.0 - (k as f64 / 255.0) * 10.0;
                    1000.0 / (1.0 + ((ppm - 7.26) / 0.05).powi(2))
                })
                .collect(),
            is_frequency_domain: true,
            raw_fid_re: None,
            raw_fid_im: None,
            sweep_width_hz: Some(5000.0),
            o1p_ppm: Some(5.0),
            pulprog: Some("zg30".to_owned()),
            te_kelvin: Some(298.15),
            source_label: "sample_1h.jdx".to_owned(),
        };

        let mut engine = EngineCore::new();
        engine
            .install_imported_spectrum_1d(&imported, &spec_path, None, true)
            .expect("install 1H");

        // Local file session (`from_archive == false`): preserves public source path.
        let local_sess = engine.bruker.as_ref().expect("active 1H session");
        assert!(!local_sess.from_archive);
        let local_rec = spectrum_record_metadata_only(local_sess, &[]);
        assert_eq!(local_rec.meta.raw_ref, local_sess.public_source_path());
        assert_eq!(
            local_rec.meta.raw_ref.as_deref(),
            Some(spec_path.to_string_lossy().as_ref())
        );

        // Archive-restored session (`from_archive == true`): `raw_ref` MUST be `None` so temp
        // extraction dirs and untrusted paths never leak into metadata-only records.
        let mut archive_sess = local_sess.clone();
        archive_sess.from_archive = true;
        archive_sess.path = PathBuf::from("/tmp/bondsmith-chemz-secret-temp/exp");
        let archive_rec = spectrum_record_metadata_only(&archive_sess, &[]);
        assert!(
            archive_rec.meta.raw_ref.is_none(),
            "archive session metadata record must have raw_ref: None, got {:?}",
            archive_rec.meta.raw_ref
        );
    }

    #[test]
    fn fix4_spectra_batch_qnmr_pda_chiral_si_pdf_and_multi_nmredata() {
        // 1. qNMR relaxation delay audit via `compute_qnmr_purity_with_input`
        let qres = nmr_compute_qnmr_impl(&QnmrRequestDto {
            mode: nmr_dsp::qnmr::QnmrMode::InternalStandard {
                std_name: "1,3,5-Trimethoxybenzene".to_owned(),
                std_mass_mg: 10.0,
                std_mw: 168.192,
                std_purity_pct: 99.5,
                std_protons: 3.0,
                std_integral: 3.0,
            },
            analyte: nmr_dsp::qnmr::QnmrAnalyteInput {
                analyte_name: "Test".to_owned(),
                analyte_mass_mg: 10.708,
                analyte_mw: 180.159,
                signals: vec![nmr_dsp::qnmr::QnmrSignal {
                    label: "CH3".to_owned(),
                    ppm: 2.35,
                    num_protons: 3.0,
                    integral: 2.97,
                }],
            },
            d1_s: Some(1.0),
            aq_s: Some(2.0),
            estimated_t1_s: Some(5.0),
            flip_angle_deg: Some(90.0),
        })
        .expect("qNMR with short D1");
        assert!(
            qres.warnings.iter().any(|w| matches!(
                w,
                nmr_dsp::qnmr::QnmrWarning::InsufficientRelaxationDelay { .. }
            )),
            "short D1+AQ (3s < 5*5s) must trigger relaxation saturation audit: {:?}",
            qres.warnings
        );

        // 2. Non-chiral UV-DAD trace with 2 peaks must NOT auto-run chiral %ee.
        let mut rt = Vec::new();
        let mut y = Vec::new();
        for i in 0..=200 {
            let t = i as f64 * 0.05;
            let v = 100.0 * (-((t - 3.0) / 0.15).powi(2)).exp()
                + 80.0 * (-((t - 6.0) / 0.15).powi(2)).exp();
            rt.push(t);
            y.push(v);
        }
        let uv_trace = spectra_io::mzml::ChromatogramTrace::from_points(
            "UV254".to_owned(),
            spectra_io::mzml::ChromatogramKind::UvAbsorbance,
            rt,
            y,
            None,
        )
        .with_wavelength_nm(Some(254.0));
        let (uv_traces, chiral_ee) = build_uv_and_chiral_from_chromatograms(&[uv_trace]);
        assert_eq!(uv_traces.len(), 1);
        assert!(
            chiral_ee.is_none(),
            "build_uv_and_chiral_from_chromatograms must leave chiral_ee None on non-chiral UV-DAD"
        );

        // 3. Cached PDA matrix survives file removal (WASM `InputFile::drop` scenario).
        let tmp_pda = TempDir::new("fix4_pda_cache");
        let pda_mzml_path = tmp_pda.path().join("ephemeral_pda.mzML");
        let wavelengths = [220.0_f64, 240.0, 254.0, 270.0, 290.0];
        let shape = [0.40_f64, 0.80, 1.00, 0.70, 0.25];
        let enc_f64 = |vals: &[f64]| -> String {
            let mut raw = Vec::with_capacity(vals.len() * 8);
            for &v in vals {
                raw.extend_from_slice(&v.to_le_bytes());
            }
            encode_base64(&raw)
        };
        let wl_b64 = enc_f64(&wavelengths);
        let mut pda_specs = String::new();
        for idx in 0..9usize {
            let rt_v = 4.0 + idx as f64 * 0.25;
            let env = (-(rt_v - 5.0).powi(2) / (2.0 * 0.45_f64.powi(2))).exp();
            let abs: Vec<f64> = shape.iter().map(|&s| s * 0.65 * env).collect();
            let abs_b64 = enc_f64(&abs);
            pda_specs.push_str(&format!(
                r#"<spectrum index="{idx}" id="pda={idx}" defaultArrayLength="5">
                  <cvParam accession="MS:1000806" name="absorption spectrum"/>
                  <scanList count="1"><scan>
                    <cvParam accession="MS:1000016" name="scan start time" value="{rt_v}" unitAccession="UO:0000031" unitName="minute"/>
                  </scan></scanList>
                  <binaryDataArrayList count="2">
                    <binaryDataArray>
                      <cvParam accession="MS:1000523" name="64-bit float"/>
                      <cvParam accession="MS:1000576" name="no compression"/>
                      <cvParam accession="MS:1000617" name="wavelength array"/>
                      <binary>{wl_b64}</binary>
                    </binaryDataArray>
                    <binaryDataArray>
                      <cvParam accession="MS:1000523" name="64-bit float"/>
                      <cvParam accession="MS:1000576" name="no compression"/>
                      <cvParam accession="MS:1000618" name="highest observed wavelength"/>
                      <binary>{abs_b64}</binary>
                    </binaryDataArray>
                  </binaryDataArrayList>
                </spectrum>"#
            ));
        }
        fs::write(
            &pda_mzml_path,
            format!(r#"<mzML><run id="pda_ephemeral"><spectrumList count="9">{pda_specs}</spectrumList></run></mzML>"#),
        )
        .unwrap();
        let v05 = V05SessionState::new();
        let pda_summary =
            ms_load_mzml_impl(&pda_mzml_path.to_string_lossy(), &v05).expect("load pda mzML");
        assert!(pda_summary.pda_available);
        // Simulate WASM `InputFile::drop` removing the temp file before PDA homogeneity analysis!
        fs::remove_file(&pda_mzml_path).unwrap();
        let pda_report = crate::v13_ops::ms_analyze_pda_homogeneity_impl(
            &crate::v13_ops::PdaHomogeneityRequest {
                mzml_path: None,
                mzml_bytes_b64: None,
                start_min: 4.2,
                end_min: 5.8,
                noise_floor_au: Some(0.01),
            },
            Some(&v05),
        )
        .expect("PDA homogeneity must use cached pda_matrix after temp file drop");
        assert!(pda_report.is_homogeneous);

        // 4. Batch NMR: dry_run does NOT mutate engine, experiment_ids & compound_assignments
        //    (`__create_new__`), lock solvent exclusion, Bruker2D experiment_type, Varian 2D.
        assert!(is_lock_solvent_residual("CDCl3", "CHCl3"));
        assert!(is_lock_solvent_residual("DMSO-d6", "DMSO"));
        assert!(is_lock_solvent_residual("D2O", "H2O"));
        assert!(!is_lock_solvent_residual("CDCl3", "EtOAc"));
        assert_eq!(
            infer_batch_experiment_kind("1H-13C", Some("generic_seq"), Some(Experiment2DType::HSQC)),
            "HSQC"
        );
        assert_eq!(
            infer_batch_experiment_kind("1H-13C", Some("generic_seq"), Some(Experiment2DType::HMBC)),
            "HMBC"
        );

        let tmp_var = TempDir::new("fix4_varian_2d");
        fs::write(tmp_var.path().join("fid"), b"dummy").unwrap();
        fs::write(
            tmp_var.path().join("procpar"),
            "sfrq 1 1 1e+09 0 0 2 1 10 1 64\n1 500.0\n0\n\
             sw 1 1 1e+09 0 0 2 1 10 1 64\n1 5000.0\n0\n\
             ni 1 1 1e+09 0 0 2 1 10 1 64\n1 64\n0\n",
        )
        .unwrap();
        assert!(is_varian_2d_dir(tmp_var.path()));

        let tmp_batch = TempDir::new("fix4_batch_opts");
        let make_jdx = |title: &str, peak_ppm: f64| {
            format!(
                "##TITLE= {title}\n\
                 ##JCAMP-DX= 5.00\n\
                 ##DATA TYPE= NMR SPECTRUM\n\
                 ##.OBSERVE NUCLEUS= ^1H\n\
                 ##.OBSERVE FREQUENCY= 500.0\n\
                 ##.SOLVENT NAME= CDCl3\n\
                 ##XUNITS= PPM\n\
                 ##YUNITS= ARBITRARY UNITS\n\
                 ##FIRSTX= 10.0\n\
                 ##LASTX= 0.0\n\
                 ##NPOINTS= 5\n\
                 ##XYPOINTS= (XY..XY)\n\
                 10.0, 1.0\n\
                 7.26, 80.0\n\
                 {peak_ppm:.2}, 60.0\n\
                 2.00, 10.0\n\
                 0.0, 1.0\n\
                 ##END=\n"
            )
        };
        let s1 = tmp_batch.path().join("SampleX");
        fs::create_dir_all(&s1).unwrap();
        fs::write(s1.join("exp1.jdx"), make_jdx("Exp1", 4.12)).unwrap();
        fs::write(s1.join("exp2.jdx"), make_jdx("Exp2", 3.45)).unwrap();

        let mut eng = EngineCore::new();
        let initial_slots = eng.slots.len();
        let dry = nmr_batch_process_folder_into_engine_impl(
            &BatchNmrRequestDto {
                root_folder: tmp_batch.path().to_string_lossy().into_owned(),
                dry_run: true,
                screen_fulmer_impurities: Some(true),
                default_solvent: Some("CDCl3".to_owned()),
                ..BatchNmrRequestDto::default()
            },
            &mut eng,
        )
        .expect("dry_run scan");
        assert_eq!(dry.samples.len(), 1);
        assert_eq!(dry.samples[0].status, "ready");
        assert!(
            !dry.samples[0].impurities.iter().any(|h| h.name == "CHCl3"),
            "lock solvent CHCl3 must be excluded from CDCl3 batch Fulmer pills"
        );
        assert_eq!(eng.slots.len(), initial_slots);
        assert!(eng.list_compound_spectra(None).unwrap().is_empty());

        // Live import selecting ONLY the first experiment and assigning `"__create_new__"`!
        let only_exp_id = dry.samples[0].experiments[0].id.clone();
        let mut assignments = BTreeMap::new();
        assignments.insert(dry.samples[0].id.clone(), "__create_new__".to_owned());
        let imported = nmr_batch_process_folder_into_engine_impl(
            &BatchNmrRequestDto {
                root_folder: tmp_batch.path().to_string_lossy().into_owned(),
                dry_run: false,
                experiment_ids: Some(vec![only_exp_id.clone()]),
                compound_assignments: Some(assignments),
                ..BatchNmrRequestDto::default()
            },
            &mut eng,
        )
        .expect("live import with __create_new__ + experiment_ids");
        assert_eq!(eng.slots.len(), initial_slots + 1);
        assert_eq!(imported.samples[0].experiments.len(), 1);
        assert_eq!(imported.samples[0].experiments[0].id, only_exp_id);
        let new_cid = imported.samples[0]
            .matched_compound_id
            .as_deref()
            .expect("newly created compound id");
        assert_ne!(new_cid, "__create_new__");
        assert_eq!(eng.list_compound_spectra(Some(new_cid)).unwrap().len(), 1);

        // 5. Multi-compound NMReData `compound_ids` + SI PDF `doi_url` + multi-compound companion SDF.
        let mut multi_eng = EngineCore::new();
        let id1 = multi_eng.active_compound_id().to_owned();
        multi_eng.load_smiles("c1ccccc1").unwrap();
        multi_eng.new_compound();
        let id2 = multi_eng.active_compound_id().to_owned();
        multi_eng.load_smiles("CCO").unwrap();
        let nmre_two = chem_export_nmredata_impl(
            &multi_eng,
            &v05,
            &NmreDataExportRequestDto {
                compound_ids: Some(vec![id1.clone(), id2.clone()]),
                ..NmreDataExportRequestDto::default()
            },
        )
        .expect("multi-compound NMReData via compound_ids");
        assert_eq!(nmre_two.sdf_text.matches("$$$$").count(), 2);

        let snap = StudyExportSnapshot::capture(&multi_eng);
        let tmp_si = TempDir::new("fix4_si_doi");
        let pdf_out = tmp_si.path().join("si_doi.pdf");
        let bad_doi = chem_compile_si_pdf_impl(
            &CompileSiPdfRequestDto {
                manuscript_title: "DOI Validation".to_owned(),
                doi_url: Some("https://evil.example.com/exfil?q=1".to_owned()),
                ..CompileSiPdfRequestDto::default()
            },
            Some(&snap),
            None,
        );
        assert!(bad_doi.is_err(), "non-DOI URL must be rejected");
        let good_si = chem_compile_si_pdf_impl(
            &CompileSiPdfRequestDto {
                manuscript_title: "DOI & Multi-NMReData SI".to_owned(),
                doi_url: Some("https://doi.org/10.1021/jacs.5b00001".to_owned()),
                include_nmredata_sdf: Some(true),
                include_zoom_insets: Some(true),
                output_path: Some(pdf_out.to_string_lossy().into_owned()),
                ..CompileSiPdfRequestDto::default()
            },
            Some(&snap),
            None,
        )
        .expect("SI PDF with valid DOI and multi-compound NMReData");
        assert!(good_si.ok);
        let sdf_artifact = good_si
            .bundled_artifacts
            .iter()
            .find(|p| p.ends_with(".nmredata.sdf"))
            .expect("companion .nmredata.sdf must be written");
        let sdf_contents = fs::read_to_string(sdf_artifact).unwrap();
        assert_eq!(
            sdf_contents.matches("$$$$").count(),
            2,
            "companion NMReData SDF must export ALL selected study compounds"
        );
    }

    #[test]
    fn issue19_and_21_bruker_2d_zip_import_skip_auto_pick_and_clear_peaks() {
        use std::io::Write as _;

        let tmp = TempDir::new("issue19_2d_zip");
        let td_f2 = 64usize;
        let td_f1 = 16usize;
        let sw_f2 = 5000.0_f64;
        let sf_f2 = 500.0_f64;
        let sw_f1 = 20000.0_f64;
        let sf_f1 = 125.0_f64;

        let acqus = format!(
            "##TITLE= Bruker 2D ZIP Test\n\
             ##$TD= {td_f2}\n\
             ##$DTYPA= 2\n\
             ##$BYTORDA= 0\n\
             ##$NC= 0\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {sw_f2}\n\
             ##$SFO1= {sf_f2}\n\
             ##$BF1= {sf_f2}\n\
             ##$O1= {:.6}\n\
             ##$DIGMOD= 0\n\
             ##$DSPFVS= 0\n\
             ##$DECIM= 0\n\
             ##$AQ_mod= 3\n\
             ##$NUC1= <1H>\n\
             ##$SOLVENT= <CDCl3>\n\
             ##$PULPROG= <hsqcetgpsisp2.2>\n\
             ##$FCOR= 0.5\n\
             ##END=\n",
            sw_f2 / sf_f2,
            5.0 * sf_f2
        );
        let acqu2s = format!(
            "##TITLE= Bruker 2D F1\n\
             ##$TD= {td_f1}\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {sw_f1}\n\
             ##$SFO1= {sf_f1}\n\
             ##$BF1= {sf_f1}\n\
             ##$O1= {:.6}\n\
             ##$FnMODE= 6\n\
             ##$NUC1= <13C>\n\
             ##$FCOR= 0.5\n\
             ##END=\n",
            sw_f1 / sf_f1,
            80.0 * sf_f1
        );

        let mut ser_bytes = Vec::with_capacity(td_f1 * 1024);
        let f2_hz = (7.0 - 5.0) * sf_f2;
        let f1_hz = (120.0 - 80.0) * sf_f1;
        for row in 0..td_f1 {
            let inc = row / 2;
            let is_sin = row % 2 == 1;
            let t1 = inc as f64 / sw_f1;
            let env1 = (-std::f64::consts::PI * 20.0 * t1).exp();
            let mod1 = if is_sin {
                (2.0 * std::f64::consts::PI * f1_hz * t1).sin()
            } else {
                (2.0 * std::f64::consts::PI * f1_hz * t1).cos()
            };
            let mut row_buf = Vec::with_capacity(1024);
            for k in 0..(td_f2 / 2) {
                let t2 = k as f64 / sw_f2;
                let amp = 1000.0 * env1 * mod1 * (-std::f64::consts::PI * 10.0 * t2).exp();
                let phase = 2.0 * std::f64::consts::PI * f2_hz * t2;
                let re = amp * phase.cos();
                let im = amp * phase.sin();
                row_buf.extend_from_slice(&re.to_le_bytes());
                row_buf.extend_from_slice(&im.to_le_bytes());
            }
            row_buf.resize(1024, 0u8);
            ser_bytes.extend_from_slice(&row_buf);
        }

        // Write a .zip archive wrapping `sample_hsqc/10/{acqus,acqu2s,ser}`.
        let zip_path = tmp.path().join("bruker_hsqc_2d.ZIP");
        {
            let file = fs::File::create(&zip_path).expect("create zip");
            let mut zip = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default()
                .compression_method(zip::CompressionMethod::Deflated);
            zip.start_file("sample_hsqc/10/acqus", opts).unwrap();
            zip.write_all(acqus.as_bytes()).unwrap();
            zip.start_file("sample_hsqc/10/acqu2s", opts).unwrap();
            zip.write_all(acqu2s.as_bytes()).unwrap();
            zip.start_file("sample_hsqc/10/ser", opts).unwrap();
            zip.write_all(&ser_bytes).unwrap();
            zip.finish().unwrap();
        }

        let v05 = V05SessionState::new();
        let loaded = nmr_load_2d_spectrum_impl(zip_path.to_str().unwrap(), &v05)
            .expect("load Bruker 2D from .zip archive");
        assert_eq!(loaded.vendor, "bruker_2d");
        assert!(loaded.has_raw_fid);
        assert_eq!(loaded.experiment, "HSQC");
        assert_eq!(loaded.pulprog, "hsqcetgpsisp2.2");
        assert_eq!(loaded.f2_nucleus, "1H");
        assert_eq!(loaded.f1_nucleus, "13C");
        assert_eq!(loaded.recipe.fcor_f1, Some(0.5));
        assert!(
            !loaded.cross_peaks.is_empty(),
            "default load should auto-pick cross peaks"
        );

        // Issue #21: clear cross-peaks on active 2D session.
        let cleared = nmr_clear_2d_peaks_impl(&v05).expect("clear 2D peaks");
        assert!(
            cleared.cross_peaks.is_empty(),
            "nmr_clear_2d_peaks_impl must empty cross_peaks"
        );

        // Issue #21: loading with skip_auto_pick = true leaves peaks empty on initial load.
        let loaded_no_pick =
            nmr_load_2d_spectrum_with_options_impl(zip_path.to_str().unwrap(), true, &v05)
                .expect("load Bruker 2D zip with skip_auto_pick=true");
        assert!(
            loaded_no_pick.cross_peaks.is_empty(),
            "skip_auto_pick=true must leave cross_peaks empty"
        );
    }
}

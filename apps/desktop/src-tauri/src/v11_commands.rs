//! Tauri v2 IPC command handlers for BondSmith v1.1 engines:
//! - Local DFT-GIAO NMR bridge (`nmr_dsp::dft_giao`)
//! - 3D-conformer geometry-aware forward NMR predictor (`nmr_dsp::forward_nmr_3d`)
//! - LC-HRMS/MS covalent adductomics builder & `.mzML` screener (`spectra_io::adductome`)
//! - 25-gate deterministic chemistry/spectroscopy CASE verifier (`bondsmith_ai::rdkit_gates`)
//!
//! All 8 commands accept a single `req: <RequestDto>` JSON payload parameter (plus managed
//! `DesktopState` / `V05SessionState` where needed), match the TypeScript modal wire contracts
//! 1:1, enforce strict DoS/SSRF/path-safety guards, never hold two mutexes simultaneously, and
//! contain zero `unsafe`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::net::{SocketAddr, ToSocketAddrs};
use std::path::{Component, Path};
use std::sync::Arc;
use std::time::{Duration, Instant};

use bondsmith_ai::rdkit_gates::{
    CaseObservedEvidence, CaseVerificationRequest, MAX_COHORT_CANDIDATES, MAX_REPAIR_ROUNDS,
    predict_nmr_3d_from_smiles, run_case_verification_request,
};
use chem_rdkit_bridge::conformer_etkdg::{
    Atom3DCoord, ConformerEnsemble, METHOD_PURE_RUST_FALLBACK, generate_conformer_ensemble,
};
use nmr_dsp::dft_giao::{
    BoltzmannNmrOptions, ConformerPopulation, DP4_CANDIDATE_RANGE, DftDeckRequest,
    DftFunctionalPreset, Dp4Computed, Dp4Options, EnergySource, GAS_CONSTANT_KCAL_MOL_K,
    HARTREE_TO_KCAL_MOL, MAX_QM_CONFORMERS, MAX_QM_OUTPUT_BYTES, ParsedQmConformer, QmAtom,
    QmConformerGeometry, QmEngine, TEMPERATURE_RANGE_K, compute_boltzmann_dft_nmr,
    generate_dft_input_deck, generate_ensemble_dft_decks, parse_gaussian_nmr_output,
    parse_orca_nmr_output, parse_xtb_ensemble_xyz, score_dp4_plus, simulate_dft_spectrum_1d,
};
use nmr_dsp::forward_nmr_3d::{
    Atom3DNode, Bond3DEdge, Conformer3DFrame, DEFAULT_TEMPERATURE_K as FORWARD_3D_DEFAULT_TEMP_K,
    External3dNmrResponse, External3dNmrSidecarConfig, ForwardNmr3DConfig, ForwardNmr3DInput,
    MAX_FORWARD_3D_ATOMS, MAX_FORWARD_3D_BONDS, MAX_SIDECAR_PAYLOAD_BYTES, MAX_SIDECAR_TIMEOUT_MS,
    Nucleus3D, SidecarEndpoint, build_sidecar_request, parse_sidecar_response,
    predict_nmr_3d_conformer_ensemble, validate_sidecar_url,
};
use nmr_dsp::heteronuclei::normalize_nucleus;
use nmr_dsp::{Solvent, parse_solvent};
use spectra_io::adductome::{
    AdductBuildRequest as CoreAdductBuildRequest, AdductMechanism, AdductScreenConfig,
    ChargeStateEnvelope, CovalentAdductSpec, CustomElectrophile, CustomNucleophile,
    DiagnosticMs2Rule, DiagnosticRuleKind, Element, ElectrophileCategory, ElectrophileInput,
    EsiChargeState, MAX_ISOTOPE_OFFSET, MAX_SCREEN_CANDIDATES, NucleophileClass, NucleophileInput,
    build_adduct_panel, build_covalent_adduct, lookup_electrophile, lookup_nucleophile,
    parse_formula, screen_mzml_for_adducts, simulate_isotope_envelope,
};
use spectra_io::mzml::{MAX_MZML_BYTES, MzmlRun, Polarity};
use tauri::State;

use crate::backend::{CompoundSpectrumKind, EngineCore};
use crate::commands::DesktopState;
use crate::draw_ops;
use crate::v04_dto::{
    clean_live_smiles, is_macos_system_dir_symlink, symlink_safe_atomic_write,
};
use crate::v05_commands::{CachedConformerEnsemble, LoadedMzmlSession, V05SessionState};
use crate::v05_dto::{
    MAX_ETKDG_CONFS, validate_existing_input_path, validate_output_file_path,
};
use crate::v11_dto::{
    ALLOWED_DFT_DECK_EXTENSIONS, AdductBuildRequestDto, AdductBuildResultDto,
    AdductDiagnosticFragmentDto, AdductEsiIonDto, AdductIsotopePeakDto, AdductMechanismIdDto,
    AdductPanelTargetDto, AdductPolarityDto, AdductScreenHitDto, AdductScreenRequestDto,
    AdductScreenResultDto, CaseVerificationLoopReportDto, CaseVerificationRequestDto,
    DftGiaoBoltzmannResultDto, DftGiaoDeckRequestDto, DftGiaoDeckResponseDto,
    DftGiaoDp4PlusRequestDto, DftGiaoDp4PlusResultDto, DftGiaoParseRequestDto,
    DftGiaoSaveDeckRequestDto, DftGiaoSaveReceiptDto, EsiChargeStateIdDto, ForwardNmr3DRequestDto,
    ForwardNmr3DResponseDto, MAX_CASE_OBSERVED_PEAKS, MAX_DFT_BATCH_BYTES,
    MAX_FORWARD_3D_IPC_CONFORMERS, MatchedMs2DiagnosticDto,
};

const MAX_SMILES_BYTES: usize = 8_192;
const DEFAULT_ETKDG_SEED: u32 = 2026_0401;
const DEFAULT_SIDECAR_TIMEOUT_MS: u64 = 15_000;

// =============================================================================
// Tauri Command Handlers (8 commands)
// =============================================================================

/// 1. Generates ORCA, Gaussian, or xTB/CREST DFT-GIAO input decks from explicit conformers,
/// the active compound's cached ETKDGv3 conformer ensemble, or an on-the-fly 3D ensemble.
#[tauri::command]
pub async fn nmr_generate_dft_deck(
    req: DftGiaoDeckRequestDto,
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
) -> Result<DftGiaoDeckResponseDto, String> {
    let target = if req.conformers.as_ref().is_none_or(Vec::is_empty) {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        Some(snapshot_deck_target_from_engine(
            &mut engine,
            req.smiles.as_deref(),
        ))
    } else {
        None
    };

    let cached_opt = if req.conformers.as_ref().is_none_or(Vec::is_empty) {
        lookup_cached_conformer_for_deck(&req, target.as_ref(), &v05)?
    } else {
        None
    };

    let (response, newly_generated) = tauri::async_runtime::spawn_blocking(move || {
        nmr_generate_dft_deck_compute(&req, target.as_ref(), cached_opt)
    })
    .await
    .map_err(|e| format!("DFT deck generation task failed: {e}"))??;

    if let Some((cache_key, ensemble)) = newly_generated
        && let Ok(mut guard) = v05.inner.lock()
    {
        guard.store_conformer_ensemble(cache_key, ensemble);
    }

    Ok(response)
}

/// 2. Atomically writes a generated DFT input deck to disk with strict extension allowlisting
/// (`.inp`, `.gjf`, `.com`, `.xyz`, `.txt`), cross-platform ADS/reserved-device-name rejection,
/// control-character/traversal rejection, 32 MiB cap, and symlink-safe atomic write.
#[tauri::command]
pub async fn nmr_save_dft_deck_file(
    req: DftGiaoSaveDeckRequestDto,
) -> Result<DftGiaoSaveReceiptDto, String> {
    tauri::async_runtime::spawn_blocking(move || nmr_save_dft_deck_file_impl(&req))
        .await
        .map_err(|e| format!("DFT deck save task failed: {e}"))?
}

/// 3. Parses ORCA, Gaussian, or xTB/CREST conformer outputs with strict DoS caps, performs
/// Boltzmann averaging and CHESHIRE linear scaling, and optionally simulates a 1D overlay trace.
#[tauri::command]
pub async fn nmr_parse_dft_boltzmann(
    req: DftGiaoParseRequestDto,
) -> Result<DftGiaoBoltzmannResultDto, String> {
    tauri::async_runtime::spawn_blocking(move || nmr_parse_dft_boltzmann_impl(&req))
        .await
        .map_err(|e| format!("DFT Boltzmann parse task failed: {e}"))?
}

/// 4. Scores 2..=64 candidate structures with DP4+ (Grimblat, Zanardi, Sarotti 2015), preserving
/// `null` for absent 1H or 13C channels.
#[tauri::command]
pub async fn nmr_score_dp4_plus(
    req: DftGiaoDp4PlusRequestDto,
) -> Result<DftGiaoDp4PlusResultDto, String> {
    tauri::async_runtime::spawn_blocking(move || nmr_score_dp4_plus_impl(&req))
        .await
        .map_err(|e| format!("DP4+ scoring task failed: {e}"))?
}

/// 5. Generates a 3D conformer ensemble (or consumes explicit 3D conformers) and runs
/// geometry-aware 3D forward NMR shift and Karplus 3J coupling prediction off the Tokio async
/// worker pool, with strict loopback-only async HTTP validation for optional sidecars.
#[tauri::command]
pub async fn nmr_predict_3d_forward(
    req: ForwardNmr3DRequestDto,
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
) -> Result<ForwardNmr3DResponseDto, String> {
    let active_target = if !has_explicit_3d_geometry(&req)
        && req.smiles.as_deref().and_then(clean_live_smiles).is_none()
    {
        let mut engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        Some(snapshot_active_smiles_from_engine(&mut engine)?)
    } else {
        None
    };
    nmr_predict_3d_forward_impl(&req, active_target.as_ref(), &v05).await
}

/// 6. Builds an exact covalent adduct specification (formula, delta mass, multi-charge ESI
/// ladder, high-resolution isotope envelope, and diagnostic MS/MS fragments).
#[tauri::command]
pub fn ms_build_covalent_adduct(
    req: AdductBuildRequestDto,
) -> Result<AdductBuildResultDto, String> {
    ms_build_covalent_adduct_impl(&req)
}

/// 7. Batch-screens the active (or specified) `.mzML` LC-HRMS/MS run against up to 256 covalent
/// adduct candidates with MS1 exact mass, isotope cosine, and MS2 diagnostic fragment matching.
#[tauri::command]
pub async fn ms_screen_mzml_adducts(
    req: AdductScreenRequestDto,
    v05: State<'_, V05SessionState>,
) -> Result<AdductScreenResultDto, String> {
    let active_mzml = {
        let guard = v05
            .inner
            .lock()
            .map_err(|_| "v05 session lock poisoned".to_owned())?;
        guard.active_mzml.clone()
    };
    tauri::async_runtime::spawn_blocking(move || {
        ms_screen_mzml_adducts_with_active(&req, active_mzml.as_ref())
    })
    .await
    .map_err(|e| format!("mzML adduct screening task failed: {e}"))?
}

/// 8. Runs the 25-gate deterministic chemistry and spectroscopy verification loop with optional
/// 3D forward NMR scoring, enriching omitted observed evidence from active 1D/2D NMR sessions.
#[tauri::command]
pub async fn ai_verify_structure_25_gates(
    req: CaseVerificationRequestDto,
    state: State<'_, DesktopState>,
    v05: State<'_, V05SessionState>,
) -> Result<CaseVerificationLoopReportDto, String> {
    // Snapshot DesktopState first and drop the lock BEFORE locking V05SessionState.
    let active_1d = {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        snapshot_active_1d_case_evidence(&engine)
    };
    let active_2d = {
        let guard = v05
            .inner
            .lock()
            .map_err(|_| "v05 session lock poisoned".to_owned())?;
        snapshot_active_2d_case_evidence(&guard)
    };
    tauri::async_runtime::spawn_blocking(move || {
        ai_verify_structure_25_gates_impl(&req, Some(&active_1d), Some(&active_2d))
    })
    .await
    .map_err(|e| format!("25-gate verification task failed: {e}"))?
}

// =============================================================================
// Snapshots & Pure-Rust Backing Implementations
// =============================================================================

/// Lock-free snapshot of active compound context for DFT deck generation.
#[derive(Debug, Clone)]
pub struct ActiveDeckTargetSnapshot {
    pub compound_id: String,
    pub compound_label: String,
    pub resolved_smiles: Option<String>,
    pub explicit_smiles: bool,
    pub canvas_non_empty: bool,
}

/// Lock-free snapshot of active compound SMILES for 3D forward NMR prediction.
#[derive(Debug, Clone)]
pub struct ActiveSmilesSnapshot {
    pub compound_id: String,
    pub smiles: String,
}

/// Lock-free snapshot of active 1D NMR evidence from `EngineCore`.
#[derive(Debug, Clone, Default)]
pub struct Active1DCaseEvidenceSnapshot {
    pub observed_1h_ppm: Vec<f64>,
    pub observed_13c_ppm: Vec<f64>,
    pub solvent: Option<String>,
}

/// Lock-free snapshot of active 2D NMR evidence from `V05SessionState`.
#[derive(Debug, Clone, Default)]
pub struct Active2DCaseEvidenceSnapshot {
    pub observed_hsqc: Vec<(f64, f64, bool)>,
    pub observed_hmbc: Vec<(f64, f64)>,
    pub observed_noesy: Vec<(f64, f64, String)>,
    pub solvent: Option<String>,
}

fn snapshot_deck_target_from_engine(
    engine: &mut EngineCore,
    req_smiles: Option<&str>,
) -> ActiveDeckTargetSnapshot {
    let compound_id = engine.active_compound_id().to_owned();
    let compound_label = engine.properties.label.trim().to_owned();
    let canvas_non_empty = !engine.scene.atoms.is_empty();

    if let Some(explicit) = req_smiles.and_then(clean_live_smiles) {
        return ActiveDeckTargetSnapshot {
            compound_id,
            compound_label,
            resolved_smiles: Some(explicit.to_owned()),
            explicit_smiles: true,
            canvas_non_empty,
        };
    }

    if !canvas_non_empty {
        return ActiveDeckTargetSnapshot {
            compound_id,
            compound_label,
            resolved_smiles: None,
            explicit_smiles: false,
            canvas_non_empty: false,
        };
    }

    if clean_live_smiles(&engine.properties.smiles).is_none() {
        engine.refresh_properties(true);
    }
    let resolved_smiles = clean_live_smiles(&engine.properties.smiles)
        .map(str::to_owned)
        .or_else(|| {
            let flat = draw_ops::flatten_superatoms(&engine.scene);
            chem_model::naming::scene_to_smiles(&flat)
        });

    ActiveDeckTargetSnapshot {
        compound_id,
        compound_label,
        resolved_smiles,
        explicit_smiles: false,
        canvas_non_empty: true,
    }
}

fn snapshot_active_smiles_from_engine(
    engine: &mut EngineCore,
) -> Result<ActiveSmilesSnapshot, String> {
    if engine.scene.atoms.is_empty() {
        return Err("canvas is empty and no SMILES was provided".to_owned());
    }
    if clean_live_smiles(&engine.properties.smiles).is_none() {
        engine.refresh_properties(true);
    }
    let smiles = clean_live_smiles(&engine.properties.smiles)
        .map(str::to_owned)
        .or_else(|| {
            let flat = draw_ops::flatten_superatoms(&engine.scene);
            chem_model::naming::scene_to_smiles(&flat)
        })
        .ok_or_else(|| {
            "could not derive SMILES from the active canvas; provide `smiles` explicitly".to_owned()
        })?;
    Ok(ActiveSmilesSnapshot {
        compound_id: engine.active_compound_id().to_owned(),
        smiles,
    })
}

fn clean_solvent_label(raw: &str) -> Option<String> {
    let trimmed = raw.trim().trim_matches(['<', '>']).trim();
    if trimmed.is_empty() {
        None
    } else {
        Some(trimmed.to_owned())
    }
}

fn snapshot_active_1d_case_evidence(engine: &EngineCore) -> Active1DCaseEvidenceSnapshot {
    let mut out = Active1DCaseEvidenceSnapshot::default();

    if let Some(ref b) = engine.bruker {
        let nuc = normalize_nucleus(&b.exp.acqus.nuc1);
        if out.solvent.is_none() {
            out.solvent = clean_solvent_label(&b.exp.acqus.solvent);
        }
        if nuc == "1H" && !engine.multiplets.is_empty() {
            out.observed_1h_ppm = engine
                .multiplets
                .iter()
                .map(|m| m.ppm_center)
                .filter(|v| v.is_finite())
                .take(MAX_CASE_OBSERVED_PEAKS)
                .collect();
        } else if nuc == "13C" && !engine.multiplets.is_empty() {
            out.observed_13c_ppm = engine
                .multiplets
                .iter()
                .map(|m| m.ppm_center)
                .filter(|v| v.is_finite())
                .take(MAX_CASE_OBSERVED_PEAKS)
                .collect();
        }
    }

    for spec in &engine.extra_spectra {
        if spec.kind != CompoundSpectrumKind::Nmr1D || spec.multiplets.is_empty() {
            continue;
        }
        let nuc = normalize_nucleus(&spec.nucleus);
        if out.solvent.is_none()
            && let Some(ref s) = spec.solvent
        {
            out.solvent = clean_solvent_label(s);
        }
        if nuc == "1H" && out.observed_1h_ppm.is_empty() {
            out.observed_1h_ppm = spec
                .multiplets
                .iter()
                .map(|m| m.ppm_center)
                .filter(|v| v.is_finite())
                .take(MAX_CASE_OBSERVED_PEAKS)
                .collect();
        } else if nuc == "13C" && out.observed_13c_ppm.is_empty() {
            out.observed_13c_ppm = spec
                .multiplets
                .iter()
                .map(|m| m.ppm_center)
                .filter(|v| v.is_finite())
                .take(MAX_CASE_OBSERVED_PEAKS)
                .collect();
        }
    }

    out
}

fn snapshot_active_2d_case_evidence(
    inner: &crate::v05_commands::V05SessionInner,
) -> Active2DCaseEvidenceSnapshot {
    let mut out = Active2DCaseEvidenceSnapshot::default();
    let Some(ref session) = inner.active_2d else {
        return out;
    };
    if let Some(ref s) = session.solvent {
        out.solvent = clean_solvent_label(s);
    }
    let exp = session.experiment_type.trim().to_ascii_lowercase();
    if exp.contains("hsqc") || exp.contains("hmqc") {
        let phase_edited = session.processed.is_phase_edited;
        out.observed_hsqc = session
            .cross_peaks
            .iter()
            .filter(|pk| pk.f2_ppm.is_finite() && pk.f1_ppm.is_finite())
            .take(MAX_CASE_OBSERVED_PEAKS)
            .map(|pk| (pk.f2_ppm, pk.f1_ppm, phase_edited && pk.is_negative))
            .collect();
    } else if exp.contains("hmbc") {
        out.observed_hmbc = session
            .cross_peaks
            .iter()
            .filter(|pk| pk.f2_ppm.is_finite() && pk.f1_ppm.is_finite())
            .take(MAX_CASE_OBSERVED_PEAKS)
            .map(|pk| (pk.f2_ppm, pk.f1_ppm))
            .collect();
    } else if exp.contains("noesy") || exp.contains("roesy") {
        out.observed_noesy = session
            .cross_peaks
            .iter()
            .filter(|pk| pk.f2_ppm.is_finite() && pk.f1_ppm.is_finite())
            .take(MAX_CASE_OBSERVED_PEAKS)
            .map(|pk| {
                let cls = if pk.snr >= 40.0 {
                    "strong"
                } else if pk.snr >= 15.0 {
                    "medium"
                } else {
                    "weak"
                };
                (pk.f2_ppm, pk.f1_ppm, cls.to_owned())
            })
            .collect();
    }
    out
}

// =============================================================================
// 1. nmr_generate_dft_deck_impl
// =============================================================================

fn cached_ensemble_to_qm_geometry(
    cached: &CachedConformerEnsemble,
    boltzmann_window_kcal: Option<f64>,
) -> Result<(Vec<QmAtom>, Vec<QmConformerGeometry>), String> {
    let first = cached
        .ensemble
        .conformers
        .first()
        .ok_or_else(|| "conformer ensemble is empty".to_owned())?;

    let mut heavy_cursor = 0usize;
    let mut atoms = Vec::with_capacity(first.atoms.len());
    for atom in &first.atoms {
        let scene_atom_id = if atom.atomic_num != 1 {
            let mapped = cached
                .heavy_atom_ids
                .as_ref()
                .and_then(|ids| ids.get(heavy_cursor))
                .map(|id| format!("a_{id}"));
            heavy_cursor += 1;
            mapped
        } else {
            None
        };
        atoms.push(QmAtom {
            element: atom.symbol.clone(),
            scene_atom_id,
        });
    }

    let window = boltzmann_window_kcal.filter(|w| w.is_finite() && *w >= 0.0);
    let mut conformers = Vec::new();
    for (idx, conf) in cached.ensemble.conformers.iter().enumerate() {
        if let Some(limit) = window
            && idx > 0
            && conf.rel_energy_kcal > limit
        {
            continue;
        }
        conformers.push(QmConformerGeometry {
            label: format!("conf_{:03}", idx + 1),
            coordinates_angstrom: conf.atoms.iter().map(|a| [a.x, a.y, a.z]).collect(),
        });
    }
    if conformers.is_empty() {
        conformers.push(QmConformerGeometry {
            label: "conf_001".to_owned(),
            coordinates_angstrom: first.atoms.iter().map(|a| [a.x, a.y, a.z]).collect(),
        });
    }
    Ok((atoms, conformers))
}

fn resolve_deck_cache_keys(
    req: &DftGiaoDeckRequestDto,
    target: Option<&ActiveDeckTargetSnapshot>,
) -> (Option<String>, Option<String>, Option<String>) {
    let explicit_smiles = req
        .smiles
        .as_deref()
        .and_then(clean_live_smiles)
        .map(str::to_owned);
    let resolved_smiles = explicit_smiles.or_else(|| target.and_then(|t| t.resolved_smiles.clone()));
    let compound_key = target
        .filter(|t| !t.explicit_smiles && t.canvas_non_empty)
        .map(|t| format!("compound:{}", t.compound_id));
    let smiles_key = resolved_smiles.as_ref().map(|s| format!("smiles:{s}"));
    (resolved_smiles, compound_key, smiles_key)
}

fn lookup_cached_conformer_for_deck(
    req: &DftGiaoDeckRequestDto,
    target: Option<&ActiveDeckTargetSnapshot>,
    v05: &V05SessionState,
) -> Result<Option<CachedConformerEnsemble>, String> {
    let (resolved_smiles, compound_key, smiles_key) = resolve_deck_cache_keys(req, target);
    let guard = v05
        .inner
        .lock()
        .map_err(|_| "v05 session lock poisoned".to_owned())?;
    let by_compound = compound_key.as_deref().and_then(|k| {
        guard.conformer_cache.get(k).filter(|entry| {
            !entry.ensemble.conformers.is_empty()
                && resolved_smiles
                    .as_deref()
                    .is_none_or(|s| entry.ensemble.smiles == s)
        })
    });
    let by_smiles = smiles_key
        .as_deref()
        .and_then(|k| guard.conformer_cache.get(k))
        .filter(|entry| !entry.ensemble.conformers.is_empty());
    Ok(by_compound.or(by_smiles).cloned())
}

fn nmr_generate_dft_deck_compute(
    req: &DftGiaoDeckRequestDto,
    target: Option<&ActiveDeckTargetSnapshot>,
    cached_opt: Option<CachedConformerEnsemble>,
) -> Result<(DftGiaoDeckResponseDto, Option<(String, ConformerEnsemble)>), String> {
    if let Some(window) = req.boltzmann_window_kcal
        && (!window.is_finite() || window < 0.0)
    {
        return Err("boltzmann_window_kcal must be finite and non-negative".to_owned());
    }

    let mut newly_generated: Option<(String, ConformerEnsemble)> = None;
    let (atoms, conformers, fallback_title) =
        if let Some(explicit_confs) = req.conformers.as_ref().filter(|c| !c.is_empty()) {
            let explicit_atoms = req
                .atoms
                .as_ref()
                .filter(|a| !a.is_empty())
                .ok_or_else(|| {
                    "`atoms` must be provided when explicit `conformers` are supplied".to_owned()
                })?;
            (explicit_atoms.clone(), explicit_confs.clone(), None)
        } else {
            let (resolved_smiles, compound_key, _) = resolve_deck_cache_keys(req, target);
            let cached = if let Some(hit) = cached_opt {
                hit
            } else {
                let smiles = resolved_smiles.ok_or_else(|| {
                    "no 3D conformers supplied and no active compound SMILES is available; draw a molecule, generate 3D conformers, or provide `smiles`".to_owned()
                })?;
                if smiles.len() > MAX_SMILES_BYTES {
                    return Err(format!(
                        "SMILES exceeds maximum allowed length of {MAX_SMILES_BYTES} bytes"
                    ));
                }
                let max_confs = req.max_conformers.unwrap_or(10).clamp(1, MAX_ETKDG_CONFS);
                let ensemble = generate_conformer_ensemble(&smiles, max_confs, DEFAULT_ETKDG_SEED)
                    .map_err(|e| format!("3D conformer generation failed: {e}"))?;
                let cache_key = compound_key.unwrap_or_else(|| format!("smiles:{smiles}"));
                newly_generated = Some((cache_key, ensemble.clone()));
                CachedConformerEnsemble {
                    ensemble,
                    heavy_atom_ids: None,
                    scene_fingerprint: None,
                }
            };

            let (atoms, confs) =
                cached_ensemble_to_qm_geometry(&cached, req.boltzmann_window_kcal)?;
            let label = target
                .map(|t| t.compound_label.as_str())
                .filter(|s| !s.is_empty())
                .map(str::to_owned);
            (atoms, confs, label)
        };

    let title = {
        let trimmed = req.title.trim();
        if !trimmed.is_empty() {
            trimmed.to_owned()
        } else {
            fallback_title.unwrap_or_else(|| "BondSmith_NMR".to_owned())
        }
    };

    let custom_level = req
        .custom_level
        .clone()
        .map(|lvl| lvl.into_core(req.solvent_model));

    let nuclei = if req.nuclei.is_empty() {
        vec![
            nmr_dsp::dft_giao::QmNucleus::H1,
            nmr_dsp::dft_giao::QmNucleus::C13,
        ]
    } else {
        req.nuclei.clone()
    };

    let core_req = DftDeckRequest {
        title,
        engine: req.engine,
        preset: req.preset,
        custom_level,
        atoms,
        conformers,
        charge: req.charge,
        multiplicity: req.multiplicity,
        nprocs: req.nprocs,
        maxcore_mb: req.maxcore_mb,
        compute_j_couplings: req.compute_j_couplings,
        nuclei,
        extra_keywords: req.extra_keywords.clone(),
    };

    let decks = match req.conformer_index {
        Some(idx) => vec![
            generate_dft_input_deck(&core_req, idx)
                .map_err(|e| format!("DFT deck generation failed: {e}"))?,
        ],
        None => generate_ensemble_dft_decks(&core_req)
            .map_err(|e| format!("DFT deck generation failed: {e}"))?,
    };

    Ok((
        DftGiaoDeckResponseDto {
            ok: true,
            decks,
            warnings: Vec::new(),
            error: None,
        },
        newly_generated,
    ))
}

/// Pure-Rust implementation of `nmr_generate_dft_deck`.
pub fn nmr_generate_dft_deck_impl(
    req: &DftGiaoDeckRequestDto,
    target: Option<&ActiveDeckTargetSnapshot>,
    v05: &V05SessionState,
) -> Result<DftGiaoDeckResponseDto, String> {
    let cached_opt = if req.conformers.as_ref().is_none_or(Vec::is_empty) {
        lookup_cached_conformer_for_deck(req, target, v05)?
    } else {
        None
    };
    let (response, newly_generated) = nmr_generate_dft_deck_compute(req, target, cached_opt)?;
    if let Some((cache_key, ensemble)) = newly_generated
        && let Ok(mut guard) = v05.inner.lock()
    {
        guard.store_conformer_ensemble(cache_key, ensemble);
    }
    Ok(response)
}

// =============================================================================
// 2. nmr_save_dft_deck_file_impl & Cross-Platform Path Segment Guards
// =============================================================================

fn is_windows_reserved_device_name(stem: &str) -> bool {
    let upper = stem.trim_end_matches(' ').to_ascii_uppercase();
    matches!(
        upper.as_str(),
        "CON"
            | "PRN"
            | "AUX"
            | "NUL"
            | "COM1"
            | "COM2"
            | "COM3"
            | "COM4"
            | "COM5"
            | "COM6"
            | "COM7"
            | "COM8"
            | "COM9"
            | "LPT1"
            | "LPT2"
            | "LPT3"
            | "LPT4"
            | "LPT5"
            | "LPT6"
            | "LPT7"
            | "LPT8"
            | "LPT9"
    )
}

fn validate_path_segments_cross_platform(
    path: &Path,
    field_label: &str,
    reject_windows_reserved: bool,
) -> Result<(), String> {
    for comp in path.components() {
        if let Component::Normal(os_seg) = comp {
            let seg = os_seg
                .to_str()
                .ok_or_else(|| format!("{field_label} contains a non-UTF-8 path segment"))?;
            if seg.chars().any(char::is_control) {
                return Err(format!(
                    "{field_label} segment `{seg}` must not contain control characters"
                ));
            }
            if seg.contains(':') {
                return Err(format!(
                    "{field_label} segment `{seg}` must not contain `:` (NTFS alternate data streams are forbidden)"
                ));
            }
            if seg.ends_with('.') || seg.ends_with(' ') {
                return Err(format!(
                    "{field_label} segment `{seg}` must not end with `.` or whitespace"
                ));
            }
            if reject_windows_reserved {
                let stem = seg.split('.').next().unwrap_or("");
                if is_windows_reserved_device_name(stem) {
                    return Err(format!(
                        "{field_label} segment `{seg}` uses a Windows reserved device name"
                    ));
                }
            }
        }
    }
    Ok(())
}

/// Pure-Rust implementation of `nmr_save_dft_deck_file`.
pub fn nmr_save_dft_deck_file_impl(
    req: &DftGiaoSaveDeckRequestDto,
) -> Result<DftGiaoSaveReceiptDto, String> {
    let raw_path = req
        .resolved_path()
        .ok_or_else(|| "output_path must not be empty".to_owned())?;
    if raw_path != raw_path.trim() {
        return Err("output_path must not contain leading or trailing whitespace".to_owned());
    }
    if raw_path.chars().any(char::is_control) {
        return Err("output_path must not contain control characters".to_owned());
    }
    validate_path_segments_cross_platform(Path::new(raw_path), "output_path", true)?;

    let content = req
        .resolved_content()
        .ok_or_else(|| "deck content must be provided".to_owned())?;
    if content.len() > MAX_QM_OUTPUT_BYTES {
        return Err(format!(
            "deck content size ({} bytes) exceeds maximum allowed {MAX_QM_OUTPUT_BYTES} bytes",
            content.len()
        ));
    }

    let requested_ext = match req
        .file_extension
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(ext_raw) => {
            if ext_raw.chars().any(char::is_control) {
                return Err("file_extension must not contain control characters".to_owned());
            }
            let stripped = ext_raw.strip_prefix('.').unwrap_or(ext_raw);
            let allowed = ALLOWED_DFT_DECK_EXTENSIONS
                .iter()
                .copied()
                .find(|a| a.eq_ignore_ascii_case(stripped))
                .ok_or_else(|| {
                    format!(
                        "unsupported file_extension `{ext_raw}` (expected one of: .inp, .gjf, .com, .xyz, .txt)"
                    )
                })?;
            Some(allowed)
        }
        None => None,
    };

    let default_ext = requested_ext.unwrap_or(match req.engine {
        Some(QmEngine::Gaussian) => "gjf",
        Some(QmEngine::XtbCrest) => "xyz",
        Some(QmEngine::Orca) | None => "inp",
    });

    let resolved =
        validate_output_file_path(raw_path, ALLOWED_DFT_DECK_EXTENSIONS, default_ext)?;
    if let Some(leaf) = resolved.file_name() {
        validate_path_segments_cross_platform(Path::new(leaf), "output_path", true)?;
    }
    let ext_ok = resolved
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| {
            ALLOWED_DFT_DECK_EXTENSIONS
                .iter()
                .any(|allowed| allowed.eq_ignore_ascii_case(e))
        });
    if !ext_ok {
        return Err(format!(
            "output path `{}` does not have an allowed DFT deck extension (.inp, .gjf, .com, .xyz, .txt)",
            resolved.display()
        ));
    }

    symlink_safe_atomic_write(&resolved, content.as_bytes())?;
    let saved_path = resolved.to_string_lossy().into_owned();
    let bytes_written = content.len();
    Ok(DftGiaoSaveReceiptDto {
        ok: true,
        cancelled: false,
        saved_path: Some(saved_path.clone()),
        bytes_written,
        message: Some(format!("Saved {bytes_written} bytes to {saved_path}")),
    })
}

// =============================================================================
// 3. nmr_parse_dft_boltzmann_impl
// =============================================================================

fn detect_qm_engine(label: &str, content: &str) -> Option<QmEngine> {
    if content.contains("* O   R   C   A *")
        || content.contains("CHEMICAL SHIELDING SUMMARY")
        || content.contains("ORCA TERMINATED NORMALLY")
        || content.contains("FINAL SINGLE POINT ENERGY")
        || content.contains("NMR CHEMICAL SHIELDING")
    {
        return Some(QmEngine::Orca);
    }
    if content.contains("Entering Gaussian System")
        || content.contains("SCF GIAO Magnetic shielding tensor")
        || content.contains("Normal termination of Gaussian")
        || content.contains("Isotropic =")
        || content.contains("SCF Done:")
    {
        return Some(QmEngine::Gaussian);
    }
    let first_non_empty = content.lines().map(str::trim).find(|l| !l.is_empty());
    if first_non_empty
        .and_then(|l| l.parse::<usize>().ok())
        .is_some_and(|n| (1..=nmr_dsp::dft_giao::MAX_QM_ATOMS).contains(&n))
    {
        return Some(QmEngine::XtbCrest);
    }
    let lower_label = label.trim().to_ascii_lowercase();
    if lower_label.ends_with(".xyz") {
        return Some(QmEngine::XtbCrest);
    }
    if lower_label.ends_with(".log") || lower_label.ends_with(".fchk") {
        return Some(QmEngine::Gaussian);
    }
    if lower_label.ends_with(".out") {
        return Some(QmEngine::Orca);
    }
    None
}

fn parse_single_conformer_output(
    label: &str,
    content: &str,
    explicit_engine: Option<QmEngine>,
) -> Result<Vec<ParsedQmConformer>, String> {
    let parse_with = |engine: QmEngine| -> Result<Vec<ParsedQmConformer>, String> {
        match engine {
            QmEngine::Orca => {
                let mut parsed = parse_orca_nmr_output(content)
                    .map_err(|e| format!("ORCA parse failed for `{label}`: {e}"))?;
                parsed.label = label.to_owned();
                Ok(vec![parsed])
            }
            QmEngine::Gaussian => {
                let mut parsed = parse_gaussian_nmr_output(content)
                    .map_err(|e| format!("Gaussian parse failed for `{label}`: {e}"))?;
                parsed.label = label.to_owned();
                Ok(vec![parsed])
            }
            QmEngine::XtbCrest => {
                let mut frames = parse_xtb_ensemble_xyz(content)
                    .map_err(|e| format!("xTB/CREST XYZ parse failed for `{label}`: {e}"))?;
                if !label.is_empty() && frames.len() == 1 {
                    frames[0].label = label.to_owned();
                } else if !label.is_empty() {
                    for (idx, frame) in frames.iter_mut().enumerate() {
                        frame.label = format!("{label}#{}", idx + 1);
                    }
                }
                Ok(frames)
            }
        }
    };

    if let Some(engine) = explicit_engine {
        return parse_with(engine);
    }
    if let Some(detected) = detect_qm_engine(label, content) {
        return parse_with(detected);
    }

    // Fallback probe order: ORCA -> Gaussian -> xTB XYZ.
    if let Ok(v) = parse_with(QmEngine::Orca) {
        return Ok(v);
    }
    if let Ok(v) = parse_with(QmEngine::Gaussian) {
        return Ok(v);
    }
    if let Ok(v) = parse_with(QmEngine::XtbCrest) {
        return Ok(v);
    }
    Err(format!(
        "could not detect ORCA, Gaussian, or xTB/CREST format for conformer `{label}`"
    ))
}

fn compute_xtb_only_boltzmann(
    conformers: &[ParsedQmConformer],
    preset: DftFunctionalPreset,
    temperature_k: f64,
    max_rel_energy_kcal_mol: Option<f64>,
) -> Result<DftGiaoBoltzmannResultDto, String> {
    if !TEMPERATURE_RANGE_K.contains(&temperature_k) {
        return Err(format!(
            "temperature_k ({temperature_k} K) must be in 50..=1000 K"
        ));
    }
    if max_rel_energy_kcal_mol.is_some_and(|w| !w.is_finite() || w < 0.0) {
        return Err("max_rel_energy_kcal_mol must be finite and non-negative".to_owned());
    }

    let energies: Option<Vec<f64>> = conformers
        .iter()
        .map(|c| c.electronic_energy_hartree)
        .collect();
    let (energy_source, populations) = match energies {
        Some(vals) => {
            if vals.iter().any(|e| !e.is_finite()) {
                return Err("xTB conformer energies must be finite".to_owned());
            }
            let lowest = vals.iter().copied().fold(f64::INFINITY, f64::min);
            let window = max_rel_energy_kcal_mol.unwrap_or(f64::INFINITY);
            let rt = GAS_CONSTANT_KCAL_MOL_K * temperature_k;
            let rels: Vec<f64> = vals
                .iter()
                .map(|e| (e - lowest) * HARTREE_TO_KCAL_MOL)
                .collect();
            let log_weights: Vec<f64> = rels
                .iter()
                .map(|de| {
                    if *de <= window {
                        -de / rt
                    } else {
                        f64::NEG_INFINITY
                    }
                })
                .collect();
            let max_lw = log_weights
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            if !max_lw.is_finite() {
                return Err("no xTB conformers passed the relative energy window".to_owned());
            }
            let log_z = max_lw
                + log_weights
                    .iter()
                    .map(|lw| (lw - max_lw).exp())
                    .sum::<f64>()
                    .ln();
            let pops = conformers
                .iter()
                .zip(vals)
                .zip(rels.iter().zip(&log_weights))
                .map(|((c, e), (de, lw))| ConformerPopulation {
                    label: c.label.clone(),
                    energy_hartree: Some(e),
                    relative_energy_kcal_mol: *de,
                    weight: (lw - log_z).exp(),
                    retained: lw.is_finite(),
                })
                .collect();
            (Some(EnergySource::Electronic), pops)
        }
        None if conformers.len() == 1 => (
            None,
            vec![ConformerPopulation {
                label: conformers[0].label.clone(),
                energy_hartree: None,
                relative_energy_kcal_mol: 0.0,
                weight: 1.0,
                retained: true,
            }],
        ),
        None => {
            return Err(
                "xTB/CREST multi-conformer XYZ requires an electronic energy on every frame"
                    .to_owned(),
            );
        }
    };

    Ok(DftGiaoBoltzmannResultDto {
        ok: true,
        preset,
        temperature_k,
        energy_source,
        conformers: populations,
        shifts: Vec::new(),
        couplings: Vec::new(),
        scaling: Vec::new(),
        error_stats: Vec::new(),
        warnings: vec![
            "xTB/CREST XYZ ensembles contain geometries and energies only (no GIAO NMR shieldings); Boltzmann weights were computed from electronic energies.".to_owned(),
        ],
        simulated_spectrum: None,
        error: None,
    })
}

/// Pure-Rust implementation of `nmr_parse_dft_boltzmann`.
pub fn nmr_parse_dft_boltzmann_impl(
    req: &DftGiaoParseRequestDto,
) -> Result<DftGiaoBoltzmannResultDto, String> {
    if req.conformer_outputs.is_empty() {
        return Err("conformer_outputs must contain at least one QM output".to_owned());
    }
    if req.conformer_outputs.len() > MAX_QM_CONFORMERS {
        return Err(format!(
            "conformer_outputs count ({}) exceeds maximum allowed {MAX_QM_CONFORMERS}",
            req.conformer_outputs.len()
        ));
    }

    // Strict DoS byte caps enforced BEFORE parsing any conformer file.
    let mut total_bytes: usize = 0;
    for (idx, item) in req.conformer_outputs.iter().enumerate() {
        let len = item.content.len();
        if len > MAX_QM_OUTPUT_BYTES {
            return Err(format!(
                "conformer #{} size ({len} bytes) exceeds 32 MiB per-file limit ({MAX_QM_OUTPUT_BYTES} bytes)",
                idx + 1
            ));
        }
        total_bytes = total_bytes.saturating_add(len);
        if total_bytes > MAX_DFT_BATCH_BYTES {
            return Err(format!(
                "total conformer batch size exceeds 64 MiB limit ({MAX_DFT_BATCH_BYTES} bytes)"
            ));
        }
    }

    if !TEMPERATURE_RANGE_K.contains(&req.temperature_k) {
        return Err(format!(
            "temperature_k ({}) must be finite and within 50..=1000 K",
            req.temperature_k
        ));
    }
    if req
        .max_rel_energy_kcal_mol
        .is_some_and(|w| !w.is_finite() || w < 0.0)
    {
        return Err("max_rel_energy_kcal_mol must be finite and non-negative".to_owned());
    }

    let mut parsed_conformers: Vec<ParsedQmConformer> = Vec::new();
    for (idx, item) in req.conformer_outputs.iter().enumerate() {
        let label = {
            let trimmed = item.label.trim();
            if !trimmed.is_empty() {
                trimmed.to_owned()
            } else if let Some(cid) = item
                .conformer_id
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
            {
                cid.to_owned()
            } else {
                format!("conf_{:03}", idx + 1)
            }
        };
        let mut frames =
            parse_single_conformer_output(&label, &item.content, item.engine.or(req.engine))?;
        if parsed_conformers.len().saturating_add(frames.len()) > MAX_QM_CONFORMERS {
            return Err(format!(
                "expanded conformer count exceeds maximum allowed {MAX_QM_CONFORMERS}"
            ));
        }
        parsed_conformers.append(&mut frames);
    }

    let all_xtb_without_shieldings = !parsed_conformers.is_empty()
        && parsed_conformers
            .iter()
            .all(|c| c.engine == QmEngine::XtbCrest && c.shieldings.is_empty());
    if all_xtb_without_shieldings {
        if !req.experimental_shifts.is_empty() {
            return Err(
                "xTB/CREST XYZ outputs contain no GIAO NMR shieldings and cannot match experimental_shifts"
                    .to_owned(),
            );
        }
        if req.simulate_options.is_some() {
            return Err(
                "xTB/CREST XYZ outputs contain no GIAO NMR shieldings to simulate a 1D spectrum"
                    .to_owned(),
            );
        }
        return compute_xtb_only_boltzmann(
            &parsed_conformers,
            req.preset,
            req.temperature_k,
            req.max_rel_energy_kcal_mol,
        );
    }

    let options = BoltzmannNmrOptions {
        preset: req.preset,
        temperature_k: req.temperature_k,
        max_rel_energy_kcal_mol: req.max_rel_energy_kcal_mol,
        energy_source: req.energy_source,
        symmetry_groups: req.symmetry_groups.clone(),
        nuclei: req.nuclei.clone(),
        scaling_overrides: req
            .custom_scaling
            .iter()
            .cloned()
            .map(Into::into)
            .collect(),
        experimental_shifts: req.experimental_shifts.clone(),
    };

    let report = compute_boltzmann_dft_nmr(&parsed_conformers, &options)
        .map_err(|e| format!("Boltzmann DFT-NMR averaging failed: {e}"))?;

    let simulated = match &req.simulate_options {
        Some(sim_opts) => Some(
            simulate_dft_spectrum_1d(&report, sim_opts)
                .map_err(|e| format!("DFT 1D spectrum simulation failed: {e}"))?,
        ),
        None => None,
    };

    Ok(DftGiaoBoltzmannResultDto::from_report(report, simulated))
}

// =============================================================================
// 4. nmr_score_dp4_plus_impl
// =============================================================================

/// Pure-Rust implementation of `nmr_score_dp4_plus`.
pub fn nmr_score_dp4_plus_impl(
    req: &DftGiaoDp4PlusRequestDto,
) -> Result<DftGiaoDp4PlusResultDto, String> {
    if !DP4_CANDIDATE_RANGE.contains(&req.candidates.len()) {
        return Err(format!(
            "DP4+ requires between {} and {} candidates (got {})",
            DP4_CANDIDATE_RANGE.start(),
            DP4_CANDIDATE_RANGE.end(),
            req.candidates.len()
        ));
    }
    if req.options.include_unscaled == Some(false) && req.options.include_scaled == Some(false) {
        return Err(
            "at least one of include_unscaled or include_scaled must be enabled".to_owned(),
        );
    }
    if let Some(tms) = req.options.tms
        && (!tms.h_ppm.is_finite() || !tms.c_ppm.is_finite())
    {
        return Err("TMS reference shieldings must be finite".to_owned());
    }

    let mut seen_labels = BTreeSet::new();
    for cand in &req.candidates {
        let label = cand.label.trim();
        if label.is_empty() {
            return Err("every DP4+ candidate must have a non-empty label".to_owned());
        }
        if !seen_labels.insert(label) {
            return Err(format!("duplicate DP4+ candidate label `{label}`"));
        }
        if cand.observations.is_empty() {
            return Err(format!(
                "DP4+ candidate `{label}` must contain at least one observation"
            ));
        }
        for obs in &cand.observations {
            if !obs.experimental_ppm.is_finite() {
                return Err(format!(
                    "non-finite experimental_ppm in candidate `{label}`"
                ));
            }
            let calc_ppm = match obs.computed {
                Dp4Computed::Shielding(v) | Dp4Computed::UnscaledShift(v) => v,
            };
            if !calc_ppm.is_finite() {
                return Err(format!("non-finite computed value in candidate `{label}`"));
            }
        }
    }

    let core_opts = Dp4Options::from(&req.options);
    let report = score_dp4_plus(&req.candidates, &core_opts)
        .map_err(|e| format!("DP4+ scoring failed: {e}"))?;

    for cand in &report.candidates {
        let all_finite = cand.dp4_plus.all_pct.is_finite()
            && cand.udp4_plus.all_pct.is_finite()
            && cand.sdp4_plus.all_pct.is_finite()
            && cand.ln_likelihood.is_finite()
            && cand.dp4_plus.h_pct.is_none_or(f64::is_finite)
            && cand.dp4_plus.c_pct.is_none_or(f64::is_finite)
            && cand.udp4_plus.h_pct.is_none_or(f64::is_finite)
            && cand.udp4_plus.c_pct.is_none_or(f64::is_finite)
            && cand.sdp4_plus.h_pct.is_none_or(f64::is_finite)
            && cand.sdp4_plus.c_pct.is_none_or(f64::is_finite);
        if !all_finite {
            return Err("DP4+ scoring produced non-finite probability".to_owned());
        }
    }

    Ok(DftGiaoDp4PlusResultDto {
        ok: true,
        report: Some(report),
        error: None,
    })
}

// =============================================================================
// 5. nmr_predict_3d_forward_impl (async, Tokio-safe, explicit conformers + sidecar)
// =============================================================================

fn has_explicit_3d_geometry(req: &ForwardNmr3DRequestDto) -> bool {
    req.atoms.as_ref().is_some_and(|v| !v.is_empty())
        || req.bonds.as_ref().is_some_and(|v| !v.is_empty())
        || req.conformers.as_ref().is_some_and(|v| !v.is_empty())
}

fn recover_formal_charges_for_ensemble(smiles: &str, atoms: &[Atom3DCoord]) -> Vec<i8> {
    let mut formal_charges = vec![0i8; atoms.len()];
    let conf_heavy_indices: Vec<usize> = atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (a.atomic_num != 1).then_some(i))
        .collect();

    // First attempt RDKit (matches predict_nmr_3d_from_smiles in bondsmith-ai).
    if let Ok(rd) = chem_rdkit_bridge::bridge()
        && let Ok(mol2d) = rd.from_smiles(smiles)
    {
        if conf_heavy_indices.is_empty() && atoms.len() == 1 && mol2d.atoms.len() == 1 {
            formal_charges[0] = mol2d.atoms[0]
                .formal_charge
                .clamp(i32::from(i8::MIN), i32::from(i8::MAX)) as i8;
            return formal_charges;
        }
        let hc: Vec<(u8, i8)> = mol2d
            .atoms
            .iter()
            .filter(|a| a.atomic_num != 1)
            .map(|a| {
                (
                    a.atomic_num,
                    a.formal_charge
                        .clamp(i32::from(i8::MIN), i32::from(i8::MAX)) as i8,
                )
            })
            .collect();
        if hc.len() == conf_heavy_indices.len()
            && hc
                .iter()
                .zip(&conf_heavy_indices)
                .all(|(&(z, _), &ci)| atoms[ci].atomic_num == z)
        {
            for (&(_, q), &ci) in hc.iter().zip(&conf_heavy_indices) {
                formal_charges[ci] = q;
            }
            return formal_charges;
        }
    }

    // Pure-Rust fallback via chem-model SMILES parser when RDKit is unavailable.
    if let Some(depiction) = chem_model::naming::scene_from_smiles(smiles, "acs", 30.0) {
        if conf_heavy_indices.is_empty()
            && atoms.len() == 1
            && depiction.scene.atoms.len() == 1
        {
            formal_charges[0] = depiction.scene.atoms[0].formal_charge;
            return formal_charges;
        }
        let scene_heavy: Vec<(&str, i8)> = depiction
            .scene
            .atoms
            .iter()
            .filter(|a| !a.element.eq_ignore_ascii_case("H"))
            .map(|a| (a.element.as_str(), a.formal_charge))
            .collect();
        if scene_heavy.len() == conf_heavy_indices.len()
            && scene_heavy
                .iter()
                .zip(&conf_heavy_indices)
                .all(|(&(el, _), &ci)| atoms[ci].symbol.eq_ignore_ascii_case(el))
        {
            for (&(_, q), &ci) in scene_heavy.iter().zip(&conf_heavy_indices) {
                formal_charges[ci] = q;
            }
        }
    }

    formal_charges
}

fn build_forward_input_from_ensemble(
    smiles: &str,
    ensemble: &ConformerEnsemble,
) -> Result<ForwardNmr3DInput, String> {
    let first = ensemble
        .conformers
        .first()
        .ok_or_else(|| "conformer ensemble is empty".to_owned())?;
    let formal_charges = recover_formal_charges_for_ensemble(smiles, &first.atoms);
    Ok(ForwardNmr3DInput {
        atoms: first
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| Atom3DNode {
                id: (a.index as u64) + 1,
                element: a.symbol.clone(),
                formal_charge: formal_charges[i],
            })
            .collect(),
        bonds: first
            .bonds
            .iter()
            .map(|b| Bond3DEdge {
                begin_idx: b.begin_idx,
                end_idx: b.end_idx,
                order: b.order,
            })
            .collect(),
        conformers: ensemble
            .conformers
            .iter()
            .take(MAX_FORWARD_3D_IPC_CONFORMERS)
            .map(|c| Conformer3DFrame {
                coordinates_angstrom: c.atoms.iter().map(|a| [a.x, a.y, a.z]).collect(),
                boltzmann_weight: None,
                rel_energy_kcal_mol: Some(c.rel_energy_kcal),
            })
            .collect(),
    })
}

async fn query_loopback_sidecar_async(
    endpoint: &SidecarEndpoint,
    input: &ForwardNmr3DInput,
    config: &ForwardNmr3DConfig,
    timeout_ms: u64,
) -> Result<External3dNmrResponse, String> {
    let sidecar_cfg = External3dNmrSidecarConfig {
        enabled: true,
        endpoint_url: endpoint.url().to_owned(),
        timeout_ms,
        max_response_bytes: MAX_SIDECAR_PAYLOAD_BYTES,
    };
    let sidecar_req = build_sidecar_request(input, config, &sidecar_cfg)
        .map_err(|e| format!("sidecar request build failed: {e}"))?;
    let req_body = sidecar_req
        .to_json()
        .map_err(|e| format!("sidecar request serialization failed: {e}"))?;

    let deadline = Instant::now() + Duration::from_millis(timeout_ms);

    // Pin `localhost` exclusively to verified loopback socket addresses (supporting dual-stack
    // IPv4 127.0.0.1 + IPv6 [::1]) so DNS/hosts tricks cannot redirect a loopback URL off-host.
    let resolved_localhost_addrs: Option<Vec<SocketAddr>> = if endpoint.host() == "localhost" {
        let port = endpoint.port();
        let addrs = tauri::async_runtime::spawn_blocking(move || {
            ("localhost", port)
                .to_socket_addrs()
                .map(|iter| iter.collect::<Vec<SocketAddr>>())
        })
        .await
        .map_err(|e| format!("localhost resolution task failed: {e}"))?
        .map_err(|e| format!("failed to resolve localhost: {e}"))?;
        if addrs.is_empty() || addrs.iter().any(|addr| !addr.ip().is_loopback()) {
            return Err("localhost resolved to a non-loopback address".to_owned());
        }
        Some(addrs)
    } else {
        None
    };

    let remaining = deadline.saturating_duration_since(Instant::now());
    if remaining.is_zero() {
        return Err(format!("loopback sidecar timed out after {timeout_ms} ms"));
    }

    // Async reqwest::Client with `.timeout(remaining)` shares ONE cumulative Tokio timer across
    // TCP connect, POST upload, response headers, and every `response.chunk().await` read.
    let mut client_builder = reqwest::Client::builder()
        .no_proxy()
        .redirect(reqwest::redirect::Policy::none())
        .connect_timeout(remaining)
        .timeout(remaining);

    if let Some(ref addrs) = resolved_localhost_addrs {
        client_builder = client_builder.resolve_to_addrs("localhost", addrs);
    }

    let client = client_builder
        .build()
        .map_err(|e| format!("failed to build loopback HTTP client: {e}"))?;

    let mut response = client
        .post(endpoint.url())
        .header(reqwest::header::CONTENT_TYPE, "application/json")
        .body(req_body)
        .send()
        .await
        .map_err(|e| {
            if e.is_timeout() || Instant::now() >= deadline {
                format!("loopback sidecar timed out after {timeout_ms} ms")
            } else {
                format!("loopback sidecar request failed: {e}")
            }
        })?;

    let status = response.status();
    if !status.is_success() {
        return Err(format!("loopback sidecar returned HTTP {}", status.as_u16()));
    }

    if let Some(content_len) = response.content_length()
        && content_len > MAX_SIDECAR_PAYLOAD_BYTES as u64
    {
        return Err(format!(
            "loopback sidecar response exceeded {MAX_SIDECAR_PAYLOAD_BYTES} bytes"
        ));
    }

    let init_cap = response.content_length().unwrap_or(0).min(64 * 1024) as usize;
    let mut body = Vec::with_capacity(init_cap);

    while let Some(chunk) = response.chunk().await.map_err(|e| {
        if e.is_timeout() || Instant::now() >= deadline {
            format!("loopback sidecar timed out after {timeout_ms} ms")
        } else {
            format!("failed reading loopback sidecar body: {e}")
        }
    })? {
        if Instant::now() > deadline {
            return Err(format!("loopback sidecar timed out after {timeout_ms} ms"));
        }
        if body.len().saturating_add(chunk.len()) > MAX_SIDECAR_PAYLOAD_BYTES {
            return Err(format!(
                "loopback sidecar response exceeded {MAX_SIDECAR_PAYLOAD_BYTES} bytes"
            ));
        }
        body.extend_from_slice(&chunk);
    }

    parse_sidecar_response(&body, &sidecar_req, &sidecar_cfg)
        .map_err(|e| format!("invalid loopback sidecar response: {e}"))
}

/// Async pure-Rust implementation of `nmr_predict_3d_forward` (safe inside Tokio runtimes).
pub async fn nmr_predict_3d_forward_impl(
    req: &ForwardNmr3DRequestDto,
    active_target: Option<&ActiveSmilesSnapshot>,
    v05: &V05SessionState,
) -> Result<ForwardNmr3DResponseDto, String> {
    let started = Instant::now();

    // Validate optional sidecar URL STRICTLY BEFORE any conformer or network work.
    let validated_endpoint = match req.sidecar_url.as_deref() {
        Some(raw) if !raw.is_empty() => Some(
            validate_sidecar_url(raw)
                .map_err(|e| format!("invalid loopback sidecar_url: {e}"))?,
        ),
        _ => None,
    };

    let timeout_ms = match req.timeout_ms {
        Some(ms) if (1..=MAX_SIDECAR_TIMEOUT_MS).contains(&ms) => ms,
        Some(ms) => {
            return Err(format!(
                "timeout_ms ({ms}) must be between 1 and {MAX_SIDECAR_TIMEOUT_MS} ms"
            ));
        }
        None => DEFAULT_SIDECAR_TIMEOUT_MS,
    };

    let temperature_k = req.temperature_k.unwrap_or(FORWARD_3D_DEFAULT_TEMP_K);
    if !temperature_k.is_finite() || !(1.0..=2_000.0).contains(&temperature_k) {
        return Err(format!(
            "temperature_k ({temperature_k}) must be finite and within 1..=2000 K"
        ));
    }

    let solvent = match req
        .solvent
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(raw) => parse_solvent(raw)
            .ok_or_else(|| format!("unsupported NMR solvent `{raw}` for 3D forward prediction"))?,
        None => Solvent::CdCl3,
    };

    let nuclei = match &req.nuclei {
        Some(list) if list.is_empty() => {
            return Err("nuclei must contain at least one supported nucleus".to_owned());
        }
        Some(list) => list.clone(),
        None => Nucleus3D::ALL.to_vec(),
    };

    let include_couplings = req.include_couplings.unwrap_or(true);
    let include_per_conformer = req.include_per_conformer.unwrap_or(true);
    let forward_cfg = ForwardNmr3DConfig {
        solvent,
        temperature_k,
        nuclei: nuclei.clone(),
        include_couplings,
        include_per_conformer,
    };

    let (
        smiles,
        conformer_count,
        method,
        used_rdkit,
        force_field,
        report,
        sidecar_input,
        cache_entry,
    ) = if has_explicit_3d_geometry(req) {
        let explicit_atoms = req
            .atoms
            .as_ref()
            .filter(|a| !a.is_empty())
            .ok_or_else(|| {
                "explicit 3D geometry requires non-empty `atoms` and `conformers`".to_owned()
            })?;
        let explicit_confs = req
            .conformers
            .as_ref()
            .filter(|c| !c.is_empty())
            .ok_or_else(|| {
                "explicit 3D geometry requires non-empty `atoms` and `conformers`".to_owned()
            })?;
        let explicit_bonds = req.bonds.as_deref().unwrap_or(&[]);

        if explicit_atoms.len() > MAX_FORWARD_3D_ATOMS {
            return Err(format!(
                "atom count ({}) exceeds 3D forward NMR limit ({MAX_FORWARD_3D_ATOMS})",
                explicit_atoms.len()
            ));
        }
        if explicit_bonds.len() > MAX_FORWARD_3D_BONDS {
            return Err(format!(
                "bond count ({}) exceeds 3D forward NMR limit ({MAX_FORWARD_3D_BONDS})",
                explicit_bonds.len()
            ));
        }
        if explicit_confs.len() > MAX_FORWARD_3D_IPC_CONFORMERS {
            return Err(format!(
                "conformer count ({}) exceeds maximum allowed {MAX_FORWARD_3D_IPC_CONFORMERS}",
                explicit_confs.len()
            ));
        }

        let input = ForwardNmr3DInput {
            atoms: explicit_atoms
                .iter()
                .enumerate()
                .map(|(i, a)| Atom3DNode {
                    id: a.id.unwrap_or((i as u64) + 1),
                    element: a.element.clone(),
                    formal_charge: a.formal_charge,
                })
                .collect(),
            bonds: explicit_bonds
                .iter()
                .map(|b| Bond3DEdge {
                    begin_idx: b.begin_idx,
                    end_idx: b.end_idx,
                    order: b.order,
                })
                .collect(),
            conformers: explicit_confs
                .iter()
                .map(|c| Conformer3DFrame {
                    coordinates_angstrom: c.coordinates_angstrom.clone(),
                    boltzmann_weight: c.boltzmann_weight,
                    rel_energy_kcal_mol: c.rel_energy_kcal_mol,
                })
                .collect(),
        };
        let conf_count = input.conformers.len();
        let cfg_for_block = forward_cfg.clone();
        let (input_back, report) = tauri::async_runtime::spawn_blocking(move || {
            let rep = predict_nmr_3d_conformer_ensemble(&input, &cfg_for_block)
                .map_err(|e| format!("3D forward NMR prediction failed: {e}"))?;
            Ok::<_, String>((input, rep))
        })
        .await
        .map_err(|e| format!("3D forward NMR prediction task failed: {e}"))??;

        let echo_smiles = req
            .smiles
            .as_deref()
            .and_then(clean_live_smiles)
            .unwrap_or("")
            .to_owned();
        (
            echo_smiles,
            conf_count,
            "explicit_conformers".to_owned(),
            false,
            "explicit".to_owned(),
            report,
            Some(input_back),
            None,
        )
    } else {
        let (smiles, cache_key) =
            if let Some(explicit) = req.smiles.as_deref().and_then(clean_live_smiles) {
                (explicit.to_owned(), format!("smiles:{explicit}"))
            } else if let Some(active) = active_target {
                (
                    active.smiles.clone(),
                    format!("compound:{}", active.compound_id),
                )
            } else {
                return Err(
                    "no SMILES provided and no active compound structure is loaded".to_owned(),
                );
            };

        if smiles.len() > MAX_SMILES_BYTES {
            return Err(format!(
                "SMILES exceeds maximum allowed length of {MAX_SMILES_BYTES} bytes"
            ));
        }

        let max_confs = req
            .max_conformers
            .unwrap_or(10)
            .clamp(1, MAX_FORWARD_3D_IPC_CONFORMERS);
        let seed = req.seed.unwrap_or(DEFAULT_ETKDG_SEED);
        let need_sidecar = validated_endpoint.is_some();
        let smiles_for_block = smiles.clone();
        let nuclei_for_block = nuclei.clone();

        let (ensemble, report, sidecar_input) = tauri::async_runtime::spawn_blocking(move || {
            let (ensemble, report) = predict_nmr_3d_from_smiles(
                &smiles_for_block,
                max_confs,
                seed,
                solvent,
                temperature_k,
                nuclei_for_block,
                include_couplings,
                include_per_conformer,
            )
            .map_err(|e| format!("3D forward NMR prediction failed: {e}"))?;
            let sidecar_input = if need_sidecar {
                Some(build_forward_input_from_ensemble(
                    &smiles_for_block,
                    &ensemble,
                )?)
            } else {
                None
            };
            Ok::<_, String>((ensemble, report, sidecar_input))
        })
        .await
        .map_err(|e| format!("3D forward NMR prediction task failed: {e}"))??;

        let conformer_count = ensemble.conformers.len();
        let method = ensemble.method.clone();
        let used_rdkit = method != METHOD_PURE_RUST_FALLBACK;
        let force_field = ensemble
            .conformers
            .first()
            .map(|c| c.force_field.clone())
            .unwrap_or_else(|| "unknown".to_owned());

        (
            smiles,
            conformer_count,
            method,
            used_rdkit,
            force_field,
            report,
            sidecar_input,
            Some((cache_key, ensemble)),
        )
    };

    // Update v05 cache synchronously after spawn_blocking returns (never held across `.await`
    // and never held simultaneously with `state.engine`).
    if let Some((cache_key, ensemble)) = cache_entry
        && let Ok(mut guard) = v05.inner.lock()
    {
        guard.store_conformer_ensemble(cache_key, ensemble);
    }

    let (sidecar, sidecar_error) = if let Some(ref endpoint) = validated_endpoint {
        match sidecar_input.as_ref() {
            Some(input) => {
                match query_loopback_sidecar_async(endpoint, input, &forward_cfg, timeout_ms).await
                {
                    Ok(resp) => (Some(resp), None),
                    Err(err) => (None, Some(err)),
                }
            }
            None => (
                None,
                Some("sidecar input was unavailable for this prediction".to_owned()),
            ),
        }
    } else {
        (None, None)
    };

    Ok(ForwardNmr3DResponseDto::from_report(
        smiles,
        conformer_count,
        method,
        used_rdkit,
        force_field,
        report,
        sidecar,
        sidecar_error,
        started.elapsed().as_secs_f64() * 1000.0,
    ))
}

// =============================================================================
// 6. ms_build_covalent_adduct_impl
// =============================================================================

fn resolve_adduct_mechanism(
    requested: Option<AdductMechanismIdDto>,
    leaving_group: Option<&str>,
    default_elec_mech: Option<&AdductMechanism>,
    elec_formula: Option<&spectra_io::adductome::ElementalFormula>,
) -> Option<AdductMechanism> {
    let mech_id = requested?;
    let explicit_lg = leaving_group.map(str::trim);
    let resolved = match mech_id {
        AdductMechanismIdDto::MichaelAddition => AdductMechanism::MichaelAddition,
        AdductMechanismIdDto::EpoxideRingOpening => AdductMechanism::EpoxideRingOpening,
        AdductMechanismIdDto::SchiffBase => AdductMechanism::SchiffBaseImine,
        AdductMechanismIdDto::Acylation => {
            let lg = match explicit_lg {
                Some(v) => v.to_owned(),
                None => match default_elec_mech {
                    Some(AdductMechanism::AcylationEsterification { leaving_group }) => {
                        leaving_group.clone()
                    }
                    _ => "H2O".to_owned(),
                },
            };
            AdductMechanism::AcylationEsterification { leaving_group: lg }
        }
        AdductMechanismIdDto::Sn2Alkylation => {
            let lg = match explicit_lg {
                Some(v) => v.to_owned(),
                None => match default_elec_mech {
                    Some(AdductMechanism::Sn2Alkylation { leaving_group }) => leaving_group.clone(),
                    _ => {
                        if let Some(f) = elec_formula {
                            if f.count(Element::I) > 0 {
                                "HI".to_owned()
                            } else if f.count(Element::Br) > 0 {
                                "HBr".to_owned()
                            } else if f.count(Element::Cl) > 0 {
                                "HCl".to_owned()
                            } else {
                                String::new()
                            }
                        } else {
                            String::new()
                        }
                    }
                },
            };
            AdductMechanism::Sn2Alkylation { leaving_group: lg }
        }
        AdductMechanismIdDto::Crosslink => {
            let loss = match explicit_lg {
                Some(v) => v.to_owned(),
                None => match default_elec_mech {
                    Some(AdductMechanism::Crosslink { bridging_loss }) => bridging_loss.clone(),
                    _ => String::new(),
                },
            };
            AdductMechanism::Crosslink {
                bridging_loss: loss,
            }
        }
    };
    Some(resolved)
}

fn format_isotope_offset_label(offset: i16) -> String {
    if offset == 0 {
        "M".to_owned()
    } else if offset > 0 {
        format!("M+{offset}")
    } else {
        format!("M{offset}")
    }
}

fn diagnostic_note_for_rule(rule: &DiagnosticMs2Rule) -> String {
    match (rule.kind, rule.is_signature) {
        (DiagnosticRuleKind::NeutralLoss, true) => {
            "Signature MS/MS constant neutral loss for adduct confirmation".to_owned()
        }
        (DiagnosticRuleKind::NeutralLoss, false) => {
            "Secondary MS/MS neutral loss transition".to_owned()
        }
        (DiagnosticRuleKind::ProductIon, true) => {
            "Signature MS/MS diagnostic product ion for adduct confirmation".to_owned()
        }
        (DiagnosticRuleKind::ProductIon, false) => {
            "Secondary MS/MS diagnostic product ion".to_owned()
        }
    }
}

/// Pure-Rust implementation of `ms_build_covalent_adduct`.
pub fn ms_build_covalent_adduct_impl(
    req: &AdductBuildRequestDto,
) -> Result<AdductBuildResultDto, String> {
    let nuc_id_trimmed = req.nucleophile_id.trim();
    let custom_nuc_formula = req
        .custom_nucleophile_formula
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty());

    let (nuc_input, wire_nuc_id, wire_nuc_label) =
        if nuc_id_trimmed.eq_ignore_ascii_case("custom") || custom_nuc_formula.is_some() {
            let formula_str = custom_nuc_formula.ok_or_else(|| {
                "custom_nucleophile_formula is required when nucleophile_id is `custom`".to_owned()
            })?;
            let formula = parse_formula(formula_str)
                .map_err(|e| format!("invalid custom_nucleophile_formula: {e}"))?;
            let label = req
                .nucleophile_label
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
                .unwrap_or_else(|| format!("Custom({formula_str})"));
            (
                NucleophileInput::Custom(CustomNucleophile {
                    name: label.clone(),
                    formula,
                    smiles: None,
                    class: NucleophileClass::Custom,
                    diagnostic_neutral_losses_da: Vec::new(),
                    diagnostic_product_ions_mz: Vec::new(),
                }),
                "custom".to_owned(),
                label,
            )
        } else {
            let preset = lookup_nucleophile(nuc_id_trimmed).ok_or_else(|| {
                format!("unknown built-in nucleophile `{nuc_id_trimmed}`")
            })?;
            (
                NucleophileInput::Builtin(preset.site),
                preset.id,
                preset.name,
            )
        };

    let elec_id_trimmed = req.electrophile_id.trim();
    let custom_elec_formula = req
        .custom_electrophile_formula
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty());

    let (elec_input, wire_elec_id, wire_elec_label, default_elec_mech, elec_formula_ref) =
        if elec_id_trimmed.eq_ignore_ascii_case("custom") || custom_elec_formula.is_some() {
            let formula_str = custom_elec_formula.ok_or_else(|| {
                "custom_electrophile_formula is required when electrophile_id is `custom`"
                    .to_owned()
            })?;
            let formula = parse_formula(formula_str)
                .map_err(|e| format!("invalid custom_electrophile_formula: {e}"))?;
            let label = req
                .electrophile_label
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
                .unwrap_or_else(|| format!("Custom({formula_str})"));
            let mech = resolve_adduct_mechanism(
                req.mechanism.or(Some(AdductMechanismIdDto::MichaelAddition)),
                req.leaving_group.as_deref(),
                None,
                Some(&formula),
            )
            .unwrap_or(AdductMechanism::MichaelAddition);
            let f_clone = formula.clone();
            (
                ElectrophileInput::Custom(CustomElectrophile {
                    name: label.clone(),
                    formula,
                    smiles: None,
                    category: ElectrophileCategory::Custom,
                    default_mechanism: mech.clone(),
                }),
                "custom".to_owned(),
                label,
                Some(mech),
                Some(f_clone),
            )
        } else {
            let preset = lookup_electrophile(elec_id_trimmed).ok_or_else(|| {
                format!("unknown built-in electrophile `{elec_id_trimmed}`")
            })?;
            (
                ElectrophileInput::Builtin(preset.id.clone()),
                preset.id,
                preset.name,
                Some(preset.default_mechanism),
                Some(preset.formula),
            )
        };

    let mechanism_override = resolve_adduct_mechanism(
        req.mechanism,
        req.leaving_group.as_deref(),
        default_elec_mech.as_ref(),
        elec_formula_ref.as_ref(),
    );

    let mut core_req = CoreAdductBuildRequest::new(nuc_input, elec_input)
        .with_stoichiometry(req.stoichiometry)
        .with_max_isotope_offset(req.max_isotope_offset);
    if let Some(mech) = mechanism_override {
        core_req = core_req.with_mechanism(mech);
    }
    if let Some(ref states) = req.charge_states
        && !states.is_empty()
    {
        core_req = core_req.with_charge_states(states.iter().map(|s| s.to_core()).collect());
    }

    let spec = build_covalent_adduct(&core_req)
        .map_err(|e| format!("covalent adduct build failed: {e}"))?;

    let esi_ladder: Vec<AdductEsiIonDto> = spec
        .charge_envelopes
        .iter()
        .filter_map(|env| {
            let cs_id = EsiChargeStateIdDto::from_core(env.charge_state)?;
            Some(AdductEsiIonDto {
                charge_state: cs_id,
                adduct_label: env.label.clone(),
                polarity: env.polarity.into(),
                charge: env.charge,
                mz: env.exact_mz,
            })
        })
        .collect();

    let primary_env = spec
        .envelope_for(EsiChargeState::Protonated(1))
        .or_else(|| spec.charge_envelopes.first());
    let isotope_envelope: Vec<AdductIsotopePeakDto> = primary_env
        .map(|env| {
            env.isotope_envelope
                .iter()
                .map(|p| AdductIsotopePeakDto {
                    nominal_offset: p.nominal_offset,
                    offset_label: format_isotope_offset_label(p.nominal_offset),
                    mz: p.mz,
                    relative_intensity: p.relative_intensity,
                    probability: p.probability,
                })
                .collect()
        })
        .unwrap_or_default();

    let diagnostic_fragments: Vec<AdductDiagnosticFragmentDto> = spec
        .diagnostic_rules
        .iter()
        .map(|r| AdductDiagnosticFragmentDto {
            label: r.label.clone(),
            kind: r.kind,
            target_da_or_mz: r.target_da_or_mz,
            polarity: r.polarity.into(),
            is_signature: r.is_signature,
            formula_loss_or_ion: r.formula.clone(),
            diagnostic_note: diagnostic_note_for_rule(r),
        })
        .collect();

    let mut warnings = Vec::new();
    if spec.adduct_formula.count(Element::Pt) > 0 {
        warnings.push(
            "Platinum monoisotopic peak anchored at 195Pt (M); lighter 194Pt appears at M-1 and heavier 196/198Pt at M+1/M+3.".to_owned(),
        );
    }
    if spec.adduct_formula.count(Element::B) > 0 {
        warnings.push(
            "Boron monoisotopic peak anchored at 11B (M); lighter 10B (19.9%) appears at M-1."
                .to_owned(),
        );
    }

    Ok(AdductBuildResultDto {
        ok: true,
        adduct_id: spec.id,
        display_name: spec.name,
        nucleophile_id: wire_nuc_id,
        nucleophile_label: wire_nuc_label,
        electrophile_id: wire_elec_id,
        electrophile_label: wire_elec_label,
        stoichiometry: spec.stoichiometry,
        mechanism: AdductMechanismIdDto::from(&spec.mechanism),
        mechanism_label: spec.mechanism.label(),
        adduct_formula_hill: spec.adduct_formula_hill,
        delta_mass_da: spec.delta_mass_da,
        monoisotopic_neutral_mass: spec.monoisotopic_neutral_mass,
        average_molecular_weight: spec.average_molecular_weight,
        smiles: None,
        esi_ladder,
        isotope_envelope,
        diagnostic_fragments,
        warnings,
        error: None,
    })
}

// =============================================================================
// 7. ms_screen_mzml_adducts_impl
// =============================================================================

fn target_dto_to_covalent_spec(
    target: &AdductPanelTargetDto,
    charge_states: &[EsiChargeState],
) -> Result<CovalentAdductSpec, String> {
    let target_id = target.target_id.trim();
    let target_name = target.name.trim();
    let nuc_id = target.nucleophile_id.trim();
    let elec_id = target.electrophile_id.trim();
    let formula_hint = target.formula_hill.trim();

    // First attempt built-in reconstruction to retain rich MS/MS signature rules.
    if !nuc_id.is_empty()
        && !elec_id.is_empty()
        && !nuc_id.eq_ignore_ascii_case("custom")
        && !elec_id.eq_ignore_ascii_case("custom")
        && let (Some(nuc), Some(elec)) = (lookup_nucleophile(nuc_id), lookup_electrophile(elec_id))
    {
        let mech = resolve_adduct_mechanism(
            target.mechanism,
            target.leaving_group.as_deref(),
            Some(&elec.default_mechanism),
            Some(&elec.formula),
        );
        let mut build_req =
            CoreAdductBuildRequest::new(nuc.site, elec.id.as_str()).with_charge_states(
                charge_states.to_vec(),
            );
        if let Some(m) = mech {
            build_req = build_req.with_mechanism(m);
        }
        if let Ok(mut spec) = build_covalent_adduct(&build_req)
            && (formula_hint.is_empty() || spec.adduct_formula_hill == formula_hint)
        {
            if !target_id.is_empty() {
                spec.id = target_id.to_owned();
            }
            if !target_name.is_empty() {
                spec.name = target_name.to_owned();
            }
            return Ok(spec);
        }
    }

    // Custom formula target reconstruction (exact isotope envelope + diagnostic MS2 rules).
    if formula_hint.is_empty() {
        return Err(format!(
            "custom adduct target `{}` requires a valid `formula_hill`",
            if target_name.is_empty() {
                target_id
            } else {
                target_name
            }
        ));
    }
    let adduct_formula = parse_formula(formula_hint)
        .map_err(|e| format!("invalid formula_hill `{formula_hint}`: {e}"))?;
    let mono = adduct_formula.monoisotopic_mass();
    let avg_mw = adduct_formula.average_molecular_weight();
    if !mono.is_finite() || mono <= 0.0 || !avg_mw.is_finite() {
        return Err(format!(
            "adduct target `{formula_hint}` produced non-finite mass"
        ));
    }

    let mut charge_envelopes = Vec::with_capacity(charge_states.len());
    for &cs in charge_states {
        if cs == EsiChargeState::Deprotonated && adduct_formula.count(Element::H) == 0 {
            continue;
        }
        let exact_mz = cs
            .ion_mz(mono)
            .map_err(|e| format!("failed computing ion m/z for `{formula_hint}`: {e}"))?;
        let isotope_envelope = simulate_isotope_envelope(&adduct_formula, cs, MAX_ISOTOPE_OFFSET)
            .map_err(|e| format!("failed simulating isotope envelope for `{formula_hint}`: {e}"))?;
        charge_envelopes.push(ChargeStateEnvelope {
            charge_state: cs,
            label: cs.label(),
            charge: cs.charge(),
            polarity: cs.polarity(),
            exact_mz,
            isotope_envelope,
        });
    }

    let mut diagnostic_rules = Vec::new();
    for &loss in &target.diagnostic_neutral_losses_da {
        if !loss.is_finite() || loss <= 0.0 {
            return Err(format!(
                "invalid diagnostic neutral loss ({loss}) on target `{target_name}`"
            ));
        }
        diagnostic_rules.push(DiagnosticMs2Rule {
            label: format!("Neutral loss (-{loss:.4} Da)"),
            kind: DiagnosticRuleKind::NeutralLoss,
            target_da_or_mz: loss,
            polarity: Polarity::Unknown,
            is_signature: true,
            formula: None,
            charge_state: None,
        });
    }
    let no_nl = diagnostic_rules.is_empty();
    for (idx, &mz) in target.diagnostic_product_ions_mz.iter().enumerate() {
        if !mz.is_finite() || mz <= 0.0 {
            return Err(format!(
                "invalid diagnostic product ion m/z ({mz}) on target `{target_name}`"
            ));
        }
        diagnostic_rules.push(DiagnosticMs2Rule {
            label: format!("Product ion (m/z {mz:.4})"),
            kind: DiagnosticRuleKind::ProductIon,
            target_da_or_mz: mz,
            polarity: Polarity::Unknown,
            is_signature: no_nl && idx == 0,
            formula: None,
            charge_state: None,
        });
    }

    let hill = adduct_formula.format_hill();
    let id = if !target_id.is_empty() {
        target_id.to_owned()
    } else {
        format!("custom:{hill}")
    };
    let name = if !target_name.is_empty() {
        target_name.to_owned()
    } else {
        hill.clone()
    };

    Ok(CovalentAdductSpec {
        id,
        name,
        nucleophile_name: if target.nucleophile_label.trim().is_empty() {
            "Custom".to_owned()
        } else {
            target.nucleophile_label.trim().to_owned()
        },
        nucleophile_class: NucleophileClass::Custom,
        nucleophile_formula: adduct_formula.clone(),
        electrophile_name: if target.electrophile_label.trim().is_empty() {
            "Custom".to_owned()
        } else {
            target.electrophile_label.trim().to_owned()
        },
        electrophile_category: ElectrophileCategory::Custom,
        electrophile_formula: spectra_io::adductome::ElementalFormula::new(),
        stoichiometry: 1,
        mechanism: AdductMechanism::MichaelAddition,
        adduct_formula_hill: hill,
        adduct_formula,
        delta_mass_da: 0.0,
        monoisotopic_neutral_mass: mono,
        average_molecular_weight: avg_mw,
        charge_envelopes,
        diagnostic_rules,
    })
}

fn load_or_reuse_mzml_run(
    mzml_path: Option<&str>,
    active_mzml: Option<&LoadedMzmlSession>,
) -> Result<(Option<String>, Arc<MzmlRun>), String> {
    if let Some(raw_path) = mzml_path.filter(|s| !s.is_empty()) {
        if raw_path != raw_path.trim() {
            return Err("mzml_path must not contain leading or trailing whitespace".to_owned());
        }
        if raw_path.chars().any(char::is_control) {
            return Err("mzml_path must not contain control characters".to_owned());
        }
        validate_path_segments_cross_platform(Path::new(raw_path), "mzml_path", false)?;

        let path = validate_existing_input_path(raw_path)?;

        // Refuse symlinks on the target file and every non-system ancestor directory so a
        // spoofed `.mzML` symlink cannot redirect reads onto arbitrary non-mzML files.
        let meta = fs::symlink_metadata(&path)
            .map_err(|e| format!("cannot stat mzML file `{}`: {e}", path.display()))?;
        if meta.file_type().is_symlink() {
            return Err(format!(
                "refusing to read mzML through symbolic link `{}`",
                path.display()
            ));
        }
        if !meta.file_type().is_file() {
            return Err(format!("mzml_path is not a file: `{}`", path.display()));
        }
        if let Some(parent) = path.parent() {
            for anc in parent.ancestors() {
                if anc.as_os_str().is_empty() || anc == Path::new("/") {
                    break;
                }
                if let Ok(pmeta) = fs::symlink_metadata(anc)
                    && pmeta.file_type().is_symlink()
                    && !is_macos_system_dir_symlink(anc)
                {
                    return Err(format!(
                        "refusing to read mzML through symbolic link directory `{}`",
                        anc.display()
                    ));
                }
            }
        }

        let canonical = fs::canonicalize(&path)
            .map_err(|e| format!("cannot canonicalize mzML path `{}`: {e}", path.display()))?;
        let is_mzml = canonical
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("mzml"));
        if !is_mzml {
            return Err(format!(
                "mzml_path must have a .mzML extension (got `{}`)",
                canonical.display()
            ));
        }

        // Reuse the cached active run if it points to the exact same canonical path.
        if let Some(loaded) = active_mzml
            && (loaded.source_path == canonical
                || loaded.source_path == path
                || fs::canonicalize(&loaded.source_path).ok().as_deref()
                    == Some(canonical.as_path()))
        {
            return Ok((
                Some(loaded.source_path.to_string_lossy().into_owned()),
                Arc::clone(&loaded.run),
            ));
        }

        let canon_meta = fs::symlink_metadata(&canonical)
            .map_err(|e| format!("cannot stat mzML file `{}`: {e}", canonical.display()))?;
        if !canon_meta.file_type().is_file() {
            return Err(format!(
                "mzml_path is not a regular file: `{}`",
                canonical.display()
            ));
        }
        if canon_meta.len() > MAX_MZML_BYTES as u64 {
            return Err(format!(
                "mzML file size {} bytes exceeds maximum {} bytes",
                canon_meta.len(),
                MAX_MZML_BYTES
            ));
        }
        let run = Arc::new(
            MzmlRun::read(&canonical)
                .map_err(|e| format!("mzML parse failed ({}): {e}", canonical.display()))?,
        );
        return Ok((Some(canonical.to_string_lossy().into_owned()), run));
    }

    let loaded = active_mzml.ok_or_else(|| {
        "no active .mzML LC-HRMS/MS run is loaded; load an .mzML file or provide `mzml_path`"
            .to_owned()
    })?;
    Ok((
        Some(loaded.source_path.to_string_lossy().into_owned()),
        Arc::clone(&loaded.run),
    ))
}

fn ms_screen_mzml_adducts_with_active(
    req: &AdductScreenRequestDto,
    active_mzml: Option<&LoadedMzmlSession>,
) -> Result<AdductScreenResultDto, String> {
    let started = Instant::now();

    let charge_states: Vec<EsiChargeState> = match &req.charge_states {
        Some(list) if !list.is_empty() => list.iter().map(|s| s.to_core()).collect(),
        _ => match req.polarity {
            AdductPolarityDto::Positive => {
                vec![EsiChargeState::Protonated(1), EsiChargeState::Sodiated]
            }
            AdductPolarityDto::Negative => vec![EsiChargeState::Deprotonated],
            AdductPolarityDto::Unknown => vec![
                EsiChargeState::Protonated(1),
                EsiChargeState::Sodiated,
                EsiChargeState::Deprotonated,
            ],
        },
    };

    let defaults = AdductScreenConfig::default();
    let config = AdductScreenConfig {
        ms1_ppm_tol: req.ms1_ppm_tol,
        ms2_ppm_tol: req.ms2_ppm_tol,
        precursor_isolation_da: req
            .precursor_isolation_da
            .unwrap_or(defaults.precursor_isolation_da),
        rt_window_min: req.rt_window_min.unwrap_or(defaults.rt_window_min),
        min_ms1_intensity: req.min_ms1_intensity.unwrap_or(defaults.min_ms1_intensity),
        min_ms2_intensity: req.min_ms2_intensity.unwrap_or(defaults.min_ms2_intensity),
        min_isotope_cosine: req.min_isotope_cosine,
        charge_states: charge_states.clone(),
        polarity: req.polarity.into(),
    };
    config
        .validate()
        .map_err(|e| format!("invalid adduct screening config: {e}"))?;

    // Fast pre-cap DoS guard BEFORE building panels or invoking isotope/formula construction.
    let raw_target_count = req.targets.len().saturating_add(req.custom_targets.len());
    if raw_target_count > MAX_SCREEN_CANDIDATES {
        return Err(format!(
            "target count ({raw_target_count}) exceeds maximum allowed {MAX_SCREEN_CANDIDATES}"
        ));
    }

    let mut candidates: Vec<CovalentAdductSpec> = Vec::new();
    let mut seen_ids: BTreeSet<String> = BTreeSet::new();

    if let Some(panel_kind) = req.panel_id {
        let panel = build_adduct_panel(panel_kind)
            .map_err(|e| format!("failed building adduct panel: {e}"))?;
        for spec in panel {
            if seen_ids.insert(spec.id.clone()) {
                candidates.push(spec);
            }
        }
    }

    let enabled_target_count = req
        .targets
        .iter()
        .chain(req.custom_targets.iter())
        .filter(|t| t.enabled)
        .count();
    if candidates.len().saturating_add(enabled_target_count) > MAX_SCREEN_CANDIDATES {
        return Err(format!(
            "candidate count ({}) exceeds maximum allowed {MAX_SCREEN_CANDIDATES}",
            candidates.len().saturating_add(enabled_target_count)
        ));
    }

    for target in req.targets.iter().chain(req.custom_targets.iter()) {
        if !target.enabled {
            continue;
        }
        let trimmed_id = target.target_id.trim();
        if !trimmed_id.is_empty() && seen_ids.contains(trimmed_id) {
            continue;
        }
        if candidates.len() >= MAX_SCREEN_CANDIDATES {
            return Err(format!(
                "candidate count exceeds maximum allowed {MAX_SCREEN_CANDIDATES}"
            ));
        }
        let spec = target_dto_to_covalent_spec(target, &charge_states)?;
        if seen_ids.insert(spec.id.clone()) {
            candidates.push(spec);
        }
    }

    if candidates.is_empty() {
        return Err(
            "at least one enabled adduct target or panel_id is required for screening".to_owned(),
        );
    }
    if candidates.len() > MAX_SCREEN_CANDIDATES {
        return Err(format!(
            "candidate count ({}) exceeds maximum allowed {MAX_SCREEN_CANDIDATES}",
            candidates.len()
        ));
    }

    let (resolved_path, run) = load_or_reuse_mzml_run(req.mzml_path.as_deref(), active_mzml)?;

    let report = screen_mzml_for_adducts(&run, &candidates, &config)
        .map_err(|e| format!("mzML adduct screening failed: {e}"))?;

    let mut target_id_counts: BTreeMap<String, usize> = BTreeMap::new();
    let hits: Vec<AdductScreenHitDto> = report
        .hits
        .into_iter()
        .map(|h| {
            let count = target_id_counts.entry(h.adduct_id.clone()).or_insert(0);
            *count += 1;
            let hit_id = format!("hit_{}_{}_{}", h.adduct_id, h.apex_scan_index, *count);
            let polarity = match h.charge_state.polarity() {
                Polarity::Unknown => req.polarity,
                other => other.into(),
            };
            AdductScreenHitDto {
                hit_id,
                target_id: h.adduct_id,
                adduct_name: h.adduct_name,
                adduct_formula_hill: h.adduct_formula_hill,
                charge_label: h.charge_label,
                confidence_tier: h.confidence_tier,
                apex_rt_min: h.apex_rt_min,
                theoretical_mz: h.theoretical_mz,
                observed_mz: h.observed_mz,
                ms1_error_ppm: h.ms1_error_ppm,
                isotope_cosine: h.isotope_cosine,
                apex_intensity: h.apex_intensity,
                matched_ms2_diagnostics: h
                    .matched_ms2_diagnostics
                    .into_iter()
                    .map(MatchedMs2DiagnosticDto::from)
                    .collect(),
                polarity,
            }
        })
        .collect();

    Ok(AdductScreenResultDto {
        ok: true,
        mzml_path: resolved_path,
        polarity: req.polarity,
        candidates_screened: report.candidates_screened,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        ms1_scan_count: report.ms1_scan_count,
        ms2_scan_count: report.ms2_scan_count,
        tier1_confirmed_count: report.tier1_confirmed_count,
        tier2_putative_count: report.tier2_putative_count,
        tier3_ms1_only_count: report.tier3_ms1_only_count,
        hits,
        warnings: Vec::new(),
        summary: report.summary,
        error: None,
        is_demo: false,
        screened_ms1_ppm_tol: req.ms1_ppm_tol,
    })
}

/// Pure-Rust implementation of `ms_screen_mzml_adducts`.
pub fn ms_screen_mzml_adducts_impl(
    req: &AdductScreenRequestDto,
    v05: &V05SessionState,
) -> Result<AdductScreenResultDto, String> {
    let active_mzml = {
        let guard = v05
            .inner
            .lock()
            .map_err(|_| "v05 session lock poisoned".to_owned())?;
        guard.active_mzml.clone()
    };
    ms_screen_mzml_adducts_with_active(req, active_mzml.as_ref())
}

// =============================================================================
// 8. ai_verify_structure_25_gates_impl
// =============================================================================

/// Pure-Rust implementation of `ai_verify_structure_25_gates`.
pub fn ai_verify_structure_25_gates_impl(
    req: &CaseVerificationRequestDto,
    active_1d: Option<&Active1DCaseEvidenceSnapshot>,
    active_2d: Option<&Active2DCaseEvidenceSnapshot>,
) -> Result<CaseVerificationLoopReportDto, String> {
    if req.candidates.is_empty() {
        return Err("at least 1 candidate structure is required".to_owned());
    }
    if req.candidates.len() > MAX_COHORT_CANDIDATES {
        return Err(format!(
            "candidate count ({}) exceeds maximum allowed {MAX_COHORT_CANDIDATES}",
            req.candidates.len()
        ));
    }
    if req.max_rounds == 0 || req.max_rounds > MAX_REPAIR_ROUNDS {
        return Err(format!(
            "max_rounds ({}) must be within 1..={MAX_REPAIR_ROUNDS}",
            req.max_rounds
        ));
    }
    if !req.hrms_ppm_tol.is_finite() || req.hrms_ppm_tol <= 0.0 {
        return Err("hrms_ppm_tol must be finite and positive".to_owned());
    }
    if let Some(mass) = req.target_exact_mass_da
        && (!mass.is_finite() || mass <= 0.0)
    {
        return Err("target_exact_mass_da must be finite and positive".to_owned());
    }
    if !req.target_score.is_finite() || !(0.0..=1.0).contains(&req.target_score) {
        return Err("target_score must be finite and within 0.0..=1.0".to_owned());
    }
    if !req.min_confidence_margin.is_finite() || !(0.0..=1.0).contains(&req.min_confidence_margin) {
        return Err("min_confidence_margin must be finite and within 0.0..=1.0".to_owned());
    }
    let h1_integral_tol = req.effective_h1_integral_tolerance();
    if !h1_integral_tol.is_finite() || h1_integral_tol < 0.0 {
        return Err("h1_integral_tolerance must be finite and non-negative".to_owned());
    }

    // Strict loopback validation BEFORE any verification or 3D forward work.
    if let Some(raw_url) = req.sidecar_url.as_deref()
        && !raw_url.is_empty()
    {
        validate_sidecar_url(raw_url)
            .map_err(|e| format!("invalid loopback sidecar_url: {e}"))?;
    }

    let mut seen_ids: BTreeSet<&str> = BTreeSet::new();
    for cand in &req.candidates {
        let id = cand.id.trim();
        if id.is_empty() {
            return Err("candidate id must not be empty".to_owned());
        }
        if !seen_ids.insert(id) {
            return Err(format!("duplicate candidate id `{id}`"));
        }
    }

    if req.observed.observed_1h_ppm.len() > MAX_CASE_OBSERVED_PEAKS
        || req.observed.observed_13c_ppm.len() > MAX_CASE_OBSERVED_PEAKS
        || req.observed.observed_hsqc.len() > MAX_CASE_OBSERVED_PEAKS
        || req.observed.observed_hmbc.len() > MAX_CASE_OBSERVED_PEAKS
        || req.observed.observed_noesy.len() > MAX_CASE_OBSERVED_PEAKS
        || req.observed.observed_3j_hz.len() > MAX_CASE_OBSERVED_PEAKS
    {
        return Err(format!(
            "observed NMR evidence list exceeds maximum of {MAX_CASE_OBSERVED_PEAKS} peaks"
        ));
    }

    // Enrich ONLY omitted/empty observed spectral channels from active 1D/2D NMR sessions.
    let observed_1h_ppm = if !req.observed.observed_1h_ppm.is_empty() {
        req.observed.observed_1h_ppm.clone()
    } else {
        active_1d
            .map(|s| s.observed_1h_ppm.clone())
            .unwrap_or_default()
    };
    let observed_13c_ppm = if !req.observed.observed_13c_ppm.is_empty() {
        req.observed.observed_13c_ppm.clone()
    } else {
        active_1d
            .map(|s| s.observed_13c_ppm.clone())
            .unwrap_or_default()
    };
    let observed_hsqc = if !req.observed.observed_hsqc.is_empty() {
        req.observed.observed_hsqc.clone()
    } else {
        active_2d
            .map(|s| s.observed_hsqc.clone())
            .unwrap_or_default()
    };
    let observed_hmbc = if !req.observed.observed_hmbc.is_empty() {
        req.observed.observed_hmbc.clone()
    } else {
        active_2d
            .map(|s| s.observed_hmbc.clone())
            .unwrap_or_default()
    };
    let observed_noesy = if !req.observed.observed_noesy.is_empty() {
        req.observed.observed_noesy.clone()
    } else {
        active_2d
            .map(|s| s.observed_noesy.clone())
            .unwrap_or_default()
    };
    let solvent = req
        .observed
        .solvent
        .as_deref()
        .and_then(clean_solvent_label)
        .or_else(|| active_1d.and_then(|s| s.solvent.clone()))
        .or_else(|| active_2d.and_then(|s| s.solvent.clone()));

    let core_req = CaseVerificationRequest {
        candidates: req.candidates.clone(),
        target_formula: req
            .target_formula
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned),
        target_exact_mass_da: req.target_exact_mass_da,
        hrms_ppm_tol: req.hrms_ppm_tol,
        max_rounds: req.max_rounds,
        target_score: req.target_score,
        min_confidence_margin: req.min_confidence_margin,
        use_forward_nmr_3d: req.use_forward_nmr_3d,
        sidecar_url: req
            .sidecar_url
            .as_deref()
            .filter(|s| !s.is_empty())
            .map(str::to_owned),
        expected_net_charge: req.effective_expected_net_charge(),
        allow_radicals: req.effective_allow_radicals(),
        allow_multi_component: req.effective_allow_multi_component(),
        require_defined_stereo: req.effective_require_defined_stereo(),
        h1_integral_tolerance: h1_integral_tol,
        observed: CaseObservedEvidence {
            observed_1h_ppm,
            observed_13c_ppm,
            observed_hsqc,
            observed_hmbc,
            observed_noesy,
            observed_hrms_mh: req.observed.observed_hrms_mh,
            observed_1h_integral_total: req.observed.observed_1h_integral_total,
            observed_3j_hz: req.observed.observed_3j_hz.clone(),
            solvent,
            observed_carbon_multiplicities: req.observed.observed_carbon_multiplicities.clone(),
            expected_net_charge: Some(req.effective_expected_net_charge()),
            allow_radicals: Some(req.effective_allow_radicals()),
            allow_multi_component: Some(req.effective_allow_multi_component()),
            require_defined_stereo: Some(req.effective_require_defined_stereo()),
            h1_integral_tolerance: Some(h1_integral_tol),
        },
    };

    let report = run_case_verification_request(&core_req, |_defects, _directives, _round| {
        Vec::new()
    })
    .map_err(|e| format!("25-gate structure verification failed: {e}"))?;

    Ok(CaseVerificationLoopReportDto::from(report))
}

// =============================================================================
// Unit Tests Covering All 8 v1.1 Commands, Wire Parity, and Security/DoS Bounds
// =============================================================================

#[cfg(test)]
mod tests {
    use std::io::{Read, Write};
    use std::net::TcpListener;
    use std::path::PathBuf;
    use std::thread;

    use super::*;
    use crate::v05_dto::encode_base64;
    use crate::v11_dto::{
        CaseObservedEvidenceDto, CustomDftLevelDto, DftGiaoConformerInputDto, Dp4OptionsDto,
        ScalingProvenanceDto,
    };
    use bondsmith_ai::rdkit_gates::{CandidateProposal, GateId, GateStatus};
    use nmr_dsp::dft_giao::{
        DftSpectrumOptions, Dp4CandidateInput, Dp4Hybridization, Dp4Level, Dp4Observation,
        ExperimentalShift, QmNucleus, SolventModel,
    };
    use nmr_dsp::forward_nmr_3d::SIDECAR_PROTOCOL;
    use spectra_io::adductome::{AdductConfidenceTier, AdductPanelKind};
    use uuid::Uuid;

    struct TempDir(PathBuf);
    impl TempDir {
        fn new(tag: &str) -> Self {
            let p = std::env::temp_dir()
                .join(format!("bondsmith-v11-test-{tag}-{}", Uuid::now_v7().simple()));
            fs::create_dir_all(&p).expect("create temp dir");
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

    const SAMPLE_ORCA_CONF1: &str = "\
                                 *****************
                                 * O   R   C   A *
                                 *****************
Program Version 6.0.0

FINAL SINGLE POINT ENERGY      -155.041234567890
Final Gibbs free energy         ...   -155.00123456 Eh

CHEMICAL SHIELDING SUMMARY (ppm)

  Nucleus  Element    Isotropic     Anisotropy
  -------  -------  ------------   ------------
      0       C          168.420         25.100
      1       H           30.510          4.200
      2       C          131.250         18.300
      3       H           28.110          3.800

                             ****ORCA TERMINATED NORMALLY****
";

    const SAMPLE_ORCA_CONF2: &str = "\
                                 *****************
                                 * O   R   C   A *
                                 *****************
Program Version 6.0.0

FINAL SINGLE POINT ENERGY      -155.039800000000
Final Gibbs free energy         ...   -155.00023456 Eh

CHEMICAL SHIELDING SUMMARY (ppm)

  Nucleus  Element    Isotropic     Anisotropy
  -------  -------  ------------   ------------
      0       C          166.100         24.000
      1       H           30.150          4.100
      2       C          133.400         17.900
      3       H           27.950          3.600

                             ****ORCA TERMINATED NORMALLY****
";

    const SAMPLE_GAUSSIAN_LOG: &str = "\
 Entering Gaussian System, Link 0=g16
 SCF Done:  E(RmPW1PW91) =  -155.041234567     A.U. after   10 cycles
 Sum of electronic and thermal Free Energies=        -155.001234
 SCF GIAO Magnetic shielding tensor (ppm):
    1  C    Isotropic =   168.4200   Anisotropy =    25.1000
    2  H    Isotropic =    30.5100   Anisotropy =     4.2000
 Normal termination of Gaussian 16 at Thu Dec 24 12:00:00 2026.
";

    const SAMPLE_XTB_XYZ: &str = "\
2
-4.12345678
H 0.0 0.0 0.0
H 0.0 0.0 0.74
2
-4.12145678
H 0.0 0.0 0.0
H 0.0 0.0 0.76
";

    fn encode_f64_le_b64(values: &[f64]) -> String {
        let mut bytes = Vec::with_capacity(values.len() * 8);
        for &v in values {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        encode_base64(&bytes)
    }

    fn build_synthetic_adduct_mzml(dir: &Path) -> (PathBuf, CovalentAdductSpec) {
        let spec = build_covalent_adduct(&CoreAdductBuildRequest::new(
            spectra_io::adductome::NucleophileSite::DgN2,
            "acrolein",
        ))
        .expect("build dG_N2+acrolein");
        let mh_env = spec
            .envelope_for(EsiChargeState::Protonated(1))
            .expect("[M+H]+ envelope");
        let ms1_mz: Vec<f64> = mh_env.isotope_envelope.iter().map(|p| p.mz).collect();
        let ms1_int: Vec<f64> = mh_env
            .isotope_envelope
            .iter()
            .map(|p| p.relative_intensity * 10_000.0)
            .collect();
        let pre_mz = mh_env.exact_mz;
        // Signature neutral loss (-116.047344 Da) and protonated guanine (152.05669).
        let frag_aglycone = pre_mz - spectra_io::adductome::DEOXYRIBOSE_NEUTRAL_LOSS_DA;
        let ms2_mz = vec![152.056_69, frag_aglycone];
        let ms2_int = vec![80_000.0, 250_000.0];

        let xml = format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="adduct_test_run">
    <spectrumList count="2">
      <spectrum index="0" id="scan=1" defaultArrayLength="{ms1_len}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="6.50" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>
          </scan>
        </scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{ms1_mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{ms1_int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="1" id="scan=2" defaultArrayLength="{ms2_len}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="6.52" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>
          </scan>
        </scanList>
        <precursorList count="1">
          <precursor>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{pre_mz:.6}"/>
              </selectedIon>
            </selectedIonList>
          </precursor>
        </precursorList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{ms2_mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{ms2_int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>
"#,
            ms1_len = ms1_mz.len(),
            ms1_mz_b64 = encode_f64_le_b64(&ms1_mz),
            ms1_int_b64 = encode_f64_le_b64(&ms1_int),
            ms2_len = ms2_mz.len(),
            ms2_mz_b64 = encode_f64_le_b64(&ms2_mz),
            ms2_int_b64 = encode_f64_le_b64(&ms2_int),
        );
        let path = dir.join("adduct_screen_sample.mzML");
        fs::write(&path, xml).expect("write synthetic mzML");
        (path, spec)
    }

    // -------------------------------------------------------------------------
    // Command 1: nmr_generate_dft_deck
    // -------------------------------------------------------------------------

    #[test]
    fn v11_cmd1_generate_dft_deck_from_smiles_and_engines() {
        let v05 = V05SessionState::new();

        // ORCA deck generated on-the-fly from SMILES (ethanol).
        let orca_req = DftGiaoDeckRequestDto {
            title: "Ethanol".to_owned(),
            smiles: Some("CCO".to_owned()),
            engine: QmEngine::Orca,
            preset: DftFunctionalPreset::Mpw1pw91_6311g2dp_Chcl3,
            custom_level: None,
            solvent_model: None,
            atoms: None,
            conformers: None,
            charge: 0,
            multiplicity: 1,
            nprocs: 4,
            maxcore_mb: 2000,
            compute_j_couplings: true,
            nuclei: vec![QmNucleus::H1, QmNucleus::C13],
            extra_keywords: Vec::new(),
            boltzmann_window_kcal: Some(5.0),
            max_conformers: Some(3),
            conformer_index: None,
        };
        let res = nmr_generate_dft_deck_impl(&orca_req, None, &v05).expect("ORCA deck generation");
        assert!(res.ok);
        assert!(!res.decks.is_empty());
        assert!(res.decks[0].file_name.ends_with(".inp"));
        assert!(res.decks[0].deck.contains("%eprnmr"));
        assert!(res.decks[0].deck.contains("ssall"));
        assert!(!res.decks[0].atom_map.is_empty());
        assert!(!res.decks[0].commands.is_empty());

        // Wire JSON check against DftGiaoModal.tsx DftGiaoDeckResponse contract.
        let json = serde_json::to_string(&res).expect("serialize deck response");
        assert!(json.contains("\"file_name\""));
        assert!(json.contains("\"deck\""));
        assert!(json.contains("\"atom_map\""));
        assert!(json.contains("\"commands\""));

        // Gaussian deck with explicit custom level & single conformer index.
        let gauss_req = DftGiaoDeckRequestDto {
            title: "Ethanol_G16".to_owned(),
            smiles: Some("CCO".to_owned()),
            engine: QmEngine::Gaussian,
            preset: DftFunctionalPreset::Custom,
            custom_level: Some(CustomDftLevelDto {
                functional: "B3LYP".to_owned(),
                basis: "6-311+G(2d,p)".to_owned(),
                solvent: Some("Chloroform".to_owned()),
                solvent_model: Some(SolventModel::Smd),
            }),
            solvent_model: None,
            atoms: None,
            conformers: None,
            charge: 0,
            multiplicity: 1,
            nprocs: 4,
            maxcore_mb: 1000,
            compute_j_couplings: false,
            nuclei: vec![QmNucleus::H1, QmNucleus::C13],
            extra_keywords: Vec::new(),
            boltzmann_window_kcal: None,
            max_conformers: Some(2),
            conformer_index: Some(0),
        };
        let gres =
            nmr_generate_dft_deck_impl(&gauss_req, None, &v05).expect("Gaussian deck generation");
        assert_eq!(gres.decks.len(), 1);
        assert!(gres.decks[0].file_name.ends_with(".gjf"));
        assert!(gres.decks[0].deck.contains("NMR=GIAO"));

        // Empty canvas + no SMILES + no conformers MUST fail (never fabricate a placeholder molecule).
        let empty_target = ActiveDeckTargetSnapshot {
            compound_id: "c_1".to_owned(),
            compound_label: "Empty".to_owned(),
            resolved_smiles: None,
            explicit_smiles: false,
            canvas_non_empty: false,
        };
        let empty_req = DftGiaoDeckRequestDto {
            smiles: None,
            ..orca_req
        };
        assert!(nmr_generate_dft_deck_impl(&empty_req, Some(&empty_target), &v05).is_err());
    }

    // -------------------------------------------------------------------------
    // Command 2: nmr_save_dft_deck_file
    // -------------------------------------------------------------------------

    #[test]
    fn v11_cmd2_save_dft_deck_file_security_and_atomic_write() {
        let dir = TempDir::new("save-deck");
        let valid_path = dir.path().join("aspirin_conf001.inp");
        let req = DftGiaoSaveDeckRequestDto {
            output_path: Some(valid_path.to_string_lossy().into_owned()),
            file_name: Some("aspirin_conf001.inp".to_owned()),
            content: Some("! MPW1PW 6-311+G(2d,p) NMR\n".to_owned()),
            deck: None,
            engine: Some(QmEngine::Orca),
            file_extension: Some(".inp".to_owned()),
        };
        let receipt = nmr_save_dft_deck_file_impl(&req).expect("save valid deck");
        assert!(receipt.ok);
        assert!(!receipt.cancelled);
        assert_eq!(
            fs::read_to_string(&valid_path).expect("read saved deck"),
            "! MPW1PW 6-311+G(2d,p) NMR\n"
        );

        // Reject forbidden extension (.sh).
        let bad_ext = DftGiaoSaveDeckRequestDto {
            output_path: Some(dir.path().join("evil.sh").to_string_lossy().into_owned()),
            content: Some("echo hi".to_owned()),
            ..Default::default()
        };
        assert!(nmr_save_dft_deck_file_impl(&bad_ext).is_err());

        // Reject path traversal (`..`).
        let bad_trav = DftGiaoSaveDeckRequestDto {
            output_path: Some(format!("{}/../escape.inp", dir.path().display())),
            content: Some("data".to_owned()),
            ..Default::default()
        };
        assert!(nmr_save_dft_deck_file_impl(&bad_trav).is_err());

        // Reject control characters in output_path.
        let bad_ctrl = DftGiaoSaveDeckRequestDto {
            output_path: Some(format!("{}/bad\nname.inp", dir.path().display())),
            content: Some("data".to_owned()),
            ..Default::default()
        };
        assert!(nmr_save_dft_deck_file_impl(&bad_ctrl).is_err());

        // Reject oversized deck (> 32 MiB).
        let huge = DftGiaoSaveDeckRequestDto {
            output_path: Some(dir.path().join("huge.inp").to_string_lossy().into_owned()),
            content: Some("A".repeat(MAX_QM_OUTPUT_BYTES + 1)),
            ..Default::default()
        };
        assert!(nmr_save_dft_deck_file_impl(&huge).is_err());

        // Reject symlink target on Unix.
        #[cfg(unix)]
        {
            let real_target = dir.path().join("real.inp");
            fs::write(&real_target, "original").expect("write real target");
            let link_path = dir.path().join("link.inp");
            std::os::unix::fs::symlink(&real_target, &link_path).expect("create symlink");
            let sym_req = DftGiaoSaveDeckRequestDto {
                output_path: Some(link_path.to_string_lossy().into_owned()),
                content: Some("overwritten".to_owned()),
                ..Default::default()
            };
            assert!(nmr_save_dft_deck_file_impl(&sym_req).is_err());
            assert_eq!(fs::read_to_string(&real_target).unwrap(), "original");
        }

        // P1-1 regressions: Windows ADS, trailing dot/space, leading/trailing whitespace,
        // and Windows reserved device names MUST be rejected cross-platform.
        for bad_rel in [
            "evil.exe:payload.inp",
            "dir./deck.inp",
            "dir /deck.inp",
            "deck.inp ",
            " deck.inp",
            "CON.inp",
            "NUL.txt",
            "prn.gjf",
            "AUX.xyz",
            "COM1.inp",
            "com9.com",
            "LPT1.inp",
            "lpt9.txt",
            "subdir/CON/deck.inp",
        ] {
            let candidate = if bad_rel.starts_with(' ') || bad_rel.ends_with(' ') {
                if bad_rel.starts_with(' ') {
                    format!(" {}/{}", dir.path().display(), bad_rel.trim_start())
                } else {
                    format!("{}/{}", dir.path().display(), bad_rel)
                }
            } else {
                format!("{}/{}", dir.path().display(), bad_rel)
            };
            let bad_req = DftGiaoSaveDeckRequestDto {
                output_path: Some(candidate.clone()),
                content: Some("data".to_owned()),
                ..Default::default()
            };
            assert!(
                nmr_save_dft_deck_file_impl(&bad_req).is_err(),
                "path `{candidate}` (case `{bad_rel}`) must be rejected"
            );
        }
    }

    // -------------------------------------------------------------------------
    // Command 3: nmr_parse_dft_boltzmann
    // -------------------------------------------------------------------------

    #[test]
    fn v11_cmd3_parse_dft_boltzmann_orca_gaussian_xtb_and_dos_caps() {
        // ORCA 2-conformer Boltzmann averaging + experimental shifts + 1D simulated spectrum.
        let req = DftGiaoParseRequestDto {
            conformer_outputs: vec![
                DftGiaoConformerInputDto {
                    conformer_id: Some("c1".to_owned()),
                    label: "conf1.out".to_owned(),
                    content: SAMPLE_ORCA_CONF1.to_owned(),
                    engine: None,
                },
                DftGiaoConformerInputDto {
                    conformer_id: Some("c2".to_owned()),
                    label: "conf2.out".to_owned(),
                    content: SAMPLE_ORCA_CONF2.to_owned(),
                    engine: None,
                },
            ],
            engine: None,
            preset: DftFunctionalPreset::Mpw1pw91_6311g2dp_Chcl3,
            temperature_k: 298.15,
            max_rel_energy_kcal_mol: Some(5.0),
            energy_source: EnergySource::Auto,
            symmetry_groups: Vec::new(),
            nuclei: Vec::new(),
            custom_scaling: Vec::new(),
            experimental_shifts: vec![ExperimentalShift {
                atom_index: 2,
                shift_ppm: 1.25,
            }],
            solvent_model: None,
            simulate_options: Some(DftSpectrumOptions::new(QmNucleus::H1, 500.0, 10.0, 0.0)),
        };
        let res = nmr_parse_dft_boltzmann_impl(&req).expect("ORCA Boltzmann parse");
        assert!(res.ok);
        assert_eq!(res.conformers.len(), 2);
        let sum_w: f64 = res.conformers.iter().map(|c| c.weight).sum();
        assert!((sum_w - 1.0).abs() < 1e-9);
        assert_eq!(res.shifts.len(), 4);
        assert!(!res.error_stats.is_empty());
        let sim = res.simulated_spectrum.as_ref().expect("simulated 1D spectrum");
        assert_eq!(sim.nucleus, QmNucleus::H1);
        assert_eq!(sim.ppm_axis.len(), sim.intensity.len());
        assert!(!sim.signals.is_empty());

        // Auto-detect Gaussian output.
        let g_req = DftGiaoParseRequestDto {
            conformer_outputs: vec![DftGiaoConformerInputDto {
                conformer_id: Some("g1".to_owned()),
                label: "gauss.log".to_owned(),
                content: SAMPLE_GAUSSIAN_LOG.to_owned(),
                engine: None,
            }],
            engine: None,
            preset: DftFunctionalPreset::Mpw1pw91_6311g2dp_Chcl3,
            temperature_k: 298.15,
            max_rel_energy_kcal_mol: None,
            energy_source: EnergySource::Auto,
            symmetry_groups: Vec::new(),
            nuclei: Vec::new(),
            custom_scaling: Vec::new(),
            experimental_shifts: Vec::new(),
            solvent_model: None,
            simulate_options: None,
        };
        let g_res = nmr_parse_dft_boltzmann_impl(&g_req).expect("Gaussian parse");
        assert_eq!(g_res.shifts.len(), 2);

        // Auto-detect xTB XYZ ensemble (Boltzmann populations from electronic energies).
        let xtb_req = DftGiaoParseRequestDto {
            conformer_outputs: vec![DftGiaoConformerInputDto {
                conformer_id: Some("x1".to_owned()),
                label: "crest_conformers.xyz".to_owned(),
                content: SAMPLE_XTB_XYZ.to_owned(),
                engine: None,
            }],
            engine: None,
            preset: DftFunctionalPreset::Mpw1pw91_6311g2dp_Chcl3,
            temperature_k: 298.15,
            max_rel_energy_kcal_mol: None,
            energy_source: EnergySource::Electronic,
            symmetry_groups: Vec::new(),
            nuclei: Vec::new(),
            custom_scaling: Vec::new(),
            experimental_shifts: Vec::new(),
            solvent_model: None,
            simulate_options: None,
        };
        let xtb_res = nmr_parse_dft_boltzmann_impl(&xtb_req).expect("xTB XYZ parse");
        assert_eq!(xtb_res.conformers.len(), 2);
        assert!(xtb_res.conformers[0].weight > xtb_res.conformers[1].weight);

        // User scaling provenance serializes as `"user_override"` (matching DftGiaoModal.tsx).
        assert_eq!(
            serde_json::to_string(&ScalingProvenanceDto::from(
                nmr_dsp::dft_giao::ScalingProvenance::UserSupplied
            ))
            .unwrap(),
            "\"user_override\""
        );

        // DoS guard: > 1024 conformers rejected before parsing.
        let too_many = DftGiaoParseRequestDto {
            conformer_outputs: (0..=MAX_QM_CONFORMERS)
                .map(|i| DftGiaoConformerInputDto {
                    conformer_id: Some(format!("c{i}")),
                    label: format!("c{i}.out"),
                    content: "x".to_owned(),
                    engine: Some(QmEngine::Orca),
                })
                .collect(),
            ..g_req.clone()
        };
        assert!(nmr_parse_dft_boltzmann_impl(&too_many).is_err());

        // Temperature out of [50, 1000] rejected.
        let bad_temp = DftGiaoParseRequestDto {
            temperature_k: 20.0,
            ..g_req
        };
        assert!(nmr_parse_dft_boltzmann_impl(&bad_temp).is_err());
    }

    // -------------------------------------------------------------------------
    // Command 4: nmr_score_dp4_plus
    // -------------------------------------------------------------------------

    #[test]
    fn v11_cmd4_score_dp4_plus_and_null_absent_channel() {
        // 1H-only DP4+: c_pct MUST serialize as JSON null, never 0.0 or NaN.
        let req = DftGiaoDp4PlusRequestDto {
            candidates: vec![
                Dp4CandidateInput {
                    label: "Isomer A".to_owned(),
                    observations: vec![
                        Dp4Observation {
                            nucleus: QmNucleus::H1,
                            hybridization: Dp4Hybridization::Sp3,
                            experimental_ppm: 1.20,
                            computed: Dp4Computed::Shielding(30.35),
                        },
                        Dp4Observation {
                            nucleus: QmNucleus::H1,
                            hybridization: Dp4Hybridization::Sp2,
                            experimental_ppm: 7.40,
                            computed: Dp4Computed::Shielding(24.50),
                        },
                        Dp4Observation {
                            nucleus: QmNucleus::H1,
                            hybridization: Dp4Hybridization::Sp3,
                            experimental_ppm: 3.80,
                            computed: Dp4Computed::Shielding(27.75),
                        },
                    ],
                },
                Dp4CandidateInput {
                    label: "Isomer B".to_owned(),
                    observations: vec![
                        Dp4Observation {
                            nucleus: QmNucleus::H1,
                            hybridization: Dp4Hybridization::Sp3,
                            experimental_ppm: 1.20,
                            computed: Dp4Computed::Shielding(29.00),
                        },
                        Dp4Observation {
                            nucleus: QmNucleus::H1,
                            hybridization: Dp4Hybridization::Sp2,
                            experimental_ppm: 7.40,
                            computed: Dp4Computed::Shielding(26.10),
                        },
                        Dp4Observation {
                            nucleus: QmNucleus::H1,
                            hybridization: Dp4Hybridization::Sp3,
                            experimental_ppm: 3.80,
                            computed: Dp4Computed::Shielding(26.90),
                        },
                    ],
                },
            ],
            options: Dp4OptionsDto {
                level: Dp4Level::Mpw1pw91631Pcm,
                ..Default::default()
            },
        };
        let res = nmr_score_dp4_plus_impl(&req).expect("DP4+ scoring");
        assert!(res.ok);
        let report = res.report.as_ref().expect("DP4+ report");
        assert_eq!(report.best_label, "Isomer A");
        assert!(report.candidates[0].dp4_plus.h_pct.is_some());
        assert!(report.candidates[0].dp4_plus.c_pct.is_none());

        let json = serde_json::to_string(&res).expect("serialize DP4+ result");
        assert!(json.contains("\"c_pct\":null"));
        assert!(!json.contains("NaN"));

        // Verify Dp4Level wire spelling matches DftGiaoModal.tsx Dp4LevelId.
        assert_eq!(
            serde_json::to_string(&Dp4Level::Mpw1pw91631Pcm).unwrap(),
            "\"mpw1pw91631_pcm\""
        );
        assert_eq!(
            serde_json::to_string(&Dp4Level::B3lyp6311Gas).unwrap(),
            "\"b3lyp6311_gas\""
        );

        // Fewer than 2 candidates must be rejected.
        let one_cand = DftGiaoDp4PlusRequestDto {
            candidates: vec![req.candidates[0].clone()],
            options: req.options.clone(),
        };
        assert!(nmr_score_dp4_plus_impl(&one_cand).is_err());

        // Non-finite shielding must be rejected.
        let mut nan_req = req;
        nan_req.candidates[0].observations[0].computed = Dp4Computed::Shielding(f64::NAN);
        assert!(nmr_score_dp4_plus_impl(&nan_req).is_err());
    }

    // -------------------------------------------------------------------------
    // Command 5: nmr_predict_3d_forward
    // -------------------------------------------------------------------------

    fn read_http_request_body(stream: &mut std::net::TcpStream) -> Vec<u8> {
        stream
            .set_read_timeout(Some(Duration::from_secs(5)))
            .expect("set read timeout");
        let mut buf = Vec::new();
        let mut tmp = [0u8; 4096];
        let header_end = loop {
            let n = stream.read(&mut tmp).expect("read HTTP request");
            assert!(n > 0, "unexpected EOF while reading HTTP headers");
            buf.extend_from_slice(&tmp[..n]);
            if let Some(pos) = buf.windows(4).position(|w| w == b"\r\n\r\n") {
                break pos + 4;
            }
        };
        let headers = String::from_utf8_lossy(&buf[..header_end]);
        let content_len: usize = headers
            .lines()
            .find_map(|line| {
                let (k, v) = line.split_once(':')?;
                k.trim()
                    .eq_ignore_ascii_case("content-length")
                    .then(|| v.trim().parse::<usize>().ok())
                    .flatten()
            })
            .unwrap_or(0);
        while buf.len() < header_end + content_len {
            let n = stream.read(&mut tmp).expect("read HTTP body");
            if n == 0 {
                break;
            }
            buf.extend_from_slice(&tmp[..n]);
        }
        buf[header_end..header_end.saturating_add(content_len).min(buf.len())].to_vec()
    }

    #[test]
    fn v11_cmd5_predict_3d_forward_and_ssrf_sidecar_validation() {
        let v05 = V05SessionState::new();
        let req = ForwardNmr3DRequestDto {
            smiles: Some("CCO".to_owned()),
            sidecar_url: None,
            max_conformers: Some(4),
            seed: Some(42),
            atoms: None,
            bonds: None,
            conformers: None,
            temperature_k: Some(298.15),
            solvent: Some("CDCl3".to_owned()),
            nuclei: Some(vec![Nucleus3D::H1, Nucleus3D::C13]),
            include_couplings: Some(true),
            include_per_conformer: Some(true),
            timeout_ms: None,
        };
        let res = tauri::async_runtime::block_on(nmr_predict_3d_forward_impl(&req, None, &v05))
            .expect("3D forward NMR");
        assert!(res.ok);
        assert_eq!(res.smiles, "CCO");
        assert!(res.conformer_count >= 1);
        assert!(!res.used_sidecar);
        assert!(res.sidecar.is_none());
        assert!(res.sidecar_error.is_none());
        assert_eq!(res.solvent, "CDCl3");
        assert!(!res.shifts.is_empty());
        assert!(!res.couplings.is_empty());

        // P1-4 exact flat wire JSON parity with client.ts ForwardNmr3DReportDto.
        let val = serde_json::to_value(&res).expect("serialize flat ForwardNmr3DResponseDto");
        let obj = val.as_object().expect("response is JSON object");
        assert_eq!(obj.get("ok").and_then(|v| v.as_bool()), Some(true));
        assert_eq!(obj.get("smiles").and_then(|v| v.as_str()), Some("CCO"));
        assert!(obj.get("conformer_count").and_then(|v| v.as_u64()).unwrap() >= 1);
        assert_eq!(obj.get("used_sidecar").and_then(|v| v.as_bool()), Some(false));
        assert!(obj.get("sidecar_error").is_some_and(|v| v.is_null()));
        assert_eq!(obj.get("solvent").and_then(|v| v.as_str()), Some("CDCl3"));
        assert_eq!(
            obj.get("temperature_k").and_then(|v| v.as_f64()),
            Some(298.15)
        );
        assert!(obj.get("conformer_weights").and_then(|v| v.as_array()).is_some_and(|a| !a.is_empty()));
        assert!(obj.get("shifts").and_then(|v| v.as_array()).is_some_and(|a| !a.is_empty()));
        assert!(obj.get("couplings").and_then(|v| v.as_array()).is_some_and(|a| !a.is_empty()));
        assert!(obj.get("aromatic_rings").and_then(|v| v.as_array()).is_some());
        assert!(obj.get("warnings").and_then(|v| v.as_array()).is_some());
        assert!(
            !obj.contains_key("report"),
            "response must emit flat top-level fields without a nested report wrapper"
        );

        // Explicit 3D conformers via alias keys (`coords_angstrom`, `weight`, `energy_kcal_mol`)
        // and canonical DMSO-d6 solvent string.
        let explicit_json = r#"{
            "atoms": [
                { "id": 1, "element": "C", "formal_charge": 0 },
                { "id": 2, "element": "H", "formal_charge": 0 },
                { "id": 3, "element": "H", "formal_charge": 0 },
                { "id": 4, "element": "H", "formal_charge": 0 },
                { "id": 5, "element": "H", "formal_charge": 0 }
            ],
            "bonds": [
                { "begin_idx": 0, "end_idx": 1, "order": 1 },
                { "begin_idx": 0, "end_idx": 2, "order": 1 },
                { "begin_idx": 0, "end_idx": 3, "order": 1 },
                { "begin_idx": 0, "end_idx": 4, "order": 1 }
            ],
            "conformers": [
                {
                    "coords_angstrom": [
                        [0.0, 0.0, 0.0],
                        [0.629, 0.629, 0.629],
                        [-0.629, -0.629, 0.629],
                        [-0.629, 0.629, -0.629],
                        [0.629, -0.629, -0.629]
                    ],
                    "energy_kcal_mol": 0.0
                },
                {
                    "coordinates_angstrom": [
                        [0.0, 0.0, 0.0],
                        [0.631, 0.631, 0.631],
                        [-0.631, -0.631, 0.631],
                        [-0.631, 0.631, -0.631],
                        [0.631, -0.631, -0.631]
                    ],
                    "rel_energy_kcal_mol": 0.4
                }
            ],
            "solvent": "DMSO-d6",
            "temperature_k": 298.15,
            "nuclei": ["1H", "13C"]
        }"#;
        let explicit_req: ForwardNmr3DRequestDto =
            serde_json::from_str(explicit_json).expect("deserialize explicit 3D conformer request");
        let explicit_res =
            tauri::async_runtime::block_on(nmr_predict_3d_forward_impl(&explicit_req, None, &v05))
                .expect("explicit 3D conformer forward NMR");
        assert!(explicit_res.ok);
        assert_eq!(explicit_res.conformer_count, 2);
        assert_eq!(explicit_res.solvent, "DMSO-d6");
        assert_eq!(explicit_res.conformer_weights.len(), 2);
        assert!(!explicit_res.shifts.is_empty());

        // Non-loopback, credentials, query, fragment, and protocol-relative `//` MUST fail!
        for bad_url in [
            "https://127.0.0.1:8765/predict",
            "http://example.com:8765/predict",
            "http://169.254.169.254:80/latest/meta-data",
            "http://user:pass@127.0.0.1:8765/predict",
            "http://127.0.0.1:8765/predict?x=1",
            "http://127.0.0.1:8765/predict#frag",
            "http://127.0.0.1:8765//evil.com/predict",
            "http://127.1:8765/predict",
        ] {
            let bad_req = ForwardNmr3DRequestDto {
                sidecar_url: Some(bad_url.to_owned()),
                ..req.clone()
            };
            assert!(
                tauri::async_runtime::block_on(nmr_predict_3d_forward_impl(&bad_req, None, &v05))
                    .is_err(),
                "sidecar_url `{bad_url}` must be rejected"
            );
        }
    }

    #[test]
    fn v11_cmd5_async_sidecar_localhost_formal_charges_slow_drip_and_oversize() {
        tauri::async_runtime::block_on(async {
            let v05 = V05SessionState::new();

            // 1. Happy path over `http://localhost:<port>/predict` (dual-stack loopback pinning)
            //    with charged acetate `CC(=O)[O-]` proving real formal_charge (-1) is forwarded
            //    and ZERO Tokio runtime panics occur.
            let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback sidecar");
            let port = listener.local_addr().unwrap().port();
            let server = thread::spawn(move || {
                let (mut stream, _) = listener.accept().expect("accept sidecar request");
                let body = read_http_request_body(&mut stream);
                let parsed: serde_json::Value =
                    serde_json::from_slice(&body).expect("valid sidecar request JSON");
                let request_id = parsed["request_id"]
                    .as_str()
                    .expect("request_id present")
                    .to_owned();
                let atoms = parsed["atoms"].as_array().expect("atoms array");
                let has_neg_oxygen = atoms.iter().any(|a| {
                    a["element"].as_str() == Some("O") && a["formal_charge"].as_i64() == Some(-1)
                });
                assert!(
                    has_neg_oxygen,
                    "sidecar request must carry real formal_charge=-1 for acetate oxygen, got {atoms:?}"
                );
                let h_index = atoms
                    .iter()
                    .position(|a| a["element"].as_str() == Some("H"))
                    .expect("at least one H atom");
                let resp_json = format!(
                    r#"{{"protocol":"{SIDECAR_PROTOCOL}","request_id":"{request_id}","model":"test-ml-3d","shifts":[{{"atom_index":{h_index},"nucleus":"1H","shift_ppm":1.91,"uncertainty_ppm":0.08}}],"couplings":[]}}"#
                );
                let http = format!(
                    "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
                    resp_json.len(),
                    resp_json
                );
                stream.write_all(http.as_bytes()).expect("write response");
                let _ = stream.flush();
            });

            let ok_req = ForwardNmr3DRequestDto {
                smiles: Some("CC(=O)[O-]".to_owned()),
                sidecar_url: Some(format!("http://localhost:{port}/predict")),
                max_conformers: Some(2),
                seed: Some(42),
                atoms: None,
                bonds: None,
                conformers: None,
                temperature_k: Some(298.15),
                solvent: Some("D2O".to_owned()),
                nuclei: Some(vec![Nucleus3D::H1, Nucleus3D::C13]),
                include_couplings: Some(false),
                include_per_conformer: Some(false),
                timeout_ms: Some(5_000),
            };
            let ok_res = nmr_predict_3d_forward_impl(&ok_req, None, &v05)
                .await
                .expect("async localhost sidecar prediction");
            server.join().expect("sidecar server thread clean");
            assert!(ok_res.ok);
            assert!(ok_res.used_sidecar, "expected sidecar success, err={:?}", ok_res.sidecar_error);
            assert!(ok_res.sidecar_error.is_none());
            assert_eq!(ok_res.solvent, "D2O");
            assert_eq!(ok_res.sidecar.as_ref().unwrap().model, "test-ml-3d");

            // 1b. Dual-stack IPv6 loopback check via `http://localhost:<port>/predict` when
            //     the host has IPv6 loopback `[::1]` enabled and `localhost` resolves to `[::1]`.
            if let Ok(v6_listener) = TcpListener::bind("[::1]:0") {
                let v6_port = v6_listener.local_addr().unwrap().port();
                let localhost_has_v6 = ("localhost", v6_port)
                    .to_socket_addrs()
                    .ok()
                    .is_some_and(|iter| iter.into_iter().any(|a| a.is_ipv6()));
                if localhost_has_v6 {
                    let v6_server = thread::spawn(move || {
                        let (mut stream, _) = v6_listener.accept().expect("accept IPv6 sidecar");
                        let body = read_http_request_body(&mut stream);
                        let parsed: serde_json::Value =
                            serde_json::from_slice(&body).expect("valid IPv6 sidecar JSON");
                        let request_id = parsed["request_id"].as_str().unwrap().to_owned();
                        let h_index = parsed["atoms"]
                            .as_array()
                            .unwrap()
                            .iter()
                            .position(|a| a["element"].as_str() == Some("H"))
                            .unwrap();
                        let resp_json = format!(
                            r#"{{"protocol":"{SIDECAR_PROTOCOL}","request_id":"{request_id}","model":"test-v6","shifts":[{{"atom_index":{h_index},"nucleus":"1H","shift_ppm":1.91}}],"couplings":[]}}"#
                        );
                        let http = format!(
                            "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
                            resp_json.len(),
                            resp_json
                        );
                        let _ = stream.write_all(http.as_bytes());
                        let _ = stream.flush();
                    });
                    let v6_req = ForwardNmr3DRequestDto {
                        sidecar_url: Some(format!("http://localhost:{v6_port}/predict")),
                        ..ok_req.clone()
                    };
                    let v6_res = nmr_predict_3d_forward_impl(&v6_req, None, &v05)
                        .await
                        .expect("IPv6 localhost sidecar");
                    v6_server.join().expect("IPv6 server clean");
                    assert!(
                        v6_res.used_sidecar,
                        "expected IPv6 localhost sidecar success, err={:?}",
                        v6_res.sidecar_error
                    );
                }
            }

            // 2. Slow-drip server: sends HTTP 200 headers immediately, then drips 1 byte every
            //    40 ms for 2 seconds. Single cumulative timeout (200 ms) MUST terminate early.
            let slow_listener = TcpListener::bind("127.0.0.1:0").expect("bind slow-drip server");
            let slow_port = slow_listener.local_addr().unwrap().port();
            let slow_server = thread::spawn(move || {
                let (mut stream, _) = slow_listener.accept().expect("accept slow request");
                let _ = read_http_request_body(&mut stream);
                let _ = stream.write_all(
                    b"HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nTransfer-Encoding: chunked\r\n\r\n",
                );
                let _ = stream.flush();
                for _ in 0..50 {
                    thread::sleep(Duration::from_millis(40));
                    if stream.write_all(b"1\r\n \r\n").is_err() || stream.flush().is_err() {
                        break;
                    }
                }
            });

            let slow_req = ForwardNmr3DRequestDto {
                smiles: Some("CCO".to_owned()),
                sidecar_url: Some(format!("http://127.0.0.1:{slow_port}/predict")),
                max_conformers: Some(1),
                seed: Some(42),
                atoms: None,
                bonds: None,
                conformers: None,
                temperature_k: Some(298.15),
                solvent: Some("CDCl3".to_owned()),
                nuclei: Some(vec![Nucleus3D::H1]),
                include_couplings: Some(false),
                include_per_conformer: Some(false),
                timeout_ms: Some(200),
            };
            let t0 = Instant::now();
            let slow_res = nmr_predict_3d_forward_impl(&slow_req, None, &v05)
                .await
                .expect("slow-drip sidecar falls back to built-in report");
            let slow_elapsed = t0.elapsed();
            assert!(slow_res.ok);
            assert!(!slow_res.used_sidecar);
            assert!(slow_res.sidecar.is_none());
            let slow_err = slow_res
                .sidecar_error
                .as_deref()
                .expect("slow-drip timeout recorded in sidecar_error");
            assert!(
                slow_err.contains("timed out"),
                "expected cumulative timeout message, got `{slow_err}`"
            );
            assert!(
                slow_elapsed < Duration::from_millis(1_500),
                "cumulative timeout failed to abort slow-drip response promptly ({slow_elapsed:?})"
            );
            let _ = slow_server.join();

            // 3. Oversized streaming chunked response (> 8 MiB without Content-Length) MUST be
            //    rejected immediately while streaming chunks.
            let big_listener = TcpListener::bind("127.0.0.1:0").expect("bind oversize server");
            let big_port = big_listener.local_addr().unwrap().port();
            let big_server = thread::spawn(move || {
                let (mut stream, _) = big_listener.accept().expect("accept oversize request");
                let _ = read_http_request_body(&mut stream);
                let _ = stream.write_all(
                    b"HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nTransfer-Encoding: chunked\r\n\r\n",
                );
                let chunk_data = vec![b' '; 65_536];
                let chunk_hdr = format!("{:x}\r\n", chunk_data.len());
                let target_chunks = (MAX_SIDECAR_PAYLOAD_BYTES / chunk_data.len()) + 4;
                for _ in 0..target_chunks {
                    if stream.write_all(chunk_hdr.as_bytes()).is_err()
                        || stream.write_all(&chunk_data).is_err()
                        || stream.write_all(b"\r\n").is_err()
                    {
                        break;
                    }
                }
                let _ = stream.write_all(b"0\r\n\r\n");
            });

            let big_req = ForwardNmr3DRequestDto {
                sidecar_url: Some(format!("http://127.0.0.1:{big_port}/predict")),
                timeout_ms: Some(5_000),
                ..slow_req
            };
            let big_res = nmr_predict_3d_forward_impl(&big_req, None, &v05)
                .await
                .expect("oversize sidecar falls back to built-in report");
            let _ = big_server.join();
            assert!(big_res.ok);
            assert!(!big_res.used_sidecar);
            assert!(big_res.sidecar.is_none());
            let big_err = big_res
                .sidecar_error
                .as_deref()
                .expect("oversize error recorded in sidecar_error");
            assert!(
                big_err.contains("exceeded"),
                "expected payload size limit error, got `{big_err}`"
            );
        });
    }

    // -------------------------------------------------------------------------
    // Command 6: ms_build_covalent_adduct
    // -------------------------------------------------------------------------

    #[test]
    fn v11_cmd6_build_covalent_adduct_builtin_custom_and_wire_parity() {
        // Built-in DNA adduct (dG_N2 + acrolein).
        let req = AdductBuildRequestDto {
            nucleophile_id: "dG_N2".to_owned(),
            nucleophile_label: None,
            custom_nucleophile_formula: None,
            electrophile_id: "acrolein".to_owned(),
            electrophile_label: None,
            custom_electrophile_formula: None,
            mechanism: Some(AdductMechanismIdDto::MichaelAddition),
            leaving_group: None,
            stoichiometry: 1,
            max_isotope_offset: 8,
            charge_states: None,
        };
        let res = ms_build_covalent_adduct_impl(&req).expect("build dG_N2 + acrolein");
        assert!(res.ok);
        assert_eq!(res.adduct_formula_hill, "C13H17N5O5");
        assert_eq!(res.esi_ladder.len(), 8);
        assert!(!res.isotope_envelope.is_empty());
        assert_eq!(res.isotope_envelope[0].offset_label, "M");
        assert!(!res.diagnostic_fragments.is_empty());

        // Verify exact wire keys matching AdductomicsModal.tsx AdductBuildResult.
        let json = serde_json::to_string(&res).expect("serialize AdductBuildResultDto");
        assert!(json.contains("\"monoisotopic_neutral_mass\""));
        assert!(json.contains("\"average_molecular_weight\""));
        assert!(json.contains("\"esi_ladder\""));
        assert!(json.contains("\"isotope_envelope\""));
        assert!(json.contains("\"diagnostic_fragments\""));
        assert!(json.contains("\"polarity\":\"positive\""));
        assert!(json.contains("\"charge_state\":\"MH+\""));
        assert!(json.contains("\"charge_state\":\"M-H-\""));

        // Custom nucleophile + custom electrophile with leaving_group crosslink.
        let custom_req: AdductBuildRequestDto = serde_json::from_str(
            r#"{
                "nucleophile_id": "custom",
                "nucleophile_label": "PeptideX",
                "custom_nucleophile_formula": "C10H18N2O4S",
                "electrophile_id": "custom",
                "electrophile_label": "LinkerY",
                "custom_electrophile_formula": "C4H6O2",
                "mechanism": "leaving_group_crosslink",
                "leaving_group": "H2O",
                "stoichiometry": 1,
                "max_isotope_offset": 6
            }"#,
        )
        .expect("deserialize custom adduct request");
        let custom_res = ms_build_covalent_adduct_impl(&custom_req).expect("build custom adduct");
        assert!(custom_res.ok);
        assert_eq!(custom_res.adduct_formula_hill, "C14H22N2O5S");
        assert_eq!(custom_res.mechanism, AdductMechanismIdDto::Crosslink);

        // Stoichiometry 0 rejected.
        let bad_stoich = AdductBuildRequestDto {
            stoichiometry: 0,
            ..req
        };
        assert!(ms_build_covalent_adduct_impl(&bad_stoich).is_err());
    }

    // -------------------------------------------------------------------------
    // Command 7: ms_screen_mzml_adducts
    // -------------------------------------------------------------------------

    #[test]
    fn v11_cmd7_screen_mzml_adducts_tier1_active_and_path_validation() {
        let dir = TempDir::new("screen-mzml");
        let (mzml_path, spec) = build_synthetic_adduct_mzml(dir.path());
        let v05 = V05SessionState::new();

        // Screen directly via validated mzml_path using curated DNA adductome panel.
        let req = AdductScreenRequestDto {
            mzml_path: Some(mzml_path.to_string_lossy().into_owned()),
            polarity: AdductPolarityDto::Positive,
            ms1_ppm_tol: 5.0,
            ms2_ppm_tol: 15.0,
            min_isotope_cosine: 0.90,
            rt_window_min: Some(0.5),
            precursor_isolation_da: Some(1.0),
            min_ms1_intensity: Some(100.0),
            min_ms2_intensity: Some(0.0),
            charge_states: None,
            panel_id: Some(AdductPanelKind::DnaAdductome),
            targets: Vec::new(),
            custom_targets: Vec::new(),
        };
        let res = ms_screen_mzml_adducts_impl(&req, &v05).expect("screen mzML via panel");
        assert!(res.ok);
        assert!(!res.is_demo);
        assert!(res.tier1_confirmed_count >= 1);
        let top = &res.hits[0];
        assert_eq!(top.confidence_tier, AdductConfidenceTier::Tier1Confirmed);
        assert_eq!(top.adduct_formula_hill, spec.adduct_formula_hill);
        assert!(!top.matched_ms2_diagnostics.is_empty());

        // Wire JSON check against AdductomicsModal.tsx AdductScreenResult.
        let json = serde_json::to_string(&res).expect("serialize screen result");
        assert!(json.contains("\"tier1_confirmed\""));
        assert!(json.contains("\"polarity\":\"positive\""));
        assert!(json.contains("\"matched_ms2_diagnostics\""));
        assert!(json.contains("\"target_id\""));

        // Screen using active_mzml from V05SessionState with explicit AdductPanelTargetDto.
        let run = Arc::new(MzmlRun::read(&mzml_path).expect("read mzML"));
        let spectrum_count = run.spectra.len();
        v05.inner.lock().unwrap().active_mzml = Some(LoadedMzmlSession {
            source_path: mzml_path.clone(),
            run,
            streaming_indexed: false,
            total_spectrum_count: spectrum_count,
            pda_available: false,
        });
        let modal_req = AdductScreenRequestDto {
            mzml_path: None,
            polarity: AdductPolarityDto::Positive,
            ms1_ppm_tol: 5.0,
            ms2_ppm_tol: 15.0,
            min_isotope_cosine: 0.90,
            rt_window_min: None,
            precursor_isolation_da: None,
            min_ms1_intensity: None,
            min_ms2_intensity: None,
            charge_states: None,
            panel_id: None,
            targets: vec![AdductPanelTargetDto {
                target_id: "dna_adductome:dG_N2+acrolein".to_owned(),
                name: "dG-N2 + Acrolein".to_owned(),
                source_panel: Some("dna_adductome".to_owned()),
                nucleophile_id: "dG_N2".to_owned(),
                nucleophile_label: "dG-N2".to_owned(),
                electrophile_id: "acrolein".to_owned(),
                electrophile_label: "Acrolein".to_owned(),
                mechanism: Some(AdductMechanismIdDto::MichaelAddition),
                leaving_group: None,
                formula_hill: "C13H17N5O5".to_owned(),
                monoisotopic_neutral_mass: Some(spec.monoisotopic_neutral_mass),
                target_mz_pos: spec.mz_for(EsiChargeState::Protonated(1)),
                target_mz_neg: spec.mz_for(EsiChargeState::Deprotonated),
                diagnostic_neutral_losses_da: vec![116.047_344],
                diagnostic_product_ions_mz: vec![152.056_69],
                enabled: true,
            }],
            custom_targets: Vec::new(),
        };
        let active_res =
            ms_screen_mzml_adducts_impl(&modal_req, &v05).expect("screen active mzML");
        assert!(active_res.ok);
        assert_eq!(active_res.hits[0].target_id, "dna_adductome:dG_N2+acrolein");

        // Reject non-.mzML extension.
        let txt_path = dir.path().join("not_mzml.txt");
        fs::write(&txt_path, "hello").unwrap();
        let bad_ext = AdductScreenRequestDto {
            mzml_path: Some(txt_path.to_string_lossy().into_owned()),
            ..req.clone()
        };
        assert!(ms_screen_mzml_adducts_impl(&bad_ext, &v05).is_err());

        // P1-3 regression: reject symlink `spoof.mzML -> not_mzml.txt` AND symlinked parent dir.
        #[cfg(unix)]
        {
            let spoof_link = dir.path().join("spoof.mzML");
            std::os::unix::fs::symlink(&txt_path, &spoof_link).expect("create spoof.mzML symlink");
            let spoof_req = AdductScreenRequestDto {
                mzml_path: Some(spoof_link.to_string_lossy().into_owned()),
                ..req.clone()
            };
            let err = ms_screen_mzml_adducts_impl(&spoof_req, &v05).unwrap_err();
            assert!(
                err.contains("symbolic link"),
                "symlink spoof.mzML must be rejected, got `{err}`"
            );

            let sym_dir = dir.path().join("symdir");
            std::os::unix::fs::symlink(dir.path(), &sym_dir).expect("create symlinked parent dir");
            let sym_parent_req = AdductScreenRequestDto {
                mzml_path: Some(
                    sym_dir
                        .join("adduct_screen_sample.mzML")
                        .to_string_lossy()
                        .into_owned(),
                ),
                ..req.clone()
            };
            assert!(ms_screen_mzml_adducts_impl(&sym_parent_req, &v05).is_err());
        }

        // P1-3 regression: reject ADS `:` and trailing whitespace in mzml_path.
        let ads_req = AdductScreenRequestDto {
            mzml_path: Some(format!("{}:stream.mzML", mzml_path.display())),
            ..req.clone()
        };
        assert!(ms_screen_mzml_adducts_impl(&ads_req, &v05).is_err());

        let ws_req = AdductScreenRequestDto {
            mzml_path: Some(format!("{} ", mzml_path.display())),
            ..req
        };
        assert!(ms_screen_mzml_adducts_impl(&ws_req, &v05).is_err());

        // Reject > 256 candidates (distinct targets).
        let too_many_targets: Vec<AdductPanelTargetDto> = (0..=MAX_SCREEN_CANDIDATES)
            .map(|i| AdductPanelTargetDto {
                target_id: format!("t_{i}"),
                name: format!("Target {i}"),
                source_panel: Some("custom".to_owned()),
                nucleophile_id: "custom".to_owned(),
                nucleophile_label: "Custom".to_owned(),
                electrophile_id: "custom".to_owned(),
                electrophile_label: "Custom".to_owned(),
                mechanism: None,
                leaving_group: None,
                formula_hill: "C10H12O2".to_owned(),
                monoisotopic_neutral_mass: None,
                target_mz_pos: None,
                target_mz_neg: None,
                diagnostic_neutral_losses_da: Vec::new(),
                diagnostic_product_ions_mz: Vec::new(),
                enabled: true,
            })
            .collect();
        let cap_req = AdductScreenRequestDto {
            targets: too_many_targets,
            ..modal_req.clone()
        };
        assert!(ms_screen_mzml_adducts_impl(&cap_req, &v05).is_err());

        // P1-3 regression: 500 identical duplicate targets MUST be rejected fast BEFORE
        // entering the spec-building loop.
        let dup_targets: Vec<AdductPanelTargetDto> = (0..500)
            .map(|_| AdductPanelTargetDto {
                target_id: "dup_target".to_owned(),
                name: "Duplicate Adduct".to_owned(),
                source_panel: Some("custom".to_owned()),
                nucleophile_id: "custom".to_owned(),
                nucleophile_label: "Custom".to_owned(),
                electrophile_id: "custom".to_owned(),
                electrophile_label: "Custom".to_owned(),
                mechanism: None,
                leaving_group: None,
                formula_hill: "C50H80N10O12S2".to_owned(),
                monoisotopic_neutral_mass: None,
                target_mz_pos: None,
                target_mz_neg: None,
                diagnostic_neutral_losses_da: Vec::new(),
                diagnostic_product_ions_mz: Vec::new(),
                enabled: true,
            })
            .collect();
        let dup_req = AdductScreenRequestDto {
            targets: dup_targets,
            ..modal_req.clone()
        };
        let t_dup = Instant::now();
        let dup_err = ms_screen_mzml_adducts_impl(&dup_req, &v05).unwrap_err();
        assert!(
            dup_err.contains("exceeds maximum"),
            "expected pre-cap error, got `{dup_err}`"
        );
        assert!(
            t_dup.elapsed() < Duration::from_millis(100),
            "500-duplicate target DoS guard should fail fast (took {:?})",
            t_dup.elapsed()
        );

        // P1-3 regression: duplicate target_id within cap MUST be skipped by seen_ids BEFORE
        // invoking `target_dto_to_covalent_spec` (verified via sentinel invalid formula on dup).
        let mut dedup_targets = modal_req.targets.clone();
        dedup_targets.push(AdductPanelTargetDto {
            target_id: "dna_adductome:dG_N2+acrolein".to_owned(),
            name: "Duplicate skipped before parse".to_owned(),
            source_panel: Some("custom".to_owned()),
            nucleophile_id: "custom".to_owned(),
            nucleophile_label: "Custom".to_owned(),
            electrophile_id: "custom".to_owned(),
            electrophile_label: "Custom".to_owned(),
            mechanism: None,
            leaving_group: None,
            formula_hill: "NOT_A_VALID_FORMULA_$$$".to_owned(),
            monoisotopic_neutral_mass: None,
            target_mz_pos: None,
            target_mz_neg: None,
            diagnostic_neutral_losses_da: Vec::new(),
            diagnostic_product_ions_mz: Vec::new(),
            enabled: true,
        });
        let dedup_req = AdductScreenRequestDto {
            targets: dedup_targets,
            ..modal_req
        };
        let dedup_res = ms_screen_mzml_adducts_impl(&dedup_req, &v05)
            .expect("duplicate target_id must skip before spec construction");
        assert_eq!(dedup_res.candidates_screened, 1);
    }

    // -------------------------------------------------------------------------
    // Command 8: ai_verify_structure_25_gates
    // -------------------------------------------------------------------------

    #[test]
    fn v11_cmd8_verify_structure_25_gates_forward3d_enrichment_and_guards() {
        let req = CaseVerificationRequestDto {
            candidates: vec![
                CandidateProposal::new("cand_etoh", "Ethanol", "CCO"),
                CandidateProposal::new("cand_dme", "Dimethyl ether", "COC"),
            ],
            target_formula: Some("C2H6O".to_owned()),
            target_exact_mass_da: Some(46.041_865),
            hrms_ppm_tol: 5.0,
            max_rounds: 2,
            target_score: 0.85,
            min_confidence_margin: 0.0,
            use_forward_nmr_3d: true,
            sidecar_url: None,
            expected_net_charge: None,
            allow_radicals: None,
            allow_multi_component: None,
            require_defined_stereo: None,
            h1_integral_tolerance: None,
            observed: CaseObservedEvidenceDto {
                observed_1h_ppm: vec![1.24, 3.72],
                observed_13c_ppm: vec![18.4, 58.3],
                observed_3j_hz: vec![7.0],
                solvent: Some("CDCl3".to_owned()),
                observed_1h_integral_total: Some(5.0),
                h1_integral_tolerance: Some(1.0),
                expected_net_charge: Some(0),
                ..Default::default()
            },
        };
        let report =
            ai_verify_structure_25_gates_impl(&req, None, None).expect("25-gate verification");
        assert!(!report.rounds.is_empty());
        assert_eq!(report.ranked_candidates.len(), 2);
        // Ethanol (2 distinct 13C signals) passes G18; dimethyl ether (1 distinct 13C signal) fails G18.
        assert_eq!(report.ranked_candidates[0].id, "cand_etoh");
        assert_eq!(report.ranked_candidates[0].gate_report.failed_count, 0);
        assert!(report.ranked_candidates[0].forward_3d.is_some());
        let dme = report
            .ranked_candidates
            .iter()
            .find(|c| c.id == "cand_dme")
            .unwrap();
        assert_eq!(
            dme.gate_report.outcome(GateId::G18).unwrap().status,
            GateStatus::Fail
        );

        // Verify citations normalize 1D kinds to `"proton_1d"` / `"carbon_1d"`.
        let json = serde_json::to_string(&report).expect("serialize verification report");
        assert!(!json.contains("\"proton1_d\""));
        assert!(!json.contains("\"carbon1_d\""));

        // Verify omitted observed evidence enriches from active 1D snapshot without overriding.
        let omitted_req = CaseVerificationRequestDto {
            observed: CaseObservedEvidenceDto::default(),
            use_forward_nmr_3d: false,
            ..req.clone()
        };
        let snap_1d = Active1DCaseEvidenceSnapshot {
            observed_1h_ppm: vec![1.24, 3.72],
            observed_13c_ppm: vec![18.4, 58.3],
            solvent: Some("CDCl3".to_owned()),
        };
        let enriched = ai_verify_structure_25_gates_impl(&omitted_req, Some(&snap_1d), None)
            .expect("enriched 25-gate verification");
        assert_eq!(enriched.ranked_candidates[0].id, "cand_etoh");

        // Reject duplicate candidate IDs.
        let dup_req = CaseVerificationRequestDto {
            candidates: vec![
                CandidateProposal::new("same_id", "A", "CCO"),
                CandidateProposal::new("same_id", "B", "COC"),
            ],
            ..req.clone()
        };
        assert!(ai_verify_structure_25_gates_impl(&dup_req, None, None).is_err());

        // Reject max_rounds outside 1..=4.
        let bad_rounds = CaseVerificationRequestDto {
            max_rounds: 5,
            ..req.clone()
        };
        assert!(ai_verify_structure_25_gates_impl(&bad_rounds, None, None).is_err());

        // Reject > 64 candidates.
        let too_many = CaseVerificationRequestDto {
            candidates: (0..=MAX_COHORT_CANDIDATES)
                .map(|i| CandidateProposal::new(format!("c_{i}"), format!("C {i}"), "CCO"))
                .collect(),
            ..req.clone()
        };
        assert!(ai_verify_structure_25_gates_impl(&too_many, None, None).is_err());

        // Reject non-loopback sidecar_url.
        let bad_sidecar = CaseVerificationRequestDto {
            sidecar_url: Some("http://evil.example:8765/predict".to_owned()),
            ..req
        };
        assert!(ai_verify_structure_25_gates_impl(&bad_sidecar, None, None).is_err());
    }

    #[test]
    fn v11_wire_json_deserialization_exact_modal_payloads_and_guards() {
        // 1. Exact DftGiaoModal.tsx DftGiaoDeckRequest payload (with no smiles/conformers,
        //    pulling active compound from EngineCore + cached ETKDG conformer ensemble).
        let modal_deck_json = r#"{
            "title": "Ethanol",
            "engine": "xtb_crest",
            "preset": "mpw1pw91_6311g2dp_chcl3",
            "custom_level": null,
            "charge": 0,
            "multiplicity": 1,
            "nprocs": 4,
            "maxcore_mb": 2000,
            "compute_j_couplings": false,
            "nuclei": ["1H", "13C"],
            "boltzmann_window_kcal": 5.0
        }"#;
        let deck_req: DftGiaoDeckRequestDto =
            serde_json::from_str(modal_deck_json).expect("deserialize DftGiaoModal deck request");
        let v05 = V05SessionState::new();
        let active_target = ActiveDeckTargetSnapshot {
            compound_id: "comp_etoh".to_owned(),
            compound_label: "Ethanol".to_owned(),
            resolved_smiles: Some("CCO".to_owned()),
            explicit_smiles: false,
            canvas_non_empty: true,
        };
        let xtb_decks = nmr_generate_dft_deck_impl(&deck_req, Some(&active_target), &v05)
            .expect("xTB deck from active compound");
        assert!(xtb_decks.ok);
        assert!(xtb_decks.decks[0].file_name.ends_with(".xyz"));
        // Verify second call reuses cached conformer ensemble cleanly.
        assert!(v05.inner.lock().unwrap().conformer_cache.contains_key("compound:comp_etoh"));
        let xtb_decks_cached = nmr_generate_dft_deck_impl(&deck_req, Some(&active_target), &v05)
            .expect("xTB deck from cached conformer ensemble");
        assert_eq!(xtb_decks_cached.decks.len(), xtb_decks.decks.len());

        // 2. Exact DftGiaoModal.tsx DftGiaoParseRequest payload + 64 MiB batch DoS cap check.
        let batch_dos_req = DftGiaoParseRequestDto {
            conformer_outputs: vec![
                DftGiaoConformerInputDto {
                    conformer_id: Some("a".to_owned()),
                    label: "a.out".to_owned(),
                    content: "X".repeat(MAX_QM_OUTPUT_BYTES),
                    engine: Some(QmEngine::Orca),
                },
                DftGiaoConformerInputDto {
                    conformer_id: Some("b".to_owned()),
                    label: "b.out".to_owned(),
                    content: "Y".repeat(MAX_QM_OUTPUT_BYTES),
                    engine: Some(QmEngine::Orca),
                },
                DftGiaoConformerInputDto {
                    conformer_id: Some("c".to_owned()),
                    label: "c.out".to_owned(),
                    content: "Z".to_owned(),
                    engine: Some(QmEngine::Orca),
                },
            ],
            engine: None,
            preset: DftFunctionalPreset::Mpw1pw91_6311g2dp_Chcl3,
            temperature_k: 298.15,
            max_rel_energy_kcal_mol: None,
            energy_source: EnergySource::Auto,
            symmetry_groups: Vec::new(),
            nuclei: Vec::new(),
            custom_scaling: Vec::new(),
            experimental_shifts: Vec::new(),
            solvent_model: None,
            simulate_options: None,
        };
        let batch_err = nmr_parse_dft_boltzmann_impl(&batch_dos_req).unwrap_err();
        assert!(batch_err.contains("64 MiB"));

        // 3. Exact CaseVerificationModal.tsx CaseVerificationRequestDto payload where
        //    expected_net_charge / allow_radicals / allow_multi_component / require_defined_stereo /
        //    h1_integral_tolerance are nested inside `observed`.
        let modal_case_json = r#"{
            "candidates": [
                { "id": "c_salt", "label": "Acetate salt", "smiles": "CC(=O)[O-].[Na+]" }
            ],
            "target_formula": null,
            "target_exact_mass_da": null,
            "hrms_ppm_tol": 5.0,
            "max_rounds": 1,
            "use_forward_nmr_3d": false,
            "sidecar_url": null,
            "observed": {
                "observed_1h_ppm": [],
                "observed_13c_ppm": [],
                "observed_hsqc": [],
                "observed_hmbc": [],
                "observed_noesy": [],
                "observed_hrms_mh": null,
                "solvent": "D2O",
                "observed_1h_integral_total": null,
                "h1_integral_tolerance": 1.0,
                "observed_3j_hz": [],
                "expected_net_charge": 0,
                "allow_radicals": false,
                "allow_multi_component": true,
                "require_defined_stereo": false
            }
        }"#;
        let case_req: CaseVerificationRequestDto =
            serde_json::from_str(modal_case_json).expect("deserialize CaseVerificationModal payload");
        assert!(case_req.effective_allow_multi_component());
        let case_rep = ai_verify_structure_25_gates_impl(&case_req, None, None)
            .expect("verify multi-component salt with allow_multi_component=true");
        assert_eq!(
            case_rep.ranked_candidates[0]
                .gate_report
                .outcome(GateId::G10)
                .unwrap()
                .status,
            GateStatus::Pass
        );

        // 4. Valid loopback sidecar URL that is unreachable fails gracefully into `sidecar_error`
        //    while still returning the built-in 3D physics report.
        let unreachable_req = ForwardNmr3DRequestDto {
            smiles: Some("CCO".to_owned()),
            sidecar_url: Some("http://127.0.0.1:1/predict".to_owned()),
            max_conformers: Some(2),
            seed: Some(42),
            atoms: None,
            bonds: None,
            conformers: None,
            temperature_k: Some(298.15),
            solvent: Some("CDCl3".to_owned()),
            nuclei: Some(vec![Nucleus3D::H1]),
            include_couplings: Some(false),
            include_per_conformer: Some(false),
            timeout_ms: Some(1_000),
        };
        let sidecar_fallback = tauri::async_runtime::block_on(nmr_predict_3d_forward_impl(
            &unreachable_req,
            None,
            &v05,
        ))
        .expect("unreachable loopback sidecar falls back to built-in physics report");
        assert!(sidecar_fallback.ok);
        assert_eq!(sidecar_fallback.solvent, "CDCl3");
        assert!(!sidecar_fallback.shifts.is_empty());
        assert!(!sidecar_fallback.used_sidecar);
        assert!(sidecar_fallback.sidecar.is_none());
        assert!(sidecar_fallback.sidecar_error.is_some());
    }
}

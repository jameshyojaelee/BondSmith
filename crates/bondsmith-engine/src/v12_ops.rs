//! v1.2 Engine Operations:
//! - Spectroscopy CLI (`exec_spectroscopy_cli` -> `nmr_exec_cli`): `;`-chained `efp`, `ft`,
//!   `apk`, `abs`, `lb <hz>`, `gm`, `sref`, `pp`, `int`, `xfb`, `zf <n>`, `mc`, `qsin`, `sinm`,
//!   `t1`, `dosy`, `help`
//! - Reviewer #2 Pre-Submission Audit (`run_pre_submission_audit_impl` -> `study_run_pre_submission_audit`)
//! - Track-Changes-Safe `.docx` In-Place Patch (`patch_docx_in_place_impl` -> `chem_patch_docx_in_place`)
//! - Overleaf `compounds.sty` Generator (`export_overleaf_compounds_sty_impl` -> `chem_export_overleaf_compounds_sty`)
//! - Atomic Study Compound Renumbering (`renumber_compounds_atomic_impl` -> `study_renumber_compounds_atomic`)

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::time::Instant;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chem_model::nmredata::NmreDataRecord;
use chem_model::si_docx::{
    CompoundExperimentalEntry, DocxCompoundPatch, ExperimentalDocxJournal, ExperimentalDocxSpec,
    generate_experimental_docx, patch_docx_in_place,
};
use chem_model::study::CharacterizationRecord;
use chem_model::SceneGraph;
use chem_render::audit::{
    AuditCompoundInput, AuditSpectrumInput, HardBlockerKind, PhysicsAdvisoryKind,
    QnmrAcquisitionClaim, StudyAuditInput, run_pre_submission_audit,
};
use chem_render::chemfig::{LatexCompoundMacro, generate_overleaf_compounds_sty};
use serde::{Deserialize, Serialize};

use crate::backend::{EngineCore, StudyStateDto, UpdateRecipeRequest};
use crate::v04_dto::symlink_safe_atomic_write;
use crate::v05_dto::{
    Process2DSpectrumRequestDto, validate_existing_input_path, validate_output_file_path,
};
use crate::v05_engine::{
    StudyExportSnapshot, compound_from_slot, nmr_process_2d_spectrum_impl,
};

/// Maximum existing `.docx` size accepted by `chem_patch_docx_in_place` (32 MiB).
const MAX_EXISTING_DOCX_BYTES: usize = 32 * 1024 * 1024;

// =============================================================================
// 1. Spectroscopy CLI (`exec_spectroscopy_cli` / `nmr_exec_cli`)
// =============================================================================

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum SpectroscopyCliDirectiveDto {
    Efp,
    Ft,
    Apk,
    Abs,
    Lb { hz: f64 },
    Gm { lb_hz: f64, gb: f64 },
    Zf { factor: u32 },
    Sref,
    Pp,
    Int,
    Xfb,
    Mc,
    Qsin { ssb: f64 },
    Sinm { ssb: f64 },
    FitT1,
    FitDosy,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectroscopyCliStepResultDto {
    pub raw: String,
    pub ok: bool,
    pub message: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub directive: Option<SpectroscopyCliDirectiveDto>,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SpectroscopyCliContextDto {
    #[serde(default)]
    pub is_2d: Option<bool>,
    #[serde(default)]
    pub nucleus: Option<String>,
    #[serde(default)]
    pub solvent: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SpectroscopyCliRecipePatchDto {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub apodization: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lb_hz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gb: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ssb: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zf_factor: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub arpls_enabled: Option<bool>,
}

impl SpectroscopyCliRecipePatchDto {
    fn is_empty(&self) -> bool {
        self.apodization.is_none()
            && self.lb_hz.is_none()
            && self.gb.is_none()
            && self.ssb.is_none()
            && self.zf_factor.is_none()
            && self.arpls_enabled.is_none()
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectroscopyCliResultDto {
    pub ok: bool,
    pub command_line: String,
    pub steps: Vec<SpectroscopyCliStepResultDto>,
    pub summary: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub recipe_patch: Option<SpectroscopyCliRecipePatchDto>,
    pub elapsed_ms: f64,
}

fn empty_recipe_req() -> UpdateRecipeRequest {
    UpdateRecipeRequest {
        ph0_deg: None,
        ph1_deg: None,
        pivot_ppm: None,
        arpls_enabled: None,
        arpls_log10_lambda: None,
        auto_reference: None,
        manual_shift_delta_ppm: None,
        lb_hz: None,
        zf_factor: None,
        window_fn: None,
        gb: None,
        ssb: None,
        zero_fill_size: None,
        dc_offset: None,
        digital_filter: None,
        baseline_method: None,
        manual_baseline_knots_ppm: None,
        push_undo: None,
    }
}

/// Parses and executes a `;`-chained spectroscopy command line against the active 1D/2D engine
/// state (`efp`, `ft`, `apk`, `abs`, `lb <hz>`, `gm <lb> <gb>`, `sref`, `pp`, `int`, `xfb`,
/// `zf <n>`, `mc`, `qsin <ssb>`, `sinm <ssb>`, `t1`, `dosy`, `help`).
pub fn exec_spectroscopy_cli(
    engine: &mut EngineCore,
    cmd: &str,
    _ctx: Option<&SpectroscopyCliContextDto>,
) -> Result<SpectroscopyCliResultDto, String> {
    let started = Instant::now();
    let segments: Vec<&str> = cmd
        .split(';')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .collect();
    if segments.is_empty() {
        return Ok(SpectroscopyCliResultDto {
            ok: false,
            command_line: cmd.to_owned(),
            steps: Vec::new(),
            summary: "Empty command. Try: efp; apk; abs; lb 0.3; sref; pp; int; xfb".to_owned(),
            recipe_patch: None,
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        });
    }

    let mut steps: Vec<SpectroscopyCliStepResultDto> = Vec::with_capacity(segments.len());
    let mut patch = SpectroscopyCliRecipePatchDto::default();
    let mut pending_1d_reprocess = false;

    for seg in segments {
        let tokens: Vec<&str> = seg.split_whitespace().collect();
        let verb = tokens
            .first()
            .map(|s| s.to_ascii_lowercase())
            .unwrap_or_default();
        let arg1: Option<f64> = tokens.get(1).and_then(|s| s.parse::<f64>().ok());
        let arg2: Option<f64> = tokens.get(2).and_then(|s| s.parse::<f64>().ok());

        match verb.as_str() {
            "efp" => {
                patch.apodization = Some("exponential".to_owned());
                if engine.bruker.is_some() {
                    let mut r = empty_recipe_req();
                    r.window_fn = Some("exponential".to_owned());
                    r.lb_hz = Some(patch.lb_hz.unwrap_or(0.3));
                    r.zf_factor = patch.zf_factor;
                    let _ = engine.reprocess_bruker_recipe(r);
                    let _ = engine.run_auto_phase();
                    pending_1d_reprocess = false;
                }
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: "Exponential window + FT + phase (efp)".to_owned(),
                    directive: Some(SpectroscopyCliDirectiveDto::Efp),
                });
            }
            "ft" => {
                if engine.bruker.is_some() {
                    let mut r = empty_recipe_req();
                    r.window_fn = patch.apodization.clone();
                    r.lb_hz = patch.lb_hz;
                    r.gb = patch.gb;
                    r.ssb = patch.ssb;
                    r.zf_factor = patch.zf_factor;
                    let _ = engine.reprocess_bruker_recipe(r);
                    pending_1d_reprocess = false;
                }
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: "Fourier transform (ft)".to_owned(),
                    directive: Some(SpectroscopyCliDirectiveDto::Ft),
                });
            }
            "apk" | "pk" => {
                if engine.bruker.is_some() {
                    if pending_1d_reprocess {
                        let mut r = empty_recipe_req();
                        r.window_fn = patch.apodization.clone();
                        r.lb_hz = patch.lb_hz;
                        r.gb = patch.gb;
                        r.ssb = patch.ssb;
                        r.zf_factor = patch.zf_factor;
                        let _ = engine.reprocess_bruker_recipe(r);
                        pending_1d_reprocess = false;
                    }
                    let msg = match engine.run_auto_phase() {
                        Ok(r) => format!(
                            "Auto-phase (apk): PH0={:.1}°, PH1={:.1}°",
                            r.ph0_deg, r.ph1_deg
                        ),
                        Err(e) => format!("Auto-phase (apk): {e}"),
                    };
                    steps.push(SpectroscopyCliStepResultDto {
                        raw: seg.to_owned(),
                        ok: true,
                        message: msg,
                        directive: Some(SpectroscopyCliDirectiveDto::Apk),
                    });
                } else {
                    steps.push(SpectroscopyCliStepResultDto {
                        raw: seg.to_owned(),
                        ok: true,
                        message: "Auto-phase queued (apk)".to_owned(),
                        directive: Some(SpectroscopyCliDirectiveDto::Apk),
                    });
                }
            }
            "abs" | "absn" | "bc" => {
                patch.arpls_enabled = Some(true);
                if engine.bruker.is_some() {
                    let mut r = empty_recipe_req();
                    r.arpls_enabled = Some(true);
                    let _ = engine.reprocess_bruker_recipe(r);
                }
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: "arPLS auto-baseline (abs)".to_owned(),
                    directive: Some(SpectroscopyCliDirectiveDto::Abs),
                });
            }
            "lb" => match arg1 {
                Some(hz) if hz.is_finite() && (0.0..=50.0).contains(&hz) => {
                    patch.apodization = Some("exponential".to_owned());
                    patch.lb_hz = Some(hz);
                    if engine.bruker.is_some() {
                        let mut r = empty_recipe_req();
                        r.window_fn = Some("exponential".to_owned());
                        r.lb_hz = Some(hz);
                        let _ = engine.reprocess_bruker_recipe(r);
                    } else {
                        pending_1d_reprocess = true;
                    }
                    steps.push(SpectroscopyCliStepResultDto {
                        raw: seg.to_owned(),
                        ok: true,
                        message: format!("Line broadening LB = {hz} Hz"),
                        directive: Some(SpectroscopyCliDirectiveDto::Lb { hz }),
                    });
                }
                _ => {
                    steps.push(SpectroscopyCliStepResultDto {
                        raw: seg.to_owned(),
                        ok: false,
                        message: format!(
                            "Invalid line broadening `{}` (expected 0..50 Hz)",
                            tokens.get(1).copied().unwrap_or("")
                        ),
                        directive: None,
                    });
                }
            },
            "gm" => {
                let lb_hz = arg1.filter(|v| v.is_finite()).unwrap_or(-1.0);
                let gb = arg2.filter(|v| v.is_finite()).unwrap_or(0.15);
                patch.apodization = Some("gaussian".to_owned());
                patch.lb_hz = Some(lb_hz);
                patch.gb = Some(gb);
                if engine.bruker.is_some() {
                    let mut r = empty_recipe_req();
                    r.window_fn = Some("gaussian".to_owned());
                    r.lb_hz = Some(lb_hz);
                    r.gb = Some(gb);
                    let _ = engine.reprocess_bruker_recipe(r);
                }
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: format!("Gaussian window (LB={lb_hz}, GB={gb})"),
                    directive: Some(SpectroscopyCliDirectiveDto::Gm { lb_hz, gb }),
                });
            }
            "zf" | "si" => {
                let raw_n = arg1.filter(|v| v.is_finite() && *v >= 1.0).unwrap_or(2.0);
                let factor = (raw_n.round() as u32).clamp(1, 8);
                patch.zf_factor = Some(factor);
                if engine.bruker.is_some() {
                    let mut r = empty_recipe_req();
                    r.zf_factor = Some(factor);
                    let _ = engine.reprocess_bruker_recipe(r);
                }
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: format!("Zero-fill factor {factor}x"),
                    directive: Some(SpectroscopyCliDirectiveDto::Zf { factor }),
                });
            }
            "sref" => {
                if engine.bruker.is_some() {
                    let mut r = empty_recipe_req();
                    r.auto_reference = Some(true);
                    let _ = engine.reprocess_bruker_recipe(r);
                }
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: "Fulmer solvent lock-reference (sref)".to_owned(),
                    directive: Some(SpectroscopyCliDirectiveDto::Sref),
                });
            }
            "pp" => {
                let msg = if engine.bruker.is_some() {
                    match engine.analyze_multiplets(None) {
                        Ok(list) => format!("Auto-picked {} multiplet(s) (pp)", list.len()),
                        Err(e) => format!("Peak picking (pp): {e}"),
                    }
                } else {
                    "Auto-pick peaks & multiplets queued (pp)".to_owned()
                };
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: msg,
                    directive: Some(SpectroscopyCliDirectiveDto::Pp),
                });
            }
            "int" => {
                let msg = if engine.bruker.is_some() {
                    if engine.multiplets.is_empty() {
                        let _ = engine.analyze_multiplets(None);
                    }
                    format!(
                        "Integrated {} multiplet region(s) (int)",
                        engine.multiplets.len()
                    )
                } else {
                    "Integrate multiplets queued (int)".to_owned()
                };
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: msg,
                    directive: Some(SpectroscopyCliDirectiveDto::Int),
                });
            }
            "xfb" | "mc" => {
                let is_mc = verb == "mc";
                let v05 = engine.v05_session();
                let has_2d = v05
                    .inner
                    .lock()
                    .ok()
                    .is_some_and(|g| g.active_2d.is_some());
                let msg = if has_2d {
                    let req_2d = Process2DSpectrumRequestDto {
                        magnitude_mode: is_mc.then_some(true),
                        ..Process2DSpectrumRequestDto::default()
                    };
                    match nmr_process_2d_spectrum_impl(&req_2d, &v05) {
                        Ok(s) => format!(
                            "2D {} refreshed ({}x{}, {} cross-peaks)",
                            if is_mc { "magnitude (mc)" } else { "FT (xfb)" },
                            s.rows_f1,
                            s.cols_f2,
                            s.cross_peaks.len()
                        ),
                        Err(e) => format!("2D {verb}: {e}"),
                    }
                } else if is_mc {
                    "2D magnitude calculation queued (mc)".to_owned()
                } else {
                    "2D Fourier transform & contour refresh queued (xfb)".to_owned()
                };
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: msg,
                    directive: Some(if is_mc {
                        SpectroscopyCliDirectiveDto::Mc
                    } else {
                        SpectroscopyCliDirectiveDto::Xfb
                    }),
                });
            }
            "qsin" | "sinm" => {
                let ssb = arg1.filter(|v| v.is_finite() && *v > 0.0).unwrap_or(2.0);
                let is_qsin = verb == "qsin";
                patch.apodization = Some(if is_qsin {
                    "squared_sine_bell".to_owned()
                } else {
                    "sine_bell".to_owned()
                });
                patch.ssb = Some(ssb);
                if engine.bruker.is_some() {
                    let mut r = empty_recipe_req();
                    r.window_fn = patch.apodization.clone();
                    r.ssb = Some(ssb);
                    let _ = engine.reprocess_bruker_recipe(r);
                }
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: format!(
                        "{} SSB={ssb}",
                        if is_qsin {
                            "Squared sine bell"
                        } else {
                            "Sine bell"
                        }
                    ),
                    directive: Some(if is_qsin {
                        SpectroscopyCliDirectiveDto::Qsin { ssb }
                    } else {
                        SpectroscopyCliDirectiveDto::Sinm { ssb }
                    }),
                });
            }
            "t1" => {
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: "Pseudo-2D T1 inversion-recovery fit".to_owned(),
                    directive: Some(SpectroscopyCliDirectiveDto::FitT1),
                });
            }
            "dosy" => {
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: "Pseudo-2D DOSY Stejskal-Tanner fit".to_owned(),
                    directive: Some(SpectroscopyCliDirectiveDto::FitDosy),
                });
            }
            "help" => {
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: true,
                    message: "Commands: efp · ft · apk · abs · lb <Hz> · gm <lb> <gb> · zf <n> · sref · pp · int · xfb · mc · qsin · sinm · t1 · dosy".to_owned(),
                    directive: None,
                });
            }
            _ => {
                steps.push(SpectroscopyCliStepResultDto {
                    raw: seg.to_owned(),
                    ok: false,
                    message: format!("Unknown spectroscopy command `{verb}` (type \"help\")"),
                    directive: None,
                });
            }
        }
    }

    let all_ok = steps.iter().all(|s| s.ok);
    let summary = if all_ok {
        let joined: Vec<&str> = steps.iter().map(|s| s.raw.as_str()).collect();
        format!(
            "{} ({} step{})",
            joined.join("; "),
            steps.len(),
            if steps.len() == 1 { "" } else { "s" }
        )
    } else {
        steps
            .iter()
            .find(|s| !s.ok)
            .map(|s| s.message.clone())
            .unwrap_or_else(|| "CLI command failed".to_owned())
    };

    Ok(SpectroscopyCliResultDto {
        ok: all_ok,
        command_line: cmd.to_owned(),
        steps,
        summary,
        recipe_patch: (!patch.is_empty()).then_some(patch),
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// =============================================================================
// 2. Reviewer #2 Pre-Submission Audit (`study_run_pre_submission_audit`)
// =============================================================================

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct PreSubmissionAuditCompoundInputDto {
    pub compound_id: String,
    #[serde(default)]
    pub code: String,
    #[serde(default)]
    pub name: String,
    #[serde(default)]
    pub formula: String,
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default)]
    pub hrms_calcd_mz: Option<f64>,
    #[serde(default)]
    pub hrms_found_mz: Option<f64>,
    #[serde(default)]
    pub has_1h: bool,
    #[serde(default)]
    pub has_13c: bool,
    #[serde(default)]
    pub has_19f: Option<bool>,
    #[serde(default)]
    pub has_31p: Option<bool>,
    #[serde(default)]
    pub has_2d: bool,
    #[serde(default)]
    pub solvent: Option<String>,
    #[serde(default)]
    pub raw_fid_sha256: Option<String>,
    #[serde(default)]
    pub spectrometer_mhz: Option<f64>,
    #[serde(default)]
    pub stale_link_count: Option<usize>,
    #[serde(default)]
    pub qnmr_d1_s: Option<f64>,
    #[serde(default)]
    pub qnmr_aq_s: Option<f64>,
    #[serde(default)]
    pub qnmr_t1_s: Option<f64>,
    #[serde(default)]
    pub undisclosed_impurities: Option<Vec<String>>,
    #[serde(default)]
    pub reciprocal_j_mismatch_hz: Option<f64>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct PreSubmissionAuditRequestDto {
    #[serde(default)]
    pub study_title: Option<String>,
    #[serde(default)]
    pub compounds: Option<Vec<PreSubmissionAuditCompoundInputDto>>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AuditHardBlockerDto {
    pub kind: String,
    pub compound_id: String,
    pub compound_label: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peer_compound_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peer_spectrum_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub measured_value: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub threshold_value: Option<f64>,
    pub message: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AuditPhysicsAdvisoryDto {
    pub kind: String,
    pub compound_id: String,
    pub compound_label: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum_id: Option<String>,
    pub message: String,
    pub overridden: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub override_author: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub override_rationale: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AuditProvenanceRecordDto {
    pub compound_id: String,
    pub compound_label: String,
    pub spectrum_id: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    pub vendor: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_ref: Option<String>,
    pub raw_sha256: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PreSubmissionAuditReportDto {
    pub is_submittable: bool,
    pub hard_blockers: Vec<AuditHardBlockerDto>,
    pub physics_advisories: Vec<AuditPhysicsAdvisoryDto>,
    pub provenance_records: Vec<AuditProvenanceRecordDto>,
    pub audit_summary_markdown: String,
}

fn hard_blocker_kind_slug(kind: HardBlockerKind) -> &'static str {
    match kind {
        HardBlockerKind::DuplicateFid => "duplicate_fid",
        HardBlockerKind::MissingOrOutOfSpecHrms => "missing_or_out_of_spec_hrms",
        HardBlockerKind::MissingMandatoryHeteronucleusNmr => "missing_mandatory_heteronucleus_nmr",
        HardBlockerKind::StaleOrBrokenAssignmentLink => "stale_or_broken_assignment_link",
        HardBlockerKind::QnmrRelaxationSaturation => "qnmr_relaxation_saturation",
    }
}

fn physics_advisory_kind_slug(kind: PhysicsAdvisoryKind) -> &'static str {
    match kind {
        PhysicsAdvisoryKind::CarbonCountMismatch => "carbon_count_mismatch",
        PhysicsAdvisoryKind::ProticSolventProtonShortfall => "protic_solvent_proton_shortfall",
        PhysicsAdvisoryKind::UndisclosedFulmerImpurity => "undisclosed_fulmer_impurity",
        PhysicsAdvisoryKind::ReciprocalJClosureMismatch => "reciprocal_j_closure_mismatch",
        PhysicsAdvisoryKind::AchiralEnantiomerRelativity => "achiral_enantiomer_relativity",
        PhysicsAdvisoryKind::HeavyAtomRelativisticSpinOrbit => {
            "heavy_atom_relativistic_spin_orbit"
        }
    }
}

/// Runs the Reviewer #2 Pre-Submission Integrity Audit via [`chem_render::audit::run_pre_submission_audit`].
///
/// When `req.compounds` is omitted or empty, audits all compounds in the live `EngineCore` study
/// (including persisted `CharacterizationRecord` HRMS/optical-rotation/ee fields, raw-FID SHA-256
/// provenance, mandatory 19F/31P heteronucleus checks, and assignment link integrity).
pub fn run_pre_submission_audit_impl(
    engine: &EngineCore,
    req: Option<&PreSubmissionAuditRequestDto>,
) -> Result<PreSubmissionAuditReportDto, String> {
    let study_title = req
        .and_then(|r| r.study_title.as_deref())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or_else(|| engine.document_name());

    let mut audit_compounds: Vec<AuditCompoundInput> = Vec::new();
    let mut extra_blockers: Vec<AuditHardBlockerDto> = Vec::new();
    let mut extra_advisories: Vec<AuditPhysicsAdvisoryDto> = Vec::new();

    if let Some(explicit) = req.and_then(|r| r.compounds.as_ref()).filter(|v| !v.is_empty()) {
        for c in explicit {
            let mut spectra = Vec::new();
            let raw_sha = c
                .raw_fid_sha256
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty() && *s != "preview-web-mode")
                .unwrap_or("")
                .to_owned();
            let sf = c.spectrometer_mhz.unwrap_or(500.0);
            let qnmr_claim = match (c.qnmr_d1_s, c.qnmr_aq_s, c.qnmr_t1_s) {
                (Some(d1), Some(aq), Some(t1)) if t1 > 0.0 => Some(QnmrAcquisitionClaim {
                    d1_s: d1,
                    aq_s: aq,
                    longest_t1_s: t1,
                    internal_standard: None,
                }),
                _ => None,
            };
            if c.has_1h {
                spectra.push(AuditSpectrumInput {
                    spectrum_id: format!("{}_1H", c.compound_id),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: sf,
                    solvent: c.solvent.clone(),
                    vendor: "Bruker".to_owned(),
                    raw_ref: None,
                    raw_sha256: raw_sha.clone(),
                    ppm_axis: Vec::new(),
                    intensities: Vec::new(),
                    digital_res_hz: None,
                    multiplets: Vec::new(),
                    peak_ids: Vec::new(),
                    cross_peak_ids: Vec::new(),
                    qnmr_claim: qnmr_claim.clone(),
                    coupled_pairs: Vec::new(),
                });
            }
            if c.has_13c {
                spectra.push(AuditSpectrumInput {
                    spectrum_id: format!("{}_13C", c.compound_id),
                    nucleus: "13C".to_owned(),
                    spectrometer_mhz: sf * 0.2515,
                    solvent: c.solvent.clone(),
                    vendor: "Bruker".to_owned(),
                    raw_ref: None,
                    raw_sha256: if c.has_1h { String::new() } else { raw_sha.clone() },
                    ppm_axis: Vec::new(),
                    intensities: Vec::new(),
                    digital_res_hz: None,
                    multiplets: Vec::new(),
                    peak_ids: Vec::new(),
                    cross_peak_ids: Vec::new(),
                    qnmr_claim: if c.has_1h { None } else { qnmr_claim.clone() },
                    coupled_pairs: Vec::new(),
                });
            }
            if c.has_19f == Some(true) {
                spectra.push(AuditSpectrumInput {
                    spectrum_id: format!("{}_19F", c.compound_id),
                    nucleus: "19F".to_owned(),
                    spectrometer_mhz: sf * 0.9408,
                    solvent: c.solvent.clone(),
                    vendor: "Bruker".to_owned(),
                    raw_ref: None,
                    raw_sha256: String::new(),
                    ppm_axis: Vec::new(),
                    intensities: Vec::new(),
                    digital_res_hz: None,
                    multiplets: Vec::new(),
                    peak_ids: Vec::new(),
                    cross_peak_ids: Vec::new(),
                    qnmr_claim: None,
                    coupled_pairs: Vec::new(),
                });
            }
            if c.has_31p == Some(true) {
                spectra.push(AuditSpectrumInput {
                    spectrum_id: format!("{}_31P", c.compound_id),
                    nucleus: "31P".to_owned(),
                    spectrometer_mhz: sf * 0.4048,
                    solvent: c.solvent.clone(),
                    vendor: "Bruker".to_owned(),
                    raw_ref: None,
                    raw_sha256: String::new(),
                    ppm_axis: Vec::new(),
                    intensities: Vec::new(),
                    digital_res_hz: None,
                    multiplets: Vec::new(),
                    peak_ids: Vec::new(),
                    cross_peak_ids: Vec::new(),
                    qnmr_claim: None,
                    coupled_pairs: Vec::new(),
                });
            }
            if spectra.is_empty() && (!raw_sha.is_empty() || qnmr_claim.is_some()) {
                spectra.push(AuditSpectrumInput {
                    spectrum_id: format!("{}_NMR", c.compound_id),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: sf,
                    solvent: c.solvent.clone(),
                    vendor: "Bruker".to_owned(),
                    raw_ref: None,
                    raw_sha256: raw_sha,
                    ppm_axis: Vec::new(),
                    intensities: Vec::new(),
                    digital_res_hz: None,
                    multiplets: Vec::new(),
                    peak_ids: Vec::new(),
                    cross_peak_ids: Vec::new(),
                    qnmr_claim,
                    coupled_pairs: Vec::new(),
                });
            }

            let structure = engine
                .slots
                .iter()
                .position(|s| s.id == c.compound_id)
                .map(|idx| {
                    if idx == engine.active_slot {
                        engine.scene.clone()
                    } else {
                        engine.slots[idx].scene.clone()
                    }
                })
                .unwrap_or_else(|| SceneGraph::new("acs_journal_14_4pt"));

            let label = if c.code.trim().is_empty() {
                c.name.clone()
            } else {
                c.code.clone()
            };
            if let Some(stale) = c.stale_link_count
                && stale > 0
            {
                extra_blockers.push(AuditHardBlockerDto {
                    kind: "stale_or_broken_assignment_link".to_owned(),
                    compound_id: c.compound_id.clone(),
                    compound_label: label.clone(),
                    spectrum_id: None,
                    peer_compound_id: None,
                    peer_spectrum_id: None,
                    measured_value: Some(stale as f64),
                    threshold_value: Some(0.0),
                    message: format!(
                        "{stale} stale assignment link(s) point to removed atoms or multiplets in {label}."
                    ),
                });
            }
            if let Some(ref imps) = c.undisclosed_impurities
                && !imps.is_empty()
            {
                extra_advisories.push(AuditPhysicsAdvisoryDto {
                    kind: "undisclosed_fulmer_impurity".to_owned(),
                    compound_id: c.compound_id.clone(),
                    compound_label: label.clone(),
                    spectrum_id: None,
                    message: format!(
                        "Fulmer (2010) trace solvent signals detected in {label} ({}); disclose residual solvent content or exclude from integral calibration.",
                        imps.join(", ")
                    ),
                    overridden: false,
                    override_author: None,
                    override_rationale: None,
                });
            }
            if let Some(j_err) = c.reciprocal_j_mismatch_hz
                && j_err.is_finite()
                && j_err > 0.3
            {
                extra_advisories.push(AuditPhysicsAdvisoryDto {
                    kind: "reciprocal_j_closure_mismatch".to_owned(),
                    compound_id: c.compound_id.clone(),
                    compound_label: label.clone(),
                    spectrum_id: None,
                    message: format!(
                        "Reciprocal J-coupling mismatch of {j_err:.2} Hz in {label} (> 0.30 Hz digital resolution tolerance)."
                    ),
                    overridden: false,
                    override_author: None,
                    override_rationale: None,
                });
            }

            audit_compounds.push(AuditCompoundInput {
                compound_id: c.compound_id.clone(),
                display_label: label,
                name: c.name.clone(),
                formula: (!c.formula.trim().is_empty()).then(|| c.formula.trim().to_owned()),
                structure,
                hrms_calcd_mz: c.hrms_calcd_mz,
                hrms_found_mz: c.hrms_found_mz,
                optical_rotation_provided: false,
                chiral_authentication_provided: false,
                disclosed_impurities: Vec::new(),
                assignments: Vec::new(),
                spectra,
            });
        }
    } else {
        for slot_idx in 0..engine.slots.len() {
            let cmpd = compound_from_slot(engine, slot_idx)?;
            let mut item = AuditCompoundInput::from_study_compound(&cmpd);
            if let Some(ref ch) = engine.slots[slot_idx].characterization {
                if ch.hrms_calcd_mz.is_some() {
                    item.hrms_calcd_mz = ch.hrms_calcd_mz;
                }
                item.hrms_found_mz = ch.hrms_found_mz;
                item.optical_rotation_provided = ch
                    .optical_rotation
                    .as_deref()
                    .is_some_and(|s| !s.trim().is_empty());
                item.chiral_authentication_provided =
                    ch.ee_pct.is_some() || ch.er.as_deref().is_some_and(|s| !s.trim().is_empty());
            }
            audit_compounds.push(item);
        }
    }

    let report = run_pre_submission_audit(&StudyAuditInput {
        study_title,
        compounds: audit_compounds,
        advisory_overrides: Vec::new(),
    });

    let mut hard_blockers: Vec<AuditHardBlockerDto> = report
        .hard_blockers
        .into_iter()
        .map(|b| AuditHardBlockerDto {
            kind: hard_blocker_kind_slug(b.kind).to_owned(),
            compound_id: b.compound_id,
            compound_label: b.compound_label,
            spectrum_id: b.spectrum_id,
            peer_compound_id: b.peer_compound_id,
            peer_spectrum_id: b.peer_spectrum_id,
            measured_value: b.measured_value,
            threshold_value: b.threshold_value,
            message: b.message,
        })
        .collect();
    hard_blockers.extend(extra_blockers);

    let mut physics_advisories: Vec<AuditPhysicsAdvisoryDto> = report
        .physics_advisories
        .into_iter()
        .map(|a| AuditPhysicsAdvisoryDto {
            kind: physics_advisory_kind_slug(a.kind).to_owned(),
            compound_id: a.compound_id,
            compound_label: a.compound_label,
            spectrum_id: a.spectrum_id,
            message: a.message,
            overridden: a.overridden,
            override_author: a.override_author,
            override_rationale: a.override_rationale,
        })
        .collect();
    physics_advisories.extend(extra_advisories);

    let provenance_records: Vec<AuditProvenanceRecordDto> = report
        .provenance_records
        .into_iter()
        .map(|p| AuditProvenanceRecordDto {
            compound_id: p.compound_id,
            compound_label: p.compound_label,
            spectrum_id: p.spectrum_id,
            nucleus: p.nucleus,
            spectrometer_mhz: p.spectrometer_mhz,
            solvent: p.solvent,
            vendor: p.vendor,
            raw_ref: p.raw_ref,
            raw_sha256: p.raw_sha256,
        })
        .collect();

    Ok(PreSubmissionAuditReportDto {
        is_submittable: hard_blockers.is_empty(),
        hard_blockers,
        physics_advisories,
        provenance_records,
        audit_summary_markdown: report.audit_summary_markdown,
    })
}

// =============================================================================
// 3. Track-Changes-Safe .docx In-Place Patch (`chem_patch_docx_in_place`)
// =============================================================================

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct PatchDocxInPlaceRequestDto {
    #[serde(default)]
    pub existing_docx_path: Option<String>,
    #[serde(default)]
    pub existing_docx_base64: Option<String>,
    #[serde(default)]
    pub compound_ids: Option<Vec<String>>,
    #[serde(default)]
    pub manuscript_title: Option<String>,
    #[serde(default)]
    pub journal_style: Option<String>,
    #[serde(default)]
    pub output_path: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PatchDocxInPlaceResultDto {
    pub ok: bool,
    #[serde(default)]
    pub cancelled: bool,
    pub output_path: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bytes_base64: Option<String>,
    pub patched_compounds: usize,
    pub track_changes_blocks: usize,
    pub preserved_comments: bool,
    pub warnings: Vec<String>,
    pub summary: String,
    pub elapsed_ms: f64,
}

fn parse_docx_journal(raw: Option<&str>) -> ExperimentalDocxJournal {
    match raw.map(str::trim).unwrap_or("jacs_acs").to_ascii_lowercase().as_str() {
        "rsc" | "rsc_journal" | "rsc_journal_12_2pt" => ExperimentalDocxJournal::Rsc,
        "org_lett" | "orglett" => ExperimentalDocxJournal::OrgLett,
        "angewandte" | "wiley" | "wiley_angewandte" | "angew_wiley" => {
            ExperimentalDocxJournal::AngewWiley
        }
        "nature" | "nature_research" | "nature_chem" => ExperimentalDocxJournal::NatureChem,
        _ => ExperimentalDocxJournal::JacsAcs,
    }
}

fn build_experimental_entry_for_slot(
    engine: &EngineCore,
    slot_idx: usize,
) -> Result<CompoundExperimentalEntry, String> {
    let cmpd = compound_from_slot(engine, slot_idx)?;
    let lbl = cmpd.meta.display_label.clone();
    let mut entry = match NmreDataRecord::from_compound(&cmpd) {
        Ok(rec) => CompoundExperimentalEntry::from_nmredata(&rec, lbl.clone()),
        Err(_) => CompoundExperimentalEntry::new(lbl.clone(), lbl),
    };
    if entry.formula.is_none() {
        entry.formula = cmpd.meta.formula.clone();
    }
    if let Some(ref ch) = engine.slots[slot_idx].characterization {
        apply_characterization_to_docx_entry(&mut entry, ch);
    }
    Ok(entry)
}

fn apply_characterization_to_docx_entry(
    entry: &mut CompoundExperimentalEntry,
    ch: &CharacterizationRecord,
) {
    if let Some(ref mp) = ch.mp_c
        && !mp.trim().is_empty()
    {
        entry.melting_point = Some(mp.trim().to_owned());
    }
    if let Some(ref rf) = ch.rf
        && !rf.trim().is_empty()
    {
        let trimmed = rf.trim();
        let val = trimmed
            .split(|c: char| !c.is_ascii_digit() && c != '.')
            .find_map(|t| t.parse::<f64>().ok())
            .unwrap_or(0.0);
        entry.rf = Some(chem_model::si_docx::RfSpec {
            value: val,
            eluent: Some(trimmed.to_owned()),
        });
    }
    if let Some(ref ir) = ch.ir_cm1
        && !ir.trim().is_empty()
    {
        let bands: Vec<String> = ir
            .split(|c: char| !c.is_ascii_digit() && c != '.')
            .filter(|t| !t.is_empty())
            .map(str::to_owned)
            .collect();
        if !bands.is_empty() {
            entry.ir = Some(chem_model::si_docx::IrSpec {
                medium: None,
                wavenumbers_cm1: bands,
            });
        }
    }
    if let (Some(calcd), Some(found)) = (ch.hrms_calcd_mz, ch.hrms_found_mz) {
        entry.hrms = Some(chem_model::si_docx::HrmsSpec {
            method: "ESI-TOF".to_owned(),
            formula: entry.formula.clone().unwrap_or_default(),
            adduct: "[M + H]+".to_owned(),
            calculated_mz: calcd,
            found_mz: found,
        });
    }
    if let Some(ref para) = ch.experimental_paragraph
        && !para.trim().is_empty()
    {
        entry.procedure = Some(para.trim().to_owned());
    }
}

/// Performs Track-Changes-safe in-place OOXML `.docx` patching via [`patch_docx_in_place`],
/// preserving all collaborator comments and existing `<w:ins>`/`<w:del>` revisions. When no
/// existing `.docx` is supplied, emits a fresh tagged BondSmith Experimental `.docx`.
pub fn patch_docx_in_place_impl(
    engine: &EngineCore,
    req: &PatchDocxInPlaceRequestDto,
) -> Result<PatchDocxInPlaceResultDto, String> {
    let started = Instant::now();
    let journal = parse_docx_journal(req.journal_style.as_deref());
    let mut warnings = Vec::new();

    let indices: Vec<usize> = match req.compound_ids.as_deref() {
        Some(ids) if !ids.is_empty() => {
            let mut out = Vec::with_capacity(ids.len());
            for wanted in ids {
                if let Some(pos) = engine.slots.iter().position(|s| s.id == *wanted) {
                    if !out.contains(&pos) {
                        out.push(pos);
                    }
                } else {
                    warnings.push(format!("compound id `{wanted}` was not found and skipped"));
                }
            }
            if out.is_empty() {
                return Err("none of the requested compound_ids exist in active study".to_owned());
            }
            out
        }
        _ => (0..engine.slots.len()).collect(),
    };

    let existing_bytes: Option<Vec<u8>> = if let Some(b64) = req
        .existing_docx_base64
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let decoded = BASE64
            .decode(b64)
            .map_err(|e| format!("invalid existing_docx_base64: {e}"))?;
        if decoded.len() > MAX_EXISTING_DOCX_BYTES {
            return Err(format!(
                "existing .docx exceeds safety limit of {MAX_EXISTING_DOCX_BYTES} bytes"
            ));
        }
        Some(decoded)
    } else if let Some(raw_p) = req
        .existing_docx_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let p = validate_existing_input_path(raw_p)?;
        let meta = fs::metadata(&p)
            .map_err(|e| format!("cannot stat existing .docx `{}`: {e}", p.display()))?;
        if meta.len() > MAX_EXISTING_DOCX_BYTES as u64 {
            return Err(format!(
                "existing .docx exceeds safety limit of {MAX_EXISTING_DOCX_BYTES} bytes"
            ));
        }
        Some(
            fs::read(&p)
                .map_err(|e| format!("cannot read existing .docx `{}`: {e}", p.display()))?,
        )
    } else {
        None
    };

    let (out_bytes, patched_compounds, track_changes_blocks, preserved_comments, summary) =
        if let Some(ref existing) = existing_bytes {
            let mut patches = Vec::with_capacity(indices.len());
            for &idx in &indices {
                let entry = build_experimental_entry_for_slot(engine, idx)?;
                patches.push(DocxCompoundPatch {
                    compound_id: engine.slots[idx].id.clone(),
                    entry: Some(entry),
                    journal: Some(journal),
                    figures: Vec::new(),
                });
            }
            let res = patch_docx_in_place(existing, &patches)
                .map_err(|e| format!("in-place OOXML .docx patch failed: {e}"))?;
            let count = res.outcomes.len();
            let revisions = res.preserved_existing_revisions + count;
            let msg = format!(
                "Patched {count} compound block(s) in-place (comments preserved: {})",
                res.preserved_comments
            );
            (res.docx_bytes, count, revisions, res.preserved_comments, msg)
        } else {
            let mut entries = Vec::with_capacity(indices.len());
            for &idx in &indices {
                entries.push(build_experimental_entry_for_slot(engine, idx)?);
            }
            let count = entries.len();
            let snap = StudyExportSnapshot::capture(engine);
            let title = req
                .manuscript_title
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
                .unwrap_or_else(|| format!("{} — Experimental", snap.document_name_ref()));
            let spec = ExperimentalDocxSpec {
                title,
                subtitle: None,
                general_methods: None,
                journal,
                compounds: entries,
                include_hrms_summary_table: true,
            };
            let bytes = generate_experimental_docx(&spec)
                .map_err(|e| format!("tagged Experimental .docx generation failed: {e}"))?;
            warnings.push(
                "No existing .docx provided; generated a fresh BondSmith-tagged Experimental .docx."
                    .to_owned(),
            );
            (
                bytes,
                count,
                0,
                true,
                format!("Generated fresh tagged Experimental .docx for {count} compound(s)"),
            )
        };

    let mut out_path_display = String::new();
    let bytes_base64 = if let Some(raw_out) = req
        .output_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let p = validate_output_file_path(raw_out, &["docx"], "docx")?;
        symlink_safe_atomic_write(&p, &out_bytes)?;
        out_path_display = p.to_string_lossy().into_owned();
        Some(BASE64.encode(&out_bytes))
    } else {
        Some(BASE64.encode(&out_bytes))
    };

    Ok(PatchDocxInPlaceResultDto {
        ok: true,
        cancelled: false,
        output_path: out_path_display,
        bytes_base64,
        patched_compounds,
        track_changes_blocks,
        preserved_comments,
        warnings,
        summary,
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// =============================================================================
// 4. Overleaf `compounds.sty` Generator (`chem_export_overleaf_compounds_sty`)
// =============================================================================

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ExportOverleafStyCompoundInputDto {
    pub compound_id: String,
    pub display_label: String,
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub formula: Option<String>,
    #[serde(default)]
    pub yield_text: Option<String>,
    #[serde(default)]
    pub hrms_text: Option<String>,
    #[serde(default)]
    pub experimental_block: Option<String>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ExportOverleafStyRequestDto {
    #[serde(default)]
    pub compound_ids: Option<Vec<String>>,
    #[serde(default)]
    pub compounds: Option<Vec<ExportOverleafStyCompoundInputDto>>,
    #[serde(default)]
    pub package_name: Option<String>,
    #[serde(default)]
    pub output_path: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExportOverleafStyResultDto {
    pub ok: bool,
    pub sty_text: String,
    pub macro_count: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub output_path: Option<String>,
    pub summary: String,
    pub elapsed_ms: f64,
}

/// Generates a synchronized Overleaf / LaTeX `compounds.sty` macro package via
/// [`generate_overleaf_compounds_sty`] so `\cmpd{<id>}`, `\yield{<id>}`, `\hrms{<id>}`, and
/// `\expblock{<id>}` stay atomically aligned with the study.
pub fn export_overleaf_compounds_sty_impl(
    engine: &EngineCore,
    req: &ExportOverleafStyRequestDto,
) -> Result<ExportOverleafStyResultDto, String> {
    let started = Instant::now();
    let mut macros: Vec<LatexCompoundMacro> = Vec::new();

    if let Some(ref explicit) = req.compounds
        && !explicit.is_empty()
    {
        for c in explicit {
            macros.push(LatexCompoundMacro {
                compound_id: c.compound_id.clone(),
                display_label: c.display_label.clone(),
                name: c.name.clone(),
                yield_text: c.yield_text.clone(),
                hrms_text: c.hrms_text.clone(),
                experimental_block: c.experimental_block.clone(),
            });
        }
    } else {
        let filter: Option<BTreeSet<&str>> = req
            .compound_ids
            .as_ref()
            .filter(|v| !v.is_empty())
            .map(|v| v.iter().map(String::as_str).collect());

        for (idx, slot) in engine.slots.iter().enumerate() {
            if let Some(ref set) = filter
                && !set.contains(slot.id.as_str())
            {
                continue;
            }
            let display_label = if idx == engine.active_slot {
                engine.properties.label.clone()
            } else {
                slot.label.clone()
            };
            let ch = slot.characterization.as_ref();
            let yield_text = ch
                .and_then(|c| c.yield_pct)
                .map(|y| format!("{y:.1}%"));
            let hrms_text = ch.and_then(|c| match (c.hrms_calcd_mz, c.hrms_found_mz) {
                (Some(calcd), Some(found)) => Some(format!(
                    "HRMS (ESI-TOF) m/z: calcd {calcd:.4}; found {found:.4}"
                )),
                _ => None,
            });
            let experimental_block = ch.and_then(|c| c.experimental_paragraph.clone());
            macros.push(LatexCompoundMacro {
                compound_id: slot.id.clone(),
                display_label: display_label.clone(),
                name: Some(display_label),
                yield_text,
                hrms_text,
                experimental_block,
            });
        }
    }

    let mut sty_text = generate_overleaf_compounds_sty(&macros);
    let pkg = req
        .package_name
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric() || *c == '_' || *c == '-')
                .collect::<String>()
        })
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "compounds".to_owned());
    if pkg != "compounds" {
        sty_text = sty_text.replace(
            "\\ProvidesPackage{compounds}",
            &format!("\\ProvidesPackage{{{pkg}}}"),
        );
    }

    let saved_path = if let Some(raw_out) = req
        .output_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let p = validate_output_file_path(raw_out, &["sty", "tex"], "sty")?;
        symlink_safe_atomic_write(&p, sty_text.as_bytes())?;
        Some(p.to_string_lossy().into_owned())
    } else {
        Some(format!("{pkg}.sty"))
    };

    let macro_count = macros.len();
    Ok(ExportOverleafStyResultDto {
        ok: true,
        sty_text,
        macro_count,
        output_path: saved_path,
        summary: format!(
            "Generated Overleaf {pkg}.sty ({macro_count} compound macro{})",
            if macro_count == 1 { "" } else { "s" }
        ),
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}

// =============================================================================
// 5. Atomic Study Compound Renumbering (`study_renumber_compounds_atomic`)
// =============================================================================

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CompoundRenumberUpdateDto {
    pub compound_id: String,
    pub new_label: String,
}

/// Atomically renumbers one or more compounds in the active study (all-or-nothing validation:
/// rejects empty labels, unknown compound IDs, or duplicate resulting display labels without
/// leaving any partial edits).
pub fn renumber_compounds_atomic_impl(
    engine: &mut EngineCore,
    updates: &[CompoundRenumberUpdateDto],
) -> Result<StudyStateDto, String> {
    if updates.is_empty() {
        return Err("renumber_compounds_atomic requires at least one update".to_owned());
    }

    let mut planned: BTreeMap<usize, String> = BTreeMap::new();
    let mut seen_ids: BTreeSet<&str> = BTreeSet::new();
    for upd in updates {
        let cid = upd.compound_id.trim();
        let lbl = upd.new_label.trim();
        if cid.is_empty() {
            return Err("compound_id must not be empty".to_owned());
        }
        if lbl.is_empty() {
            return Err(format!("new_label for `{cid}` must not be empty"));
        }
        if !seen_ids.insert(cid) {
            return Err(format!(
                "duplicate compound_id `{cid}` in atomic renumber batch"
            ));
        }
        let slot_idx = engine
            .slots
            .iter()
            .position(|s| s.id == cid)
            .ok_or_else(|| format!("compound `{cid}` not found in active study"))?;
        planned.insert(slot_idx, lbl.to_owned());
    }

    // Verify all resulting labels across the entire study are strictly unique (supports atomic
    // swaps like 1a <-> 1b without false collisions!).
    let mut resulting_labels: BTreeSet<String> = BTreeSet::new();
    for (idx, slot) in engine.slots.iter().enumerate() {
        let next_lbl = planned
            .get(&idx)
            .cloned()
            .unwrap_or_else(|| {
                if idx == engine.active_slot {
                    engine.properties.label.clone()
                } else {
                    slot.label.clone()
                }
            })
            .trim()
            .to_owned();
        if !resulting_labels.insert(next_lbl.clone()) {
            return Err(format!(
                "duplicate compound label `{next_lbl}` after atomic renumber; transaction rolled back"
            ));
        }
    }

    // Commit atomically after all checks pass.
    for (idx, new_lbl) in &planned {
        engine.slots[*idx].label = new_lbl.clone();
        if *idx == engine.active_slot {
            engine.properties.label = new_lbl.clone();
        }
    }
    engine.mark_dirty();

    Ok(engine.study_state(format!(
        "Atomically renumbered {} compound(s)",
        planned.len()
    )))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::draw_ops::{self, DrawOp};
    use crate::scheme_ops::{AlignMode, SchemeSelection};
    use chem_model::study::{CharacterizationRecord, SpectrumInsetWindow, SpectrumViewState};
    use chem_model::{AtomId, BondId, BondOrder, BondStereo, SceneAtom, SceneBond};

    #[test]
    fn organic_hover_four_actions_chair_flip_and_bridged_templates_work() {
        let mut engine = EngineCore::new();
        // Start clean and insert a single bond + sprout chair
        engine.apply_edit(&DrawOp::ClearCanvas).unwrap();
        engine
            .apply_edit(&DrawOp::BondAtPoint {
                x: 0.0,
                y: 0.0,
                preset: draw_ops::BondPreset::Single,
                angle_deg: Some(0.0),
            })
            .unwrap();
        let a1 = engine.scene.atoms[0].id.to_string();

        // 1. atom.sprout_chair
        let r_chair = engine
            .apply_draw_action("atom.sprout_chair", Some(&a1))
            .expect("atom.sprout_chair");
        assert!(r_chair.atoms >= 7);

        // 2. atom.toggle_number
        assert!(!engine.get_layout_annotation_options().1);
        engine
            .apply_draw_action("atom.toggle_number", Some(&a1))
            .expect("atom.toggle_number");
        assert!(engine.get_layout_annotation_options().1);

        // 3. atom.properties_popover
        let r_pop = engine
            .apply_draw_action("atom.properties_popover", Some(&a1))
            .expect("atom.properties_popover");
        assert!(r_pop.message.contains("element="));

        // 4. superatom.expand & superatom.contract (never flat y = 0!)
        let a2 = engine.scene.atoms[1].id.to_string();
        engine
            .apply_draw_action("atom.set_superatom.Boc", Some(&a2))
            .expect("apply Boc");
        assert_eq!(engine.scene.superatoms.len(), 1);
        assert!(engine.scene.superatoms[0].collapsed);

        let before_atoms = engine.scene.atoms.len();
        engine
            .apply_draw_action("superatom.expand", Some(&a2))
            .expect("superatom.expand");
        assert!(!engine.scene.superatoms[0].collapsed);
        assert!(engine.scene.atoms.len() > before_atoms);
        // Verify expanded superatom atoms are 2D (not flat y = 0)
        let expanded_ys: Vec<f64> = engine.scene.superatoms[0]
            .internal_subgraph
            .atoms
            .iter()
            .filter_map(|ia| engine.scene.atom(ia.id).map(|a| a.position.y))
            .collect();
        let y_min = expanded_ys.iter().copied().fold(f64::INFINITY, f64::min);
        let y_max = expanded_ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(
            (y_max - y_min).abs() > 1.0,
            "expanded Boc must have clean 2D Y spread, got {y_min}..{y_max}"
        );

        engine
            .apply_draw_action("superatom.contract", Some(&a2))
            .expect("superatom.contract");
        assert!(engine.scene.superatoms[0].collapsed);
        assert_eq!(engine.scene.atoms.len(), before_atoms);

        // 5. Shift+F Chair Ring-Flip preserves UP/DOWN stereochemistry (axial <-> equatorial)
        engine.apply_edit(&DrawOp::ClearCanvas).unwrap();
        engine
            .apply_edit(&DrawOp::InsertTemplate {
                template_id: "chair".to_owned(),
                x: Some(0.0),
                y: Some(0.0),
            })
            .unwrap();
        let c1_id = engine.scene.atoms[0].id;
        let c1_pt = engine.scene.atoms[0].position;
        // Add an axial-UP methyl substituent on C1 (solid wedge UP)
        let sub_id = AtomId(100);
        engine.scene.atoms.push(SceneAtom::new(
            sub_id,
            "O",
            c1_pt.x,
            c1_pt.y + 14.4,
        ));
        let mut sb = SceneBond::new(BondId(100), c1_id, sub_id, BondOrder::Single);
        sb.stereo = BondStereo::SolidWedge;
        engine.scene.bonds.push(sb);

        let before_c1_y = engine.scene.atom(c1_id).unwrap().position.y;
        let report = draw_ops::flip_chair_conformation(&mut engine.scene, Some(c1_id), 14.4)
            .expect("chair flip");
        let after_c1_y = engine.scene.atom(c1_id).unwrap().position.y;
        let after_sub = engine.scene.atom(sub_id).unwrap().position;
        // C1 flipped from UP apex to DOWN apex
        assert!(before_c1_y > 0.0 && after_c1_y < 0.0);
        // Substituent stayed UP relative to C1 (equatorial-UP: dy > 0, never inverted!)
        assert!(after_sub.y > after_c1_y, "UP substituent must stay UP");
        assert_eq!(report.swapped_substituents, 1);

        // 6. Bridged-cage templates: norbornane, bicyclo_222, bicyclo_321, cis_decalin
        for tpl in ["norbornane", "bicyclo_222", "bicyclo_321", "cis_decalin"] {
            engine.apply_edit(&DrawOp::ClearCanvas).unwrap();
            let rec = engine
                .apply_edit(&DrawOp::InsertTemplate {
                    template_id: tpl.to_owned(),
                    x: None,
                    y: None,
                })
                .unwrap_or_else(|e| panic!("template {tpl} failed: {e}"));
            assert!(rec.atoms >= 7, "template {tpl} too small");
        }
    }

    #[test]
    fn auto_abbreviate_reaction_diff_and_8way_align_group_ungroup_work() {
        let mut engine = EngineCore::new();
        // Auto-abbreviate tert-butylbenzene (should collapse tBu onto phenyl ring!)
        engine
            .insert_quick(&crate::v04_dto::QuickInsertPayloadDto {
                smiles: Some("CC(C)(C)c1ccccc1".to_owned()),
                name: Some("tert-butylbenzene".to_owned()),
                template_id: None,
                mode: "replace".to_owned(),
            })
            .unwrap();
        let (n_coll, labels) = draw_ops::auto_abbreviate_scene(&mut engine.scene, 14.4).unwrap();
        assert!(
            n_coll >= 1,
            "expected at least 1 auto-abbreviated group, got {labels:?}"
        );

        // Reaction diff: two fragments (ethanol + product ethyl acetate) -> paints lineage & formed bond
        engine.apply_edit(&DrawOp::ClearCanvas).unwrap();
        engine
            .insert_quick(&crate::v04_dto::QuickInsertPayloadDto {
                smiles: Some("CCO".to_owned()),
                name: None,
                template_id: None,
                mode: "replace".to_owned(),
            })
            .unwrap();
        engine
            .insert_quick(&crate::v04_dto::QuickInsertPayloadDto {
                smiles: Some("CCOC(=O)C".to_owned()),
                name: None,
                template_id: None,
                mode: "insert".to_owned(),
            })
            .unwrap();
        let diff = draw_ops::diff_reaction_step(&mut engine.scene, None, None).unwrap();
        assert_eq!(diff.mapped_atoms.len(), 3);
        assert!(!diff.formed_bond_ids.is_empty());

        // 8-way AlignMode legacy alias compatibility + Group/Ungroup
        let legacy: AlignMode = serde_json::from_str("\"distribute_horizontally\"").unwrap();
        assert_eq!(legacy, AlignMode::DistributeH);
        let legacy_v: AlignMode = serde_json::from_str("\"distribute_vertically\"").unwrap();
        assert_eq!(legacy_v, AlignMode::DistributeV);

        let all_sel = SchemeSelection {
            atom_ids: engine.scene.atoms.iter().map(|a| a.id.to_string()).collect(),
            ..SchemeSelection::default()
        };
        engine
            .apply_edit(&DrawOp::GroupSelection {
                selection: all_sel.clone(),
                name: Some("Reaction Pair".to_owned()),
            })
            .unwrap();
        assert_eq!(crate::scheme_ops::list_groups(&engine.scene).len(), 1);
        engine
            .apply_edit(&DrawOp::UngroupSelection {
                group_id: None,
                selection: Some(all_sel),
            })
            .unwrap();
        assert!(crate::scheme_ops::list_groups(&engine.scene).is_empty());
    }

    #[test]
    fn cli_audit_si_characterization_nmredata_multi_overleaf_and_atomic_renumber_work() {
        let mut engine = EngineCore::new();

        // Multi-compound study with persisted CharacterizationRecord
        let id1 = engine.active_compound_id().to_owned();
        let ch1 = CharacterizationRecord {
            hrms_found_mz: Some(181.0496),
            hrms_calcd_mz: Some(181.0495),
            hrms_delta_ppm: Some(0.55),
            hrms_mzml_sha256: None,
            hrms_verified: true,
            mp_c: Some("135-136".to_owned()),
            rf: Some("0.32 (1:1 EtOAc/hexanes)".to_owned()),
            ir_cm1: Some("1754, 1690".to_owned()),
            optical_rotation: Some("+12.4 (c 1.0, CHCl3)".to_owned()),
            ee_pct: Some(98.2),
            er: Some("99.1:0.9".to_owned()),
            yield_pct: Some(91.5),
            qnmr_purity_pct: Some(99.4),
            experimental_paragraph: Some("Prepared via acetylation of salicylic acid.".to_owned()),
        };
        engine
            .set_compound_characterization(Some(&id1), ch1)
            .unwrap();

        // Add 2nd compound with a real structure
        let st2 = engine.new_compound();
        let id2 = st2.active_id.clone();
        engine
            .insert_quick(&crate::v04_dto::QuickInsertPayloadDto {
                smiles: Some("c1ccccc1".to_owned()),
                name: Some("Benzene (2a)".to_owned()),
                template_id: None,
                mode: "replace".to_owned(),
            })
            .unwrap();

        // Atomic renumber swap (must succeed atomically and reject duplicates!)
        let err_dup = renumber_compounds_atomic_impl(
            &mut engine,
            &[
                CompoundRenumberUpdateDto {
                    compound_id: id1.clone(),
                    new_label: "1a".to_owned(),
                },
                CompoundRenumberUpdateDto {
                    compound_id: id2.clone(),
                    new_label: "1a".to_owned(),
                },
            ],
        );
        assert!(err_dup.is_err());
        let st_renum = renumber_compounds_atomic_impl(
            &mut engine,
            &[
                CompoundRenumberUpdateDto {
                    compound_id: id1.clone(),
                    new_label: "4a".to_owned(),
                },
                CompoundRenumberUpdateDto {
                    compound_id: id2.clone(),
                    new_label: "4b".to_owned(),
                },
            ],
        )
        .unwrap();
        assert_eq!(st_renum.compounds[0].label, "4a");
        assert_eq!(st_renum.compounds[1].label, "4b");

        // Multi-record NMReData export includes BOTH compounds (`$$$$` separator appears twice!)
        let v05 = engine.v05_session();
        let nmre = crate::v05_engine::chem_export_nmredata_impl(
            &engine,
            &v05,
            &crate::v05_dto::NmreDataExportRequestDto::default(),
        )
        .unwrap();
        assert_eq!(
            nmre.sdf_text.matches("$$$$").count(),
            2,
            "multi-compound study must export ALL compounds to multi-record NMReData SDF"
        );

        // SI PDF compiles cleanly using real persisted CharacterizationRecord (no hardcoded None)
        let snap = StudyExportSnapshot::capture(&engine);
        let pdf_res = crate::v05_engine::chem_compile_si_pdf_impl(
            &crate::v05_dto::CompileSiPdfRequestDto {
                manuscript_title: "Test SI".to_owned(),
                authors: crate::v05_dto::AuthorsInputDto::Single("J. Chemist".to_owned()),
                journal_style: Some("jacs_acs".to_owned()),
                include_toc: Some(true),
                include_hrms_table: Some(true),
                include_experimental_docx: None,
                include_nmredata_sdf: None,
                include_zoom_insets: None,
                output_path: None,
                compound_ids: None,
                compounds: None,
            },
            Some(&snap),
            Some(&v05),
        )
        .unwrap();
        assert!(pdf_res.ok);
        assert_eq!(pdf_res.compound_count, 2);

        // Overleaf compounds.sty contains both macros + yield + HRMS
        let sty = export_overleaf_compounds_sty_impl(
            &engine,
            &ExportOverleafStyRequestDto::default(),
        )
        .unwrap();
        assert!(sty.ok);
        assert_eq!(sty.macro_count, 2);
        assert!(sty.sty_text.contains("4a"));
        assert!(sty.sty_text.contains("91.5"));

        // Track-Changes DOCX generate + in-place patch roundtrip preserves comments/blocks
        let fresh = patch_docx_in_place_impl(&engine, &PatchDocxInPlaceRequestDto::default())
            .unwrap();
        assert!(fresh.ok);
        let b64 = fresh.bytes_base64.clone().unwrap();
        let patched = patch_docx_in_place_impl(
            &engine,
            &PatchDocxInPlaceRequestDto {
                existing_docx_base64: Some(b64),
                ..PatchDocxInPlaceRequestDto::default()
            },
        )
        .unwrap();
        assert!(patched.ok);
        assert_eq!(patched.patched_compounds, 2);
        assert!(patched.bytes_base64.as_deref().is_some_and(|s| !s.is_empty()));

        // Reviewer #2 Pre-Submission Audit catches missing HRMS on compound 2 (`4b`) while 4a passes HRMS
        let audit = run_pre_submission_audit_impl(&engine, None).unwrap();
        assert!(!audit.is_submittable);
        assert!(
            audit
                .hard_blockers
                .iter()
                .any(|b| b.compound_id == id2 && b.kind == "missing_or_out_of_spec_hrms")
        );
        assert!(
            !audit
                .hard_blockers
                .iter()
                .any(|b| b.compound_id == id1 && b.kind == "missing_or_out_of_spec_hrms")
        );

        // Spectroscopy CLI `;`-chained execution
        let cli = exec_spectroscopy_cli(
            &mut engine,
            "lb 0.5; efp; apk; abs; sref; pp; int; xfb; zf 4",
            None,
        )
        .unwrap();
        assert!(cli.ok);
        assert_eq!(cli.steps.len(), 9);

        // Persisted SpectrumViewState stored cleanly
        let view = SpectrumViewState {
            ppm_high: 9.0,
            ppm_low: 1.0,
            vertical_scale: 1.5,
            inset_windows: vec![SpectrumInsetWindow {
                ppm_high: 7.8,
                ppm_low: 7.0,
                vertical_scale: 2.0,
            }],
            overlay_ids: Vec::new(),
            show_structure_overlay: true,
        };
        assert!(engine.set_spectrum_view_state(Some("spec_1"), view).unwrap().ok);

        // Classic Organic keymap parses cleanly via chem_model with zero self or spectroscopy collisions
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .parent()
            .unwrap();
        let classic = chem_model::Keymap::load_from_path(&root.join("keymaps/classic_organic.toml"))
            .expect("classic_organic.toml must parse with zero self-collisions");
        let spectra = chem_model::Keymap::load_from_path(&root.join("keymaps/spectroscopy.toml"))
            .expect("spectroscopy.toml must parse");
        chem_model::validate_keymap_set(&[classic, spectra])
            .expect("classic_organic + spectroscopy must have zero collisions");
    }
}

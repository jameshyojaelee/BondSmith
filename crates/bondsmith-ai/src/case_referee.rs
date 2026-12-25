//! Self-contained AI-ready CASE (Computer-Assisted Structure Elucidation) Regioisomer &
//! Diastereomer Referee.
//!
//! Deterministically ranks candidate chemical structures (regioisomers, constitutional isomers,
//! or diastereomers with optional 3D interatomic NOE distances) against multimodal analytical
//! evidence using only pure-Rust local graph perception and shift prediction:
//!
//! 1. **HRMS exact mass** (`[M+H]+` `Δppm` via AME2020 / CODATA 2022 tables in `chem_rdkit_bridge::mass`)
//! 2. **1D ¹H and ¹³C chemical shifts** (exact monotone signal-to-group assignment MAE/RMSD +
//!    symmetry cardinality scoring against `nmr_dsp::predict`)
//! 3. **Multiplicity-edited HSQC** (`1J C–H` paired shift agreement + `CH2` phase-editing gate)
//! 4. **Long-range HMBC** (2–3 bond `2J`/`3J` graph-BFS connectivity satisfaction vs `> 4`-bond
//!    contradictions)
//! 5. **Through-space NOESY/ROESY** (3D distance `< 4.5 Å` satisfaction vs long-range
//!    contradictions)
//!
//! Outputs ranked candidates, `winner_id`, `confidence_margin`, clickable structured evidence
//! citations (e.g. `"[HMBC: δH 7.42 -> δC 159.1]"`, `"[1H: δ 3.82 -> atom a_4]"`), and a concise
//! Markdown summary ready for the AI Assistant Drawer and MCP tools.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt::Write as _;

use chem_model::naming::scene_from_smiles;
use chem_model::{AtomId, BondOrder, DEFAULT_STYLE_ID, SceneBond, SceneGraph};
use chem_rdkit_bridge::mass::{AdductMasses, Composition};
use nmr_dsp::assign2d::{
    NoeDistanceConstraint, ProtonSiteKey, boltzmann_effective_noe_distance,
};
use nmr_dsp::predict::{
    AlkeneStereo, GroupedPredictedSignal, NmrPredictionReport, PhysicsAdvisory, PredictAtom,
    PredictBond, PredictBondOrder, PredictMolecule, PredictedShift, predict_nmr_1d_with_solvent,
};
use serde::{Deserialize, Serialize};

use crate::error::AiError;

/// Default HRMS mass-error tolerance in parts per million (`ppm`) when omitted in requests.
pub const DEFAULT_HRMS_TOL_PPM: f64 = 5.0;

/// Maximum 3D through-space distance (Å) considered satisfied for an observed positive NOESY cross-peak.
pub const NOESY_SATISFACTION_MAX_ANGSTROM: f64 = 4.5;

/// Canonical statistical shift-ranking methodology label for empirical 2D/conformer shift prediction.
///
/// Explicitly labeled `"Empirical Shift Consistency"` (never `"DP4+"`, which is strictly reserved
/// for GIAO-DFT magnetic shielding tensors).
pub const EMPIRICAL_SHIFT_CONSISTENCY_METHOD: &str = "Empirical Shift Consistency";

/// Degrees of freedom (`ν = 11`) for heavy-tailed Student-t chemical shift likelihood scoring.
pub const STUDENT_T_DOF_NU: f64 = 11.0;

/// Minimum number of matched 1D chemical shift pairs (`n >= 4`) strictly required before applying
/// internal OLS linear scaling `δ_scaled = (δ_pred - b) / m`.
pub const MIN_LINEAR_SCALING_SITES: usize = 4;

/// Relative conformer free-energy perturbation half-width (`±1.5 kcal/mol`) for Boltzmann
/// posterior sensitivity intervals at `298.15 K`.
pub const BOLTZMANN_SENSITIVITY_KCAL_MOL: f64 = 1.5;

/// Thermal energy `R * T` at `298.15 K` in `kcal/mol`.
const RT_298K_KCAL_MOL: f64 = 0.592_484;
/// Empirical Student-t (`ν = 11`) ¹H residual scale parameter (ppm).
const STUDENT_T_SIGMA_1H_PPM: f64 = 0.22;
/// Empirical Student-t (`ν = 11`) ¹³C residual scale parameter (ppm).
const STUDENT_T_SIGMA_13C_PPM: f64 = 2.30;

fn default_empirical_shift_consistency_method() -> String {
    EMPIRICAL_SHIFT_CONSISTENCY_METHOD.to_owned()
}

/// Characteristic ¹H shift residual scale (ppm) for smooth empirical scoring.
const SCALE_1H_PPM: f64 = 0.35;
/// Characteristic ¹³C shift residual scale (ppm) for smooth empirical scoring.
const SCALE_13C_PPM: f64 = 3.5;
/// Characteristic HSQC/HMBC ¹H shift matching tolerance (ppm).
const TOL_2D_H_PPM: f64 = 0.45;
/// Characteristic HSQC/HMBC ¹³C shift matching tolerance (ppm).
const TOL_2D_C_PPM: f64 = 4.5;
/// Maximum normalized 2D shift distance for NOESY satisfaction (matching HMBC's 2.2 gate).
const NOESY_MAX_SHIFT_DIST: f64 = 2.2;
/// Maximum experimental 13C separation (ppm) allowed for two diastereotopic CH2 HSQC peaks
/// sharing one CH2 carbon site.
const HSQC_CH2_PAIR_MAX_C_DIFF_PPM: f64 = 0.6;
/// Maximum experimental 1H separation (ppm) allowed for two diastereotopic CH2 HSQC peaks
/// sharing one CH2 carbon site.
const HSQC_CH2_PAIR_MAX_H_DIFF_PPM: f64 = 3.5;
/// Finite magnitude cap applied to extreme shift differentials to prevent `f64` overflow to `Inf`.
const MAX_SHIFT_ERR_PPM: f64 = 1.0e9;
/// Finite magnitude cap applied to reported HRMS ppm errors to prevent `f64` overflow to `Inf`.
const MAX_REPORTED_HRMS_PPM: f64 = 1.0e12;
/// Finite magnitude cap applied to reported 3D NOE distances (Angstroms).
const MAX_REPORTED_NOE_DIST_A: f64 = 1.0e6;

#[inline]
fn safe_shift_delta(obs: f64, pred: f64) -> f64 {
    let d = obs - pred;
    if d.is_finite() {
        d.clamp(-MAX_SHIFT_ERR_PPM, MAX_SHIFT_ERR_PPM)
    } else if obs >= pred {
        MAX_SHIFT_ERR_PPM
    } else {
        -MAX_SHIFT_ERR_PPM
    }
}

#[inline]
fn safe_2d_shift_dist(
    obs_a: f64,
    pred_a: f64,
    tol_a: f64,
    obs_b: f64,
    pred_b: f64,
    tol_b: f64,
) -> f64 {
    let na = safe_shift_delta(obs_a, pred_a) / tol_a;
    let nb = safe_shift_delta(obs_b, pred_b) / tol_b;
    let d = na.hypot(nb);
    if d.is_finite() {
        d.min(MAX_SHIFT_ERR_PPM)
    } else {
        MAX_SHIFT_ERR_PPM
    }
}

/// Default bond length (pt) passed to [`scene_from_smiles`] when building topology graphs.
const DEFAULT_BOND_LEN_PT: f64 = 14.4;

/// A candidate regioisomer, constitutional isomer, or diastereomer submitted to the CASE referee.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseCandidate {
    /// Stable caller-assigned candidate identifier (e.g. `"cand_para"`, `"isomer_A"`).
    pub id: String,
    /// Human-readable display name (e.g. `"4-bromoanisole (para)"`).
    pub label: String,
    /// Candidate SMILES string.
    pub smiles: String,
    /// Optional 3D through-space heavy-atom interatomic distances `(atom_id_a, atom_id_b, dist_angstrom)`
    /// (1-based heavy-atom IDs matching `scene_from_smiles` / SMILES atom order) used to score
    /// diastereomeric NOESY/ROESY contacts.
    #[serde(default)]
    pub noe_distances_3d: Vec<(u64, u64, f64)>,
}

impl CaseCandidate {
    /// Promote this candidate into a [`StereoCaseCandidate`] preserving explicit prochiral proton
    /// NOE keys (`a_4:H_ax` vs `a_4:H_eq`, `a_4:H_proR` vs `a_4:H_proS`).
    #[must_use]
    pub fn with_explicit_noe_constraints(
        self,
        explicit_noe_constraints: Vec<NoeDistanceConstraint>,
    ) -> StereoCaseCandidate {
        StereoCaseCandidate {
            id: self.id,
            label: self.label,
            smiles: self.smiles,
            noe_distances_3d: self.noe_distances_3d,
            explicit_noe_constraints,
            conformers: Vec::new(),
        }
    }

    /// Promote this candidate into a [`StereoCaseCandidate`] with a 3D conformer ensemble for
    /// Boltzmann shift/`r^-6` averaging and `±1.5 kcal/mol` posterior sensitivity analysis.
    #[must_use]
    pub fn with_conformers(self, conformers: Vec<CaseConformerInput>) -> StereoCaseCandidate {
        StereoCaseCandidate {
            id: self.id,
            label: self.label,
            smiles: self.smiles,
            noe_distances_3d: self.noe_distances_3d,
            explicit_noe_constraints: Vec::new(),
            conformers,
        }
    }
}

/// Single 3D conformer state with relative free energy (`kcal/mol`) and optional
/// conformer-specific predicted shifts and explicit-proton 3D NOE distances.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseConformerInput {
    /// Stable conformer identifier (e.g. `"conf_chair_ax"`, `"conf_1"`).
    pub id: String,
    /// Relative conformer energy `ΔE` in `kcal/mol` (Boltzmann-weighted at `298.15 K` with
    /// `±1.5 kcal/mol` sensitivity sweep).
    pub energy_kcal_mol: f64,
    /// Optional per-atom ¹H chemical shifts `(atom_id, shift_ppm)` in this conformer.
    #[serde(default)]
    pub proton_shifts_ppm: Vec<(u64, f64)>,
    /// Optional per-atom ¹³C chemical shifts `(atom_id, shift_ppm)` in this conformer.
    #[serde(default)]
    pub carbon_shifts_ppm: Vec<(u64, f64)>,
    /// Optional heavy-atom 3D NOE distances `(atom_id_a, atom_id_b, dist_angstrom)` in this conformer.
    #[serde(default)]
    pub noe_distances_3d: Vec<(u64, u64, f64)>,
    /// Optional explicit-proton-keyed 3D NOE distances (`a_4:H_ax` vs `a_4:H_eq`) in this conformer.
    #[serde(default)]
    pub explicit_noe_constraints: Vec<NoeDistanceConstraint>,
}

/// Stereo- and conformer-aware CASE candidate supporting explicit prochiral proton NOE keys
/// (`atom_id` + `h_slot`, e.g. `a_4:H_ax` vs `a_4:H_eq`) and multi-conformer Boltzmann ensembles
/// while accepting legacy heavy-atom `noe_distances_3d` seamlessly.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StereoCaseCandidate {
    /// Stable caller-assigned candidate identifier.
    pub id: String,
    /// Human-readable display name.
    pub label: String,
    /// Candidate SMILES string (including optional `(E)`/`(Z)` `/` and `\` directional bonds).
    pub smiles: String,
    /// Legacy heavy-atom 3D interatomic distances `(atom_id_a, atom_id_b, dist_angstrom)`.
    #[serde(default)]
    pub noe_distances_3d: Vec<(u64, u64, f64)>,
    /// Explicit prochiral proton 3D NOE distance constraints (`a_4:H_proR`/`H_ax` vs `a_4:H_proS`/`H_eq`).
    /// Never collapsed onto a single averaged carbon ID.
    #[serde(default)]
    pub explicit_noe_constraints: Vec<NoeDistanceConstraint>,
    /// Optional 3D conformer ensemble with relative energies (`kcal/mol`) for Boltzmann averaging
    /// and `±1.5 kcal/mol` sensitivity bands.
    #[serde(default)]
    pub conformers: Vec<CaseConformerInput>,
}

impl From<CaseCandidate> for StereoCaseCandidate {
    fn from(c: CaseCandidate) -> Self {
        Self {
            id: c.id,
            label: c.label,
            smiles: c.smiles,
            noe_distances_3d: c.noe_distances_3d,
            explicit_noe_constraints: Vec::new(),
            conformers: Vec::new(),
        }
    }
}

impl From<&CaseCandidate> for StereoCaseCandidate {
    fn from(c: &CaseCandidate) -> Self {
        Self {
            id: c.id.clone(),
            label: c.label.clone(),
            smiles: c.smiles.clone(),
            noe_distances_3d: c.noe_distances_3d.clone(),
            explicit_noe_constraints: Vec::new(),
            conformers: Vec::new(),
        }
    }
}

/// Multimodal analytical evidence request for [`referee_candidates`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseRefereeRequest {
    /// Two or more (or single sanity-checked) candidate structures to rank.
    pub candidates: Vec<CaseCandidate>,
    /// Observed 1D ¹H chemical shifts in ppm.
    #[serde(default)]
    pub observed_1h_ppm: Vec<f64>,
    /// Observed 1D ¹³C chemical shifts in ppm.
    #[serde(default)]
    pub observed_13c_ppm: Vec<f64>,
    /// Observed multiplicity-edited HSQC cross-peaks: `(h_ppm, c_ppm, is_ch2)`.
    #[serde(default)]
    pub observed_hsqc: Vec<(f64, f64, bool)>,
    /// Observed long-range HMBC cross-peaks: `(h_ppm, c_ppm)`.
    #[serde(default)]
    pub observed_hmbc: Vec<(f64, f64)>,
    /// Observed NOESY/ROESY cross-peaks: `(h1_ppm, h2_ppm, intensity_class)`
    /// (`"strong"`, `"medium"`, `"weak"`, or `"absent"`).
    #[serde(default)]
    pub observed_noesy: Vec<(f64, f64, String)>,
    /// Observed high-resolution `[M+H]+` exact mass (`m/z` in Da).
    #[serde(default)]
    pub observed_hrms_mh: Option<f64>,
    /// Allowed HRMS mass error tolerance in ppm (defaults to [`DEFAULT_HRMS_TOL_PPM`] = `5.0`).
    #[serde(default)]
    pub hrms_tol_ppm: Option<f64>,
}

/// Stereo- and conformer-aware multimodal analytical evidence request for [`referee_stereo_candidates`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StereoCaseRefereeRequest {
    /// Candidate structures (with optional explicit-proton NOE keys and conformer energies).
    pub candidates: Vec<StereoCaseCandidate>,
    /// Observed 1D ¹H chemical shifts in ppm.
    #[serde(default)]
    pub observed_1h_ppm: Vec<f64>,
    /// Observed 1D ¹³C chemical shifts in ppm.
    #[serde(default)]
    pub observed_13c_ppm: Vec<f64>,
    /// Observed multiplicity-edited HSQC cross-peaks: `(h_ppm, c_ppm, is_ch2)`.
    #[serde(default)]
    pub observed_hsqc: Vec<(f64, f64, bool)>,
    /// Observed long-range HMBC cross-peaks: `(h_ppm, c_ppm)`.
    #[serde(default)]
    pub observed_hmbc: Vec<(f64, f64)>,
    /// Observed NOESY/ROESY cross-peaks: `(h1_ppm, h2_ppm, intensity_class)`.
    #[serde(default)]
    pub observed_noesy: Vec<(f64, f64, String)>,
    /// Observed high-resolution `[M+H]+` exact mass (`m/z` in Da).
    #[serde(default)]
    pub observed_hrms_mh: Option<f64>,
    /// Allowed HRMS mass error tolerance in ppm (defaults to [`DEFAULT_HRMS_TOL_PPM`] = `5.0`).
    #[serde(default)]
    pub hrms_tol_ppm: Option<f64>,
    /// Optional NMR solvent (`"CDCl3"`, `"DMSO-d6"`, `"D2O"`, `"CD3OD"`) for exchangeable `OH`/`NH` modeling.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
}

impl From<&CaseRefereeRequest> for StereoCaseRefereeRequest {
    fn from(req: &CaseRefereeRequest) -> Self {
        Self {
            candidates: req.candidates.iter().map(StereoCaseCandidate::from).collect(),
            observed_1h_ppm: req.observed_1h_ppm.clone(),
            observed_13c_ppm: req.observed_13c_ppm.clone(),
            observed_hsqc: req.observed_hsqc.clone(),
            observed_hmbc: req.observed_hmbc.clone(),
            observed_noesy: req.observed_noesy.clone(),
            observed_hrms_mh: req.observed_hrms_mh,
            hrms_tol_ppm: req.hrms_tol_ppm,
            solvent: None,
        }
    }
}

/// Analytical modality producing an [`EvidenceCitation`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceKind {
    Hrms,
    Proton1D,
    Carbon1D,
    Hsqc,
    Hmbc,
    Noesy,
}

/// Whether an [`EvidenceCitation`] supports, is neutral toward, or contradicts a candidate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceSupport {
    Supporting,
    Neutral,
    Contradicting,
}

/// Structured, clickable analytical evidence citation suitable for UI highlight chips and MCP.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EvidenceCitation {
    pub kind: EvidenceKind,
    pub support: EvidenceSupport,
    /// Clickable badge text, e.g. `"[HMBC: δH 7.42 -> δC 159.1]"` or `"[1H: δ 3.82 -> atom a_4]"`.
    pub tag: String,
    /// Plain-English chemical explanation of the match or contradiction.
    pub detail: String,
    /// Canonical prefixed atom IDs (`"a_<u64>"`) linked to this evidence item.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub atom_ids: Vec<String>,
    /// Primary observed chemical shift (ppm) or HRMS `m/z`, when applicable.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_ppm: Option<f64>,
    /// Secondary observed chemical shift (ppm) for 2D correlations (`δC` or second `δH`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_secondary_ppm: Option<f64>,
    /// Predicted chemical shift (ppm) or calculated HRMS `m/z`, when applicable.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub predicted_ppm: Option<f64>,
    /// Covalent bond separation (`nJ`) for HMBC correlations.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bond_distance: Option<usize>,
    /// 3D interatomic distance in Å for NOESY contacts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub distance_angstrom: Option<f64>,
}

/// HRMS `[M+H]+` exact-mass evaluation for a single candidate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HrmsScoreBreakdown {
    pub formula: String,
    pub neutral_monoisotopic_mass: f64,
    pub predicted_mh: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_mh: Option<f64>,
    /// Signed mass error `(observed - predicted) / predicted * 1e6` in ppm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error_ppm: Option<f64>,
    /// Absolute mass error `|error_ppm|` in ppm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub abs_error_ppm: Option<f64>,
    pub tolerance_ppm: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub within_tolerance: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub score: Option<f64>,
}

/// Result of internal OLS linear scaling (`δ_scaled = (δ_pred - b) / m`, gated on `n >= 4`)
/// and Student-t (`ν = 11`) chemical-shift log-likelihood evaluation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LinearShiftScaling {
    /// `true` iff `n >= 4` matched sites had non-degenerate variance and physical `(m, b)`.
    pub applied: bool,
    /// Fitted OLS slope `m` in `δ_pred ≈ m * δ_obs + b` (`1.0` when `applied == false`).
    pub slope: f64,
    /// Fitted OLS intercept `b` (ppm) in `δ_pred ≈ m * δ_obs + b` (`0.0` when `applied == false`).
    pub intercept: f64,
    /// Internally scaled predicted shifts `(δ_pred - b) / m` (or raw `δ_pred` when `applied == false`).
    pub scaled_shifts_ppm: Vec<f64>,
    /// Mean absolute error (ppm) between `δ_obs` and `scaled_shifts_ppm`.
    pub scaled_mae_ppm: f64,
    /// Calibrated Student-t (`ν = 11`) log-likelihood summed over the matched sites.
    pub student_t_log_likelihood: f64,
}

/// 1D chemical shift (¹H or ¹³C) scoring summary for a single candidate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Shift1DScoreBreakdown {
    pub observed_count: usize,
    pub predicted_signal_count: usize,
    pub matched_count: usize,
    pub excess_observed_count: usize,
    pub missing_predicted_count: usize,
    pub mae_ppm: f64,
    pub rmsd_ppm: f64,
    pub max_abs_error_ppm: f64,
    pub score: f64,
    /// Whether internal OLS linear scaling (`δ_scaled = (δ_pred - b) / m`) was applied (`n >= 4`).
    #[serde(default)]
    pub linear_scaling_applied: bool,
    /// Fitted OLS slope `m` when `linear_scaling_applied` is `true`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale_slope: Option<f64>,
    /// Fitted OLS intercept `b` (ppm) when `linear_scaling_applied` is `true`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale_intercept: Option<f64>,
    /// Mean absolute error (ppm) after internal linear scaling when `linear_scaling_applied` is `true`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scaled_mae_ppm: Option<f64>,
    /// Calibrated Student-t (`ν = 11`) log-likelihood contribution for this 1D nucleus channel.
    #[serde(default)]
    pub student_t_log_likelihood: f64,
}

/// Multiplicity-edited HSQC (`1J C–H` + `CH2` phase) scoring summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HsqcScoreBreakdown {
    pub total_peaks: usize,
    pub satisfied_count: usize,
    pub ch2_phase_mismatches: usize,
    pub contradictions: usize,
    pub mean_shift_distance: f64,
    pub score: f64,
}

/// Long-range HMBC (`2–3` bond vs `> 4` bond) scoring summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HmbcScoreBreakdown {
    pub total_peaks: usize,
    pub satisfied_2_3_bond: usize,
    pub weak_4_bond: usize,
    pub contradictions_gt_4_bond: usize,
    pub score: f64,
}

/// Through-space NOESY/ROESY 3D distance scoring summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NoesyScoreBreakdown {
    pub total_peaks: usize,
    pub satisfied_lt_4_5a: usize,
    pub contradictions_long_range: usize,
    pub used_3d_distance_count: usize,
    pub score: f64,
}

/// Complete multimodal score breakdown for one ranked candidate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CandidateScore {
    /// 1-based rank (`1` = top candidate).
    pub rank: usize,
    pub id: String,
    pub label: String,
    pub smiles: String,
    pub formula: String,
    /// Composite agreement score in `0.0..=1.0`.
    pub overall_score: f64,
    /// Calibrated Student-t (`ν = 11`) Empirical Shift Consistency posterior probability across
    /// submitted candidates in `0.0..=1.0`.
    pub posterior_probability: f64,
    /// Optional `[min_posterior, max_posterior]` sensitivity interval under `±1.5 kcal/mol`
    /// Boltzmann conformer relative-energy perturbations (present when conformers are supplied).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boltzmann_posterior_band: Option<[f64; 2]>,
    pub hrms: HrmsScoreBreakdown,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub proton_1d: Option<Shift1DScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub carbon_13c: Option<Shift1DScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hsqc: Option<HsqcScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hmbc: Option<HmbcScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub noesy: Option<NoesyScoreBreakdown>,
    pub supporting_count: usize,
    pub contradiction_count: usize,
    pub citations: Vec<EvidenceCitation>,
    /// Deterministic physical-chemistry scope advisories (enantiomer indistinguishability,
    /// `SO-HALA`/`ZORA` heavy-atom spin-orbit errors, amide/Boc rotamers, prototropic tautomers).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub advisories: Vec<PhysicsAdvisory>,
}

/// Ranked CASE referee verdict with clickable citations and a concise Markdown summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseRefereeReport {
    pub winner_id: String,
    pub winner_label: String,
    /// Composite score margin (`winner.overall_score - runner_up.overall_score`, or
    /// `winner.overall_score` when only one candidate was submitted), clamped to `0.0..=1.0`.
    pub confidence_margin: f64,
    /// Statistical shift-ranking methodology label (`"Empirical Shift Consistency"`;
    /// `"DP4+"` is strictly reserved for GIAO-DFT magnetic shieldings).
    #[serde(default = "default_empirical_shift_consistency_method")]
    pub scoring_method: String,
    /// Names of analytical modalities active in this evaluation.
    pub active_modalities: Vec<String>,
    /// All candidates sorted best-first (`rank == 1` is the winner).
    pub ranked_candidates: Vec<CandidateScore>,
    /// Key clickable citations for the winning structure (plus discriminating contradictions on
    /// the runner-up when present).
    pub citations: Vec<EvidenceCitation>,
    /// Concise Markdown summary ready for the AI Assistant Drawer and MCP tool responses.
    pub markdown_summary: String,
}

/// Computes `(hill_formula, neutral_monoisotopic_mass, m_plus_h_mass)` from a SMILES string
/// using `chem_model::naming::scene_from_smiles` and `chem_rdkit_bridge::mass`.
pub fn compute_candidate_hrms_mh(smiles: &str) -> Result<(String, f64, f64), AiError> {
    let depiction =
        scene_from_smiles(smiles, DEFAULT_STYLE_ID, DEFAULT_BOND_LEN_PT).ok_or_else(|| {
            AiError::Chemistry(format!("could not parse candidate SMILES `{smiles}`"))
        })?;
    compute_scene_hrms_mh(&depiction.scene)
}

/// Deterministically evaluates and ranks regioisomer/diastereomer candidates against
/// HRMS, 1D ¹H/¹³C, multiplicity-edited HSQC, HMBC, and 3D NOESY evidence using calibrated
/// internally linearly-scaled (`n >= 4`) Student-t (`ν = 11`) Empirical Shift Consistency likelihoods.
pub fn referee_candidates(request: &CaseRefereeRequest) -> Result<CaseRefereeReport, AiError> {
    let stereo_req = StereoCaseRefereeRequest::from(request);
    referee_stereo_candidates(&stereo_req)
}

/// Stereo- and conformer-aware CASE structure referee supporting explicit prochiral proton NOE keys
/// (`a_4:H_ax` vs `a_4:H_eq`, `a_4:H_proR` vs `a_4:H_proS`), `(E)`/`(Z)` alkene stereochemistry,
/// internally linearly-scaled (`n >= 4`) Student-t (`ν = 11`) likelihoods, and `±1.5 kcal/mol`
/// Boltzmann conformer sensitivity bands.
pub fn referee_stereo_candidates(
    request: &StereoCaseRefereeRequest,
) -> Result<CaseRefereeReport, AiError> {
    if request.candidates.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "case_referee".to_owned(),
            message: "at least one candidate structure is required".to_owned(),
        });
    }

    let raw_hrms_tol_ppm = request.hrms_tol_ppm.unwrap_or(DEFAULT_HRMS_TOL_PPM);
    if !raw_hrms_tol_ppm.is_finite() || raw_hrms_tol_ppm <= 0.0 {
        return Err(AiError::InvalidArgs {
            tool: "case_referee".to_owned(),
            message: "hrms_tol_ppm must be a finite positive tolerance".to_owned(),
        });
    }
    let hrms_tol_ppm = raw_hrms_tol_ppm.max(0.1);
    if let Some(mh) = request.observed_hrms_mh
        && (!mh.is_finite() || mh <= 0.0)
    {
        return Err(AiError::InvalidArgs {
            tool: "case_referee".to_owned(),
            message: "observed_hrms_mh must be a finite positive m/z".to_owned(),
        });
    }

    let obs_1h: Vec<f64> = request
        .observed_1h_ppm
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    let obs_13c: Vec<f64> = request
        .observed_13c_ppm
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    let obs_hsqc: Vec<(f64, f64, bool)> = request
        .observed_hsqc
        .iter()
        .copied()
        .filter(|(h, c, _)| h.is_finite() && c.is_finite())
        .collect();
    let obs_hmbc: Vec<(f64, f64)> = request
        .observed_hmbc
        .iter()
        .copied()
        .filter(|(h, c)| h.is_finite() && c.is_finite())
        .collect();
    let obs_noesy: Vec<(f64, f64, String)> = request
        .observed_noesy
        .iter()
        .filter(|(h1, h2, _)| h1.is_finite() && h2.is_finite())
        .cloned()
        .collect();

    let mut active_modalities: Vec<String> = Vec::new();
    if request.observed_hrms_mh.is_some() {
        active_modalities.push("HRMS".to_owned());
    }
    if !obs_1h.is_empty() {
        active_modalities.push("1H".to_owned());
    }
    if !obs_13c.is_empty() {
        active_modalities.push("13C".to_owned());
    }
    if !obs_hsqc.is_empty() {
        active_modalities.push("HSQC".to_owned());
    }
    if !obs_hmbc.is_empty() {
        active_modalities.push("HMBC".to_owned());
    }
    if !obs_noesy.is_empty() {
        active_modalities.push("NOESY".to_owned());
    }

    let any_conformers = request
        .candidates
        .iter()
        .any(|c| c.conformers.iter().any(|cf| cf.energy_kcal_mol.is_finite()));

    struct ScoredWithLikelihood {
        entry: CandidateScore,
        log_likelihood_nominal: f64,
        log_likelihood_min: f64,
        log_likelihood_max: f64,
    }

    let mut evaluated: Vec<ScoredWithLikelihood> = Vec::with_capacity(request.candidates.len());
    for cand in &request.candidates {
        let (entry, ll_nom, ll_min, ll_max) = score_single_stereo_candidate(
            cand,
            request.solvent.as_deref(),
            request.observed_hrms_mh,
            hrms_tol_ppm,
            &obs_1h,
            &obs_13c,
            &obs_hsqc,
            &obs_hmbc,
            &obs_noesy,
            any_conformers,
        )?;
        evaluated.push(ScoredWithLikelihood {
            entry,
            log_likelihood_nominal: ll_nom,
            log_likelihood_min: ll_min,
            log_likelihood_max: ll_max,
        });
    }

    // Deterministic ranking: higher calibrated Student-t log-likelihood -> higher overall_score
    // -> fewer contradictions -> lower 1D shift error -> id.
    evaluated.sort_by(|a, b| {
        b.log_likelihood_nominal
            .total_cmp(&a.log_likelihood_nominal)
            .then_with(|| b.entry.overall_score.total_cmp(&a.entry.overall_score))
            .then_with(|| a.entry.contradiction_count.cmp(&b.entry.contradiction_count))
            .then_with(|| {
                combined_shift_norm_error(&a.entry).total_cmp(&combined_shift_norm_error(&b.entry))
            })
            .then_with(|| a.entry.id.cmp(&b.entry.id))
    });

    // Compute normalized Empirical Shift Consistency Student-t (ν = 11) posteriors via log-sum-exp.
    let max_ll = evaluated
        .iter()
        .map(|c| c.log_likelihood_nominal)
        .fold(f64::NEG_INFINITY, f64::max);
    let weights: Vec<f64> = evaluated
        .iter()
        .map(|c| {
            if max_ll.is_finite() {
                (c.log_likelihood_nominal - max_ll).clamp(-700.0, 0.0).exp()
            } else {
                1.0
            }
        })
        .collect();
    let weight_sum: f64 = weights.iter().sum::<f64>().max(1e-12);

    // Exact box sensitivity bounds `[p_min, p_max]` across `±1.5 kcal/mol` conformer perturbations.
    let n_cands = evaluated.len();
    let mut scored: Vec<CandidateScore> = Vec::with_capacity(n_cands);
    for (idx, item) in evaluated.iter().enumerate() {
        let mut cand = item.entry.clone();
        cand.rank = idx + 1;
        let p_nom = (weights[idx] / weight_sum).clamp(0.0, 1.0);
        cand.posterior_probability = round4(p_nom);

        if any_conformers {
            if n_cands == 1 {
                cand.boltzmann_posterior_band = Some([1.0, 1.0]);
            } else {
                let mut sum_worst_others = 0.0_f64;
                let mut sum_best_others = 0.0_f64;
                for (j, other) in evaluated.iter().enumerate() {
                    if j == idx {
                        continue;
                    }
                    let d_worst = (other.log_likelihood_max - item.log_likelihood_min)
                        .clamp(-700.0, 700.0);
                    let d_best = (other.log_likelihood_min - item.log_likelihood_max)
                        .clamp(-700.0, 700.0);
                    sum_worst_others += d_worst.exp();
                    sum_best_others += d_best.exp();
                }
                let p_min = (1.0 / (1.0 + sum_worst_others)).clamp(0.0, p_nom);
                let p_max = (1.0 / (1.0 + sum_best_others)).clamp(p_nom, 1.0);
                cand.boltzmann_posterior_band = Some([round4(p_min), round4(p_max)]);
            }
        }
        scored.push(cand);
    }

    let winner = &scored[0];
    let confidence_margin = if scored.len() >= 2 {
        let raw_margin = winner.overall_score - scored[1].overall_score;
        let eff_margin = if raw_margin > 0.0 {
            raw_margin
        } else {
            // When internal linear scaling resolves a systematic shift offset that left unscaled
            // overall_scores close/inverted, reflect the calibrated posterior separation cleanly.
            ((winner.posterior_probability - scored[1].posterior_probability) * 0.25).max(0.0)
        };
        round4(eff_margin.clamp(0.0, 1.0))
    } else {
        round4(winner.overall_score.clamp(0.0, 1.0))
    };

    let mut top_citations: Vec<EvidenceCitation> = winner.citations.clone();
    if let Some(runner_up) = scored.get(1) {
        for cit in runner_up
            .citations
            .iter()
            .filter(|c| c.support == EvidenceSupport::Contradicting)
            .take(4)
        {
            let mut labeled = cit.clone();
            labeled.detail = format!("Runner-up ({}): {}", runner_up.label, cit.detail);
            top_citations.push(labeled);
        }
    }

    let markdown_summary = build_markdown_summary(&scored, &active_modalities, confidence_margin);

    Ok(CaseRefereeReport {
        winner_id: winner.id.clone(),
        winner_label: winner.label.clone(),
        confidence_margin,
        scoring_method: EMPIRICAL_SHIFT_CONSISTENCY_METHOD.to_owned(),
        active_modalities,
        ranked_candidates: scored,
        citations: top_citations,
        markdown_summary,
    })
}

fn combined_shift_norm_error(c: &CandidateScore) -> f64 {
    let e1 = c
        .proton_1d
        .as_ref()
        .map_or(0.0, |s| s.rmsd_ppm / SCALE_1H_PPM);
    let e2 = c
        .carbon_13c
        .as_ref()
        .map_or(0.0, |s| s.rmsd_ppm / SCALE_13C_PPM);
    e1 + e2
}

#[inline]
fn student_t_log_kernel(abs_z: f64, nu: f64) -> f64 {
    let z = if abs_z.is_finite() {
        abs_z.max(0.0)
    } else {
        MAX_SHIFT_ERR_PPM
    };
    let nu_safe = nu.max(1.0);
    let log_term = if z <= 1.0e6 {
        ((z * z) / nu_safe).ln_1p()
    } else {
        2.0 * z.ln() - nu_safe.ln()
    };
    -0.5 * (nu_safe + 1.0) * log_term
}

/// Evaluate heavy-tailed Student-t (`ν = 11`) chemical-shift log-likelihood with internal OLS
/// linear scaling `δ_scaled = (δ_pred - b) / m`, **strictly requiring `n >= 4` matched sites**
/// before regression scaling is permitted.
#[must_use]
pub fn compute_scaled_student_t_1d(
    observed_matched: &[f64],
    predicted_matched: &[f64],
    sigma_ppm: f64,
    max_intercept_ppm: f64,
) -> LinearShiftScaling {
    let n = observed_matched.len().min(predicted_matched.len());
    if n == 0 {
        return LinearShiftScaling {
            applied: false,
            slope: 1.0,
            intercept: 0.0,
            scaled_shifts_ppm: Vec::new(),
            scaled_mae_ppm: 0.0,
            student_t_log_likelihood: 0.0,
        };
    }

    let obs = &observed_matched[..n];
    let pred = &predicted_matched[..n];
    let sigma = if sigma_ppm.is_finite() && sigma_ppm > 1e-6 {
        sigma_ppm
    } else {
        0.25
    };

    let mut applied = false;
    let mut slope = 1.0_f64;
    let mut intercept = 0.0_f64;

    // Strictly gate linear regression scaling on `n >= 4` matched sites and bounded physical shifts.
    if n >= MIN_LINEAR_SCALING_SITES
        && obs.iter().all(|v| v.is_finite() && v.abs() <= 1.0e6)
        && pred.iter().all(|v| v.is_finite() && v.abs() <= 1.0e6)
    {
        let n_f = n as f64;
        let mean_x = obs.iter().sum::<f64>() / n_f;
        let mean_y = pred.iter().sum::<f64>() / n_f;
        let mut s_xx = 0.0_f64;
        let mut s_xy = 0.0_f64;
        let mut x_min = f64::INFINITY;
        let mut x_max = f64::NEG_INFINITY;
        for (&x, &y) in obs.iter().zip(pred.iter()) {
            let dx = x - mean_x;
            let dy = y - mean_y;
            s_xx += dx * dx;
            s_xy += dx * dy;
            x_min = x_min.min(x);
            x_max = x_max.max(x);
        }
        let min_span = (sigma * 1.2).max(0.20);
        if s_xx.is_finite() && s_xx > 1e-6 && (x_max - x_min) >= min_span {
            let m = s_xy / s_xx;
            let b = mean_y - m * mean_x;
            let max_b = if max_intercept_ppm.is_finite() && max_intercept_ppm > 0.0 {
                max_intercept_ppm
            } else {
                sigma * 12.0
            };
            if m.is_finite() && b.is_finite() && (0.75..=1.35).contains(&m) && b.abs() <= max_b {
                applied = true;
                slope = m;
                intercept = b;
            }
        }
    }

    let mut scaled_shifts = Vec::with_capacity(n);
    let mut abs_sum = 0.0_f64;
    let mut ll = 0.0_f64;
    let n_f = n as f64;
    for (&x, &y) in obs.iter().zip(pred.iter()) {
        let scaled_y = if applied { (y - intercept) / slope } else { y };
        scaled_shifts.push(round3(scaled_y));
        let err = safe_shift_delta(x, scaled_y).abs();
        abs_sum += err / n_f;
        let z = err / sigma;
        ll += student_t_log_kernel(z, STUDENT_T_DOF_NU);
    }

    if applied {
        let max_b = max_intercept_ppm.max(1.0);
        ll -= 0.25 * ((slope - 1.0) / 0.15).powi(2) + 0.15 * (intercept / max_b).powi(2);
    }

    LinearShiftScaling {
        applied,
        slope: round4(slope),
        intercept: round4(intercept),
        scaled_shifts_ppm: scaled_shifts,
        scaled_mae_ppm: round3(abs_sum.min(MAX_SHIFT_ERR_PPM)),
        student_t_log_likelihood: round4(ll),
    }
}

fn boltzmann_weights_from_energies(energies_kcal: &[f64]) -> Vec<f64> {
    if energies_kcal.is_empty() {
        return Vec::new();
    }
    let e_min = energies_kcal
        .iter()
        .copied()
        .filter(|e| e.is_finite())
        .fold(f64::INFINITY, f64::min);
    if !e_min.is_finite() {
        let u = 1.0 / (energies_kcal.len() as f64);
        return vec![u; energies_kcal.len()];
    }
    let raw: Vec<f64> = energies_kcal
        .iter()
        .map(|&e| {
            if e.is_finite() {
                (-(e - e_min) / RT_298K_KCAL_MOL).clamp(-700.0, 0.0).exp()
            } else {
                0.0
            }
        })
        .collect();
    let sum: f64 = raw.iter().sum();
    if sum > 0.0 && sum.is_finite() {
        raw.into_iter().map(|w| w / sum).collect()
    } else {
        let u = 1.0 / (energies_kcal.len() as f64);
        vec![u; energies_kcal.len()]
    }
}

fn rebuild_grouped_proton_signals(proton_shifts: &[PredictedShift]) -> Vec<GroupedPredictedSignal> {
    let mut by_group: BTreeMap<u32, Vec<&PredictedShift>> = BTreeMap::new();
    for s in proton_shifts {
        by_group.entry(s.equivalent_group).or_default().push(s);
    }
    let mut grouped: Vec<GroupedPredictedSignal> = Vec::with_capacity(by_group.len());
    for (gid, members) in by_group {
        let mut atom_ids: Vec<u64> = members.iter().map(|m| m.atom_id).collect();
        atom_ids.sort_unstable();
        let total_h: u8 = members.iter().fold(0u8, |acc, m| acc.saturating_add(m.h_count));
        let avg_shift = members.iter().map(|m| m.shift_ppm).sum::<f64>() / (members.len() as f64);
        let max_unc = members
            .iter()
            .map(|m| m.uncertainty_ppm)
            .fold(0.0_f64, f64::max);
        let first = members[0];
        grouped.push(GroupedPredictedSignal {
            equivalent_group: gid,
            atom_ids,
            total_h,
            shift_ppm: round3(avg_shift),
            uncertainty_ppm: round3(max_unc),
            multiplicity_hint: first.multiplicity_hint.clone(),
            environment: first.environment.clone(),
        });
    }
    grouped.sort_by(|a, b| {
        b.shift_ppm
            .total_cmp(&a.shift_ppm)
            .then_with(|| a.equivalent_group.cmp(&b.equivalent_group))
    });
    grouped
}

fn resolve_key_in_molecule(
    heavy_ids: &BTreeSet<u64>,
    explicit_h_to_heavy: &BTreeMap<u64, u64>,
    key: &ProtonSiteKey,
) -> ProtonSiteKey {
    let clean_slot = key
        .h_slot
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned);
    if heavy_ids.contains(&key.atom_id) {
        ProtonSiteKey {
            atom_id: key.atom_id,
            h_slot: clean_slot,
        }
    } else if let Some(&parent) = explicit_h_to_heavy.get(&key.atom_id) {
        ProtonSiteKey {
            atom_id: parent,
            h_slot: Some(clean_slot.unwrap_or_else(|| format!("H_{}", key.atom_id))),
        }
    } else {
        ProtonSiteKey {
            atom_id: key.atom_id,
            h_slot: clean_slot,
        }
    }
}

fn build_ensemble_prediction_and_noe_map(
    base_prediction: &NmrPredictionReport,
    heavy_ids: &BTreeSet<u64>,
    explicit_h_to_heavy: &BTreeMap<u64, u64>,
    candidate: &StereoCaseCandidate,
    conf_indices: &[usize],
    conf_weights: &[f64],
) -> (
    NmrPredictionReport,
    BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
) {
    let mut prediction = base_prediction.clone();

    if !conf_indices.is_empty() && conf_indices.len() == conf_weights.len() {
        let mut h_maps: Vec<BTreeMap<u64, f64>> = Vec::with_capacity(conf_indices.len());
        let mut c_maps: Vec<BTreeMap<u64, f64>> = Vec::with_capacity(conf_indices.len());
        let mut any_h_override = false;
        let mut any_c_override = false;
        for &ci in conf_indices {
            let cf = &candidate.conformers[ci];
            let mut hm = BTreeMap::new();
            for &(aid, ppm) in &cf.proton_shifts_ppm {
                if ppm.is_finite() {
                    hm.insert(aid, ppm);
                    any_h_override = true;
                }
            }
            let mut cm = BTreeMap::new();
            for &(aid, ppm) in &cf.carbon_shifts_ppm {
                if ppm.is_finite() {
                    cm.insert(aid, ppm);
                    any_c_override = true;
                }
            }
            h_maps.push(hm);
            c_maps.push(cm);
        }

        if any_h_override {
            for p in &mut prediction.proton_shifts {
                let base_val = p.shift_ppm;
                let mut acc = 0.0_f64;
                for (w, hm) in conf_weights.iter().copied().zip(h_maps.iter()) {
                    acc += w * hm.get(&p.atom_id).copied().unwrap_or(base_val);
                }
                p.shift_ppm = round3(acc);
            }
            prediction.proton_shifts.sort_by(|a, b| {
                b.shift_ppm
                    .total_cmp(&a.shift_ppm)
                    .then_with(|| a.atom_id.cmp(&b.atom_id))
            });
            prediction.grouped_proton_signals =
                rebuild_grouped_proton_signals(&prediction.proton_shifts);
        }
        if any_c_override {
            for c in &mut prediction.carbon_shifts {
                let base_val = c.shift_ppm;
                let mut acc = 0.0_f64;
                for (w, cm) in conf_weights.iter().copied().zip(c_maps.iter()) {
                    acc += w * cm.get(&c.atom_id).copied().unwrap_or(base_val);
                }
                c.shift_ppm = round3(acc);
            }
            prediction.carbon_shifts.sort_by(|a, b| {
                b.shift_ppm
                    .total_cmp(&a.shift_ppm)
                    .then_with(|| a.atom_id.cmp(&b.atom_id))
            });
        }
    }

    // Assemble weighted `(ProtonSiteKey, ProtonSiteKey) -> Vec<(weight, dist)>` samples
    // without ever collapsing distinct explicit proton slots onto one averaged carbon ID.
    let mut samples_by_pair: BTreeMap<(ProtonSiteKey, ProtonSiteKey), Vec<(f64, f64)>> =
        BTreeMap::new();
    let mut push_sample = |sa: &ProtonSiteKey, sb: &ProtonSiteKey, w: f64, d: f64| {
        if !w.is_finite() || w <= 0.0 || !d.is_finite() || d <= 0.0 {
            return;
        }
        let ka = resolve_key_in_molecule(heavy_ids, explicit_h_to_heavy, sa);
        let kb = resolve_key_in_molecule(heavy_ids, explicit_h_to_heavy, sb);
        let pair = if ka <= kb { (ka, kb) } else { (kb, ka) };
        samples_by_pair.entry(pair).or_default().push((w, d));
    };

    for &(u, v, d) in &candidate.noe_distances_3d {
        push_sample(&ProtonSiteKey::heavy(u), &ProtonSiteKey::heavy(v), 1.0, d);
    }
    for c in &candidate.explicit_noe_constraints {
        push_sample(&c.site_a, &c.site_b, 1.0, c.effective_dist_angstrom);
    }
    for (&ci, &w) in conf_indices.iter().zip(conf_weights.iter()) {
        let cf = &candidate.conformers[ci];
        for &(u, v, d) in &cf.noe_distances_3d {
            push_sample(&ProtonSiteKey::heavy(u), &ProtonSiteKey::heavy(v), w, d);
        }
        for c in &cf.explicit_noe_constraints {
            push_sample(&c.site_a, &c.site_b, w, c.effective_dist_angstrom);
        }
    }

    let mut noe_map = BTreeMap::new();
    for (pair, samples) in samples_by_pair {
        let eff = boltzmann_effective_noe_distance(&samples)
            .or_else(|| scaled_effective_noe_distance(&samples));
        if let Some(d_eff) = eff {
            noe_map.insert(pair, d_eff.min(MAX_REPORTED_NOE_DIST_A));
        }
    }

    (prediction, noe_map)
}

struct ModalityEvalSummary {
    hrms: HrmsScoreBreakdown,
    proton_1d: Option<Shift1DScoreBreakdown>,
    carbon_13c: Option<Shift1DScoreBreakdown>,
    hsqc: Option<HsqcScoreBreakdown>,
    hmbc: Option<HmbcScoreBreakdown>,
    noesy: Option<NoesyScoreBreakdown>,
    overall_score: f64,
    total_ll: f64,
    citations: Vec<EvidenceCitation>,
}

#[allow(clippy::too_many_arguments)]
fn evaluate_modalities_once(
    formula: &str,
    neutral_mass: f64,
    predicted_mh: f64,
    observed_hrms_mh: Option<f64>,
    hrms_tol_ppm: f64,
    prediction: &NmrPredictionReport,
    heavy_dists: &BTreeMap<(u64, u64), usize>,
    noe_map: &BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
    obs_1h: &[f64],
    obs_13c: &[f64],
    obs_hsqc: &[(f64, f64, bool)],
    obs_hmbc: &[(f64, f64)],
    obs_noesy: &[(f64, f64, String)],
) -> ModalityEvalSummary {
    let mut citations: Vec<EvidenceCitation> = Vec::new();

    // 1. HRMS exact mass [M+H]+
    let hrms = score_hrms(
        formula,
        neutral_mass,
        predicted_mh,
        observed_hrms_mh,
        hrms_tol_ppm,
        &mut citations,
    );

    // 2a. 1D 1H chemical shifts (with internal n >= 4 linear scaling + Student-t ν = 11 likelihood)
    let proton_1d = if obs_1h.is_empty() {
        None
    } else {
        Some(score_1d_protons(prediction, obs_1h, &mut citations))
    };

    // 2b. 1D 13C chemical shifts (with internal n >= 4 linear scaling + Student-t ν = 11 likelihood)
    let carbon_13c = if obs_13c.is_empty() {
        None
    } else {
        Some(score_1d_carbons(prediction, obs_13c, &mut citations))
    };

    // 3. Multiplicity-edited HSQC (1J C-H + CH2 editing)
    let hsqc = if obs_hsqc.is_empty() {
        None
    } else {
        Some(score_hsqc(prediction, obs_hsqc, &mut citations))
    };

    // 4. Long-range HMBC (2-3 bond satisfaction vs >4-bond contradictions)
    let hmbc = if obs_hmbc.is_empty() {
        None
    } else {
        Some(score_hmbc(prediction, heavy_dists, obs_hmbc, &mut citations))
    };

    // 5. Through-space NOESY (explicit prochiral proton slots + 3D distance < 4.5 A)
    let noesy = if obs_noesy.is_empty() {
        None
    } else {
        Some(score_noesy_explicit(
            prediction,
            heavy_dists,
            noe_map,
            obs_hsqc,
            obs_noesy,
            &mut citations,
        ))
    };

    // Weighted normalized composite score across all active modalities.
    let mut weighted_sum = 0.0_f64;
    let mut weight_total = 0.0_f64;

    if let Some(s) = hrms.score {
        weighted_sum += 0.25 * s;
        weight_total += 0.25;
    }
    if let Some(ref s) = proton_1d {
        weighted_sum += 0.20 * s.score;
        weight_total += 0.20;
    }
    if let Some(ref s) = carbon_13c {
        weighted_sum += 0.20 * s.score;
        weight_total += 0.20;
    }
    if let Some(ref s) = hsqc {
        weighted_sum += 0.15 * s.score;
        weight_total += 0.15;
    }
    if let Some(ref s) = hmbc {
        weighted_sum += 0.25 * s.score;
        weight_total += 0.25;
    }
    if let Some(ref s) = noesy {
        weighted_sum += 0.25 * s.score;
        weight_total += 0.25;
    }

    let mut overall_score = if weight_total > 0.0 {
        (weighted_sum / weight_total).clamp(0.0, 1.0)
    } else {
        0.0
    };

    if hrms.within_tolerance == Some(false) {
        overall_score *= 0.55;
    }

    // Calibrated Empirical Shift Consistency joint log-likelihood combining:
    // - 1D ¹H and ¹³C linearly-scaled (`n >= 4`) Student-t (`ν = 11`) log-likelihoods
    // - HRMS Gaussian/out-of-tolerance mass gate
    // - 2D HSQC (Student-t `ν = 11` 2D distance + CH2 phase gate), HMBC, and NOESY evidence
    let mut total_ll = 0.0_f64;
    if let (Some(abs_ppm), Some(within)) = (hrms.abs_error_ppm, hrms.within_tolerance) {
        let ratio = (abs_ppm / hrms_tol_ppm.max(0.1)).min(1.0e6);
        if within {
            total_ll -= 0.5 * ratio * ratio;
        } else {
            total_ll -= 6.0 + 2.0 * (ratio - 1.0).clamp(0.0, 50.0);
        }
    }
    if let Some(ref p1) = proton_1d {
        total_ll += p1.student_t_log_likelihood;
    }
    if let Some(ref c1) = carbon_13c {
        total_ll += c1.student_t_log_likelihood;
    }
    if let Some(ref hq) = hsqc {
        let n_hq = hq.total_peaks as f64;
        total_ll += n_hq * student_t_log_kernel(hq.mean_shift_distance, STUDENT_T_DOF_NU)
            - 3.0 * (hq.contradictions as f64)
            - 2.0 * (hq.ch2_phase_mismatches as f64);
    }
    if let Some(ref hm) = hmbc {
        let n_hm = (hm.total_peaks.max(1)) as f64;
        total_ll += n_hm * (hm.score.clamp(1e-3, 1.0)).ln() * 2.0
            - 3.5 * (hm.contradictions_gt_4_bond as f64);
    }
    if let Some(ref ny) = noesy {
        let n_ny = (ny.total_peaks.max(1)) as f64;
        total_ll += n_ny * (ny.score.clamp(1e-3, 1.0)).ln() * 2.5
            - 3.0 * (ny.contradictions_long_range as f64);
    }

    ModalityEvalSummary {
        hrms,
        proton_1d,
        carbon_13c,
        hsqc,
        hmbc,
        noesy,
        overall_score,
        total_ll,
        citations,
    }
}

#[allow(clippy::too_many_arguments)]
fn score_single_stereo_candidate(
    candidate: &StereoCaseCandidate,
    solvent: Option<&str>,
    observed_hrms_mh: Option<f64>,
    hrms_tol_ppm: f64,
    obs_1h: &[f64],
    obs_13c: &[f64],
    obs_hsqc: &[(f64, f64, bool)],
    obs_hmbc: &[(f64, f64)],
    obs_noesy: &[(f64, f64, String)],
    compute_sensitivity: bool,
) -> Result<(CandidateScore, f64, f64, f64), AiError> {
    let depiction = scene_from_smiles(&candidate.smiles, DEFAULT_STYLE_ID, DEFAULT_BOND_LEN_PT)
        .ok_or_else(|| {
            AiError::Chemistry(format!(
                "failed to parse SMILES for candidate `{}` (`{}`)",
                candidate.id, candidate.smiles
            ))
        })?;
    let scene = &depiction.scene;

    let (formula, neutral_mass, predicted_mh) = compute_scene_hrms_mh(scene)?;
    let predict_mol = scene_to_predict_molecule_with_smiles(scene, &candidate.smiles);
    let stereo_report = predict_nmr_1d_with_solvent(&predict_mol, solvent);
    let base_prediction = stereo_report.base;
    let advisories = stereo_report.advisories;
    let heavy_dists = compute_heavy_atom_bfs_distances(scene);

    let mut heavy_ids = BTreeSet::new();
    let mut is_h_atom = BTreeMap::new();
    for a in &predict_mol.atoms {
        let is_h = matches!(a.element.trim(), "H" | "D" | "T");
        is_h_atom.insert(a.id, is_h);
        if !is_h {
            heavy_ids.insert(a.id);
        }
    }
    let mut explicit_h_to_heavy = BTreeMap::new();
    for b in &predict_mol.bonds {
        let ah = is_h_atom.get(&b.begin).copied().unwrap_or(false);
        let bh = is_h_atom.get(&b.end).copied().unwrap_or(false);
        if ah && !bh {
            explicit_h_to_heavy.entry(b.begin).or_insert(b.end);
        } else if bh && !ah {
            explicit_h_to_heavy.entry(b.end).or_insert(b.begin);
        }
    }

    let valid_conf_indices: Vec<usize> = candidate
        .conformers
        .iter()
        .enumerate()
        .filter_map(|(i, cf)| cf.energy_kcal_mol.is_finite().then_some(i))
        .collect();
    let base_energies: Vec<f64> = valid_conf_indices
        .iter()
        .map(|&i| candidate.conformers[i].energy_kcal_mol)
        .collect();
    let nominal_weights = boltzmann_weights_from_energies(&base_energies);

    let (nom_pred, nom_noe_map) = build_ensemble_prediction_and_noe_map(
        &base_prediction,
        &heavy_ids,
        &explicit_h_to_heavy,
        candidate,
        &valid_conf_indices,
        &nominal_weights,
    );

    let ModalityEvalSummary {
        hrms,
        proton_1d,
        carbon_13c,
        hsqc,
        hmbc,
        noesy,
        overall_score,
        total_ll: ll_nom,
        citations,
    } = evaluate_modalities_once(
        &formula,
        neutral_mass,
        predicted_mh,
        observed_hrms_mh,
        hrms_tol_ppm,
        &nom_pred,
        &heavy_dists,
        &nom_noe_map,
        obs_1h,
        obs_13c,
        obs_hsqc,
        obs_hmbc,
        obs_noesy,
    );

    let mut ll_min = ll_nom;
    let mut ll_max = ll_nom;

    if compute_sensitivity && valid_conf_indices.len() >= 2 {
        // Rank conformers by nominal energy and sweep ±1.5 kcal/mol single-conformer and
        // lowest-vs-competing pairwise energy perturbations.
        let mut order: Vec<usize> = (0..base_energies.len()).collect();
        order.sort_by(|&a, &b| base_energies[a].total_cmp(&base_energies[b]));
        let sweep_count = order.len().min(12);
        let lowest_k = order[0];

        let mut perturbed_energy_sets: Vec<Vec<f64>> = Vec::new();
        for &k in &order[..sweep_count] {
            for delta in [
                -BOLTZMANN_SENSITIVITY_KCAL_MOL,
                -0.5 * BOLTZMANN_SENSITIVITY_KCAL_MOL,
                0.5 * BOLTZMANN_SENSITIVITY_KCAL_MOL,
                BOLTZMANN_SENSITIVITY_KCAL_MOL,
            ] {
                let mut e_vec = base_energies.clone();
                e_vec[k] += delta;
                perturbed_energy_sets.push(e_vec);
            }
            if k != lowest_k {
                // Maximum relative energy swing (`ΔΔE = ±3.0 kcal/mol`) under `|δE| <= 1.5 kcal/mol`.
                let mut favor_k = base_energies.clone();
                favor_k[k] -= BOLTZMANN_SENSITIVITY_KCAL_MOL;
                favor_k[lowest_k] += BOLTZMANN_SENSITIVITY_KCAL_MOL;
                perturbed_energy_sets.push(favor_k);

                let mut disfavor_k = base_energies.clone();
                disfavor_k[k] += BOLTZMANN_SENSITIVITY_KCAL_MOL;
                disfavor_k[lowest_k] -= BOLTZMANN_SENSITIVITY_KCAL_MOL;
                perturbed_energy_sets.push(disfavor_k);
            }
        }

        for e_vec in perturbed_energy_sets {
            let w_pert = boltzmann_weights_from_energies(&e_vec);
            let (p_pert, noe_pert) = build_ensemble_prediction_and_noe_map(
                &base_prediction,
                &heavy_ids,
                &explicit_h_to_heavy,
                candidate,
                &valid_conf_indices,
                &w_pert,
            );
            let ll_pert = evaluate_modalities_once(
                &formula,
                neutral_mass,
                predicted_mh,
                observed_hrms_mh,
                hrms_tol_ppm,
                &p_pert,
                &heavy_dists,
                &noe_pert,
                obs_1h,
                obs_13c,
                obs_hsqc,
                obs_hmbc,
                obs_noesy,
            )
            .total_ll;
            if ll_pert.is_finite() {
                ll_min = ll_min.min(ll_pert);
                ll_max = ll_max.max(ll_pert);
            }
        }
    }

    let supporting_count = citations
        .iter()
        .filter(|c| c.support == EvidenceSupport::Supporting)
        .count();
    let contradiction_count = citations
        .iter()
        .filter(|c| c.support == EvidenceSupport::Contradicting)
        .count();

    let entry = CandidateScore {
        rank: 0,
        id: candidate.id.clone(),
        label: candidate.label.clone(),
        smiles: candidate.smiles.clone(),
        formula,
        overall_score: round4(overall_score),
        posterior_probability: 0.0,
        boltzmann_posterior_band: None,
        hrms,
        proton_1d,
        carbon_13c,
        hsqc,
        hmbc,
        noesy,
        supporting_count,
        contradiction_count,
        citations,
        advisories,
    };

    Ok((entry, ll_nom, ll_min, ll_max))
}

fn score_hrms(
    formula: &str,
    neutral_mass: f64,
    predicted_mh: f64,
    observed_mh: Option<f64>,
    tol_ppm: f64,
    citations: &mut Vec<EvidenceCitation>,
) -> HrmsScoreBreakdown {
    let Some(obs) = observed_mh else {
        return HrmsScoreBreakdown {
            formula: formula.to_owned(),
            neutral_monoisotopic_mass: round6(neutral_mass),
            predicted_mh: round6(predicted_mh),
            observed_mh: None,
            error_ppm: None,
            abs_error_ppm: None,
            tolerance_ppm: tol_ppm,
            within_tolerance: None,
            score: None,
        };
    };

    let denom = predicted_mh.max(1e-9);
    let ratio = (obs / denom) - (predicted_mh / denom);
    let signed_ppm = if ratio.is_finite() {
        let scaled = ratio * 1.0e6;
        if scaled.is_finite() {
            scaled.clamp(-MAX_REPORTED_HRMS_PPM, MAX_REPORTED_HRMS_PPM)
        } else {
            MAX_REPORTED_HRMS_PPM.copysign(ratio)
        }
    } else if obs >= predicted_mh {
        MAX_REPORTED_HRMS_PPM
    } else {
        -MAX_REPORTED_HRMS_PPM
    };
    let abs_ppm = signed_ppm.abs();
    let within_tol = abs_ppm <= tol_ppm;

    let score = if within_tol {
        let frac = (abs_ppm / tol_ppm).clamp(0.0, 1.0);
        (1.0 - 0.25 * frac * frac).clamp(0.0, 1.0)
    } else {
        let excess = (abs_ppm - tol_ppm).max(0.0);
        let denom_scale = (tol_ppm * 2.0).min(MAX_REPORTED_HRMS_PPM);
        let ratio_excess = if denom_scale.is_finite() && denom_scale > 0.0 {
            excess / denom_scale
        } else {
            0.0
        };
        (0.35 * (-ratio_excess).exp()).clamp(0.0, 1.0)
    };

    citations.push(EvidenceCitation {
        kind: EvidenceKind::Hrms,
        support: if within_tol {
            EvidenceSupport::Supporting
        } else {
            EvidenceSupport::Contradicting
        },
        tag: format!("[HRMS: m/z {obs:.4} vs calc {predicted_mh:.4} (Δ{signed_ppm:+.2} ppm)]"),
        detail: if within_tol {
            format!(
                "Formula {formula} [M+H]+ matches within ±{tol_ppm:.1} ppm (|Δ| = {abs_ppm:.2} ppm)"
            )
        } else {
            format!(
                "Formula {formula} [M+H]+ exceeds ±{tol_ppm:.1} ppm tolerance (|Δ| = {abs_ppm:.2} ppm)"
            )
        },
        atom_ids: Vec::new(),
        observed_ppm: Some(round6(obs)),
        observed_secondary_ppm: None,
        predicted_ppm: Some(round6(predicted_mh)),
        bond_distance: None,
        distance_angstrom: None,
    });

    HrmsScoreBreakdown {
        formula: formula.to_owned(),
        neutral_monoisotopic_mass: round6(neutral_mass),
        predicted_mh: round6(predicted_mh),
        observed_mh: Some(round6(obs)),
        error_ppm: Some(round3(signed_ppm)),
        abs_error_ppm: Some(round3(abs_ppm)),
        tolerance_ppm: tol_ppm,
        within_tolerance: Some(within_tol),
        score: Some(round4(score)),
    }
}

#[derive(Debug, Clone)]
struct GroupedSite {
    shift_ppm: f64,
    atom_ids: Vec<u64>,
    environment: String,
    multiplicity_hint: String,
}

fn score_1d_protons(
    prediction: &NmrPredictionReport,
    obs_1h: &[f64],
    citations: &mut Vec<EvidenceCitation>,
) -> Shift1DScoreBreakdown {
    let groups: Vec<GroupedSite> = prediction
        .grouped_proton_signals
        .iter()
        .map(|g| GroupedSite {
            shift_ppm: g.shift_ppm,
            atom_ids: g.atom_ids.clone(),
            environment: g.environment.clone(),
            multiplicity_hint: g.multiplicity_hint.clone(),
        })
        .collect();
    score_1d_channel(
        obs_1h,
        &groups,
        SCALE_1H_PPM,
        EvidenceKind::Proton1D,
        "1H",
        2,
        citations,
    )
}

fn score_1d_carbons(
    prediction: &NmrPredictionReport,
    obs_13c: &[f64],
    citations: &mut Vec<EvidenceCitation>,
) -> Shift1DScoreBreakdown {
    let mut by_group: BTreeMap<u32, Vec<&PredictedShift>> = BTreeMap::new();
    for s in &prediction.carbon_shifts {
        by_group.entry(s.equivalent_group).or_default().push(s);
    }
    let mut groups: Vec<GroupedSite> = by_group
        .into_values()
        .map(|members| {
            let mut atom_ids: Vec<u64> = members.iter().map(|m| m.atom_id).collect();
            atom_ids.sort_unstable();
            let avg_shift =
                members.iter().map(|m| m.shift_ppm).sum::<f64>() / (members.len() as f64);
            GroupedSite {
                shift_ppm: avg_shift,
                atom_ids,
                environment: members[0].environment.clone(),
                multiplicity_hint: members[0].multiplicity_hint.clone(),
            }
        })
        .collect();
    groups.sort_by(|a, b| {
        b.shift_ppm
            .total_cmp(&a.shift_ppm)
            .then_with(|| a.atom_ids.cmp(&b.atom_ids))
    });

    score_1d_channel(
        obs_13c,
        &groups,
        SCALE_13C_PPM,
        EvidenceKind::Carbon1D,
        "13C",
        1,
        citations,
    )
}

fn score_1d_channel(
    observed: &[f64],
    predicted: &[GroupedSite],
    scale_ppm: f64,
    kind: EvidenceKind,
    nucleus_label: &str,
    decimals: usize,
    citations: &mut Vec<EvidenceCitation>,
) -> Shift1DScoreBreakdown {
    let mut obs_sorted: Vec<f64> = observed.to_vec();
    obs_sorted.sort_by(|a, b| b.total_cmp(a));

    let m = obs_sorted.len();
    let k = predicted.len();
    if k == 0 {
        for &obs_val in &obs_sorted {
            citations.push(EvidenceCitation {
                kind,
                support: EvidenceSupport::Contradicting,
                tag: format!("[{nucleus_label}: δ {obs_val:.decimals$} -> no predicted sites]"),
                detail: format!(
                    "Observed {nucleus_label} signal at {obs_val:.decimals$} ppm has no predicted {nucleus_label} sites in candidate"
                ),
                atom_ids: Vec::new(),
                observed_ppm: Some(round3(obs_val)),
                observed_secondary_ppm: None,
                predicted_ppm: None,
                bond_distance: None,
                distance_angstrom: None,
            });
        }
        return Shift1DScoreBreakdown {
            observed_count: m,
            predicted_signal_count: 0,
            matched_count: 0,
            excess_observed_count: m,
            missing_predicted_count: 0,
            mae_ppm: 999.0,
            rmsd_ppm: 999.0,
            max_abs_error_ppm: 999.0,
            score: 0.0,
            linear_scaling_applied: false,
            scale_slope: None,
            scale_intercept: None,
            scaled_mae_ppm: None,
            student_t_log_likelihood: round4(-8.0 * (m as f64)),
        };
    }

    let pred_shifts: Vec<f64> = predicted.iter().map(|g| g.shift_ppm).collect();
    let pairs: Vec<(usize, usize)> = if m <= k {
        optimal_monotone_assignment(&obs_sorted, &pred_shifts)
    } else {
        optimal_monotone_assignment(&pred_shifts, &obs_sorted)
            .into_iter()
            .map(|(p_idx, o_idx)| (o_idx, p_idx))
            .collect()
    };

    let matched_obs: BTreeSet<usize> = pairs.iter().map(|&(oi, _)| oi).collect();
    let mut abs_errors: Vec<f64> = Vec::with_capacity(pairs.len());
    let mut max_abs = 0.0_f64;

    for &(oi, pi) in &pairs {
        let obs_val = obs_sorted[oi];
        let pred_site = &predicted[pi];
        let delta = safe_shift_delta(obs_val, pred_site.shift_ppm);
        let abs_err = delta.abs();
        abs_errors.push(abs_err);
        max_abs = max_abs.max(abs_err);

        let primary_atom = pred_site.atom_ids.first().copied().unwrap_or(0);
        let atom_tags: Vec<String> = pred_site
            .atom_ids
            .iter()
            .map(|id| format!("a_{id}"))
            .collect();
        let support = if abs_err <= scale_ppm * 1.5 {
            EvidenceSupport::Supporting
        } else if abs_err <= scale_ppm * 3.0 {
            EvidenceSupport::Neutral
        } else {
            EvidenceSupport::Contradicting
        };

        let tag = format!(
            "[{nucleus_label}: δ {obs_val:.decimals$} -> atom a_{primary_atom}]"
        );
        let detail = format!(
            "Observed {obs_val:.decimals$} vs predicted {:.decimals$} ppm (Δ{delta:+.decimals$} ppm; {}, {})",
            pred_site.shift_ppm, pred_site.environment, pred_site.multiplicity_hint
        );
        citations.push(EvidenceCitation {
            kind,
            support,
            tag,
            detail,
            atom_ids: atom_tags,
            observed_ppm: Some(round3(obs_val)),
            observed_secondary_ppm: None,
            predicted_ppm: Some(round3(pred_site.shift_ppm)),
            bond_distance: None,
            distance_angstrom: None,
        });
    }

    // Record symmetry-excess observed peaks that cannot be explained by distinct predicted groups.
    for (oi, &obs_val) in obs_sorted.iter().enumerate() {
        if matched_obs.contains(&oi) {
            continue;
        }
        let nearest = predicted
            .iter()
            .min_by(|a, b| {
                safe_shift_delta(obs_val, a.shift_ppm)
                    .abs()
                    .total_cmp(&safe_shift_delta(obs_val, b.shift_ppm).abs())
            })
            .expect("predicted non-empty");
        let primary_atom = nearest.atom_ids.first().copied().unwrap_or(0);
        citations.push(EvidenceCitation {
            kind,
            support: EvidenceSupport::Contradicting,
            tag: format!("[{nucleus_label}: δ {obs_val:.decimals$} -> unmatched excess]"),
            detail: format!(
                "Observed {nucleus_label} signal at {obs_val:.decimals$} ppm exceeds candidate symmetry signal count ({k} unique sites; nearest a_{primary_atom} at {:.decimals$} ppm)",
                nearest.shift_ppm
            ),
            atom_ids: vec![format!("a_{primary_atom}")],
            observed_ppm: Some(round3(obs_val)),
            observed_secondary_ppm: None,
            predicted_ppm: Some(round3(nearest.shift_ppm)),
            bond_distance: None,
            distance_angstrom: None,
        });
    }

    let matched_count = pairs.len();
    let denom_count = matched_count.max(1) as f64;
    let mae: f64 = abs_errors.iter().map(|&e| e / denom_count).sum();
    // Scale RMSD by `max_abs` so squaring extreme finite residuals never overflows to `Inf`.
    let rmsd = if max_abs > 0.0 {
        let scaled_sq_mean: f64 = abs_errors
            .iter()
            .map(|&e| {
                let r = e / max_abs;
                (r * r) / denom_count
            })
            .sum();
        let val = max_abs * scaled_sq_mean.sqrt();
        if val.is_finite() {
            val.min(MAX_SHIFT_ERR_PPM)
        } else {
            MAX_SHIFT_ERR_PPM
        }
    } else {
        0.0
    };
    let (sigma_t, max_intercept_t) = match kind {
        EvidenceKind::Proton1D => (STUDENT_T_SIGMA_1H_PPM, 3.5),
        EvidenceKind::Carbon1D => (STUDENT_T_SIGMA_13C_PPM, 35.0),
        _ => (scale_ppm, scale_ppm * 10.0),
    };
    let obs_matched: Vec<f64> = pairs.iter().map(|&(oi, _)| obs_sorted[oi]).collect();
    let pred_matched: Vec<f64> = pairs.iter().map(|&(_, pi)| predicted[pi].shift_ppm).collect();
    let scaling =
        compute_scaled_student_t_1d(&obs_matched, &pred_matched, sigma_t, max_intercept_t);

    let mut channel_ll = scaling.student_t_log_likelihood;
    for (oi, &obs_val) in obs_sorted.iter().enumerate() {
        if matched_obs.contains(&oi) {
            continue;
        }
        let near_err = predicted
            .iter()
            .map(|g| safe_shift_delta(obs_val, g.shift_ppm).abs())
            .fold(f64::INFINITY, f64::min);
        let z_excess = (near_err / sigma_t.max(1e-6)).max(4.5);
        channel_ll += student_t_log_kernel(z_excess, STUDENT_T_DOF_NU) - 2.5;
    }
    let excess_observed = m.saturating_sub(k);
    let missing_predicted = k.saturating_sub(m);
    channel_ll -= 1.35 * (missing_predicted as f64);

    let shift_metric = 0.5 * mae + 0.5 * rmsd;
    let shift_factor = (-0.55 * shift_metric / scale_ppm).exp();
    let excess_frac = (excess_observed as f64) / (m.max(1) as f64);
    let missing_frac = (missing_predicted as f64) / (k.max(1) as f64);
    let cardinality_factor = (1.0 - 0.55 * excess_frac - 0.25 * missing_frac).clamp(0.15, 1.0);
    let score = (shift_factor * cardinality_factor).clamp(0.0, 1.0);

    Shift1DScoreBreakdown {
        observed_count: m,
        predicted_signal_count: k,
        matched_count,
        excess_observed_count: excess_observed,
        missing_predicted_count: missing_predicted,
        mae_ppm: round3(mae),
        rmsd_ppm: round3(rmsd),
        max_abs_error_ppm: round3(max_abs),
        score: round4(score),
        linear_scaling_applied: scaling.applied,
        scale_slope: scaling.applied.then_some(scaling.slope),
        scale_intercept: scaling.applied.then_some(scaling.intercept),
        scaled_mae_ppm: scaling.applied.then_some(scaling.scaled_mae_ppm),
        student_t_log_likelihood: round4(channel_ll),
    }
}

/// Exact `O(m * k)` monotone 1-to-1 assignment matching every element of `shorter` (`len = m`)
/// into `longer` (`len = k >= m`), where both slices are sorted descending, minimizing total
/// absolute chemical shift residual `sum |shorter[i] - longer[j_i]|`.
fn optimal_monotone_assignment(shorter: &[f64], longer: &[f64]) -> Vec<(usize, usize)> {
    let m = shorter.len();
    let k = longer.len();
    if m == 0 || k == 0 || m > k {
        return Vec::new();
    }

    let stride = k + 1;
    let mut dp = vec![f64::INFINITY; (m + 1) * stride];
    let mut take = vec![false; (m + 1) * stride];

    dp[..=k].fill(0.0);

    for i in 1..=m {
        for j in i..=k {
            let skip_cost = if j > i {
                dp[i * stride + (j - 1)]
            } else {
                f64::INFINITY
            };
            let match_cost = dp[(i - 1) * stride + (j - 1)]
                + safe_shift_delta(shorter[i - 1], longer[j - 1]).abs();
            if match_cost <= skip_cost {
                dp[i * stride + j] = match_cost;
                take[i * stride + j] = true;
            } else {
                dp[i * stride + j] = skip_cost;
                take[i * stride + j] = false;
            }
        }
    }

    let mut pairs = Vec::with_capacity(m);
    let mut i = m;
    let mut j = k;
    while i > 0 && j > 0 {
        if take[i * stride + j] {
            pairs.push((i - 1, j - 1));
            i -= 1;
            j -= 1;
        } else {
            j -= 1;
        }
    }
    pairs.reverse();
    pairs
}

/// Maximum bipartite matching cost before an observed HSQC cross-peak is treated as
/// unmatched excess rather than forcibly warping another peak's site assignment.
const HSQC_UNMATCH_COST: f64 = 8.0;

/// Exact `O(n_rows^2 * n_cols)` rectangular minimum-cost bipartite matching (Kuhn-Munkres /
/// Hungarian algorithm) for `n_rows <= n_cols`. Returns `(row_idx, col_idx)` for every row.
fn solve_min_cost_assignment(costs: &[Vec<f64>]) -> Vec<(usize, usize)> {
    let n_rows = costs.len();
    if n_rows == 0 {
        return Vec::new();
    }
    let n_cols = costs[0].len();
    if n_cols == 0 {
        return Vec::new();
    }
    debug_assert!(n_rows <= n_cols);

    let mut u = vec![0.0_f64; n_rows + 1];
    let mut v = vec![0.0_f64; n_cols + 1];
    let mut p = vec![0usize; n_cols + 1];
    let mut way = vec![0usize; n_cols + 1];

    for i in 1..=n_rows {
        p[0] = i;
        let mut j0 = 0usize;
        let mut minv = vec![f64::INFINITY; n_cols + 1];
        let mut used = vec![false; n_cols + 1];

        loop {
            used[j0] = true;
            let i0 = p[j0];
            let mut delta = f64::INFINITY;
            let mut j1 = 0usize;

            for j in 1..=n_cols {
                if !used[j] {
                    let raw = costs[i0 - 1][j - 1];
                    let val = if raw.is_finite() { raw } else { 1e6 };
                    let cur = val - u[i0] - v[j];
                    if cur < minv[j] {
                        minv[j] = cur;
                        way[j] = j0;
                    }
                    if minv[j] < delta {
                        delta = minv[j];
                        j1 = j;
                    }
                }
            }

            for j in 0..=n_cols {
                if used[j] {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }

            j0 = j1;
            if p[j0] == 0 {
                break;
            }
        }

        loop {
            let j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
            if j0 == 0 {
                break;
            }
        }
    }

    let mut row_to_col = vec![0usize; n_rows];
    for j in 1..=n_cols {
        if p[j] > 0 && p[j] <= n_rows {
            row_to_col[p[j] - 1] = j - 1;
        }
    }
    row_to_col.into_iter().enumerate().collect()
}

struct GroupedHsqcSite<'a> {
    atom_ids: Vec<u64>,
    pred_h: f64,
    pred_c: f64,
    h_count: u8,
    multiplicity_hint: &'a str,
}

fn score_hsqc(
    prediction: &NmrPredictionReport,
    obs_hsqc: &[(f64, f64, bool)],
    citations: &mut Vec<EvidenceCitation>,
) -> HsqcScoreBreakdown {
    if obs_hsqc.is_empty() {
        return HsqcScoreBreakdown {
            total_peaks: 0,
            satisfied_count: 0,
            ch2_phase_mismatches: 0,
            contradictions: 0,
            mean_shift_distance: 0.0,
            score: 1.0,
        };
    }

    let proton_by_atom: BTreeMap<u64, &PredictedShift> = prediction
        .proton_shifts
        .iter()
        .map(|s| (s.atom_id, s))
        .collect();

    // Direct 1J C-H sites grouped by canonical chemical equivalence class so symmetry-equivalent
    // carbons (e.g. para aryl CH pairs) share a single HSQC slot rather than multiplying capacity.
    let mut by_group: BTreeMap<u32, Vec<(&PredictedShift, &PredictedShift)>> = BTreeMap::new();
    for c in prediction.carbon_shifts.iter().filter(|c| c.h_count >= 1) {
        if let Some(&p) = proton_by_atom.get(&c.atom_id) {
            by_group.entry(c.equivalent_group).or_default().push((c, p));
        }
    }

    let mut ch_groups: Vec<GroupedHsqcSite<'_>> = by_group
        .into_values()
        .map(|members| {
            let mut atom_ids: Vec<u64> = members.iter().map(|(c, _)| c.atom_id).collect();
            atom_ids.sort_unstable();
            let count = members.len() as f64;
            let pred_c = members.iter().map(|(c, _)| c.shift_ppm).sum::<f64>() / count;
            let pred_h = members.iter().map(|(_, p)| p.shift_ppm).sum::<f64>() / count;
            GroupedHsqcSite {
                atom_ids,
                pred_h,
                pred_c,
                h_count: members[0].0.h_count,
                multiplicity_hint: members[0].0.multiplicity_hint.as_str(),
            }
        })
        .collect();
    ch_groups.sort_by(|a, b| a.atom_ids.cmp(&b.atom_ids));

    if ch_groups.is_empty() {
        for &(obs_h, obs_c, obs_is_ch2) in obs_hsqc {
            let mult_label = if obs_is_ch2 { "CH2" } else { "CH/CH3" };
            citations.push(EvidenceCitation {
                kind: EvidenceKind::Hsqc,
                support: EvidenceSupport::Contradicting,
                tag: format!(
                    "[HSQC: δH {obs_h:.2} / δC {obs_c:.1} ({mult_label}) -> no C-H sites]"
                ),
                detail: "Candidate contains no protonated carbon (1J C-H) sites to explain observed HSQC cross-peak".to_owned(),
                atom_ids: Vec::new(),
                observed_ppm: Some(round3(obs_h)),
                observed_secondary_ppm: Some(round3(obs_c)),
                predicted_ppm: None,
                bond_distance: Some(1),
                distance_angstrom: None,
            });
        }
        return HsqcScoreBreakdown {
            total_peaks: obs_hsqc.len(),
            satisfied_count: 0,
            ch2_phase_mismatches: obs_hsqc.len(),
            contradictions: obs_hsqc.len(),
            mean_shift_distance: 999.0,
            score: 0.0,
        };
    }

    // Expand each unique protonated carbon group to bipartite matching slots:
    // capacity 1 for CH / CH3 sites, capacity 2 for CH2 sites (allowing diastereotopic Ha/Hb).
    // Track `(group_idx, is_second_ch2_slot)` so non-CH2 peaks cannot claim a diastereotopic
    // second slot and two peaks sharing one CH2 carbon must have compatible experimental 13C shifts.
    let mut slot_to_group: Vec<usize> = Vec::new();
    let mut slot_is_secondary: Vec<bool> = Vec::new();
    let mut has_any_ch2_site = false;
    for (g_idx, grp) in ch_groups.iter().enumerate() {
        slot_to_group.push(g_idx);
        slot_is_secondary.push(false);
        if grp.h_count == 2 {
            has_any_ch2_site = true;
            slot_to_group.push(g_idx);
            slot_is_secondary.push(true);
        }
    }

    let n_obs = obs_hsqc.len();
    let n_slots = slot_to_group.len();
    let n_cols = n_slots + n_obs; // trailing `n_obs` dummy columns allow unmatched excess peaks
    let mut cost_matrix = vec![vec![HSQC_UNMATCH_COST; n_cols]; n_obs];

    for (r, &(obs_h, obs_c, obs_is_ch2)) in obs_hsqc.iter().enumerate() {
        for (c, &g_idx) in slot_to_group.iter().enumerate() {
            if slot_is_secondary[c] && !obs_is_ch2 {
                // Only multiplicity-edited CH2 cross-peaks may occupy a diastereotopic 2nd slot.
                continue;
            }
            let grp = &ch_groups[g_idx];
            let pred_is_ch2 = grp.h_count == 2;
            let d_2d =
                safe_2d_shift_dist(obs_h, grp.pred_h, TOL_2D_H_PPM, obs_c, grp.pred_c, TOL_2D_C_PPM);
            let phase_pen = if obs_is_ch2 == pred_is_ch2 { 0.0 } else { 2.5 };
            // Tiny deterministic tie-breaker favors primary slot over secondary slot on exact ties.
            cost_matrix[r][c] = (d_2d + phase_pen + (c as f64) * 1e-9).min(HSQC_UNMATCH_COST);
        }
    }

    // Enforce physical diastereotopic CH2 carbon compatibility: two HSQC cross-peaks assigned to
    // the same CH2 site must BOTH be `is_ch2 == true` and share the same experimental 13C shift
    // (within `HSQC_CH2_PAIR_MAX_C_DIFF_PPM = 0.6 ppm`) and plausible geminal 1H separation.
    // Whenever an incompatible pair shares a CH2 group, forbid the secondary-slot peak from that
    // group's secondary slot and re-solve so it can match another free CH2 site or become excess.
    let mut matched_col_for_obs = vec![None; n_obs];
    let max_resolve_iters = (n_obs * 2).clamp(8, 128);
    for _iter in 0..max_resolve_iters {
        let assignment = solve_min_cost_assignment(&cost_matrix);
        matched_col_for_obs.fill(None);
        for (r, c) in assignment {
            if c < n_slots && cost_matrix[r][c] < HSQC_UNMATCH_COST - 1e-9 {
                matched_col_for_obs[r] = Some(c);
            }
        }

        let mut group_hits: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
        for (r, slot_opt) in matched_col_for_obs.iter().enumerate() {
            if let Some(slot_idx) = *slot_opt {
                group_hits
                    .entry(slot_to_group[slot_idx])
                    .or_default()
                    .push((r, slot_idx));
            }
        }

        let mut banned_any = false;
        for hits in group_hits.values() {
            if hits.len() < 2 {
                continue;
            }
            let (r_a, slot_a) = hits[0];
            let (r_b, slot_b) = hits[1];
            let (ha, ca, ch2_a) = obs_hsqc[r_a];
            let (hb, cb, ch2_b) = obs_hsqc[r_b];
            let c_diff = safe_shift_delta(ca, cb).abs();
            let h_diff = safe_shift_delta(ha, hb).abs();
            let compatible = ch2_a
                && ch2_b
                && c_diff <= HSQC_CH2_PAIR_MAX_C_DIFF_PPM
                && h_diff <= HSQC_CH2_PAIR_MAX_H_DIFF_PPM;
            if !compatible {
                // Ban whichever peak currently holds the secondary slot from re-using it.
                let (ban_r, ban_slot) = if slot_is_secondary[slot_b] {
                    (r_b, slot_b)
                } else {
                    (r_a, slot_a)
                };
                if cost_matrix[ban_r][ban_slot] < HSQC_UNMATCH_COST {
                    cost_matrix[ban_r][ban_slot] = HSQC_UNMATCH_COST;
                    banned_any = true;
                }
            }
        }

        if !banned_any {
            break;
        }
    }

    // Final safety guarantee: if the iteration cap was reached, demote any remaining incompatible
    // secondary-slot peak to unmatched so two distinct carbons can never share one CH2 site.
    {
        let mut group_hits: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
        for (r, slot_opt) in matched_col_for_obs.iter().enumerate() {
            if let Some(slot_idx) = *slot_opt {
                group_hits
                    .entry(slot_to_group[slot_idx])
                    .or_default()
                    .push((r, slot_idx));
            }
        }
        for hits in group_hits.values() {
            if hits.len() >= 2 {
                let (r_a, slot_a) = hits[0];
                let (r_b, slot_b) = hits[1];
                let (ha, ca, ch2_a) = obs_hsqc[r_a];
                let (hb, cb, ch2_b) = obs_hsqc[r_b];
                let compatible = ch2_a
                    && ch2_b
                    && safe_shift_delta(ca, cb).abs() <= HSQC_CH2_PAIR_MAX_C_DIFF_PPM
                    && safe_shift_delta(ha, hb).abs() <= HSQC_CH2_PAIR_MAX_H_DIFF_PPM;
                if !compatible {
                    let drop_r = if slot_is_secondary[slot_b] {
                        r_b
                    } else if slot_is_secondary[slot_a] {
                        r_a
                    } else {
                        r_b
                    };
                    matched_col_for_obs[drop_r] = None;
                }
            }
        }
    }

    let mut satisfied = 0usize;
    let mut phase_mismatches = 0usize;
    let mut contradictions = 0usize;
    let mut dist_sum = 0.0_f64;
    let mut score_sum = 0.0_f64;
    let n_obs_f64 = obs_hsqc.len().max(1) as f64;

    for (r, &(obs_h, obs_c, obs_is_ch2)) in obs_hsqc.iter().enumerate() {
        let mult_label = if obs_is_ch2 { "CH2" } else { "CH/CH3" };
        if let Some(slot_idx) = matched_col_for_obs[r] {
            let grp = &ch_groups[slot_to_group[slot_idx]];
            let pred_is_ch2 = grp.h_count == 2;
            let phase_ok = obs_is_ch2 == pred_is_ch2;
            let d_2d =
                safe_2d_shift_dist(obs_h, grp.pred_h, TOL_2D_H_PPM, obs_c, grp.pred_c, TOL_2D_C_PPM);
            let primary_atom = grp.atom_ids[0];
            let atom_tags: Vec<String> =
                grp.atom_ids.iter().map(|id| format!("a_{id}")).collect();
            dist_sum += d_2d / n_obs_f64;

            let peak_score = if phase_ok {
                (-0.35 * d_2d * d_2d).exp()
            } else {
                0.08 * (-0.5 * d_2d).exp()
            };
            score_sum += peak_score;

            let support = if phase_ok && d_2d <= 1.8 {
                satisfied += 1;
                EvidenceSupport::Supporting
            } else if !phase_ok {
                phase_mismatches += 1;
                contradictions += 1;
                EvidenceSupport::Contradicting
            } else if d_2d > 2.2 {
                contradictions += 1;
                EvidenceSupport::Contradicting
            } else {
                EvidenceSupport::Neutral
            };

            let detail = if phase_ok {
                format!(
                    "1J C-H match to a_{primary_atom} ({}: pred δH {:.2} / δC {:.1}, norm dist {d_2d:.2})",
                    grp.multiplicity_hint, grp.pred_h, grp.pred_c
                )
            } else {
                format!(
                    "Edited HSQC phase mismatch: observed {mult_label} but matched site a_{primary_atom} is {} (pred δH {:.2} / δC {:.1})",
                    grp.multiplicity_hint, grp.pred_h, grp.pred_c
                )
            };

            citations.push(EvidenceCitation {
                kind: EvidenceKind::Hsqc,
                support,
                tag: format!(
                    "[HSQC: δH {obs_h:.2} / δC {obs_c:.1} ({mult_label}) -> atom a_{primary_atom}]"
                ),
                detail,
                atom_ids: atom_tags,
                observed_ppm: Some(round3(obs_h)),
                observed_secondary_ppm: Some(round3(obs_c)),
                predicted_ppm: Some(round3(grp.pred_c)),
                bond_distance: Some(1),
                distance_angstrom: None,
            });
        } else {
            // Unmatched excess observed HSQC cross-peak: no distinct available 1J C-H site slot.
            contradictions += 1;
            if obs_is_ch2 && !has_any_ch2_site {
                phase_mismatches += 1;
            }
            let (nearest_grp, nearest_d) = ch_groups
                .iter()
                .map(|g| {
                    let d = safe_2d_shift_dist(
                        obs_h,
                        g.pred_h,
                        TOL_2D_H_PPM,
                        obs_c,
                        g.pred_c,
                        TOL_2D_C_PPM,
                    );
                    (g, d)
                })
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .expect("ch_groups non-empty");
            dist_sum += nearest_d.max(3.0) / n_obs_f64;

            let nearest_atom = nearest_grp.atom_ids[0];
            citations.push(EvidenceCitation {
                kind: EvidenceKind::Hsqc,
                support: EvidenceSupport::Contradicting,
                tag: format!(
                    "[HSQC: δH {obs_h:.2} / δC {obs_c:.1} ({mult_label}) -> unmatched excess]"
                ),
                detail: format!(
                    "Unmatched excess HSQC cross-peak: candidate has only {} unique 1J C-H group(s) ({n_slots} matching slot(s); nearest a_{nearest_atom} at pred δH {:.2} / δC {:.1})",
                    ch_groups.len(),
                    nearest_grp.pred_h,
                    nearest_grp.pred_c
                ),
                atom_ids: vec![format!("a_{nearest_atom}")],
                observed_ppm: Some(round3(obs_h)),
                observed_secondary_ppm: Some(round3(obs_c)),
                predicted_ppm: Some(round3(nearest_grp.pred_c)),
                bond_distance: Some(1),
                distance_angstrom: None,
            });
        }
    }

    HsqcScoreBreakdown {
        total_peaks: obs_hsqc.len(),
        satisfied_count: satisfied,
        ch2_phase_mismatches: phase_mismatches,
        contradictions,
        mean_shift_distance: round3(dist_sum),
        score: round4((score_sum / n_obs_f64).clamp(0.0, 1.0)),
    }
}

fn score_hmbc(
    prediction: &NmrPredictionReport,
    heavy_dists: &BTreeMap<(u64, u64), usize>,
    obs_hmbc: &[(f64, f64)],
    citations: &mut Vec<EvidenceCitation>,
) -> HmbcScoreBreakdown {
    if prediction.proton_shifts.is_empty() || prediction.carbon_shifts.is_empty() {
        for &(obs_h, obs_c) in obs_hmbc {
            citations.push(EvidenceCitation {
                kind: EvidenceKind::Hmbc,
                support: EvidenceSupport::Contradicting,
                tag: format!("[HMBC: δH {obs_h:.2} -> δC {obs_c:.1}]"),
                detail: "Candidate lacks predicted 1H or 13C sites needed for HMBC correlation"
                    .to_owned(),
                atom_ids: Vec::new(),
                observed_ppm: Some(round3(obs_h)),
                observed_secondary_ppm: Some(round3(obs_c)),
                predicted_ppm: None,
                bond_distance: None,
                distance_angstrom: None,
            });
        }
        return HmbcScoreBreakdown {
            total_peaks: obs_hmbc.len(),
            satisfied_2_3_bond: 0,
            weak_4_bond: 0,
            contradictions_gt_4_bond: obs_hmbc.len(),
            score: 0.0,
        };
    }

    let mut satisfied_2_3 = 0usize;
    let mut weak_4 = 0usize;
    let mut contradictions = 0usize;
    let mut score_sum = 0.0_f64;

    for &(obs_h, obs_c) in obs_hmbc {
        // Select candidate proton and carbon sites within shift tolerance (with wider fallback
        // so out-of-window contradictions still carry concrete diagnostic atom IDs).
        let mut h_cands: Vec<&PredictedShift> = prediction
            .proton_shifts
            .iter()
            .filter(|p| safe_shift_delta(obs_h, p.shift_ppm).abs() <= 0.60)
            .collect();
        if h_cands.is_empty() {
            h_cands = prediction
                .proton_shifts
                .iter()
                .filter(|p| safe_shift_delta(obs_h, p.shift_ppm).abs() <= 1.25)
                .collect();
        }
        if h_cands.is_empty()
            && let Some(nearest) = prediction.proton_shifts.iter().min_by(|a, b| {
                safe_shift_delta(obs_h, a.shift_ppm)
                    .abs()
                    .total_cmp(&safe_shift_delta(obs_h, b.shift_ppm).abs())
            })
        {
            h_cands.push(nearest);
        }

        let mut c_cands: Vec<&PredictedShift> = prediction
            .carbon_shifts
            .iter()
            .filter(|c| safe_shift_delta(obs_c, c.shift_ppm).abs() <= 6.0)
            .collect();
        if c_cands.is_empty() {
            c_cands = prediction
                .carbon_shifts
                .iter()
                .filter(|c| safe_shift_delta(obs_c, c.shift_ppm).abs() <= 12.0)
                .collect();
        }
        if c_cands.is_empty()
            && let Some(nearest) = prediction.carbon_shifts.iter().min_by(|a, b| {
                safe_shift_delta(obs_c, a.shift_ppm)
                    .abs()
                    .total_cmp(&safe_shift_delta(obs_c, b.shift_ppm).abs())
            })
        {
            c_cands.push(nearest);
        }

        struct HmbcCandidateMatch {
            pair_score: f64,
            d_2d: f64,
            h_to_c_bonds: Option<usize>,
            p_id: u64,
            c_id: u64,
            pred_h: f64,
            pred_c: f64,
        }

        // Evaluate all compatible (proton_site, carbon_site) pairs using H-to-C bond count
        // `n_bonds = heavy_graph_dist(h_parent, c_atom) + 1`.
        let mut best: Option<HmbcCandidateMatch> = None;
        for p in &h_cands {
            for c in &c_cands {
                let d_2d = safe_2d_shift_dist(
                    obs_h,
                    p.shift_ppm,
                    TOL_2D_H_PPM,
                    obs_c,
                    c.shift_ppm,
                    TOL_2D_C_PPM,
                );
                let h_to_c_bonds = lookup_heavy_dist(heavy_dists, p.atom_id, c.atom_id)
                    .map(|d| d.saturating_add(1));
                let pair_score = match h_to_c_bonds {
                    Some(2 | 3) => (-0.25 * d_2d * d_2d).exp(),
                    Some(4) => 0.45 * (-0.35 * d_2d * d_2d).exp(),
                    Some(1) => 0.15 * (-0.35 * d_2d * d_2d).exp(),
                    _ => 0.0,
                };

                let replace = match &best {
                    None => true,
                    Some(cur) => {
                        pair_score > cur.pair_score + 1e-12
                            || ((pair_score - cur.pair_score).abs() <= 1e-12
                                && (d_2d < cur.d_2d - 1e-12
                                    || ((d_2d - cur.d_2d).abs() <= 1e-12
                                        && (p.atom_id, c.atom_id) < (cur.p_id, cur.c_id))))
                    }
                };
                if replace {
                    best = Some(HmbcCandidateMatch {
                        pair_score,
                        d_2d,
                        h_to_c_bonds,
                        p_id: p.atom_id,
                        c_id: c.atom_id,
                        pred_h: p.shift_ppm,
                        pred_c: c.shift_ppm,
                    });
                }
            }
        }

        let HmbcCandidateMatch {
            pair_score,
            d_2d,
            h_to_c_bonds,
            p_id,
            c_id,
            pred_h,
            pred_c,
        } = best.expect("h_cands and c_cands non-empty");
        score_sum += pair_score;

        let (support, detail) = match h_to_c_bonds {
            Some(jb @ (2 | 3)) if d_2d <= 2.2 => {
                satisfied_2_3 += 1;
                (
                    EvidenceSupport::Supporting,
                    format!(
                        "{jb}-bond {jb}J_CH connectivity satisfied (a_{p_id} [pred {pred_h:.2}] -> a_{c_id} [pred {pred_c:.1}], norm dist {d_2d:.2})"
                    ),
                )
            }
            Some(4) if d_2d <= 2.2 => {
                weak_4 += 1;
                (
                    EvidenceSupport::Neutral,
                    format!(
                        "Weak 4-bond 4J_CH path (a_{p_id} [pred {pred_h:.2}] -> a_{c_id} [pred {pred_c:.1}], norm dist {d_2d:.2})"
                    ),
                )
            }
            Some(jb) if jb > 4 => {
                contradictions += 1;
                (
                    EvidenceSupport::Contradicting,
                    format!(
                        "HMBC contradiction: {jb}-bond separation (>4 bonds) between closest sites a_{p_id} ({pred_h:.2} ppm) and a_{c_id} ({pred_c:.1} ppm)"
                    ),
                )
            }
            Some(jb) => {
                contradictions += 1;
                (
                    EvidenceSupport::Contradicting,
                    format!(
                        "Unsatisfied HMBC ({jb}-bond path a_{p_id} [{pred_h:.2}] -> a_{c_id} [{pred_c:.1}], norm shift dist {d_2d:.2})"
                    ),
                )
            }
            None => {
                contradictions += 1;
                (
                    EvidenceSupport::Contradicting,
                    format!(
                        "HMBC contradiction: disconnected fragments between a_{p_id} and a_{c_id}"
                    ),
                )
            }
        };

        citations.push(EvidenceCitation {
            kind: EvidenceKind::Hmbc,
            support,
            tag: format!("[HMBC: δH {obs_h:.2} -> δC {obs_c:.1}]"),
            detail,
            atom_ids: vec![format!("a_{p_id}"), format!("a_{c_id}")],
            observed_ppm: Some(round3(obs_h)),
            observed_secondary_ppm: Some(round3(obs_c)),
            predicted_ppm: Some(round3(pred_c)),
            bond_distance: h_to_c_bonds,
            distance_angstrom: None,
        });
    }

    let n = obs_hmbc.len().max(1) as f64;
    let contradiction_frac = (contradictions as f64) / n;
    let raw_mean = score_sum / n;
    let score = (raw_mean * (1.0 - 0.35 * contradiction_frac)).clamp(0.0, 1.0);

    HmbcScoreBreakdown {
        total_peaks: obs_hmbc.len(),
        satisfied_2_3_bond: satisfied_2_3,
        weak_4_bond: weak_4,
        contradictions_gt_4_bond: contradictions,
        score: round4(score),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NoesyIntensityClass {
    Strong,
    Medium,
    Weak,
    Absent,
}

impl NoesyIntensityClass {
    fn parse(raw: &str) -> Self {
        match raw.trim().to_ascii_lowercase().as_str() {
            "strong" | "s" | "vs" => Self::Strong,
            "medium" | "m" | "med" => Self::Medium,
            "absent" | "none" | "missing" | "no" => Self::Absent,
            _ => Self::Weak,
        }
    }
}

fn score_noesy_explicit(
    prediction: &NmrPredictionReport,
    heavy_dists: &BTreeMap<(u64, u64), usize>,
    noe_map: &BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
    obs_hsqc: &[(f64, f64, bool)],
    obs_noesy: &[(f64, f64, String)],
    citations: &mut Vec<EvidenceCitation>,
) -> NoesyScoreBreakdown {
    if prediction.proton_shifts.is_empty() {
        for (obs_h1, obs_h2, intensity_raw) in obs_noesy {
            let intensity_label = if intensity_raw.trim().is_empty() {
                "weak"
            } else {
                intensity_raw.trim()
            };
            citations.push(EvidenceCitation {
                kind: EvidenceKind::Noesy,
                support: EvidenceSupport::Contradicting,
                tag: format!(
                    "[NOESY: δH {obs_h1:.2} <-> δH {obs_h2:.2} ({intensity_label}) -> no 1H sites]"
                ),
                detail: "Candidate contains no predicted 1H sites to satisfy NOESY contact"
                    .to_owned(),
                atom_ids: Vec::new(),
                observed_ppm: Some(round3(*obs_h1)),
                observed_secondary_ppm: Some(round3(*obs_h2)),
                predicted_ppm: None,
                bond_distance: None,
                distance_angstrom: None,
            });
        }
        return NoesyScoreBreakdown {
            total_peaks: obs_noesy.len(),
            satisfied_lt_4_5a: 0,
            contradictions_long_range: obs_noesy.len(),
            used_3d_distance_count: 0,
            score: 0.0,
        };
    }

    // Collect distinct explicit prochiral proton slots per heavy atom (e.g. `a_4:H_ax`, `a_4:H_eq`).
    let mut explicit_slots_by_heavy: BTreeMap<u64, Vec<String>> = BTreeMap::new();
    for (ka, kb) in noe_map.keys() {
        if let Some(ref sl) = ka.h_slot {
            let entry = explicit_slots_by_heavy.entry(ka.atom_id).or_default();
            if !entry.contains(sl) {
                entry.push(sl.clone());
            }
        }
        if let Some(ref sl) = kb.h_slot {
            let entry = explicit_slots_by_heavy.entry(kb.atom_id).or_default();
            if !entry.contains(sl) {
                entry.push(sl.clone());
            }
        }
    }
    for slots in explicit_slots_by_heavy.values_mut() {
        slots.sort();
    }

    // Cluster distinct observed 1H shifts appearing in NOESY (and edited CH2 HSQC) within 0.04 ppm
    // so diastereotopic CH2 resonances map 1-to-1 onto explicit prochiral proton slots without
    // collapsing onto an averaged carbon ID or double-dipping one shift onto both H_ax and H_eq.
    let mut shift_clusters: Vec<f64> = Vec::new();
    let mut register_shift = |ppm: f64| {
        if !ppm.is_finite() {
            return;
        }
        if !shift_clusters
            .iter()
            .any(|&c| safe_shift_delta(ppm, c).abs() <= 0.04)
        {
            shift_clusters.push(ppm);
        }
    };
    for (h1, h2, _) in obs_noesy {
        register_shift(*h1);
        register_shift(*h2);
    }
    for &(hh, _cc, is_ch2) in obs_hsqc {
        if is_ch2 {
            register_shift(hh);
        }
    }
    shift_clusters.sort_by(|a, b| b.total_cmp(a));

    let cluster_of = |ppm: f64| -> Option<usize> {
        shift_clusters
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| {
                safe_shift_delta(ppm, **a)
                    .abs()
                    .total_cmp(&safe_shift_delta(ppm, **b).abs())
            })
            .and_then(|(idx, &c)| (safe_shift_delta(ppm, c).abs() <= 0.045).then_some(idx))
    };

    let carbon_by_atom: BTreeMap<u64, &PredictedShift> = prediction
        .carbon_shifts
        .iter()
        .map(|c| (c.atom_id, c))
        .collect();
    let proton_by_atom: BTreeMap<u64, &PredictedShift> = prediction
        .proton_shifts
        .iter()
        .map(|p| (p.atom_id, p))
        .collect();

    // Identify heavy atoms with >= 2 explicit prochiral slots (e.g. CH2 `H_ax` / `H_eq`) and the
    // top <= 2 compatible observed proton shift clusters that may bind to those two slots.
    let mut prochiral_centers: Vec<(u64, [String; 2], Vec<usize>)> = Vec::new();
        for (&heavy_id, slots) in &explicit_slots_by_heavy {
            if slots.len() < 2 {
                continue;
            }
            let Some(&p_site) = proton_by_atom.get(&heavy_id) else {
                continue;
            };
            let pred_c_opt = carbon_by_atom.get(&heavy_id).map(|c| c.shift_ppm);
            let mut candidate_clusters: Vec<(usize, f64)> = Vec::new();
            for (ci, &cl_ppm) in shift_clusters.iter().enumerate() {
                if safe_shift_delta(cl_ppm, p_site.shift_ppm).abs() <= 1.00 {
                    let mut rank_cost = safe_shift_delta(cl_ppm, p_site.shift_ppm).abs();
                    if let Some(pc) = pred_c_opt
                        && obs_hsqc.iter().any(|&(hh, cc, is_ch2)| {
                            is_ch2
                                && safe_shift_delta(hh, cl_ppm).abs() <= 0.05
                                && safe_shift_delta(cc, pc).abs() <= 4.5
                        })
                    {
                        rank_cost *= 0.25;
                    }
                    candidate_clusters.push((ci, rank_cost));
                }
            }
        candidate_clusters.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
        let chosen_clusters: Vec<usize> = candidate_clusters
            .into_iter()
            .take(2)
            .map(|(ci, _)| ci)
            .collect();
        if !chosen_clusters.is_empty() {
            prochiral_centers.push((
                heavy_id,
                [slots[0].clone(), slots[1].clone()],
                chosen_clusters,
            ));
        }
    }

    let lookup_explicit_dist = |ka: &ProtonSiteKey, kb: &ProtonSiteKey| -> Option<f64> {
        let pair = if ka <= kb {
            (ka.clone(), kb.clone())
        } else {
            (kb.clone(), ka.clone())
        };
        if let Some(&d) = noe_map.get(&pair) {
            return Some(d);
        }
        // Allow matching against a heavy-only partner when ONLY ONE endpoint carries an explicit
        // prochiral slot (e.g. `(a_4:H_ax, a_1)`), while NEVER collapsing `a_4:H_ax` and `a_4:H_eq`.
        if ka.h_slot.is_some() && !explicit_slots_by_heavy.contains_key(&kb.atom_id) {
            let kb_heavy = ProtonSiteKey::heavy(kb.atom_id);
            let p2 = if *ka <= kb_heavy {
                (ka.clone(), kb_heavy)
            } else {
                (kb_heavy, ka.clone())
            };
            if let Some(&d) = noe_map.get(&p2) {
                return Some(d);
            }
        }
        if kb.h_slot.is_some() && !explicit_slots_by_heavy.contains_key(&ka.atom_id) {
            let ka_heavy = ProtonSiteKey::heavy(ka.atom_id);
            let p2 = if ka_heavy <= *kb {
                (ka_heavy, kb.clone())
            } else {
                (kb.clone(), ka_heavy)
            };
            if let Some(&d) = noe_map.get(&p2) {
                return Some(d);
            }
        }
        None
    };

    let evaluate_with_orientation =
        |flips: &[bool], emit_citations: Option<&mut Vec<EvidenceCitation>>|
         -> NoesyScoreBreakdown {
            let mut slot_assignment: BTreeMap<(u64, usize), Option<String>> = BTreeMap::new();
            for ((heavy_id, pair_slots, cl_list), &flip) in
                prochiral_centers.iter().zip(flips.iter())
            {
                let (first_slot, second_slot) = if flip {
                    (&pair_slots[1], &pair_slots[0])
                } else {
                    (&pair_slots[0], &pair_slots[1])
                };
                if let Some(&c0) = cl_list.first() {
                    slot_assignment.insert((*heavy_id, c0), Some(first_slot.clone()));
                }
                if let Some(&c1) = cl_list.get(1) {
                    slot_assignment.insert((*heavy_id, c1), Some(second_slot.clone()));
                }
            }

            let allowed_keys_for = |atom_id: u64, obs_ppm: f64| -> Vec<ProtonSiteKey> {
                if let Some(slots) = explicit_slots_by_heavy.get(&atom_id) {
                    if slots.len() == 1 {
                        return vec![ProtonSiteKey::with_slot(atom_id, slots[0].clone())];
                    }
                    if let Some(ci) = cluster_of(obs_ppm)
                        && let Some(Some(assigned)) = slot_assignment.get(&(atom_id, ci))
                    {
                        return vec![ProtonSiteKey::with_slot(atom_id, assigned.clone())];
                    }
                    // Unbound 3rd cluster cannot claim a prochiral slot already owned by two clusters
                    let center_entry = prochiral_centers.iter().find(|(id, _, _)| *id == atom_id);
                    if let Some((_, _, bound_cls)) = center_entry
                        && bound_cls.len() >= 2
                    {
                        return Vec::new();
                    }
                    return slots
                        .iter()
                        .map(|s| ProtonSiteKey::with_slot(atom_id, s.clone()))
                        .collect();
                }
                vec![ProtonSiteKey::heavy(atom_id)]
            };

            let mut satisfied = 0usize;
            let mut contradictions = 0usize;
            let mut used_3d = 0usize;
            let mut score_sum = 0.0_f64;
            let mut out_cits = emit_citations;

            for (h1, h2, intensity_raw) in obs_noesy {
                let obs_h1 = *h1;
                let obs_h2 = *h2;
                let cls = NoesyIntensityClass::parse(intensity_raw);
                let intensity_label = if intensity_raw.trim().is_empty() {
                    "weak"
                } else {
                    intensity_raw.trim()
                };

                let find_noesy_cands = |obs_h: f64| -> Vec<&PredictedShift> {
                    let mut cands = find_proton_candidates(&prediction.proton_shifts, obs_h);
                    // Diastereotopic axial/equatorial CH2 protons in rigid rings split up to
                    // ±0.95 ppm around their 2D topological average shift; ensure explicit-slot
                    // or HSQC-anchored CH2 carbons within 1.00 ppm are never dropped at 0.60 ppm.
                    for p in &prediction.proton_shifts {
                        if safe_shift_delta(obs_h, p.shift_ppm).abs() <= 1.00
                            && (explicit_slots_by_heavy.contains_key(&p.atom_id)
                                || (p.h_count == 2
                                    && carbon_by_atom.get(&p.atom_id).is_some_and(|pc| {
                                        obs_hsqc.iter().any(|&(hh, cc, is_ch2)| {
                                            is_ch2
                                                && safe_shift_delta(obs_h, hh).abs() <= 0.05
                                                && safe_shift_delta(cc, pc.shift_ppm).abs() <= 4.5
                                        })
                                    })))
                            && !cands.iter().any(|q| q.atom_id == p.atom_id)
                        {
                            cands.push(p);
                        }
                    }
                    cands
                };

                let cands1 = find_noesy_cands(obs_h1);
                let cands2 = find_noesy_cands(obs_h2);
                let distinct_shifts = safe_shift_delta(obs_h1, obs_h2).abs() > 0.05;

                struct NoesyCandidatePair {
                    pair_score: f64,
                    d_2d: f64,
                    dist_a: f64,
                    from_3d: bool,
                    k1: ProtonSiteKey,
                    k2: ProtonSiteKey,
                }

                let hsqc_adjusted_pred_h = |cands: &[&PredictedShift],
                                            p: &PredictedShift,
                                            obs_h: f64|
                 -> Option<f64> {
                    if !obs_h.is_finite() || obs_h.abs() > 1.0e6 {
                        return Some(p.shift_ppm);
                    }
                    let anchor = obs_hsqc.iter().copied().find(|&(hh, cc, _)| {
                        hh.abs() <= 1.0e6
                            && cc.abs() <= 1.0e6
                            && safe_shift_delta(obs_h, hh).abs() <= 0.045
                    });
                    let Some((_hh, cc, is_ch2)) = anchor else {
                        return Some(p.shift_ppm);
                    };
                    let min_c_err = cands
                        .iter()
                        .filter_map(|q| {
                            let qc = carbon_by_atom.get(&q.atom_id)?;
                            ((q.h_count == 2) == is_ch2)
                                .then(|| safe_shift_delta(cc, qc.shift_ppm).abs())
                        })
                        .fold(f64::INFINITY, f64::min);
                    if min_c_err > 5.5 {
                        return Some(p.shift_ppm);
                    }
                    let Some(&pc) = carbon_by_atom.get(&p.atom_id) else {
                        // Exchangeable OH/NH has no 13C atom and cannot steal an HSQC-anchored C-H peak.
                        return None;
                    };
                    let c_err = safe_shift_delta(cc, pc.shift_ppm).abs();
                    if ((p.h_count == 2) == is_ch2) && c_err <= (min_c_err + 1.5).min(5.5) {
                        Some(0.25 * p.shift_ppm + 0.75 * obs_h)
                    } else {
                        Some(p.shift_ppm)
                    }
                };

                let mut evaluated_pairs: Vec<NoesyCandidatePair> = Vec::new();
                for p1 in &cands1 {
                    let Some(eff_h1) = hsqc_adjusted_pred_h(&cands1, p1, obs_h1) else {
                        continue;
                    };
                    let keys1 = allowed_keys_for(p1.atom_id, obs_h1);
                    for p2 in &cands2 {
                        let Some(eff_h2) = hsqc_adjusted_pred_h(&cands2, p2, obs_h2) else {
                            continue;
                        };
                        let keys2 = allowed_keys_for(p2.atom_id, obs_h2);
                        for k1 in &keys1 {
                            for k2 in &keys2 {
                                // Two distinct shifts cannot point to the same undifferentiated heavy
                                // site or the same explicit prochiral proton slot, though geminal
                                // `a_4:H_ax <-> a_4:H_eq` on the same CH2 carbon IS physically distinct!
                                let same_physical_proton = if k1.h_slot.is_some()
                                    && k2.h_slot.is_some()
                                {
                                    k1 == k2
                                } else {
                                    p1.atom_id == p2.atom_id
                                };
                                if distinct_shifts
                                    && same_physical_proton
                                    && (prediction.proton_shifts.len() > 1 || k1.h_slot.is_some())
                                {
                                    continue;
                                }

                                let d_2d = safe_2d_shift_dist(
                                    obs_h1,
                                    eff_h1,
                                    TOL_2D_H_PPM,
                                    obs_h2,
                                    eff_h2,
                                    TOL_2D_H_PPM,
                                );

                                let (dist_a, from_3d) =
                                    if let Some(d3) = lookup_explicit_dist(k1, k2) {
                                        (d3, true)
                                    } else if p1.atom_id == p2.atom_id {
                                        (1.78, false)
                                    } else if let Some(hops) =
                                        lookup_heavy_dist(heavy_dists, p1.atom_id, p2.atom_id)
                                    {
                                        ((hops as f64) * 1.45, false)
                                    } else {
                                        (9.99, false)
                                    };

                                let dist_score = noesy_distance_score(dist_a, cls);
                                let shift_weight = (-0.15 * d_2d * d_2d).exp();
                                let pair_score = dist_score * shift_weight;

                                evaluated_pairs.push(NoesyCandidatePair {
                                    pair_score,
                                    d_2d,
                                    dist_a,
                                    from_3d,
                                    k1: k1.clone(),
                                    k2: k2.clone(),
                                });
                            }
                        }
                    }
                }

                let best = if evaluated_pairs.is_empty() {
                    None
                } else {
                    let min_d2d_all = evaluated_pairs
                        .iter()
                        .map(|p| p.d_2d)
                        .fold(f64::INFINITY, f64::min);

                    let has_shift_compatible_3d = evaluated_pairs
                        .iter()
                        .any(|p| p.from_3d && p.d_2d <= min_d2d_all + 0.75);

                    let pool: Vec<&NoesyCandidatePair> = if has_shift_compatible_3d {
                        evaluated_pairs.iter().filter(|p| p.from_3d).collect()
                    } else {
                        evaluated_pairs.iter().collect()
                    };

                    let min_d2d_pool = pool.iter().map(|p| p.d_2d).fold(f64::INFINITY, f64::min);
                    let shift_consistent: Vec<&NoesyCandidatePair> = pool
                        .into_iter()
                        .filter(|p| p.d_2d <= min_d2d_pool + 0.50)
                        .collect();

                    let chosen = match cls {
                        NoesyIntensityClass::Absent => shift_consistent.into_iter().min_by(|a, b| {
                            a.d_2d
                                .total_cmp(&b.d_2d)
                                .then_with(|| a.dist_a.total_cmp(&b.dist_a))
                                .then_with(|| (&a.k1, &a.k2).cmp(&(&b.k1, &b.k2)))
                        }),
                        NoesyIntensityClass::Strong
                        | NoesyIntensityClass::Medium
                        | NoesyIntensityClass::Weak => {
                            shift_consistent.into_iter().max_by(|a, b| {
                                a.pair_score
                                    .total_cmp(&b.pair_score)
                                    .then_with(|| b.d_2d.total_cmp(&a.d_2d))
                                    .then_with(|| (&b.k1, &b.k2).cmp(&(&a.k1, &a.k2)))
                            })
                        }
                    };

                    chosen.map(|p| {
                        (
                            p.pair_score,
                            p.d_2d,
                            p.dist_a,
                            p.from_3d,
                            p.k1.clone(),
                            p.k2.clone(),
                        )
                    })
                };

                let has_pair = best.is_some();
                let (pair_score, d_2d, dist_a, from_3d, k1, k2) = match best {
                    Some(v) => v,
                    None => (
                        0.0,
                        f64::INFINITY,
                        9.99,
                        false,
                        ProtonSiteKey::heavy(cands1[0].atom_id),
                        ProtonSiteKey::heavy(cands2[0].atom_id),
                    ),
                };
                let shift_in_window = has_pair && d_2d <= NOESY_MAX_SHIFT_DIST;
                if from_3d && shift_in_window {
                    used_3d += 1;
                }
                score_sum += pair_score;

                let t1 = k1.canonical_tag();
                let t2 = k2.canonical_tag();
                let src_note = if from_3d {
                    "3D distance"
                } else {
                    "topological fallback"
                };

                let (support, detail) = match cls {
                    NoesyIntensityClass::Absent => {
                        if !shift_in_window {
                            let shift_desc = if has_pair {
                                format!("norm shift dist {d_2d:.2} > {NOESY_MAX_SHIFT_DIST:.1}")
                            } else {
                                "no distinct shift-matched proton pair".to_owned()
                            };
                            (
                                EvidenceSupport::Neutral,
                                format!(
                                    "NOESY (absent) out of shift window ({shift_desc}): cannot confirm absence on {t1} <-> {t2}"
                                ),
                            )
                        } else if dist_a >= NOESY_SATISFACTION_MAX_ANGSTROM {
                            satisfied += 1;
                            (
                                EvidenceSupport::Supporting,
                                format!(
                                    "NOESY ({intensity_label}) satisfied: {t1} <-> {t2} = {dist_a:.2} Å ({src_note}, norm shift dist {d_2d:.2})"
                                ),
                            )
                        } else {
                            contradictions += 1;
                            (
                                EvidenceSupport::Contradicting,
                                format!(
                                    "NOESY ({intensity_label}) contradiction: {t1} <-> {t2} = {dist_a:.2} Å ({src_note}; threshold {NOESY_SATISFACTION_MAX_ANGSTROM:.1} Å)"
                                ),
                            )
                        }
                    }
                    NoesyIntensityClass::Strong
                    | NoesyIntensityClass::Medium
                    | NoesyIntensityClass::Weak => {
                        if !shift_in_window {
                            contradictions += 1;
                            let shift_desc = if has_pair {
                                format!("norm shift dist {d_2d:.2} > {NOESY_MAX_SHIFT_DIST:.1}")
                            } else {
                                "no distinct shift-matched proton pair".to_owned()
                            };
                            (
                                EvidenceSupport::Contradicting,
                                format!(
                                    "NOESY ({intensity_label}) shift mismatch contradiction: {t1} <-> {t2} outside shift window ({shift_desc}; {dist_a:.2} Å, {src_note})"
                                ),
                            )
                        } else if dist_a < NOESY_SATISFACTION_MAX_ANGSTROM {
                            satisfied += 1;
                            (
                                EvidenceSupport::Supporting,
                                format!(
                                    "NOESY ({intensity_label}) satisfied: {t1} <-> {t2} = {dist_a:.2} Å ({src_note}, norm shift dist {d_2d:.2})"
                                ),
                            )
                        } else {
                            contradictions += 1;
                            (
                                EvidenceSupport::Contradicting,
                                format!(
                                    "NOESY ({intensity_label}) contradiction: {t1} <-> {t2} = {dist_a:.2} Å ({src_note}; threshold {NOESY_SATISFACTION_MAX_ANGSTROM:.1} Å)"
                                ),
                            )
                        }
                    }
                };

                if let Some(ref mut cits) = out_cits {
                    cits.push(EvidenceCitation {
                        kind: EvidenceKind::Noesy,
                        support,
                        tag: format!(
                            "[NOESY: δH {obs_h1:.2} <-> δH {obs_h2:.2} ({intensity_label}) -> {t1}/{t2}]"
                        ),
                        detail,
                        atom_ids: vec![t1, t2],
                        observed_ppm: Some(round3(obs_h1)),
                        observed_secondary_ppm: Some(round3(obs_h2)),
                        predicted_ppm: None,
                        bond_distance: lookup_heavy_dist(heavy_dists, k1.atom_id, k2.atom_id),
                        distance_angstrom: Some(round3(dist_a)),
                    });
                }
            }

            let n = obs_noesy.len().max(1) as f64;
            let contradiction_frac = (contradictions as f64) / n;
            let score = ((score_sum / n) * (1.0 - 0.35 * contradiction_frac)).clamp(0.0, 1.0);

            NoesyScoreBreakdown {
                total_peaks: obs_noesy.len(),
                satisfied_lt_4_5a: satisfied,
                contradictions_long_range: contradictions,
                used_3d_distance_count: used_3d,
                score: round4(score),
            }
        };

    let n_centers = prochiral_centers.len();
    let mut best_flips = vec![false; n_centers];
    if n_centers > 0 && n_centers <= 7 {
        let mut best_summary: Option<NoesyScoreBreakdown> = None;
        for mask in 0..(1usize << n_centers) {
            let flips: Vec<bool> = (0..n_centers).map(|b| ((mask >> b) & 1) == 1).collect();
            let cand_bd = evaluate_with_orientation(&flips, None);
            let better = match &best_summary {
                None => true,
                Some(cur) => {
                    cand_bd.score > cur.score + 1e-9
                        || ((cand_bd.score - cur.score).abs() <= 1e-9
                            && (cand_bd.satisfied_lt_4_5a > cur.satisfied_lt_4_5a
                                || (cand_bd.satisfied_lt_4_5a == cur.satisfied_lt_4_5a
                                    && cand_bd.contradictions_long_range
                                        < cur.contradictions_long_range)))
                }
            };
            if better {
                best_summary = Some(cand_bd);
                best_flips = flips;
            }
        }
    } else if n_centers > 7 {
        let mut cur_bd = evaluate_with_orientation(&best_flips, None);
        for idx in 0..n_centers {
            best_flips[idx] = !best_flips[idx];
            let trial = evaluate_with_orientation(&best_flips, None);
            if trial.score > cur_bd.score + 1e-9 {
                cur_bd = trial;
            } else {
                best_flips[idx] = !best_flips[idx];
            }
        }
    }

    evaluate_with_orientation(&best_flips, Some(citations))
}

fn scaled_effective_noe_distance(samples: &[(f64, f64)]) -> Option<f64> {
    let r_min = samples
        .iter()
        .filter(|&&(w, r)| w.is_finite() && w > 0.0 && r.is_finite() && r > 0.0)
        .map(|&(_, r)| r)
        .fold(f64::INFINITY, f64::min);
    if !r_min.is_finite() || r_min <= 0.0 {
        return None;
    }
    let mut w_sum = 0.0_f64;
    let mut scaled_sum = 0.0_f64;
    for &(w, r) in samples {
        if w.is_finite() && w > 0.0 && r.is_finite() && r > 0.0 {
            w_sum += w;
            scaled_sum += w * (r_min / r).powi(6);
        }
    }
    if w_sum <= 0.0 || scaled_sum <= 0.0 || !scaled_sum.is_finite() {
        return None;
    }
    let r_eff = r_min * (scaled_sum / w_sum).powf(-1.0 / 6.0);
    r_eff.is_finite().then(|| round3(r_eff))
}

fn find_proton_candidates(shifts: &[PredictedShift], obs_h: f64) -> Vec<&PredictedShift> {
    let mut cands: Vec<&PredictedShift> = shifts
        .iter()
        .filter(|p| safe_shift_delta(obs_h, p.shift_ppm).abs() <= 0.60)
        .collect();
    if cands.is_empty() {
        cands = shifts
            .iter()
            .filter(|p| safe_shift_delta(obs_h, p.shift_ppm).abs() <= 1.25)
            .collect();
    }
    if cands.is_empty()
        && let Some(nearest) = shifts.iter().min_by(|a, b| {
            safe_shift_delta(obs_h, a.shift_ppm)
                .abs()
                .total_cmp(&safe_shift_delta(obs_h, b.shift_ppm).abs())
        })
    {
        cands.push(nearest);
    }
    cands
}

fn noesy_distance_score(dist_a: f64, cls: NoesyIntensityClass) -> f64 {
    match cls {
        NoesyIntensityClass::Strong => {
            if dist_a <= 3.0 {
                1.0
            } else if dist_a < NOESY_SATISFACTION_MAX_ANGSTROM {
                1.0 - 0.20 * ((dist_a - 3.0) / (NOESY_SATISFACTION_MAX_ANGSTROM - 3.0))
            } else {
                0.12 * (-(dist_a - NOESY_SATISFACTION_MAX_ANGSTROM) / 1.5).exp()
            }
        }
        NoesyIntensityClass::Medium => {
            if dist_a <= 3.8 {
                1.0
            } else if dist_a < NOESY_SATISFACTION_MAX_ANGSTROM {
                1.0 - 0.15 * ((dist_a - 3.8) / (NOESY_SATISFACTION_MAX_ANGSTROM - 3.8))
            } else {
                0.14 * (-(dist_a - NOESY_SATISFACTION_MAX_ANGSTROM) / 1.5).exp()
            }
        }
        NoesyIntensityClass::Weak => {
            if dist_a < NOESY_SATISFACTION_MAX_ANGSTROM {
                1.0
            } else {
                0.15 * (-(dist_a - NOESY_SATISFACTION_MAX_ANGSTROM) / 1.5).exp()
            }
        }
        NoesyIntensityClass::Absent => {
            if dist_a >= NOESY_SATISFACTION_MAX_ANGSTROM {
                1.0
            } else {
                0.10 * (-(NOESY_SATISFACTION_MAX_ANGSTROM - dist_a) / 1.0).exp()
            }
        }
    }
}

fn compute_scene_hrms_mh(scene: &SceneGraph) -> Result<(String, f64, f64), AiError> {
    let mut comp = Composition::new();
    let mut net_charge: i32 = 0;

    for atom in &scene.atoms {
        let (z, default_iso) = element_symbol_to_atomic_num(&atom.element);
        if z == 0 {
            return Err(AiError::Chemistry(format!(
                "unsupported element `{}` in candidate structure",
                atom.element
            )));
        }
        let iso = atom.isotope.unwrap_or(default_iso);
        comp.add(z, iso, 1);

        let extra_h = u32::from(atom.implicit_h) + u32::from(atom.explicit_h);
        if extra_h > 0 {
            comp.add(1, 0, extra_h);
        }
        net_charge += i32::from(atom.formal_charge);
    }
    comp.set_net_charge(net_charge);

    let formula = comp.hill_formula();
    let neutral_mass = comp
        .neutral_monoisotopic_mass()
        .map_err(|e| AiError::Chemistry(format!("exact mass calculation failed: {e}")))?;
    let m_plus_h = if net_charge == 1 {
        comp.monoisotopic_mass()
            .map_err(|e| AiError::Chemistry(format!("exact ion mass calculation failed: {e}")))?
    } else {
        AdductMasses::for_neutral_mass(neutral_mass).m_plus_h
    };
    Ok((formula, neutral_mass, m_plus_h))
}

fn infer_scene_double_bond_stereo(
    scene: &SceneGraph,
    bond: &SceneBond,
    smiles_has_directional_slash: bool,
) -> Option<AlkeneStereo> {
    if bond.order != BondOrder::Double {
        return None;
    }
    if let Some(cip) = bond.cip.as_deref().map(str::trim) {
        if cip.eq_ignore_ascii_case("E") {
            return Some(AlkeneStereo::E);
        }
        if cip.eq_ignore_ascii_case("Z") {
            return Some(AlkeneStereo::Z);
        }
    }
    if !smiles_has_directional_slash {
        return None;
    }

    let atom_by_id: BTreeMap<AtomId, &chem_model::SceneAtom> =
        scene.atoms.iter().map(|a| (a.id, a)).collect();
    let u_atom = atom_by_id.get(&bond.begin)?;
    let v_atom = atom_by_id.get(&bond.end)?;
    if !u_atom.element.trim().eq_ignore_ascii_case("C")
        || !v_atom.element.trim().eq_ignore_ascii_case("C")
    {
        return None;
    }

    let dx = v_atom.position.x - u_atom.position.x;
    let dy = v_atom.position.y - u_atom.position.y;
    let bond_len = dx.hypot(dy);
    if !bond_len.is_finite() || bond_len <= 1e-6 {
        return None;
    }

    let bond_mult = |order: BondOrder| -> u8 {
        match order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Quadruple => 4,
            BondOrder::Aromatic => 2,
        }
    };

    let neighbor_priority = |center: AtomId, nb: AtomId, edge_ord: BondOrder| -> (u8, Vec<u8>, u8) {
        let z_nb = atom_by_id
            .get(&nb)
            .map_or(0, |a| element_symbol_to_atomic_num(&a.element).0);
        let mut child_z: Vec<u8> = Vec::new();
        for b2 in &scene.bonds {
            let (other, ord2) = if b2.begin == nb && b2.end != center {
                (b2.end, b2.order)
            } else if b2.end == nb && b2.begin != center {
                (b2.begin, b2.order)
            } else {
                continue;
            };
            let z2 = atom_by_id
                .get(&other)
                .map_or(0, |a| element_symbol_to_atomic_num(&a.element).0);
            child_z.extend(std::iter::repeat_n(z2, usize::from(bond_mult(ord2))));
        }
        // Pad with implicit hydrogens (`Z = 1`).
        if let Some(nb_atom) = atom_by_id.get(&nb) {
            let h_tot = nb_atom.implicit_h.saturating_add(nb_atom.explicit_h);
            child_z.extend(std::iter::repeat_n(1u8, usize::from(h_tot)));
        }
        child_z.sort_unstable_by(|a, b| b.cmp(a));
        (z_nb, child_z, bond_mult(edge_ord))
    };

    type NeighborPriorityKey = (u8, Vec<u8>, u8);
    let pick_highest_neighbor = |center: AtomId, exclude: AtomId| -> Option<AtomId> {
        let mut scored_nbs: Vec<(AtomId, NeighborPriorityKey)> = Vec::new();
        for b2 in &scene.bonds {
            let nb = if b2.begin == center && b2.end != exclude && b2.end != center {
                b2.end
            } else if b2.end == center && b2.begin != exclude && b2.begin != center {
                b2.begin
            } else {
                continue;
            };
            scored_nbs.push((nb, neighbor_priority(center, nb, b2.order)));
        }
        if scored_nbs.is_empty() {
            return None;
        }
        scored_nbs.sort_by(|a, b| b.1.cmp(&a.1));
        if scored_nbs.len() >= 2 && scored_nbs[0].1 == scored_nbs[1].1 {
            // Two identical-priority substituents on the same alkene carbon => non-stereogenic!
            return None;
        }
        Some(scored_nbs[0].0)
    };

    let best_u = pick_highest_neighbor(bond.begin, bond.end)?;
    let best_v = pick_highest_neighbor(bond.end, bond.begin)?;
    let pu = atom_by_id.get(&best_u)?.position;
    let pv = atom_by_id.get(&best_v)?.position;

    let cross_u = dx * (pu.y - u_atom.position.y) - dy * (pu.x - u_atom.position.x);
    let cross_v = dx * (pv.y - v_atom.position.y) - dy * (pv.x - v_atom.position.x);
    let eps = 1e-4 * bond_len;
    if !cross_u.is_finite() || !cross_v.is_finite() || cross_u.abs() <= eps || cross_v.abs() <= eps
    {
        return None;
    }

    if cross_u * cross_v < 0.0 {
        Some(AlkeneStereo::E)
    } else {
        Some(AlkeneStereo::Z)
    }
}

fn scene_to_predict_molecule_with_smiles(scene: &SceneGraph, smiles: &str) -> PredictMolecule {
    let smiles_has_slash = smiles.contains('/') || smiles.contains('\\');
    let mut arom_atoms = BTreeSet::new();
    for b in &scene.bonds {
        if b.order == BondOrder::Aromatic {
            arom_atoms.insert(b.begin);
            arom_atoms.insert(b.end);
        }
    }
    let atoms = scene
        .atoms
        .iter()
        .map(|a| PredictAtom {
            id: a.id.0,
            element: a.element.clone(),
            formal_charge: a.formal_charge,
            implicit_h: a.implicit_h,
            explicit_h_count: a.explicit_h,
            is_aromatic: arom_atoms.contains(&a.id),
        })
        .collect();
    let bonds = scene
        .bonds
        .iter()
        .filter_map(|b| {
            if b.begin == b.end {
                return None;
            }
            let order = match b.order {
                BondOrder::Single => PredictBondOrder::Single,
                BondOrder::Double => match infer_scene_double_bond_stereo(scene, b, smiles_has_slash)
                {
                    Some(st) => PredictBondOrder::DoubleStereo(st),
                    None => PredictBondOrder::Double,
                },
                BondOrder::Triple | BondOrder::Quadruple => PredictBondOrder::Triple,
                BondOrder::Aromatic => PredictBondOrder::Aromatic,
            };
            Some(PredictBond {
                begin: b.begin.0,
                end: b.end.0,
                order,
            })
        })
        .collect();
    PredictMolecule { atoms, bonds }
}

/// Computes all-pairs shortest-path bond distances across the heavy-atom graph via BFS.
fn compute_heavy_atom_bfs_distances(scene: &SceneGraph) -> BTreeMap<(u64, u64), usize> {
    let heavy_ids: BTreeSet<u64> = scene
        .atoms
        .iter()
        .filter(|a| !matches!(a.element.trim(), "H" | "D" | "T"))
        .map(|a| a.id.0)
        .collect();

    let mut adj: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    for &id in &heavy_ids {
        adj.entry(id).or_default();
    }
    for b in &scene.bonds {
        let u = b.begin.0;
        let v = b.end.0;
        if u != v && heavy_ids.contains(&u) && heavy_ids.contains(&v) {
            adj.entry(u).or_default().push(v);
            adj.entry(v).or_default().push(u);
        }
    }

    let mut dists: BTreeMap<(u64, u64), usize> = BTreeMap::new();
    for &src in &heavy_ids {
        let mut visited: BTreeMap<u64, usize> = BTreeMap::new();
        let mut queue: VecDeque<u64> = VecDeque::new();
        visited.insert(src, 0);
        queue.push_back(src);

        while let Some(u) = queue.pop_front() {
            let d = visited[&u];
            if src <= u {
                dists.insert((src, u), d);
            }
            if let Some(nbrs) = adj.get(&u) {
                for &v in nbrs {
                    if let std::collections::btree_map::Entry::Vacant(e) = visited.entry(v) {
                        e.insert(d + 1);
                        queue.push_back(v);
                    }
                }
            }
        }
    }
    dists
}

fn lookup_heavy_dist(dists: &BTreeMap<(u64, u64), usize>, a: u64, b: u64) -> Option<usize> {
    if a == b {
        return Some(0);
    }
    let key = if a <= b { (a, b) } else { (b, a) };
    dists.get(&key).copied()
}

fn element_symbol_to_atomic_num(raw: &str) -> (u8, u16) {
    const SYMBOLS: [&str; 118] = [
        "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
        "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga",
        "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
        "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm",
        "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os",
        "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa",
        "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg",
        "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    let trimmed = raw.trim();
    if trimmed == "D" {
        return (1, 2);
    }
    if trimmed == "T" {
        return (1, 3);
    }
    if let Some(pos) = SYMBOLS.iter().position(|&s| s.eq_ignore_ascii_case(trimmed)) {
        ((pos + 1) as u8, 0)
    } else {
        (0, 0)
    }
}

fn build_markdown_summary(
    ranked: &[CandidateScore],
    active_modalities: &[String],
    confidence_margin: f64,
) -> String {
    let mut md = String::new();
    let winner = &ranked[0];

    let _ = writeln!(md, "### CASE Structure Referee Verdict");
    let _ = writeln!(
        md,
        "**Winner (#1):** `{}` ({}) - score **{:.1}%** (posterior {:.1}%, margin {:.3})",
        winner.label,
        winner.formula,
        winner.overall_score * 100.0,
        winner.posterior_probability * 100.0,
        confidence_margin
    );
    let _ = writeln!(
        md,
        "**Scoring method:** {EMPIRICAL_SHIFT_CONSISTENCY_METHOD} (calibrated Student-t, nu = 11)"
    );
    if let Some([p_lo, p_hi]) = winner.boltzmann_posterior_band {
        let _ = writeln!(
            md,
            "**Boltzmann conformer sensitivity (+/-1.5 kcal/mol):** {:.1}% - {:.1}%",
            p_lo * 100.0,
            p_hi * 100.0
        );
    }
    if active_modalities.is_empty() {
        let _ = writeln!(md, "_No experimental observations supplied._");
    } else {
        let _ = writeln!(md, "**Active evidence:** {}", active_modalities.join(", "));
    }
    let _ = writeln!(md);
    let _ = writeln!(
        md,
        "| Rank | Candidate | Formula | Score | HRMS Δppm | ¹H MAE | ¹³C MAE | Contradictions |"
    );
    let _ = writeln!(
        md,
        "|---:|---|---|---:|---:|---:|---:|---:|"
    );

    for cand in ranked {
        let hrms_cell = cand
            .hrms
            .error_ppm
            .map_or_else(|| "-".to_owned(), |e| format!("{e:+.2}"));
        let h1_cell = cand
            .proton_1d
            .as_ref()
            .map_or_else(|| "-".to_owned(), |s| format!("{:.2}", s.mae_ppm));
        let c13_cell = cand
            .carbon_13c
            .as_ref()
            .map_or_else(|| "-".to_owned(), |s| format!("{:.1}", s.mae_ppm));
        let _ = writeln!(
            md,
            "| {} | {} | {} | {:.1}% | {} | {} | {} | {} |",
            cand.rank,
            cand.label,
            cand.formula,
            cand.overall_score * 100.0,
            hrms_cell,
            h1_cell,
            c13_cell,
            cand.contradiction_count
        );
    }

    let key_cits: Vec<&EvidenceCitation> = winner
        .citations
        .iter()
        .filter(|c| c.support == EvidenceSupport::Supporting)
        .take(5)
        .collect();
    if !key_cits.is_empty() {
        let _ = writeln!(md);
        let _ = writeln!(md, "**Key supporting citations ({}):**", winner.label);
        for cit in key_cits {
            let _ = writeln!(md, "- {}: {}", cit.tag, cit.detail);
        }
    }

    if let Some(runner_up) = ranked.get(1) {
        let runner_contradictions: Vec<&EvidenceCitation> = runner_up
            .citations
            .iter()
            .filter(|c| c.support == EvidenceSupport::Contradicting)
            .take(3)
            .collect();
        if !runner_contradictions.is_empty() {
            let _ = writeln!(md);
            let _ = writeln!(md, "**Why runner-up (`{}`) lost:**", runner_up.label);
            for cit in runner_contradictions {
                let _ = writeln!(md, "- {}: {}", cit.tag, cit.detail);
            }
        }
    }

    md
}

#[inline]
fn round_scaled(v: f64, scale: f64) -> f64 {
    if !v.is_finite() {
        return 0.0;
    }
    if v.abs() >= 1.0e15 {
        // Already an exact integer in IEEE-754 f64; avoids `v * scale` overflow to Inf.
        return v;
    }
    let out = (v * scale).round() / scale;
    if out == 0.0 {
        0.0
    } else if out.is_finite() {
        out
    } else {
        v
    }
}

#[inline]
fn round3(v: f64) -> f64 {
    round_scaled(v, 1_000.0)
}

#[inline]
fn round4(v: f64) -> f64 {
    round_scaled(v, 10_000.0)
}

#[inline]
fn round6(v: f64) -> f64 {
    round_scaled(v, 1_000_000.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use nmr_dsp::predict::PhysicsAdvisoryKind;

    #[test]
    fn linear_scaling_strictly_requires_at_least_four_matched_sites() {
        // Exactly 3 points on a line `pred = 1.05 * obs + 0.45`: MUST NOT scale (`n < 4`).
        let obs_3 = [7.20, 4.10, 1.30];
        let pred_3: Vec<f64> = obs_3.iter().map(|&x| 1.05 * x + 0.45).collect();
        let res_3 = compute_scaled_student_t_1d(&obs_3, &pred_3, STUDENT_T_SIGMA_1H_PPM, 3.5);
        assert!(
            !res_3.applied,
            "n = 3 must NEVER apply OLS linear scaling: {res_3:?}"
        );
        assert!((res_3.slope - 1.0).abs() < 1e-9);
        assert!(res_3.intercept.abs() < 1e-9);
        assert!(res_3.scaled_mae_ppm > 0.50);

        // 4 points on `pred = 1.05 * obs + 0.45`: MUST scale (`n >= 4`) and collapse scaled MAE ~ 0!
        let obs_4 = [7.50, 5.40, 3.20, 1.10];
        let pred_4: Vec<f64> = obs_4.iter().map(|&x| 1.05 * x + 0.45).collect();
        let res_4 = compute_scaled_student_t_1d(&obs_4, &pred_4, STUDENT_T_SIGMA_1H_PPM, 3.5);
        assert!(
            res_4.applied,
            "n = 4 must apply OLS linear scaling: {res_4:?}"
        );
        assert!((res_4.slope - 1.05).abs() < 1e-3);
        assert!((res_4.intercept - 0.45).abs() < 1e-3);
        assert!(
            res_4.scaled_mae_ppm < 0.005,
            "expected near-zero scaled MAE, got {}",
            res_4.scaled_mae_ppm
        );
        assert!(res_4.student_t_log_likelihood > res_3.student_t_log_likelihood);
    }

    #[test]
    fn referee_labels_empirical_shift_consistency_never_dp4_plus_and_distinguishes_ez_cinnamate() {
        // (E)-methyl cinnamate (`COC(=O)/C=C/c1ccccc1`) vs (Z)-methyl cinnamate (`COC(=O)/C=C\c1ccccc1`).
        // Experimental CDCl3 olefinic + OMe + aryl 1H shifts of (E)-methyl cinnamate (~7.69, 6.44, 7.52, 7.38, 3.80).
        let req = CaseRefereeRequest {
            candidates: vec![
                CaseCandidate {
                    id: "z_cinnamate".to_owned(),
                    label: "(Z)-Methyl cinnamate".to_owned(),
                    smiles: r"COC(=O)/C=C\c1ccccc1".to_owned(),
                    noe_distances_3d: Vec::new(),
                },
                CaseCandidate {
                    id: "e_cinnamate".to_owned(),
                    label: "(E)-Methyl cinnamate".to_owned(),
                    smiles: "COC(=O)/C=C/c1ccccc1".to_owned(),
                    noe_distances_3d: Vec::new(),
                },
            ],
            observed_1h_ppm: vec![7.69, 7.52, 7.38, 6.44, 3.80],
            observed_13c_ppm: Vec::new(),
            observed_hsqc: Vec::new(),
            observed_hmbc: Vec::new(),
            observed_noesy: Vec::new(),
            observed_hrms_mh: None,
            hrms_tol_ppm: None,
        };

        let report = referee_candidates(&req).expect("cinnamate E/Z referee");
        assert_eq!(report.scoring_method, EMPIRICAL_SHIFT_CONSISTENCY_METHOD);
        assert!(!report.scoring_method.contains("DP4"));
        assert!(!report.markdown_summary.contains("DP4"));
        assert!(
            report
                .markdown_summary
                .contains("Empirical Shift Consistency")
        );
        assert_eq!(
            report.winner_id, "e_cinnamate",
            "(E)-methyl cinnamate must beat (Z)-methyl cinnamate on (E) olefinic shifts:\n{}",
            report.markdown_summary
        );
        assert!(
            report.ranked_candidates[0].posterior_probability
                > report.ranked_candidates[1].posterior_probability
        );
        let p1 = report.ranked_candidates[0]
            .proton_1d
            .as_ref()
            .expect("1H breakdown");
        assert!(
            p1.linear_scaling_applied,
            "5 matched 1H signals (n >= 4) should apply internal linear scaling"
        );
    }

    #[test]
    fn explicit_prochiral_proton_noes_and_boltzmann_conformer_sensitivity_band_work() {
        //Substituted cyclohexane ring: `C[C@H]1CC[C@H](O)CC1` vs `C[C@H]1CC[C@@H](O)CC1`.
        //Atom 3 (`CH2`) carries explicit prochiral protons `a_3:H_ax` (1.25 ppm) and `a_3:H_eq` (2.05 ppm).
        //Atom 2 (`CH-Me`, ~1.55 ppm) and Atom 5 (`CH-OH`, ~3.60 ppm) both show strong 1,3-diaxial NOEs
        //to `1.25 ppm` (`a_3:H_ax`) and absent NOEs to `2.05 ppm` (`a_3:H_eq`) in the syn-diaxial isomer,
        //whereas in the trans isomer one methine is equatorial/opposite face and violates `1.25 ppm`.
        let syn_cand = CaseCandidate {
            id: "syn_isomer".to_owned(),
            label: "cis-1,4-isomer (diaxial H contacts to H3_ax)".to_owned(),
            smiles: "C[C@H]1CC[C@H](O)CC1".to_owned(),
            noe_distances_3d: Vec::new(),
        }
        .with_explicit_noe_constraints(vec![
            NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.42).unwrap(),
            NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 2.48).unwrap(),
            NoeDistanceConstraint::from_tags("a_2", "a_3:H_eq", 4.78).unwrap(),
            NoeDistanceConstraint::from_tags("a_5", "a_3:H_eq", 4.82).unwrap(),
        ]);

        let mut anti_cand = CaseCandidate {
            id: "anti_isomer".to_owned(),
            label: "trans-1,4-isomer (opposite-face H contacts)".to_owned(),
            smiles: "C[C@H]1CC[C@@H](O)CC1".to_owned(),
            noe_distances_3d: Vec::new(),
        }
        .with_explicit_noe_constraints(vec![
            NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.44).unwrap(),
            NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 4.85).unwrap(),
            NoeDistanceConstraint::from_tags("a_2", "a_3:H_eq", 4.80).unwrap(),
            NoeDistanceConstraint::from_tags("a_5", "a_3:H_eq", 2.46).unwrap(),
        ]);

        // Also supply a 2-conformer Boltzmann ensemble on `anti_cand` (+0.0 and +0.9 kcal/mol)
        // to verify `boltzmann_posterior_band` (`±1.5 kcal/mol`) computation and bounds.
        anti_cand.conformers = vec![
            CaseConformerInput {
                id: "chair_1".to_owned(),
                energy_kcal_mol: 0.0,
                proton_shifts_ppm: Vec::new(),
                carbon_shifts_ppm: Vec::new(),
                noe_distances_3d: Vec::new(),
                explicit_noe_constraints: vec![
                    NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.44).unwrap(),
                    NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 4.85).unwrap(),
                ],
            },
            CaseConformerInput {
                id: "twist_boat_2".to_owned(),
                energy_kcal_mol: 1.1,
                proton_shifts_ppm: Vec::new(),
                carbon_shifts_ppm: Vec::new(),
                noe_distances_3d: Vec::new(),
                explicit_noe_constraints: vec![
                    NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.60).unwrap(),
                    NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 3.90).unwrap(),
                ],
            },
        ];

        let req = StereoCaseRefereeRequest {
            candidates: vec![anti_cand, syn_cand],
            observed_1h_ppm: Vec::new(),
            observed_13c_ppm: Vec::new(),
            observed_hsqc: vec![(1.25, 31.5, true), (2.05, 31.5, true)],
            observed_hmbc: Vec::new(),
            observed_noesy: vec![
                (1.55, 1.25, "strong".to_owned()),
                (3.60, 1.25, "strong".to_owned()),
                (1.55, 2.05, "absent".to_owned()),
                (3.60, 2.05, "absent".to_owned()),
            ],
            observed_hrms_mh: None,
            hrms_tol_ppm: None,
            solvent: Some("CDCl3".to_owned()),
        };

        let report = referee_stereo_candidates(&req).expect("explicit prochiral NOE referee");
        assert_eq!(report.winner_id, "syn_isomer");
        let winner = &report.ranked_candidates[0];
        let loser = &report.ranked_candidates[1];
        assert_eq!(winner.noesy.as_ref().unwrap().satisfied_lt_4_5a, 4);
        assert_eq!(winner.noesy.as_ref().unwrap().contradictions_long_range, 0);
        assert!(loser.noesy.as_ref().unwrap().contradictions_long_range >= 2);

        // Citations must preserve explicit prochiral tags (`a_3:H_ax`, `a_3:H_eq`) without collapsing!
        assert!(
            winner
                .citations
                .iter()
                .any(|c| c.atom_ids.iter().any(|id| id == "a_3:H_ax"))
        );
        assert!(
            winner
                .citations
                .iter()
                .any(|c| c.atom_ids.iter().any(|id| id == "a_3:H_eq"))
        );

        // Boltzmann ±1.5 kcal/mol sensitivity band must bracket nominal posterior `[lo <= nom <= hi]`.
        let [w_lo, w_hi] = winner
            .boltzmann_posterior_band
            .expect("winner sensitivity band");
        assert!(w_lo <= winner.posterior_probability && winner.posterior_probability <= w_hi);
        assert!(w_hi > w_lo, "conformer energy perturbation should produce non-degenerate band");

        // Achiral 1,4-disubstituted cyclohexanol (Cs symmetry plane) must NOT false-alarm
        // `EnantiomerIndistinguishability`, whereas chiral 2-methylcyclohexanol MUST emit it!
        assert!(
            !winner
                .advisories
                .iter()
                .any(|a| a.kind == PhysicsAdvisoryKind::EnantiomerIndistinguishability)
        );
        let chiral_rep = referee_candidates(&CaseRefereeRequest {
            candidates: vec![CaseCandidate {
                id: "chiral_2me".to_owned(),
                label: "(1R,2S)-2-Methylcyclohexanol".to_owned(),
                smiles: "C[C@H]1CCCC[C@H]1O".to_owned(),
                noe_distances_3d: Vec::new(),
            }],
            observed_1h_ppm: vec![3.60],
            observed_13c_ppm: Vec::new(),
            observed_hsqc: Vec::new(),
            observed_hmbc: Vec::new(),
            observed_noesy: Vec::new(),
            observed_hrms_mh: None,
            hrms_tol_ppm: None,
        })
        .expect("chiral 2-methylcyclohexanol referee");
        assert!(
            chiral_rep.ranked_candidates[0]
                .advisories
                .iter()
                .any(|a| a.kind == PhysicsAdvisoryKind::EnantiomerIndistinguishability)
        );
    }
}

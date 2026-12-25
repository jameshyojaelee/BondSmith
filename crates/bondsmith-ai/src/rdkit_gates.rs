//! BondSmith v1.1 25-Gate Deterministic Chemistry & Spectroscopy Verifier and
//! Closed-Loop Proposer -> Critic -> Verifier -> Repair CASE Engine.
//!
//! Inspired by iterative neuro-symbolic structure verification workflows (Google Research
//! arXiv:2612.28288), every candidate SMILES is evaluated deterministically across 25
//! orthogonal hard gates grouped into 5 families:
//!
//! 1. **Valence & Electronic Sanity (`G01`-`G05`)**: RDKit/SMILES parse & sanitization,
//!    octet/valence bounds, formal-charge realism & net-charge parity, radical guard,
//!    and small-ring cumulated double/triple bonds.
//! 2. **Formula, Mass & Unsaturation (`G06`-`G10`)**: exact molecular formula match,
//!    HRMS monoisotopic mass tolerance, DBE/RDB parity, Nitrogen Rule parity, and
//!    single connected component check.
//! 3. **Ring Strain, Bredt & Topology (`G11`-`G15`)**: Bredt's rule bridgehead alkene
//!    check, strained trans-cycloalkene check (pre-sanitization SMILES stereo inspection),
//!    3/4-membered anti-aromatic/cyclopropadiene clash, severe 3-membered spiro/bridged
//!    ring-junction anomaly, and aromaticity/Kekule canonicalization consistency.
//! 4. **Stereochemistry & Symmetry (`G16`-`G20`)**: stereocenter completeness, spurious
//!    stereo marker detection (pre-sanitization SMILES inspection), diastereotopic-aware
//!    13C topological symmetry count, total non-exchangeable 1H integral parity, and
//!    multiplicity-edited HSQC/DEPT-135 carbon-type compatibility.
//! 5. **Spectral & Functional-Group Consistency (`G21`-`G25`)**: carbonyl 13C parity,
//!    aldehyde 1H/13C parity, aromatic region 1H/13C parity, oxygenated/heteroatom sp3
//!    1H/13C parity, and canonical InChIKey cohort deduplication (including mobile-H
//!    tautomers).
//!
//! The closed-loop engine ([`run_closed_loop_case_verification`]) couples the 25-gate
//! verifier with [`crate::case_referee::referee_candidates`], emitting structured
//! [`CriticDefect`]s and concrete [`RepairDirective`]s for up to 4 repair rounds.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt::Write as _;

use chem_model::naming::scene_from_smiles;
use chem_model::{BondOrder, DEFAULT_STYLE_ID, SceneGraph};
use chem_rdkit_bridge::conformer_etkdg::{ConformerEnsemble, generate_conformer_ensemble};
use chem_rdkit_bridge::mass::{
    AdductMasses, Composition, element_symbol, most_abundant_isotope,
};
use chem_rdkit_bridge::{
    BondKind, BondStereo, ChiralTag, Molecule2D, StereoKind, StereoSpecified,
};
use nmr_dsp::forward_nmr_3d::{
    Atom3DNode, Bond3DEdge, Conformer3DFrame, CouplingKind3D, ForwardNmr3DConfig,
    ForwardNmr3DInput, ForwardNmr3DReport, MAX_FORWARD_3D_ATOMS, MAX_FORWARD_3D_BONDS,
    MAX_FORWARD_3D_CONFORMERS, Nucleus3D, predict_nmr_3d_conformer_ensemble, validate_sidecar_url,
};
use nmr_dsp::predict::{
    PredictAtom, PredictBond, PredictBondOrder, PredictMolecule, predict_nmr_1d,
};
use nmr_dsp::{Solvent, parse_solvent, solvent_exclusion_windows_for_nucleus};
use serde::{Deserialize, Serialize};

use crate::case_referee::{
    CaseCandidate, CaseRefereeRequest, EvidenceCitation, EvidenceKind, EvidenceSupport,
    HmbcScoreBreakdown, HrmsScoreBreakdown, HsqcScoreBreakdown, NoesyScoreBreakdown,
    Shift1DScoreBreakdown, referee_candidates,
};
use crate::error::AiError;

/// Total number of orthogonal chemistry and spectroscopy verification gates.
pub const TOTAL_GATES: usize = 25;

/// Default HRMS exact-mass error tolerance in ppm.
pub const DEFAULT_HRMS_PPM_TOL: f64 = 5.0;

/// Default total non-exchangeable 1H integral tolerance in protons.
pub const DEFAULT_H1_INTEGRAL_TOL: f64 = 1.0;

/// Default maximum closed-loop repair rounds.
pub const DEFAULT_MAX_REPAIR_ROUNDS: usize = 4;

/// Maximum closed-loop repair rounds allowed.
pub const MAX_REPAIR_ROUNDS: usize = 4;

/// Maximum candidate structures allowed in a single verification cohort.
pub const MAX_COHORT_CANDIDATES: usize = 64;

/// Hard byte cap on a single SMILES input to prevent worst-case parser/graph DoS.
pub const MAX_SMILES_BYTES: usize = 16_384;

/// Hard heavy-atom cap on a single candidate molecule to bound graph algorithms deterministically.
pub const MAX_HEAVY_ATOMS: usize = 512;

/// Default early-stopping composite spectral score target (`0.0..=1.0`).
pub const DEFAULT_TARGET_SCORE: f64 = 0.85;

/// Maximum ring size considered strained for cyclic alkynes, cyclic allenes, and trans-cycloalkenes.
const MAX_STRAINED_RING_SIZE: usize = 7;

/// Maximum bridged ring-system atom count violating Bredt's rule.
const MAX_BREDT_BRIDGED_ATOMS: usize = 8;

/// Default bond length (pt) passed to `scene_from_smiles` for NMR topology/shift fallback.
const DEFAULT_BOND_LEN_PT: f64 = 14.4;

/// Maximum 13C separation (ppm) for collapsing a diastereotopic CH2 HSQC cross-peak pair.
const HSQC_CH2_PAIR_MAX_C_DIFF_PPM: f64 = 0.25;

/// Minimum and maximum 1H separation (ppm) required to collapse a diastereotopic CH2 pair.
const HSQC_CH2_PAIR_MIN_H_DIFF_PPM: f64 = 0.02;
const HSQC_CH2_PAIR_MAX_H_DIFF_PPM: f64 = 3.5;

/// Exact proton mass (Da) used for ionic `[M+H]+` exact-mass calculations.
const PROTON_MASS_DA: f64 = 1.007_276_466_621;

/// Maximum `ppm` magnitude emitted in `G07` messages (never `inf` or `NaN`).
const MAX_REPORTED_PPM: f64 = 1.0e12;

fn default_hrms_ppm_tol() -> f64 {
    DEFAULT_HRMS_PPM_TOL
}

fn default_h1_integral_tol() -> f64 {
    DEFAULT_H1_INTEGRAL_TOL
}

fn default_max_rounds() -> usize {
    DEFAULT_MAX_REPAIR_ROUNDS
}

fn default_target_score() -> f64 {
    DEFAULT_TARGET_SCORE
}

// ============================================================================
// Public Types & Wire DTOs (matching CaseVerificationModal.tsx 1:1)
// ============================================================================

/// Identifier for each of the 25 orthogonal deterministic verification gates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum GateId {
    G01,
    G02,
    G03,
    G04,
    G05,
    G06,
    G07,
    G08,
    G09,
    G10,
    G11,
    G12,
    G13,
    G14,
    G15,
    G16,
    G17,
    G18,
    G19,
    G20,
    G21,
    G22,
    G23,
    G24,
    G25,
}

impl GateId {
    /// All 25 gates in canonical order (`G01`..`G25`).
    pub const ALL: [Self; TOTAL_GATES] = [
        Self::G01,
        Self::G02,
        Self::G03,
        Self::G04,
        Self::G05,
        Self::G06,
        Self::G07,
        Self::G08,
        Self::G09,
        Self::G10,
        Self::G11,
        Self::G12,
        Self::G13,
        Self::G14,
        Self::G15,
        Self::G16,
        Self::G17,
        Self::G18,
        Self::G19,
        Self::G20,
        Self::G21,
        Self::G22,
        Self::G23,
        Self::G24,
        Self::G25,
    ];

    /// Short canonical code (`"G01"`..`"G25"`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::G01 => "G01",
            Self::G02 => "G02",
            Self::G03 => "G03",
            Self::G04 => "G04",
            Self::G05 => "G05",
            Self::G06 => "G06",
            Self::G07 => "G07",
            Self::G08 => "G08",
            Self::G09 => "G09",
            Self::G10 => "G10",
            Self::G11 => "G11",
            Self::G12 => "G12",
            Self::G13 => "G13",
            Self::G14 => "G14",
            Self::G15 => "G15",
            Self::G16 => "G16",
            Self::G17 => "G17",
            Self::G18 => "G18",
            Self::G19 => "G19",
            Self::G20 => "G20",
            Self::G21 => "G21",
            Self::G22 => "G22",
            Self::G23 => "G23",
            Self::G24 => "G24",
            Self::G25 => "G25",
        }
    }

    /// Gate family classification.
    #[must_use]
    pub const fn family(self) -> GateFamily {
        match self {
            Self::G01 | Self::G02 | Self::G03 | Self::G04 | Self::G05 => {
                GateFamily::ValenceElectronic
            }
            Self::G06 | Self::G07 | Self::G08 | Self::G09 | Self::G10 => GateFamily::FormulaMass,
            Self::G11 | Self::G12 | Self::G13 | Self::G14 | Self::G15 => {
                GateFamily::RingStrainTopology
            }
            Self::G16 | Self::G17 | Self::G18 | Self::G19 | Self::G20 => {
                GateFamily::StereoSymmetry
            }
            Self::G21 | Self::G22 | Self::G23 | Self::G24 | Self::G25 => {
                GateFamily::SpectralFunctional
            }
        }
    }

    /// Concise human-readable gate title.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::G01 => "RDKit/SMILES Parse & Sanitization",
            Self::G02 => "Octet & Valence Bounds",
            Self::G03 => "Formal-Charge Realism & Net-Charge Parity",
            Self::G04 => "Unpaired Radical Guard",
            Self::G05 => "Small-Ring Cumulated Double/Triple Bonds",
            Self::G06 => "Exact Molecular Formula Match",
            Self::G07 => "HRMS Monoisotopic Exact Mass Tolerance",
            Self::G08 => "Double Bond Equivalents (DBE) Parity",
            Self::G09 => "Nitrogen Rule Parity Consistency",
            Self::G10 => "Single Connected Component Check",
            Self::G11 => "Bredt's Rule Bridgehead Double Bond",
            Self::G12 => "Strained Trans-Cycloalkene Guard",
            Self::G13 => "Cyclopropadiene & Anti-Aromatic Small-Ring Clash",
            Self::G14 => "3-Membered Spiro/Bridged Ring-Junction Strain",
            Self::G15 => "Aromaticity & Kekule Canonicalization Consistency",
            Self::G16 => "Stereocenter Completeness",
            Self::G17 => "Spurious Stereochemistry Guard",
            Self::G18 => "13C Symmetry-Class Cardinality",
            Self::G19 => "Total Non-Exchangeable 1H Integral Parity",
            Self::G20 => "HSQC / DEPT-135 Carbon-Multiplicity Compatibility",
            Self::G21 => "Carbonyl 13C (150-225 ppm) Parity",
            Self::G22 => "Aldehyde 1H / 13C Parity",
            Self::G23 => "Aromatic Region 1H / 13C Parity",
            Self::G24 => "Oxygenated / Heteroatom sp3 1H / 13C Parity",
            Self::G25 => "Canonical InChIKey Cohort Distinctness",
        }
    }
}

impl std::fmt::Display for GateId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Functional grouping of the 25 verification gates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GateFamily {
    ValenceElectronic,
    FormulaMass,
    RingStrainTopology,
    StereoSymmetry,
    SpectralFunctional,
}

/// Deterministic pass/fail/skip outcome for a single gate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GateStatus {
    Pass,
    Fail,
    Skipped,
}

/// Outcome of evaluating one deterministic gate (`G01`..`G25`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GateOutcome {
    pub gate_id: GateId,
    pub name: String,
    pub family: GateFamily,
    pub status: GateStatus,
    pub message: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub remediation: Option<String>,
}

impl GateOutcome {
    fn pass(gate_id: GateId, message: impl Into<String>) -> Self {
        Self {
            gate_id,
            name: gate_id.name().to_owned(),
            family: gate_id.family(),
            status: GateStatus::Pass,
            message: message.into(),
            remediation: None,
        }
    }

    fn fail(gate_id: GateId, message: impl Into<String>, remediation: impl Into<String>) -> Self {
        Self {
            gate_id,
            name: gate_id.name().to_owned(),
            family: gate_id.family(),
            status: GateStatus::Fail,
            message: message.into(),
            remediation: Some(remediation.into()),
        }
    }

    fn skipped(gate_id: GateId, message: impl Into<String>) -> Self {
        Self {
            gate_id,
            name: gate_id.name().to_owned(),
            family: gate_id.family(),
            status: GateStatus::Skipped,
            message: message.into(),
            remediation: None,
        }
    }
}

/// Explicit multiplicity-edited HSQC / DEPT-135 carbon-type counts for gate `G20`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CarbonMultiplicityCounts {
    /// Observed count of distinct CH (methine) carbon signals.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ch: Option<usize>,
    /// Observed count of distinct CH2 (methylene) carbon signals.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ch2: Option<usize>,
    /// Observed count of distinct CH3 (methyl) carbon signals.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ch3: Option<usize>,
    /// Observed count of distinct Cq (quaternary) carbon signals.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cq: Option<usize>,
    /// Observed count of combined positive DEPT-135 (CH + CH3) carbon signals.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ch_or_ch3: Option<usize>,
}

impl CarbonMultiplicityCounts {
    fn is_empty(&self) -> bool {
        self.ch.is_none()
            && self.ch2.is_none()
            && self.ch3.is_none()
            && self.cq.is_none()
            && self.ch_or_ch3.is_none()
    }
}

/// Analytical and structural constraints supplied to [`evaluate_25_chemistry_gates`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GateEvalContext {
    /// Expected net formal charge (default `0`).
    #[serde(default)]
    pub expected_net_charge: i32,
    /// Permit unpaired radical electrons (default `false`).
    #[serde(default)]
    pub allow_radicals: bool,
    /// Permit disconnected multi-component SMILES (default `false`).
    #[serde(default)]
    pub allow_multi_component: bool,
    /// Require all stereogenic centers and double bonds to have defined configuration (`G16`).
    #[serde(default)]
    pub require_defined_stereo: bool,
    /// Target molecular formula (e.g. `"C9H8O4"`), used by `G06` and `G08`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_formula: Option<String>,
    /// Target neutral monoisotopic exact mass in Da, used by `G07` and `G09`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_exact_mass_da: Option<f64>,
    /// Optional observed HRMS `[M+H]+` m/z in Da, used by `G07` and `G09` when neutral mass is omitted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_hrms_mh: Option<f64>,
    /// Allowed HRMS exact-mass error tolerance in ppm (default `5.0`).
    #[serde(default = "default_hrms_ppm_tol")]
    pub hrms_ppm_tol: f64,
    /// Optional deuterated NMR solvent (e.g. `"CDCl3"`, `"DMSO-d6"`) for solvent peak exclusion.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    /// Observed 1D 1H chemical shifts in ppm.
    #[serde(default)]
    pub observed_1h_ppm: Vec<f64>,
    /// Observed 1D 13C chemical shifts in ppm.
    #[serde(default)]
    pub observed_13c_ppm: Vec<f64>,
    /// Observed multiplicity-edited HSQC cross-peaks `(h_ppm, c_ppm, is_ch2)`.
    #[serde(default)]
    pub observed_hsqc: Vec<(f64, f64, bool)>,
    /// Optional explicit DEPT-135 / HSQC carbon-type signal counts (`G20`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_carbon_multiplicities: Option<CarbonMultiplicityCounts>,
    /// Observed total non-exchangeable 1H integral in protons (`G19`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_1h_integral_total: Option<f64>,
    /// Allowed tolerance in protons for `G19` (default `1.0`).
    #[serde(default = "default_h1_integral_tol")]
    pub h1_integral_tolerance: f64,
    /// Observed NOESY/ROESY cross-peaks `(h1_ppm, h2_ppm, intensity)`. Non-empty activates `G16`.
    #[serde(default)]
    pub observed_noesy: Vec<(f64, f64, String)>,
    /// Observed vicinal `3J(H,H)` couplings in Hz, scored by 3D Karplus when `use_forward_nmr_3d` is enabled.
    #[serde(default)]
    pub observed_3j_hz: Vec<f64>,
    /// Enable 3D ETKDGv3 conformer generation + `nmr_dsp::forward_nmr_3d` scoring (`forward_3d`).
    #[serde(default)]
    pub use_forward_nmr_3d: bool,
    /// Optional loopback-only 3D ML sidecar URL (validated via `validate_sidecar_url`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sidecar_url: Option<String>,
    /// Peer candidate SMILES in the cohort checked for InChIKey duplication (`G25`).
    #[serde(default)]
    pub cohort_smiles: Vec<String>,
    /// Already-accepted canonical InChIKeys in the cohort checked for duplication (`G25`).
    #[serde(default)]
    pub seen_inchikeys: Vec<String>,
}

impl Default for GateEvalContext {
    fn default() -> Self {
        Self {
            expected_net_charge: 0,
            allow_radicals: false,
            allow_multi_component: false,
            require_defined_stereo: false,
            target_formula: None,
            target_exact_mass_da: None,
            observed_hrms_mh: None,
            hrms_ppm_tol: DEFAULT_HRMS_PPM_TOL,
            solvent: None,
            observed_1h_ppm: Vec::new(),
            observed_13c_ppm: Vec::new(),
            observed_hsqc: Vec::new(),
            observed_carbon_multiplicities: None,
            observed_1h_integral_total: None,
            h1_integral_tolerance: DEFAULT_H1_INTEGRAL_TOL,
            observed_noesy: Vec::new(),
            observed_3j_hz: Vec::new(),
            use_forward_nmr_3d: false,
            sidecar_url: None,
            cohort_smiles: Vec::new(),
            seen_inchikeys: Vec::new(),
        }
    }
}

/// Wire-compatible observed NMR/MS evidence bundle matching `CaseVerificationModal.tsx`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CaseObservedEvidence {
    #[serde(default)]
    pub observed_1h_ppm: Vec<f64>,
    #[serde(default)]
    pub observed_13c_ppm: Vec<f64>,
    #[serde(default)]
    pub observed_hsqc: Vec<(f64, f64, bool)>,
    #[serde(default)]
    pub observed_hmbc: Vec<(f64, f64)>,
    #[serde(default)]
    pub observed_noesy: Vec<(f64, f64, String)>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_hrms_mh: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_1h_integral_total: Option<f64>,
    #[serde(default)]
    pub observed_3j_hz: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_carbon_multiplicities: Option<CarbonMultiplicityCounts>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expected_net_charge: Option<i32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub allow_radicals: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub allow_multi_component: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub require_defined_stereo: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub h1_integral_tolerance: Option<f64>,
}

/// Canonical wire-compatible verification request matching `CaseVerificationModal.tsx` 1:1.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseVerificationRequest {
    pub candidates: Vec<CandidateProposal>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_formula: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_exact_mass_da: Option<f64>,
    #[serde(default = "default_hrms_ppm_tol")]
    pub hrms_ppm_tol: f64,
    #[serde(default = "default_max_rounds")]
    pub max_rounds: usize,
    #[serde(default = "default_target_score")]
    pub target_score: f64,
    #[serde(default)]
    pub min_confidence_margin: f64,
    #[serde(default)]
    pub use_forward_nmr_3d: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sidecar_url: Option<String>,
    #[serde(default)]
    pub expected_net_charge: i32,
    #[serde(default)]
    pub allow_radicals: bool,
    #[serde(default)]
    pub allow_multi_component: bool,
    #[serde(default)]
    pub require_defined_stereo: bool,
    #[serde(default = "default_h1_integral_tol")]
    pub h1_integral_tolerance: f64,
    #[serde(default)]
    pub observed: CaseObservedEvidence,
}

impl GateEvalContext {
    /// Constructs a [`GateEvalContext`] seeded with observations from a [`CaseRefereeRequest`].
    #[must_use]
    pub fn from_case_referee_request(req: &CaseRefereeRequest) -> Self {
        Self {
            observed_hrms_mh: req.observed_hrms_mh,
            hrms_ppm_tol: req.hrms_tol_ppm.unwrap_or(DEFAULT_HRMS_PPM_TOL),
            observed_1h_ppm: req.observed_1h_ppm.clone(),
            observed_13c_ppm: req.observed_13c_ppm.clone(),
            observed_hsqc: req.observed_hsqc.clone(),
            observed_noesy: req.observed_noesy.clone(),
            ..Self::default()
        }
    }
}

/// Full 25-gate deterministic verification report for a single candidate SMILES.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Gate25Report {
    pub input_smiles: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub canonical_smiles: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inchikey: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub neutral_monoisotopic_mass_da: Option<f64>,
    pub used_rdkit: bool,
    pub passed_count: usize,
    pub failed_count: usize,
    pub skipped_count: usize,
    /// True when zero hard gates failed (`failed_count == 0`).
    pub all_passed: bool,
    /// Ordered outcomes for all 25 gates (`G01`..`G25`).
    pub outcomes: Vec<GateOutcome>,
}

impl Gate25Report {
    /// Returns the outcome for a specific [`GateId`].
    #[must_use]
    pub fn outcome(&self, gate_id: GateId) -> Option<&GateOutcome> {
        self.outcomes.iter().find(|o| o.gate_id == gate_id)
    }

    /// True if every one of the 25 gates evaluated to [`GateStatus::Pass`].
    #[must_use]
    pub fn all_25_passed(&self) -> bool {
        self.passed_count == TOTAL_GATES && self.failed_count == 0
    }

    /// True if at least one gate evaluated to [`GateStatus::Fail`].
    #[must_use]
    pub fn has_failures(&self) -> bool {
        self.failed_count > 0
    }

    /// Returns all failed gate outcomes in canonical gate order.
    #[must_use]
    pub fn failed_gates(&self) -> Vec<&GateOutcome> {
        self.outcomes
            .iter()
            .filter(|o| o.status == GateStatus::Fail)
            .collect()
    }
}

/// Candidate structure proposal input for the closed-loop CASE verifier.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CandidateProposal {
    pub id: String,
    pub label: String,
    pub smiles: String,
    /// Optional 3D through-space interatomic distances `(atom_id_a, atom_id_b, dist_angstrom)`
    /// forwarded to [`referee_candidates`] for NOESY/ROESY scoring.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub noe_distances_3d: Vec<(u64, u64, f64)>,
}

impl CandidateProposal {
    /// Creates a candidate proposal without explicit 3D NOE distances.
    #[must_use]
    pub fn new(
        id: impl Into<String>,
        label: impl Into<String>,
        smiles: impl Into<String>,
    ) -> Self {
        Self {
            id: id.into(),
            label: label.into(),
            smiles: smiles.into(),
            noe_distances_3d: Vec::new(),
        }
    }
}

/// Optional 3D-conformer forward NMR agreement breakdown (wire-compatible with desktop UI).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Forward3dScore {
    pub score: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shift_mae_ppm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coupling_mae_hz: Option<f64>,
}

/// Ranked candidate combining its 25-gate verification report and multimodal spectral scores.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VerifiedCandidateScore {
    /// 1-based rank (`1` = top candidate).
    pub rank: usize,
    pub id: String,
    pub label: String,
    pub smiles: String,
    pub gate_report: Gate25Report,
    /// Composite spectral agreement in `0.0..=1.0` (`None` when no spectral data was supplied).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub combined_score: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms: Option<HrmsScoreBreakdown>,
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub forward_3d: Option<Forward3dScore>,
    #[serde(default)]
    pub citations: Vec<EvidenceCitation>,
}

/// Structured defect raised by the Critic for a failed gate or contradicting spectral citation.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CriticDefect {
    pub candidate_id: String,
    /// Failed gate ID, or `None` when the defect stems from a spectral contradiction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gate_id: Option<GateId>,
    pub summary: String,
}

/// Concrete repair instruction emitted by the Critic for the next Proposer round.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RepairDirective {
    pub candidate_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gate_id: Option<GateId>,
    pub instruction: String,
}

/// Audit record of one Proposer -> Verifier -> Critic -> Repair round.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LoopRoundRecord {
    /// 1-based round number.
    pub round: usize,
    pub candidates: Vec<VerifiedCandidateScore>,
    pub defects: Vec<CriticDefect>,
    pub directives: Vec<RepairDirective>,
}

/// Concise per-round digest inside [`EvidenceTrail`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RoundEvidenceDigest {
    pub round: usize,
    pub candidate_count: usize,
    pub zero_failure_count: usize,
    pub defect_count: usize,
    pub directive_count: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub top_candidate_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub top_combined_score: Option<f64>,
    pub top_passed_gates: usize,
    pub top_failed_gates: usize,
}

/// Structured round-by-round audit trail emitted by [`run_closed_loop_case_verification`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EvidenceTrail {
    pub rounds_executed: usize,
    pub total_candidates_evaluated: usize,
    pub total_defects_identified: usize,
    pub total_directives_issued: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub winning_candidate_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub winning_round: Option<usize>,
    pub round_digests: Vec<RoundEvidenceDigest>,
}

/// Configuration for [`run_closed_loop_case_verification`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseVerificationLoopConfig {
    /// Maximum repair rounds (`1..=4`, default `4`).
    #[serde(default = "default_max_rounds")]
    pub max_rounds: usize,
    /// Composite spectral score target (`0.0..=1.0`, default `0.85`) for early convergence.
    #[serde(default = "default_target_score")]
    pub target_score: f64,
    /// Optional minimum score margin over runner-up (`0.0..=1.0`, default `0.0`).
    #[serde(default)]
    pub min_confidence_margin: f64,
}

impl Default for CaseVerificationLoopConfig {
    fn default() -> Self {
        Self {
            max_rounds: DEFAULT_MAX_REPAIR_ROUNDS,
            target_score: DEFAULT_TARGET_SCORE,
            min_confidence_margin: 0.0,
        }
    }
}

/// Complete report returned by [`run_closed_loop_case_verification`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseVerificationLoopReport {
    pub rounds: Vec<LoopRoundRecord>,
    pub ranked_candidates: Vec<VerifiedCandidateScore>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stop_reason: Option<String>,
    pub evidence_trail: EvidenceTrail,
    pub markdown_summary: String,
}

// ============================================================================
// Raw Pre-Sanitization SMILES Parser (for G02/G12/G15/G17 before RDKit strips)
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RawBondOrder {
    Single,
    Double,
    Triple,
    Quadruple,
    Aromatic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StereoDir {
    Up,
    Down,
}

impl StereoDir {
    const fn flip(self) -> Self {
        match self {
            Self::Up => Self::Down,
            Self::Down => Self::Up,
        }
    }
}

#[derive(Debug, Clone)]
struct RawAtom {
    symbol: String,
    atomic_num: u8,
    isotope: u16,
    aromatic: bool,
    formal_charge: i32,
    bracket_h: Option<u8>,
    has_chiral_tag: bool,
}

#[derive(Debug, Clone)]
struct RawBond {
    u: usize,
    v: usize,
    order: RawBondOrder,
    /// Direction from `u` toward `v` (`/` => `Up`, `\` => `Down`).
    dir_u_to_v: Option<StereoDir>,
    contradictory_dir: bool,
}

#[derive(Debug, Clone)]
struct RawSmilesGraph {
    atoms: Vec<RawAtom>,
    bonds: Vec<RawBond>,
    adj: Vec<Vec<(usize, usize)>>,
}

impl RawSmilesGraph {
    fn neighbors(&self, idx: usize) -> &[(usize, usize)] {
        &self.adj[idx]
    }

    /// Outward stereo direction on bond `bi` viewed from `origin` (`u` or `v`).
    fn bond_dir_from(&self, bi: usize, origin: usize) -> Option<StereoDir> {
        let b = &self.bonds[bi];
        let dir = b.dir_u_to_v?;
        if b.u == origin {
            Some(dir)
        } else if b.v == origin {
            Some(dir.flip())
        } else {
            None
        }
    }

    fn connected_components(&self) -> usize {
        let n = self.atoms.len();
        if n == 0 {
            return 0;
        }
        let mut seen = vec![false; n];
        let mut comps = 0usize;
        for start in 0..n {
            if seen[start] {
                continue;
            }
            comps += 1;
            let mut q = VecDeque::new();
            seen[start] = true;
            q.push_back(start);
            while let Some(u) = q.pop_front() {
                for &(v, _) in &self.adj[u] {
                    if !seen[v] {
                        seen[v] = true;
                        q.push_back(v);
                    }
                }
            }
        }
        comps
    }

    /// Computes implied + explicit H count for a raw SMILES atom.
    fn total_h_for_raw_atom(&self, idx: usize) -> u32 {
        let atom = &self.atoms[idx];
        let explicit_h_nbrs = self
            .neighbors(idx)
            .iter()
            .filter(|&&(nb, _)| self.atoms[nb].atomic_num == 1)
            .count() as u32;
        if let Some(bh) = atom.bracket_h {
            return u32::from(bh) + explicit_h_nbrs;
        }
        let bo_sum = self.raw_bond_order_sum(idx);
        let implicit = match atom.atomic_num {
            5 => 3u32.saturating_sub(bo_sum),
            6 => 4u32.saturating_sub(bo_sum),
            7 => 3u32.saturating_sub(bo_sum),
            8 => 2u32.saturating_sub(bo_sum),
            9 | 17 | 35 | 53 => 1u32.saturating_sub(bo_sum),
            15 => {
                if bo_sum <= 3 {
                    3 - bo_sum
                } else {
                    5u32.saturating_sub(bo_sum)
                }
            }
            16 => {
                if bo_sum <= 2 {
                    2 - bo_sum
                } else if bo_sum <= 4 {
                    4 - bo_sum
                } else {
                    6u32.saturating_sub(bo_sum)
                }
            }
            _ => 0,
        };
        implicit + explicit_h_nbrs
    }

    fn raw_bond_order_sum(&self, idx: usize) -> u32 {
        let mut non_arom = 0u32;
        let mut arom = 0u32;
        for &(_, bi) in self.neighbors(idx) {
            match self.bonds[bi].order {
                RawBondOrder::Single => non_arom += 1,
                RawBondOrder::Double => non_arom += 2,
                RawBondOrder::Triple => non_arom += 3,
                RawBondOrder::Quadruple => non_arom += 4,
                RawBondOrder::Aromatic => arom += 1,
            }
        }
        let arom_contrib = if arom == 0 {
            0
        } else if arom >= 2
            && matches!(self.atoms[idx].atomic_num, 7 | 8 | 16 | 15)
            && self.is_in_5_ring_raw(idx)
        {
            arom
        } else {
            (arom * 3) / 2
        };
        non_arom + arom_contrib
    }

    fn is_in_5_ring_raw(&self, start: usize) -> bool {
        let is_arom_edge = |bi: usize| self.bonds[bi].order == RawBondOrder::Aromatic;
        for &(a, e1) in &self.adj[start] {
            if !is_arom_edge(e1) {
                continue;
            }
            for &(b, e2) in &self.adj[a] {
                if b == start || !is_arom_edge(e2) {
                    continue;
                }
                for &(c, e3) in &self.adj[b] {
                    if c == start || c == a || !is_arom_edge(e3) {
                        continue;
                    }
                    for &(d, e4) in &self.adj[c] {
                        if d == start || d == a || d == b || !is_arom_edge(e4) {
                            continue;
                        }
                        if self.adj[d]
                            .iter()
                            .any(|&(nb, e5)| nb == start && is_arom_edge(e5))
                        {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    /// Shortest path in heavy-atom edges between `src` and `dst`, avoiding an excluded bond.
    fn shortest_path_avoiding_bond(
        &self,
        src: usize,
        dst: usize,
        avoid_bond: usize,
        max_depth: usize,
    ) -> Option<Vec<usize>> {
        let n = self.atoms.len();
        let mut parent: Vec<Option<usize>> = vec![None; n];
        let mut dist: Vec<usize> = vec![usize::MAX; n];
        let mut q = VecDeque::new();
        dist[src] = 0;
        q.push_back(src);

        while let Some(u) = q.pop_front() {
            if u == dst {
                let mut path = Vec::new();
                let mut cur = dst;
                path.push(cur);
                while let Some(p) = parent[cur] {
                    path.push(p);
                    cur = p;
                }
                path.reverse();
                return Some(path);
            }
            if dist[u] >= max_depth {
                continue;
            }
            for &(v, bi) in self.neighbors(u) {
                if bi == avoid_bond || self.atoms[v].atomic_num == 1 {
                    continue;
                }
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    parent[v] = Some(u);
                    q.push_back(v);
                }
            }
        }
        None
    }

    /// Shortest path in heavy-atom edges between `src` and `dst`, avoiding an excluded atom.
    fn shortest_path_avoiding_atom(
        &self,
        src: usize,
        dst: usize,
        avoid_atom: usize,
        max_depth: usize,
    ) -> Option<usize> {
        let n = self.atoms.len();
        let mut dist: Vec<usize> = vec![usize::MAX; n];
        let mut q = VecDeque::new();
        dist[src] = 0;
        q.push_back(src);

        while let Some(u) = q.pop_front() {
            if u == dst {
                return Some(dist[u]);
            }
            if dist[u] >= max_depth {
                continue;
            }
            for &(v, _) in self.neighbors(u) {
                if v == avoid_atom || self.atoms[v].atomic_num == 1 {
                    continue;
                }
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    q.push_back(v);
                }
            }
        }
        None
    }
}

#[derive(Debug, Clone, Copy)]
struct PendingBond {
    order: Option<RawBondOrder>,
    dir: Option<StereoDir>,
}

fn parse_raw_smiles(input: &str) -> Result<RawSmilesGraph, String> {
    let trimmed = input.trim();
    if trimmed.is_empty() {
        return Err("SMILES string is empty".to_owned());
    }
    if trimmed.len() > MAX_SMILES_BYTES {
        return Err(format!(
            "SMILES length {} bytes exceeds maximum allowed ({MAX_SMILES_BYTES} bytes)",
            trimmed.len()
        ));
    }
    let bytes = trimmed.as_bytes();
    let len = bytes.len();
    let mut pos = 0usize;

    let mut atoms: Vec<RawAtom> = Vec::new();
    let mut bonds: Vec<RawBond> = Vec::new();
    let mut heavy_atom_count = 0usize;
    let mut branch_stack: Vec<usize> = Vec::new();
    let mut ring_open: BTreeMap<u16, (usize, Option<PendingBond>)> = BTreeMap::new();
    let mut current: Option<usize> = None;
    let mut pending_bond: Option<PendingBond> = None;
    let mut existing_pairs: BTreeSet<(usize, usize)> = BTreeSet::new();

    while pos < len {
        let ch = bytes[pos] as char;
        match ch {
            '(' => {
                if pending_bond.is_some() {
                    return Err("bond symbol immediately before branch '('".to_owned());
                }
                let Some(cur) = current else {
                    return Err("branch '(' has no preceding atom".to_owned());
                };
                branch_stack.push(cur);
                pos += 1;
            }
            ')' => {
                if pending_bond.is_some() {
                    return Err("dangling bond symbol before branch close ')'".to_owned());
                }
                let Some(prev) = branch_stack.pop() else {
                    return Err("unmatched closing parenthesis ')'".to_owned());
                };
                current = Some(prev);
                pos += 1;
            }
            '.' => {
                if pending_bond.is_some() {
                    return Err("dangling bond symbol before component separator '.'".to_owned());
                }
                current = None;
                pos += 1;
            }
            '-' | '=' | '#' | '$' | ':' | '/' | '\\' => {
                if current.is_none() {
                    return Err(format!("bond symbol '{ch}' has no preceding atom"));
                }
                if pending_bond.is_some() {
                    return Err(format!("duplicate consecutive bond symbol '{ch}'"));
                }
                pending_bond = Some(match ch {
                    '-' => PendingBond {
                        order: Some(RawBondOrder::Single),
                        dir: None,
                    },
                    '=' => PendingBond {
                        order: Some(RawBondOrder::Double),
                        dir: None,
                    },
                    '#' => PendingBond {
                        order: Some(RawBondOrder::Triple),
                        dir: None,
                    },
                    '$' => PendingBond {
                        order: Some(RawBondOrder::Quadruple),
                        dir: None,
                    },
                    ':' => PendingBond {
                        order: Some(RawBondOrder::Aromatic),
                        dir: None,
                    },
                    '/' => PendingBond {
                        order: Some(RawBondOrder::Single),
                        dir: Some(StereoDir::Up),
                    },
                    '\\' => PendingBond {
                        order: Some(RawBondOrder::Single),
                        dir: Some(StereoDir::Down),
                    },
                    _ => unreachable!(),
                });
                pos += 1;
            }
            '0'..='9' | '%' => {
                let Some(cur) = current else {
                    return Err("ring closure digit has no preceding atom".to_owned());
                };
                let ring_num: u16 = if ch == '%' {
                    if pos + 2 >= len
                        || !bytes[pos + 1].is_ascii_digit()
                        || !bytes[pos + 2].is_ascii_digit()
                    {
                        return Err("invalid two-digit ring closure '%NN'".to_owned());
                    }
                    let d1 = u16::from(bytes[pos + 1] - b'0');
                    let d2 = u16::from(bytes[pos + 2] - b'0');
                    pos += 3;
                    d1 * 10 + d2
                } else {
                    pos += 1;
                    u16::from(ch as u8 - b'0')
                };
                let pb = pending_bond.take();
                if let Some((open_atom, open_pb)) = ring_open.remove(&ring_num) {
                    if open_atom == cur {
                        return Err(format!("ring closure {ring_num} forms self-loop"));
                    }
                    let pair = (open_atom.min(cur), open_atom.max(cur));
                    if !existing_pairs.insert(pair) {
                        return Err(format!("duplicate bond on ring closure {ring_num}"));
                    }
                    let (order, dir_open_to_cur, contradictory_dir) = resolve_ring_bond(
                        &atoms[open_atom],
                        &atoms[cur],
                        open_pb,
                        pb,
                    )?;
                    bonds.push(RawBond {
                        u: open_atom,
                        v: cur,
                        order,
                        dir_u_to_v: dir_open_to_cur,
                        contradictory_dir,
                    });
                } else {
                    ring_open.insert(ring_num, (cur, pb));
                }
            }
            '[' => {
                let (atom, next_pos) = parse_bracket_atom(trimmed, pos)?;
                pos = next_pos;
                if atom.atomic_num != 1 {
                    heavy_atom_count += 1;
                    if heavy_atom_count > MAX_HEAVY_ATOMS {
                        return Err(format!(
                            "molecule exceeds maximum allowed heavy-atom count ({MAX_HEAVY_ATOMS})"
                        ));
                    }
                }
                let new_idx = atoms.len();
                atoms.push(atom);
                attach_raw_atom(
                    &atoms,
                    &mut bonds,
                    &mut existing_pairs,
                    current,
                    new_idx,
                    pending_bond.take(),
                )?;
                current = Some(new_idx);
            }
            _ => {
                let (atom, next_pos) = parse_organic_atom(trimmed, pos)?;
                pos = next_pos;
                if atom.atomic_num != 1 {
                    heavy_atom_count += 1;
                    if heavy_atom_count > MAX_HEAVY_ATOMS {
                        return Err(format!(
                            "molecule exceeds maximum allowed heavy-atom count ({MAX_HEAVY_ATOMS})"
                        ));
                    }
                }
                let new_idx = atoms.len();
                atoms.push(atom);
                attach_raw_atom(
                    &atoms,
                    &mut bonds,
                    &mut existing_pairs,
                    current,
                    new_idx,
                    pending_bond.take(),
                )?;
                current = Some(new_idx);
            }
        }
    }

    if pending_bond.is_some() {
        return Err("trailing bond symbol at end of SMILES".to_owned());
    }
    if !branch_stack.is_empty() {
        return Err("unclosed branch parenthesis '(' in SMILES".to_owned());
    }
    if !ring_open.is_empty() {
        let nums: Vec<String> = ring_open.keys().map(u16::to_string).collect();
        return Err(format!("unclosed ring closure(s): {}", nums.join(", ")));
    }
    if atoms.is_empty() {
        return Err("SMILES contains no atoms".to_owned());
    }

    let mut adj = vec![Vec::new(); atoms.len()];
    for (bi, b) in bonds.iter().enumerate() {
        adj[b.u].push((b.v, bi));
        adj[b.v].push((b.u, bi));
    }

    Ok(RawSmilesGraph { atoms, bonds, adj })
}

fn attach_raw_atom(
    atoms: &[RawAtom],
    bonds: &mut Vec<RawBond>,
    existing_pairs: &mut BTreeSet<(usize, usize)>,
    prev: Option<usize>,
    new_idx: usize,
    pending: Option<PendingBond>,
) -> Result<(), String> {
    if let Some(u) = prev {
        let pair = (u.min(new_idx), u.max(new_idx));
        if !existing_pairs.insert(pair) {
            return Err("duplicate bond between atoms".to_owned());
        }
        let order = pending.and_then(|p| p.order).unwrap_or_else(|| {
            if atoms[u].aromatic && atoms[new_idx].aromatic {
                RawBondOrder::Aromatic
            } else {
                RawBondOrder::Single
            }
        });
        let dir_u_to_v = pending.and_then(|p| p.dir);
        bonds.push(RawBond {
            u,
            v: new_idx,
            order,
            dir_u_to_v,
            contradictory_dir: false,
        });
    } else if pending.is_some() {
        return Err("bond symbol without preceding atom".to_owned());
    }
    Ok(())
}

fn resolve_ring_bond(
    a: &RawAtom,
    b: &RawAtom,
    open_pb: Option<PendingBond>,
    close_pb: Option<PendingBond>,
) -> Result<(RawBondOrder, Option<StereoDir>, bool), String> {
    let o1 = open_pb.and_then(|p| p.order);
    let o2 = close_pb.and_then(|p| p.order);
    let order = match (o1, o2) {
        (Some(x), Some(y)) if x != y => {
            return Err("conflicting bond orders on ring closure endpoints".to_owned());
        }
        (Some(x), _) | (_, Some(x)) => x,
        (None, None) => {
            if a.aromatic && b.aromatic {
                RawBondOrder::Aromatic
            } else {
                RawBondOrder::Single
            }
        }
    };
    let d1 = open_pb.and_then(|p| p.dir);
    let d2_as_open_to_close = close_pb.and_then(|p| p.dir).map(StereoDir::flip);
    let (dir, contradictory) = match (d1, d2_as_open_to_close) {
        (Some(x), Some(y)) if x != y => (Some(x), true),
        (Some(x), _) | (_, Some(x)) => (Some(x), false),
        (None, None) => (None, false),
    };
    Ok((order, dir, contradictory))
}

fn parse_organic_atom(s: &str, pos: usize) -> Result<(RawAtom, usize), String> {
    let rest = &s[pos..];
    if rest.starts_with("Cl") {
        return Ok((
            RawAtom {
                symbol: "Cl".to_owned(),
                atomic_num: 17,
                isotope: 0,
                aromatic: false,
                formal_charge: 0,
                bracket_h: None,
                has_chiral_tag: false,
            },
            pos + 2,
        ));
    }
    if rest.starts_with("Br") {
        return Ok((
            RawAtom {
                symbol: "Br".to_owned(),
                atomic_num: 35,
                isotope: 0,
                aromatic: false,
                formal_charge: 0,
                bracket_h: None,
                has_chiral_tag: false,
            },
            pos + 2,
        ));
    }
    let ch = rest
        .chars()
        .next()
        .ok_or_else(|| "unexpected end of SMILES".to_owned())?;
    let (sym, z, arom) = match ch {
        'B' => ("B", 5, false),
        'C' => ("C", 6, false),
        'N' => ("N", 7, false),
        'O' => ("O", 8, false),
        'P' => ("P", 15, false),
        'S' => ("S", 16, false),
        'F' => ("F", 9, false),
        'I' => ("I", 53, false),
        'b' => ("B", 5, true),
        'c' => ("C", 6, true),
        'n' => ("N", 7, true),
        'o' => ("O", 8, true),
        'p' => ("P", 15, true),
        's' => ("S", 16, true),
        '*' => ("*", 0, false),
        _ => return Err(format!("invalid SMILES token '{ch}' at byte {pos}")),
    };
    Ok((
        RawAtom {
            symbol: sym.to_owned(),
            atomic_num: z,
            isotope: 0,
            aromatic: arom,
            formal_charge: 0,
            bracket_h: None,
            has_chiral_tag: false,
        },
        pos + ch.len_utf8(),
    ))
}

fn parse_bracket_atom(s: &str, start: usize) -> Result<(RawAtom, usize), String> {
    let bytes = s.as_bytes();
    let len = bytes.len();
    let mut i = start + 1; // skip '['

    // 1. Optional isotope digits
    let iso_start = i;
    while i < len && bytes[i].is_ascii_digit() {
        i += 1;
    }
    let isotope: u16 = if i > iso_start {
        s[iso_start..i]
            .parse::<u16>()
            .map_err(|_| "invalid isotope number in bracket atom".to_owned())?
    } else {
        0
    };

    if i >= len {
        return Err("unclosed bracket atom '['".to_owned());
    }

    // 2. Element symbol (uppercase + optional lowercase, or lowercase aromatic, or '*')
    let (symbol, atomic_num, aromatic) = if bytes[i] == b'*' {
        i += 1;
        ("*".to_owned(), 0, false)
    } else if bytes[i].is_ascii_lowercase() {
        let sym_start = i;
        i += 1;
        if i < len && bytes[i].is_ascii_lowercase() {
            let two = &s[sym_start..i + 1];
            if matches!(two, "se" | "as" | "te") {
                i += 1;
            }
        }
        let raw_sym = &s[sym_start..i];
        let norm = capitalize_symbol(raw_sym);
        let z = symbol_to_z(&norm)
            .ok_or_else(|| format!("unknown aromatic element '{raw_sym}' in bracket atom"))?;
        (norm, z, true)
    } else if bytes[i].is_ascii_uppercase() {
        let sym_start = i;
        i += 1;
        if i < len && bytes[i].is_ascii_lowercase() {
            let two = &s[sym_start..i + 1];
            if symbol_to_z(two).is_some() {
                i += 1;
            }
        }
        let raw_sym = &s[sym_start..i];
        let z = symbol_to_z(raw_sym)
            .ok_or_else(|| format!("unknown element '{raw_sym}' in bracket atom"))?;
        (raw_sym.to_owned(), z, false)
    } else {
        return Err(format!(
            "expected element symbol in bracket atom at byte {i}"
        ));
    };

    // 3. Optional chirality (@, @@, @TH1, @AL1, @SP1, @TB1, @OH1, etc.)
    let mut has_chiral_tag = false;
    if i < len && bytes[i] == b'@' {
        has_chiral_tag = true;
        i += 1;
        if i < len && bytes[i] == b'@' {
            i += 1;
        } else if i + 1 < len && bytes[i].is_ascii_uppercase() && bytes[i + 1].is_ascii_uppercase()
        {
            i += 2;
            while i < len && bytes[i].is_ascii_digit() {
                i += 1;
            }
        }
    }

    // 4. Optional explicit H count (defaults to 0 inside brackets if omitted)
    let mut bracket_h: u8 = 0;
    if i < len && bytes[i] == b'H' {
        i += 1;
        let h_start = i;
        while i < len && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == h_start {
            bracket_h = 1;
        } else {
            bracket_h = s[h_start..i]
                .parse::<u8>()
                .map_err(|_| "invalid H count in bracket atom".to_owned())?;
        }
    }

    // 5. Optional formal charge (+, ++, +2, -, --, -2), bounded to [-32, 32]
    let mut formal_charge: i32 = 0;
    if i < len && (bytes[i] == b'+' || bytes[i] == b'-') {
        let sign: i32 = if bytes[i] == b'+' { 1 } else { -1 };
        let sign_byte = bytes[i];
        i += 1;
        if i < len && bytes[i].is_ascii_digit() {
            let q_start = i;
            while i < len && bytes[i].is_ascii_digit() {
                i += 1;
            }
            let mag = s[q_start..i]
                .parse::<i32>()
                .map_err(|_| "invalid formal charge in bracket atom".to_owned())?;
            if mag > 32 {
                return Err(format!(
                    "formal charge magnitude {mag} exceeds maximum allowed (32)"
                ));
            }
            formal_charge = sign * mag;
        } else {
            let mut count = 1i32;
            while i < len && bytes[i] == sign_byte {
                count = count.saturating_add(1);
                i += 1;
            }
            if count > 32 {
                return Err(format!(
                    "formal charge magnitude {count} exceeds maximum allowed (32)"
                ));
            }
            formal_charge = sign * count;
        }
    }

    // 6. Optional atom map class (:123)
    if i < len && bytes[i] == b':' {
        i += 1;
        let c_start = i;
        while i < len && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == c_start {
            return Err("empty atom-map class after ':' in bracket atom".to_owned());
        }
    }

    if i >= len || bytes[i] != b']' {
        return Err(format!("unclosed or invalid bracket atom near byte {i}"));
    }
    i += 1; // skip ']'

    Ok((
        RawAtom {
            symbol,
            atomic_num,
            isotope,
            aromatic,
            formal_charge,
            bracket_h: Some(bracket_h),
            has_chiral_tag,
        },
        i,
    ))
}

fn capitalize_symbol(raw: &str) -> String {
    let mut chars = raw.chars();
    let Some(first) = chars.next() else {
        return String::new();
    };
    let mut out = String::with_capacity(raw.len());
    out.extend(first.to_uppercase());
    for c in chars {
        out.extend(c.to_lowercase());
    }
    out
}

fn symbol_to_z(sym: &str) -> Option<u8> {
    if sym == "D" || sym == "T" {
        return Some(1);
    }
    (1u8..=118u8).find(|&z| element_symbol(z).is_some_and(|s| s == sym))
}

// ============================================================================
// Unified Molecular Graph View (RDKit-preferred with pure-Rust fallback)
// ============================================================================

#[derive(Debug, Clone)]
struct GraphAtom {
    idx: usize,
    symbol: String,
    atomic_num: u8,
    isotope: u16,
    formal_charge: i32,
    num_hs: u32,
    num_radical_electrons: u32,
    aromatic: bool,
    chiral_tag: ChiralTag,
}

#[derive(Debug, Clone)]
struct GraphBond {
    u: usize,
    v: usize,
    kind: BondKind,
    aromatic: bool,
    stereo: BondStereo,
}

#[derive(Debug, Clone)]
struct AnalyzedMolecule {
    atoms: Vec<GraphAtom>,
    bonds: Vec<GraphBond>,
    adj: Vec<Vec<(usize, usize)>>,
    net_charge: i32,
    num_fragments: u32,
    canonical_smiles: Option<String>,
    inchikey: Option<String>,
    stereo: Vec<chem_rdkit_bridge::StereoElement>,
    composition: Composition,
    hill_formula: String,
    neutral_mass_da: Option<f64>,
    used_rdkit: bool,
}

impl AnalyzedMolecule {
    fn from_rdkit(mol: &Molecule2D) -> Self {
        let mut idx_map: BTreeMap<u32, usize> = BTreeMap::new();
        let mut atoms = Vec::with_capacity(mol.atoms.len());
        for (i, a) in mol.atoms.iter().enumerate() {
            idx_map.insert(a.idx, i);
            atoms.push(GraphAtom {
                idx: i,
                symbol: a.symbol.clone(),
                atomic_num: a.atomic_num,
                isotope: a.isotope,
                formal_charge: a.formal_charge,
                num_hs: a.num_hs,
                num_radical_electrons: a.num_radical_electrons,
                aromatic: a.aromatic,
                chiral_tag: a.chiral_tag,
            });
        }
        let mut bonds = Vec::with_capacity(mol.bonds.len());
        let mut adj = vec![Vec::new(); atoms.len()];
        for b in &mol.bonds {
            if let (Some(&u), Some(&v)) = (idx_map.get(&b.begin), idx_map.get(&b.end)) {
                let bi = bonds.len();
                bonds.push(GraphBond {
                    u,
                    v,
                    kind: b.kind,
                    aromatic: b.aromatic,
                    stereo: b.stereo,
                });
                adj[u].push((v, bi));
                adj[v].push((u, bi));
            }
        }
        let composition = mol.composition();
        let hill_formula = composition.hill_formula();
        let neutral_mass_da = composition.neutral_monoisotopic_mass().ok();
        Self {
            atoms,
            bonds,
            adj,
            net_charge: mol.net_charge,
            num_fragments: mol.num_fragments,
            canonical_smiles: Some(mol.canonical_smiles.clone()),
            inchikey: mol.inchikey.clone(),
            stereo: mol.stereo.clone(),
            composition,
            hill_formula,
            neutral_mass_da,
            used_rdkit: true,
        }
    }
}

fn rdkit_bridge_for_gates() -> Option<&'static chem_rdkit_bridge::RdkitBridge> {
    if std::env::var("BONDSMITH_DISABLE_RDKIT")
        .ok()
        .is_some_and(|v| v == "1" || v.eq_ignore_ascii_case("true"))
    {
        return None;
    }
    chem_rdkit_bridge::bridge().ok()
}

/// Pure-Rust fallback structural deduplication key (tautomer-aware 6-round Weisfeiler-Lehman
/// graph hash) used by `G25` when native RDKit is unavailable so Kekule duplicates, atom-order
/// variants, and classic mobile-H tautomers (e.g. 2-hydroxypyridine vs 2-pyridone) deduplicate
/// identically without fabricating a fake IUPAC Standard InChIKey.
fn pure_rust_structural_key(mol: &AnalyzedMolecule) -> String {
    const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
    const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;
    let mix = |mut h: u64, v: u64| -> u64 {
        for b in v.to_le_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(FNV_PRIME);
        }
        h
    };

    let heavy_indices: Vec<usize> = mol
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (a.atomic_num != 1 || a.isotope != 0).then_some(i))
        .collect();
    let mut heavy_pos: BTreeMap<usize, usize> = BTreeMap::new();
    for (pos, &idx) in heavy_indices.iter().enumerate() {
        heavy_pos.insert(idx, pos);
    }
    let m = heavy_indices.len();
    let mut colors: Vec<u64> = Vec::with_capacity(m);
    let mut hadj: Vec<Vec<(usize, u8)>> = vec![Vec::new(); m];
    for (pos, &idx) in heavy_indices.iter().enumerate() {
        let a = &mol.atoms[idx];
        let mut h = FNV_OFFSET;
        h = mix(h, u64::from(a.atomic_num));
        h = mix(h, u64::from(a.isotope));
        h = mix(h, a.formal_charge as u64);
        // Ignore mobile H on N/O/S so lactim-lactam / 2-hydroxypyridine <-> 2-pyridone tautomers
        // share the same heavy-atom canonical key.
        let hs = if matches!(a.atomic_num, 7 | 8 | 16) {
            0
        } else {
            mol.total_attached_hs(idx)
        };
        h = mix(h, u64::from(hs));
        let mut hdeg = 0u64;
        for &(nb, bi) in &mol.adj[idx] {
            if let Some(&nb_pos) = heavy_pos.get(&nb) {
                hdeg += 1;
                let b = &mol.bonds[bi];
                let b_atom = &mol.atoms[nb];
                // Normalize Single/Double/Aromatic on aromatic or N/O/S-tautomeric edges while
                // preserving Triple/Quadruple and isolated aliphatic C=C vs C-C distinction.
                let is_taut_or_arom = b.aromatic
                    || a.aromatic
                    || b_atom.aromatic
                    || matches!(a.atomic_num, 7 | 8 | 16)
                    || matches!(b_atom.atomic_num, 7 | 8 | 16);
                let b_code = match b.kind {
                    BondKind::Triple => 3,
                    BondKind::Quadruple => 4,
                    BondKind::Single | BondKind::Double | BondKind::Aromatic if is_taut_or_arom => 5,
                    BondKind::Single => 1,
                    BondKind::Double => 2,
                    BondKind::Aromatic => 5,
                    _ => 0,
                };
                hadj[pos].push((nb_pos, b_code));
            }
        }
        h = mix(h, hdeg);
        colors.push(h);
    }

    for _ in 0..6 {
        let mut next = Vec::with_capacity(m);
        for pos in 0..m {
            let mut nbs: Vec<(u8, u64)> = hadj[pos]
                .iter()
                .map(|&(nb_pos, b_code)| (b_code, colors[nb_pos]))
                .collect();
            nbs.sort_unstable();
            let mut h = mix(FNV_OFFSET, colors[pos]);
            for (b_code, c) in nbs {
                h = mix(h, u64::from(b_code));
                h = mix(h, c);
            }
            next.push(h);
        }
        colors = next;
    }

    colors.sort_unstable();
    let mut final_h = FNV_OFFSET;
    for b in mol.hill_formula.as_bytes() {
        final_h ^= u64::from(*b);
        final_h = final_h.wrapping_mul(FNV_PRIME);
    }
    final_h = mix(final_h, mol.net_charge as u64);
    final_h = mix(final_h, u64::from(mol.num_fragments));
    for c in colors {
        final_h = mix(final_h, c);
    }
    // Fold double-bond (E)/(Z) directional parity and tetrahedral chiral markers from raw SMILES
    // so diastereomers like (E)-2-butene (`C/C=C/C`) vs (Z)-2-butene (`C/C=C\C`) stay distinct.
    if let Ok(raw_g) = parse_raw_smiles(mol.canonical_smiles.as_deref().unwrap_or("")) {
        let mut ez_tags: Vec<(u8, u8, u8)> = Vec::new();
        for b in &raw_g.bonds {
            if b.order != RawBondOrder::Double {
                continue;
            }
            let dir_at = |end: usize, other: usize| -> Option<i8> {
                for &(nb, rbi) in &raw_g.adj[end] {
                    if nb == other {
                        continue;
                    }
                    let rb = &raw_g.bonds[rbi];
                    let s = match rb.dir_u_to_v {
                        Some(StereoDir::Up) => 1i8,
                        Some(StereoDir::Down) => -1i8,
                        None => 0i8,
                    };
                    if s != 0 {
                        // Normalize direction pointing away from `end`.
                        return Some(if rb.u == end { s } else { -s });
                    }
                }
                None
            };
            if let (Some(du), Some(dv)) = (dir_at(b.u, b.v), dir_at(b.v, b.u)) {
                let z1 = raw_g.atoms[b.u].atomic_num.min(raw_g.atoms[b.v].atomic_num);
                let z2 = raw_g.atoms[b.u].atomic_num.max(raw_g.atoms[b.v].atomic_num);
                // When both single bonds leave their respective double-bond ends, opposite
                // normalized signs (`du == -dv`, e.g. `C/C=C/C`: u->nb is -1, v->nb is +1)
                // correspond to trans (E), while equal signs (`C/C=C\C`) correspond to cis (Z).
                let is_trans = u8::from(du != dv);
                ez_tags.push((z1, z2, is_trans));
            }
        }
        ez_tags.sort_unstable();
        for (z1, z2, t) in ez_tags {
            final_h = mix(final_h, (u64::from(z1) << 16) | (u64::from(z2) << 8) | u64::from(t));
        }
        let chiral_count = raw_g.atoms.iter().filter(|a| a.has_chiral_tag).count() as u64;
        if chiral_count > 0 {
            let smi = mol.canonical_smiles.as_deref().unwrap_or("");
            let cw = smi.matches("@@").count() as u64;
            let ccw = smi.matches('@').count().saturating_sub(2 * cw as usize) as u64;
            final_h = mix(final_h, 0x5732_0000 | (cw << 8) | ccw);
        }
    }

    format!("WL64:{}:{final_h:016X}", mol.hill_formula)
}

fn fallback_dedup_key_from_smiles(smiles: &str) -> Option<String> {
    let trimmed = smiles.trim();
    let raw = parse_raw_smiles(trimmed).ok()?;
    let dep = scene_from_smiles(trimmed, DEFAULT_STYLE_ID, DEFAULT_BOND_LEN_PT)?;
    let mol = AnalyzedMolecule::from_scene(&dep.scene, trimmed, Some(&raw));
    Some(pure_rust_structural_key(&mol))
}

/// Marks aromatic atoms and ring bonds on a pure-Rust `AnalyzedMolecule` using both the parsed
/// SMILES lowercase aromatic flags and Kekule 6-membered conjugated ring perception.
fn perceive_pure_rust_aromaticity(
    atoms: &mut [GraphAtom],
    bonds: &mut [GraphBond],
    adj: &[Vec<(usize, usize)>],
    raw: Option<&RawSmilesGraph>,
) {
    let n = atoms.len();
    // 1. Propagate explicit SMILES lowercase aromatic flags from `raw` when heavy atoms align.
    if let Some(raw_g) = raw {
        let raw_heavy: Vec<usize> = raw_g
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(i, a)| (a.atomic_num != 1 || a.isotope != 0 || a.formal_charge != 0).then_some(i))
            .collect();
        let mol_heavy: Vec<usize> = atoms
            .iter()
            .enumerate()
            .filter_map(|(i, a)| (a.atomic_num != 1 || a.isotope != 0 || a.formal_charge != 0).then_some(i))
            .collect();
        if raw_heavy.len() == mol_heavy.len()
            && raw_heavy
                .iter()
                .zip(mol_heavy.iter())
                .all(|(&ri, &mi)| raw_g.atoms[ri].atomic_num == atoms[mi].atomic_num)
        {
            for (&ri, &mi) in raw_heavy.iter().zip(mol_heavy.iter()) {
                if raw_g.atoms[ri].aromatic {
                    atoms[mi].aromatic = true;
                }
            }
        }
    }

    // 2. Also perceive Kekulized 6-membered alternating C/N rings (e.g. `C1=CC=CC=C1`).
    let is_arom_elem = |z: u8| matches!(z, 6 | 7);
    let mut ring_edge = vec![false; bonds.len()];
    for s in 0..n {
        if !is_arom_elem(atoms[s].atomic_num) {
            continue;
        }
        // Check 6-cycles starting at minimum vertex `s` with alternating Single/Double bonds.
        let mut stack: Vec<(usize, Vec<usize>, Vec<usize>)> = vec![(s, vec![s], Vec::new())];
        while let Some((cur, path, epath)) = stack.pop() {
            if path.len() == 6 {
                for &(nb, bi) in &adj[cur] {
                    if nb == s && matches!(bonds[bi].kind, BondKind::Single | BondKind::Double | BondKind::Aromatic) {
                        let mut full_edges = epath.clone();
                        full_edges.push(bi);
                        let dbl_count = full_edges
                            .iter()
                            .filter(|&&e| bonds[e].kind == BondKind::Double)
                            .count();
                        let all_sp2_ring = path.iter().all(|&v| {
                            adj[v].iter().any(|&(_, e)| {
                                full_edges.contains(&e)
                                    && matches!(bonds[e].kind, BondKind::Double | BondKind::Aromatic)
                            })
                        });
                        if dbl_count == 3 && all_sp2_ring {
                            for &v in &path {
                                atoms[v].aromatic = true;
                            }
                            for &e in &full_edges {
                                ring_edge[e] = true;
                            }
                        }
                    }
                }
                continue;
            }
            for &(nb, bi) in &adj[cur] {
                if nb <= s || path.contains(&nb) || !is_arom_elem(atoms[nb].atomic_num) {
                    continue;
                }
                if !matches!(bonds[bi].kind, BondKind::Single | BondKind::Double | BondKind::Aromatic) {
                    continue;
                }
                let mut np = path.clone();
                np.push(nb);
                let mut ne = epath.clone();
                ne.push(bi);
                stack.push((nb, np, ne));
            }
        }
    }

    // 3. Mark ring bonds connecting two aromatic atoms (in a ring of size <= 7) as aromatic.
    for (bi, b) in bonds.iter_mut().enumerate() {
        if ring_edge[bi] || b.kind == BondKind::Aromatic {
            b.aromatic = true;
            atoms[b.u].aromatic = true;
            atoms[b.v].aromatic = true;
        } else if atoms[b.u].aromatic && atoms[b.v].aromatic {
            // Confirm `b` lies in a small aromatic ring (<= 7 members) rather than a biphenyl C-C bridge.
            let mut visited = vec![false; n];
            let mut q = VecDeque::new();
            visited[b.u] = true;
            q.push_back((b.u, 0usize));
            let mut in_arom_ring = false;
            while let Some((curr, dist)) = q.pop_front() {
                if dist >= 6 {
                    continue;
                }
                for &(nb, e) in &adj[curr] {
                    if e == bi || !atoms[nb].aromatic {
                        continue;
                    }
                    if nb == b.v {
                        in_arom_ring = true;
                        break;
                    }
                    if !visited[nb] {
                        visited[nb] = true;
                        q.push_back((nb, dist + 1));
                    }
                }
                if in_arom_ring {
                    break;
                }
            }
            if in_arom_ring {
                b.aromatic = true;
            }
        }
    }
}

/// Infers unpaired radical electrons on bracket-specified atoms in the pure-Rust fallback
/// (e.g. neutral divalent iodine `C[I]C` or neutral trivalent `[CH3]`) when RDKit is unavailable.
fn perceive_pure_rust_bracket_radicals(
    atoms: &mut [GraphAtom],
    bonds: &[GraphBond],
    adj: &[Vec<(usize, usize)>],
    raw: Option<&RawSmilesGraph>,
) {
    let Some(raw_g) = raw else { return };
    let raw_heavy: Vec<usize> = raw_g
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (a.atomic_num != 1 || a.isotope != 0 || a.formal_charge != 0).then_some(i))
        .collect();
    let mol_heavy: Vec<usize> = atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (a.atomic_num != 1 || a.isotope != 0 || a.formal_charge != 0).then_some(i))
        .collect();
    if raw_heavy.len() != mol_heavy.len()
        || !raw_heavy
            .iter()
            .zip(mol_heavy.iter())
            .all(|(&ri, &mi)| raw_g.atoms[ri].atomic_num == atoms[mi].atomic_num)
    {
        return;
    }

    for (&ri, &mi) in raw_heavy.iter().zip(mol_heavy.iter()) {
        if raw_g.atoms[ri].bracket_h.is_none() || atoms[mi].num_radical_electrons > 0 {
            continue;
        }
        let a = &atoms[mi];
        if a.formal_charge != 0 || a.aromatic {
            continue;
        }
        let mut bo_sum = 0u32;
        for &(_, bi) in &adj[mi] {
            bo_sum += match bonds[bi].kind {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
                _ => 1,
            };
        }
        let used = bo_sum + a.num_hs;
        let is_odd_radical = match a.atomic_num {
            53 => used == 2,                   // neutral divalent iodine radical (e.g. `C[I]C`)
            6 | 14 => used == 1 || used == 3,  // neutral C/Si radicals
            7 | 15 => used == 2 || used == 4,  // neutral N/P radicals
            8 | 16 => used == 1,               // neutral O/S radicals
            _ => false,
        };
        if is_odd_radical {
            atoms[mi].num_radical_electrons = 1;
        }
    }
}

impl AnalyzedMolecule {
    fn from_scene(scene: &SceneGraph, smiles: &str, raw: Option<&RawSmilesGraph>) -> Self {
        let mut id_map: BTreeMap<u64, usize> = BTreeMap::new();
        let mut arom_atoms: BTreeSet<u64> = BTreeSet::new();
        for b in &scene.bonds {
            if b.order == BondOrder::Aromatic {
                arom_atoms.insert(b.begin.0);
                arom_atoms.insert(b.end.0);
            }
        }
        let mut atoms = Vec::with_capacity(scene.atoms.len());
        let mut comp = Composition::new();
        let mut net_charge = 0i32;
        for (i, a) in scene.atoms.iter().enumerate() {
            id_map.insert(a.id.0, i);
            let z = symbol_to_z(a.element.trim()).unwrap_or(0);
            let iso = a.isotope.unwrap_or(if a.element.trim() == "D" {
                2
            } else if a.element.trim() == "T" {
                3
            } else {
                0
            });
            let hs = u32::from(a.implicit_h) + u32::from(a.explicit_h);
            if z > 0 {
                comp.add(z, iso, 1);
            }
            if hs > 0 {
                comp.add(1, 0, hs);
            }
            net_charge += i32::from(a.formal_charge);
            atoms.push(GraphAtom {
                idx: i,
                symbol: a.element.clone(),
                atomic_num: z,
                isotope: iso,
                formal_charge: i32::from(a.formal_charge),
                num_hs: hs,
                num_radical_electrons: u32::from(a.radical_electrons),
                aromatic: arom_atoms.contains(&a.id.0),
                chiral_tag: ChiralTag::None,
            });
        }
        comp.set_net_charge(net_charge);
        let mut bonds = Vec::with_capacity(scene.bonds.len());
        let mut adj = vec![Vec::new(); atoms.len()];
        for b in &scene.bonds {
            if let (Some(&u), Some(&v)) = (id_map.get(&b.begin.0), id_map.get(&b.end.0))
                && u != v
            {
                let kind = match b.order {
                    BondOrder::Single => BondKind::Single,
                    BondOrder::Double => BondKind::Double,
                    BondOrder::Triple => BondKind::Triple,
                    BondOrder::Quadruple => BondKind::Quadruple,
                    BondOrder::Aromatic => BondKind::Aromatic,
                };
                let bi = bonds.len();
                bonds.push(GraphBond {
                    u,
                    v,
                    kind,
                    aromatic: b.order == BondOrder::Aromatic,
                    stereo: BondStereo::None,
                });
                adj[u].push((v, bi));
                adj[v].push((u, bi));
            }
        }
        perceive_pure_rust_aromaticity(&mut atoms, &mut bonds, &adj, raw);
        perceive_pure_rust_bracket_radicals(&mut atoms, &bonds, &adj, raw);
        let num_fragments = count_components(atoms.len(), &adj) as u32;
        let hill_formula = comp.hill_formula();
        let neutral_mass_da = comp.neutral_monoisotopic_mass().ok();
        Self {
            atoms,
            bonds,
            adj,
            net_charge,
            num_fragments,
            canonical_smiles: Some(smiles.trim().to_owned()),
            inchikey: None,
            stereo: Vec::new(),
            composition: comp,
            hill_formula,
            neutral_mass_da,
            used_rdkit: false,
        }
    }

    fn dedup_key(&self) -> Option<String> {
        if let Some(ref ik) = self.inchikey {
            return Some(ik.clone());
        }
        if !self.atoms.is_empty() {
            return Some(pure_rust_structural_key(self));
        }
        self.canonical_smiles.clone()
    }

    /// Counts attached protium (`1H`) atoms only, excluding deuterium (`[2H]`) and tritium (`[3H]`)
    /// so deuterated positions are not miscounted as `1H` in `G19`/`G20`.
    fn total_attached_hs(&self, idx: usize) -> u32 {
        let mut hs = self.atoms[idx].num_hs;
        for &(nb, _) in &self.adj[idx] {
            let n = &self.atoms[nb];
            if n.atomic_num == 1 && n.isotope != 2 && n.isotope != 3 {
                hs += 1;
            }
        }
        hs
    }

    fn is_in_5_ring_aromatic(&self, start: usize) -> bool {
        let is_arom_edge = |bi: usize| {
            self.bonds[bi].aromatic || self.bonds[bi].kind == BondKind::Aromatic
        };
        for &(a, e1) in &self.adj[start] {
            if !is_arom_edge(e1) {
                continue;
            }
            for &(b, e2) in &self.adj[a] {
                if b == start || !is_arom_edge(e2) {
                    continue;
                }
                for &(c, e3) in &self.adj[b] {
                    if c == start || c == a || !is_arom_edge(e3) {
                        continue;
                    }
                    for &(d, e4) in &self.adj[c] {
                        if d == start || d == a || d == b || !is_arom_edge(e4) {
                            continue;
                        }
                        if self.adj[d]
                            .iter()
                            .any(|&(nb, e5)| nb == start && is_arom_edge(e5))
                        {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    fn bond_order_sum(&self, idx: usize) -> u32 {
        let mut non_arom = 0u32;
        let mut arom = 0u32;
        for &(_, bi) in &self.adj[idx] {
            match self.bonds[bi].kind {
                BondKind::Single => non_arom += 1,
                BondKind::Double => non_arom += 2,
                BondKind::Triple => non_arom += 3,
                BondKind::Quadruple => non_arom += 4,
                BondKind::Aromatic => arom += 1,
                BondKind::Dative | BondKind::Zero | BondKind::Hydrogen | BondKind::Other => {}
            }
        }
        let arom_contrib = if arom == 0 {
            0
        } else if arom == 2 && self.is_in_5_ring_aromatic(idx) {
            match self.atoms[idx].atomic_num {
                8 | 16 if self.atoms[idx].formal_charge == 0 => 2,
                7 | 15
                    if self.atoms[idx].formal_charge == 0
                        && (non_arom > 0 || self.atoms[idx].num_hs > 0) =>
                {
                    2
                }
                _ => (arom * 3) / 2,
            }
        } else {
            (arom * 3) / 2
        };
        non_arom + arom_contrib
    }

    fn to_predict_molecule(&self) -> PredictMolecule {
        let atoms = self
            .atoms
            .iter()
            .map(|a| {
                let element = match (a.atomic_num, a.isotope) {
                    (1, 2) => "D".to_owned(),
                    (1, 3) => "T".to_owned(),
                    _ => a.symbol.clone(),
                };
                PredictAtom {
                    id: (a.idx as u64) + 1,
                    element,
                    formal_charge: a
                        .formal_charge
                        .clamp(i32::from(i8::MIN), i32::from(i8::MAX))
                        as i8,
                    implicit_h: a.num_hs.min(u32::from(u8::MAX)) as u8,
                    explicit_h_count: 0,
                    is_aromatic: a.aromatic,
                }
            })
            .collect();
        let bonds = self
            .bonds
            .iter()
            .filter_map(|b| {
                if b.u == b.v {
                    return None;
                }
                let order = if b.aromatic {
                    PredictBondOrder::Aromatic
                } else {
                    match b.kind {
                        BondKind::Single => PredictBondOrder::Single,
                        BondKind::Double => PredictBondOrder::Double,
                        BondKind::Triple | BondKind::Quadruple => PredictBondOrder::Triple,
                        BondKind::Aromatic => PredictBondOrder::Aromatic,
                        _ => PredictBondOrder::Single,
                    }
                };
                Some(PredictBond {
                    begin: (b.u as u64) + 1,
                    end: (b.v as u64) + 1,
                    order,
                })
            })
            .collect();
        PredictMolecule { atoms, bonds }
    }

    fn shortest_path_len(
        &self,
        src: usize,
        dst: usize,
        avoid_bond: Option<usize>,
        avoid_atom: Option<usize>,
        max_depth: usize,
    ) -> Option<usize> {
        let n = self.atoms.len();
        let mut dist = vec![usize::MAX; n];
        let mut q = VecDeque::new();
        dist[src] = 0;
        q.push_back(src);
        while let Some(u) = q.pop_front() {
            if u == dst {
                return Some(dist[u]);
            }
            if dist[u] >= max_depth {
                continue;
            }
            for &(v, bi) in &self.adj[u] {
                if avoid_bond == Some(bi)
                    || avoid_atom == Some(v)
                    || self.atoms[v].atomic_num == 1
                {
                    continue;
                }
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    q.push_back(v);
                }
            }
        }
        None
    }
}

fn count_components(n: usize, adj: &[Vec<(usize, usize)>]) -> usize {
    if n == 0 {
        return 0;
    }
    let mut seen = vec![false; n];
    let mut count = 0usize;
    for start in 0..n {
        if seen[start] {
            continue;
        }
        count += 1;
        let mut q = VecDeque::new();
        seen[start] = true;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            for &(v, _) in &adj[u] {
                if !seen[v] {
                    seen[v] = true;
                    q.push_back(v);
                }
            }
        }
    }
    count
}

// ============================================================================
// Core 25-Gate Evaluation Entry Points
// ============================================================================

/// Evaluates all 25 orthogonal deterministic chemistry and spectroscopy gates (`G01`..`G25`)
/// on a single candidate SMILES under the given [`GateEvalContext`].
#[must_use]
pub fn evaluate_25_chemistry_gates(smiles: &str, ctx: &GateEvalContext) -> Gate25Report {
    let trimmed = smiles.trim();
    let raw_parse = parse_raw_smiles(trimmed);

    // Attempt RDKit bridge parsing only when raw SMILES syntax and size/heavy-atom caps pass.
    let rdkit_bridge = rdkit_bridge_for_gates();
    let mut rdkit_err: Option<String> = None;
    let mut rdkit_mol: Option<Molecule2D> = None;

    if raw_parse.is_ok()
        && let Some(rd) = rdkit_bridge
    {
        match rd.from_smiles(trimmed) {
            Ok(m) => {
                let heavy = m.atoms.iter().filter(|a| a.atomic_num != 1).count();
                if heavy > MAX_HEAVY_ATOMS {
                    rdkit_err = Some(format!(
                        "molecule heavy-atom count ({heavy}) exceeds maximum allowed ({MAX_HEAVY_ATOMS})"
                    ));
                } else {
                    rdkit_mol = Some(m);
                }
            }
            Err(e) => rdkit_err = Some(e.to_string()),
        }
    }

    let analyzed: Option<AnalyzedMolecule> = if let Some(ref m) = rdkit_mol {
        Some(AnalyzedMolecule::from_rdkit(m))
    } else if rdkit_bridge.is_none() {
        // Pure-Rust fallback when native RDKit dylib is not present.
        raw_parse.as_ref().ok().and_then(|raw_g| {
            scene_from_smiles(trimmed, DEFAULT_STYLE_ID, DEFAULT_BOND_LEN_PT)
                .map(|dep| AnalyzedMolecule::from_scene(&dep.scene, trimmed, Some(raw_g)))
        })
    } else {
        None
    };

    // G01: RDKit / SMILES Parse & Sanitization
    let g01 = match (&raw_parse, &analyzed, &rdkit_err) {
        (Err(e), _, _) => GateOutcome::fail(
            GateId::G01,
            format!("SMILES syntax error: {e}"),
            "Provide a syntactically valid SMILES string with balanced brackets and ring closures.",
        ),
        (Ok(_), Some(mol), _) => {
            if mol.used_rdkit {
                GateOutcome::pass(
                    GateId::G01,
                    format!(
                        "Parsed and sanitized by RDKit ({} atoms, {} bonds)",
                        mol.atoms.len(),
                        mol.bonds.len()
                    ),
                )
            } else {
                GateOutcome::pass(
                    GateId::G01,
                    format!(
                        "Parsed by pure-Rust fallback ({} atoms, {} bonds)",
                        mol.atoms.len(),
                        mol.bonds.len()
                    ),
                )
            }
        }
        (Ok(_), None, Some(err)) => GateOutcome::fail(
            GateId::G01,
            format!("RDKit sanitization failed: {err}"),
            "Repair valence, ring-closure, or aromaticity errors so the SMILES sanitizes cleanly in RDKit.",
        ),
        (Ok(_), None, None) => GateOutcome::fail(
            GateId::G01,
            "Candidate SMILES failed molecular graph construction",
            "Supply a valid Kekule or aromatic SMILES string.",
        ),
    };

    // If raw SMILES itself could not even be tokenized, G02..G25 are skipped.
    let Ok(raw_graph) = raw_parse else {
        let mut outcomes = Vec::with_capacity(TOTAL_GATES);
        outcomes.push(g01);
        for &gid in &GateId::ALL[1..] {
            outcomes.push(GateOutcome::skipped(
                gid,
                "Skipped because G01 SMILES parsing failed",
            ));
        }
        return finalize_gate25_report(trimmed, None, outcomes);
    };

    // If RDKit rejected sanitization (e.g. pentavalent C or bad aromatic ring), still run
    // raw-graph structural diagnostics on G02, G03, G05, G10, G12, G15 so the Critic gets
    // specific gate-level failure causes instead of opaque skips!
    let Some(mol) = analyzed else {
        let mut outcomes = Vec::with_capacity(TOTAL_GATES);
        outcomes.push(g01);
        outcomes.push(eval_g02_raw(&raw_graph));
        outcomes.push(eval_g03_raw(&raw_graph, ctx));
        outcomes.push(GateOutcome::skipped(
            GateId::G04,
            "Skipped because G01 sanitization failed",
        ));
        outcomes.push(eval_g05_raw(&raw_graph));
        for &gid in &[GateId::G06, GateId::G07, GateId::G08, GateId::G09] {
            outcomes.push(GateOutcome::skipped(
                gid,
                "Skipped because G01 sanitization failed",
            ));
        }
        outcomes.push(eval_g10_raw(&raw_graph, ctx));
        outcomes.push(GateOutcome::skipped(
            GateId::G11,
            "Skipped because G01 sanitization failed",
        ));
        outcomes.push(eval_g12_trans_cycloalkene(&raw_graph, None));
        outcomes.push(GateOutcome::skipped(
            GateId::G13,
            "Skipped because G01 sanitization failed",
        ));
        outcomes.push(GateOutcome::skipped(
            GateId::G14,
            "Skipped because G01 sanitization failed",
        ));
        outcomes.push(eval_g15_sanitization_failure(&raw_graph, rdkit_err.as_deref()));
        for &gid in &GateId::ALL[15..] {
            outcomes.push(GateOutcome::skipped(
                gid,
                "Skipped because G01 sanitization failed",
            ));
        }
        return finalize_gate25_report(trimmed, None, outcomes);
    };

    // Precompute shared derived representations for G02..G25.
    let predict_mol = mol.to_predict_molecule();
    let prediction = predict_nmr_1d(&predict_mol);
    let target_comp = ctx
        .target_formula
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .and_then(|raw| parse_target_formula_composition(raw, ctx.expected_net_charge));
    let non_solvent_1h = filter_solvent_peaks(&ctx.observed_1h_ppm, ctx.solvent.as_deref(), "1H");
    let non_solvent_13c =
        filter_solvent_peaks(&ctx.observed_13c_ppm, ctx.solvent.as_deref(), "13C");
    let carbon_sym = compute_carbon_symmetry_profile(&mol, &prediction);

    let outcomes = vec![
        g01,
        eval_g02_valence(&mol),
        eval_g03_formal_charge(&mol, ctx),
        eval_g04_radicals(&mol, ctx),
        eval_g05_cumulated_small_rings(&mol),
        eval_g06_formula_match(&mol, ctx, target_comp.as_ref()),
        eval_g07_hrms_mass(&mol, ctx),
        eval_g08_dbe_parity(&mol, ctx, target_comp.as_ref()),
        eval_g09_nitrogen_rule(&mol, ctx, target_comp.as_ref()),
        eval_g10_connected_component(&mol, ctx),
        eval_g11_bredts_rule(&mol),
        eval_g12_trans_cycloalkene(&raw_graph, Some(&mol)),
        eval_g13_antiaromatic_small_ring(&mol),
        eval_g14_three_membered_junction_strain(&mol),
        eval_g15_aromaticity_kekule(&mol, rdkit_bridge),
        eval_g16_stereocenter_completeness(&raw_graph, &mol, ctx),
        eval_g17_spurious_stereo(&raw_graph, &mol),
        eval_g18_c13_symmetry(&mol, &carbon_sym, &ctx.observed_13c_ppm, &non_solvent_13c),
        eval_g19_h1_integral_parity(&mol, ctx),
        eval_g20_hsqc_dept_multiplicity(&mol, &carbon_sym, ctx),
        eval_g21_carbonyl_parity(&mol, &non_solvent_13c),
        eval_g22_aldehyde_parity(&mol, &non_solvent_1h, &non_solvent_13c),
        eval_g23_aromatic_parity(&mol, &non_solvent_1h, &non_solvent_13c),
        eval_g24_heteroatom_sp3_parity(&mol, &non_solvent_1h, &non_solvent_13c),
        eval_g25_inchikey_dedup(&mol, ctx, rdkit_bridge),
    ];

    finalize_gate25_report(trimmed, Some(&mol), outcomes)
}

/// Evaluates all 25 gates across a cohort of candidates with automatic sequential `G25`
/// InChIKey deduplication across cohort members.
#[must_use]
pub fn evaluate_cohort_25_gates(
    candidates: &[CandidateProposal],
    ctx: &GateEvalContext,
) -> Vec<Gate25Report> {
    let mut seen: Vec<String> = ctx.seen_inchikeys.clone();
    // Precompute canonical keys for `ctx.cohort_smiles` once to avoid O(N*M) RDKit parses in G25.
    if !ctx.cohort_smiles.is_empty() {
        let rdkit_bridge = rdkit_bridge_for_gates();
        for peer in &ctx.cohort_smiles {
            let peer_trimmed = peer.trim();
            if peer_trimmed.is_empty()
                || peer_trimmed.len() > MAX_SMILES_BYTES
                || parse_raw_smiles(peer_trimmed).is_err()
            {
                continue;
            }
            let peer_key = if let Some(rd) = rdkit_bridge {
                rd.from_smiles(peer_trimmed)
                    .ok()
                    .and_then(|pm| pm.inchikey.or(Some(pm.canonical_smiles)))
            } else {
                fallback_dedup_key_from_smiles(peer_trimmed).or_else(|| Some(peer_trimmed.to_owned()))
            };
            if let Some(k) = peer_key
                && !seen.iter().any(|existing| existing == &k)
            {
                seen.push(k);
            }
        }
    }

    let mut reports = Vec::with_capacity(candidates.len());
    for cand in candidates {
        let mut local_ctx = ctx.clone();
        local_ctx.cohort_smiles.clear();
        local_ctx.seen_inchikeys = seen.clone();
        let report = evaluate_25_chemistry_gates(&cand.smiles, &local_ctx);
        let dedup_k = report
            .inchikey
            .clone()
            .or_else(|| fallback_dedup_key_from_smiles(&cand.smiles))
            .or_else(|| report.canonical_smiles.clone());
        if let Some(ref key) = dedup_k
            && !seen.iter().any(|k| k == key)
        {
            seen.push(key.clone());
        }
        reports.push(report);
    }

    reports
}

fn finalize_gate25_report(
    input_smiles: &str,
    mol: Option<&AnalyzedMolecule>,
    outcomes: Vec<GateOutcome>,
) -> Gate25Report {
    let mut passed_count = 0usize;
    let mut failed_count = 0usize;
    let mut skipped_count = 0usize;
    for o in &outcomes {
        match o.status {
            GateStatus::Pass => passed_count += 1,
            GateStatus::Fail => failed_count += 1,
            GateStatus::Skipped => skipped_count += 1,
        }
    }
    Gate25Report {
        input_smiles: input_smiles.to_owned(),
        canonical_smiles: mol.and_then(|m| m.canonical_smiles.clone()),
        inchikey: mol.and_then(|m| m.inchikey.clone()),
        formula: mol.map(|m| m.hill_formula.clone()),
        neutral_monoisotopic_mass_da: mol.and_then(|m| m.neutral_mass_da.map(round6)),
        used_rdkit: mol.is_some_and(|m| m.used_rdkit),
        passed_count,
        failed_count,
        skipped_count,
        all_passed: failed_count == 0,
        outcomes,
    }
}

// ============================================================================
// Family 1: Valence & Electronic Sanity (G02 - G05)
// ============================================================================

fn check_atom_valence_violation(
    atomic_num: u8,
    symbol: &str,
    formal_charge: i32,
    valence: u32,
    radicals: u32,
    check_discrete_closed_shell: bool,
) -> Option<String> {
    let total = valence + radicals;
    match atomic_num {
        1 => {
            let max = if formal_charge == 0 { 1 } else { 0 };
            if total > max {
                return Some(format!(
                    "{symbol} (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
        }
        5 => {
            let max = match formal_charge {
                0 => 3,
                -1 => 4,
                1 => 2,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "B (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
        }
        6 => {
            let max = match formal_charge {
                0 => 4,
                1 | -1 => 3,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "C (charge {formal_charge:+}) has valence {total} (max {max}; pentavalent/hypervalent carbon is impossible)"
                ));
            }
        }
        7 => {
            let max = match formal_charge {
                0 => 3,
                1 => 4,
                -1 => 2,
                -2 => 1,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "N (charge {formal_charge:+}) has valence {total} (max {max}; represent nitro as [N+](=O)[O-])"
                ));
            }
        }
        8 => {
            let max = match formal_charge {
                0 => 2,
                1 => 3,
                -1 => 1,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "O (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
        }
        9 => {
            let max = match formal_charge {
                0 => 1,
                1 => 2,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "F (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
        }
        14 => {
            let max = match formal_charge {
                0 => 4,
                -1 => 5,
                -2 => 6,
                1 => 3,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "Si (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
        }
        15 => {
            let max = match formal_charge {
                0 => 5,
                1 => 4,
                -1 => 6,
                -2 => 1,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "P (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
            if check_discrete_closed_shell
                && formal_charge == 0
                && radicals == 0
                && !matches!(valence, 3 | 5)
            {
                return Some(format!(
                    "P (neutral) has invalid closed-shell valence {valence} (expected 3 or 5)"
                ));
            }
        }
        16 => {
            let max = match formal_charge {
                0 => 6,
                1 | -1 => 5,
                2 => 4,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "S (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
            if check_discrete_closed_shell
                && formal_charge == 0
                && radicals == 0
                && !matches!(valence, 2 | 4 | 6)
            {
                return Some(format!(
                    "S (neutral) has invalid closed-shell valence {valence} (expected 2, 4, or 6)"
                ));
            }
        }
        17 | 35 | 53 => {
            let max = match formal_charge {
                0 => 7,
                1 => 6,
                -1 => 0,
                _ => 0,
            };
            if total > max {
                return Some(format!(
                    "{symbol} (charge {formal_charge:+}) has valence {total} (max {max})"
                ));
            }
            if check_discrete_closed_shell
                && formal_charge == 0
                && radicals == 0
                && !matches!(valence, 1 | 3 | 5 | 7)
            {
                return Some(format!(
                    "{symbol} (neutral) has invalid even/closed-shell valence {valence} (expected 1, 3, 5, or 7)"
                ));
            }
        }
        _ => {}
    }
    None
}

fn eval_g02_valence(mol: &AnalyzedMolecule) -> GateOutcome {
    let mut violations = Vec::new();
    for a in &mol.atoms {
        let bo = mol.bond_order_sum(a.idx);
        let valence = bo + a.num_hs;
        if let Some(msg) = check_atom_valence_violation(
            a.atomic_num,
            &a.symbol,
            a.formal_charge,
            valence,
            a.num_radical_electrons,
            true,
        ) {
            violations.push(format!("atom #{}: {msg}", a.idx + 1));
        }
    }
    if violations.is_empty() {
        GateOutcome::pass(
            GateId::G02,
            format!(
                "All {} atoms satisfy main-group octet and valence bounds",
                mol.atoms.len()
            ),
        )
    } else {
        GateOutcome::fail(
            GateId::G02,
            format!("Valence violation(s): {}", violations.join("; ")),
            "Remove excess bonds or adjust formal charges so every atom obeys octet/valence bounds (C<=4, N<=3/4+, O<=2/3+, F<=1, P in {3,5}, S in {2,4,6}, Cl/Br/I in {1,3,5,7}).",
        )
    }
}

fn eval_g02_raw(raw: &RawSmilesGraph) -> GateOutcome {
    let mut violations = Vec::new();
    for (i, a) in raw.atoms.iter().enumerate() {
        let bo = raw.raw_bond_order_sum(i);
        let explicit_bracket_h = u32::from(a.bracket_h.unwrap_or(0));
        let valence = bo + explicit_bracket_h;
        // For organic halogens with explicit bond order >= 1 (e.g. `CClC`, `CBrC`, `CIC`),
        // SMILES adds 0 implicit H so `valence` is already exact and discrete checks apply.
        let exact_valence = a.bracket_h.is_some()
            || (matches!(a.atomic_num, 17 | 35 | 53) && bo >= 1);
        if let Some(msg) = check_atom_valence_violation(
            a.atomic_num,
            &a.symbol,
            a.formal_charge,
            valence,
            0,
            exact_valence,
        ) {
            violations.push(format!("atom #{}: {msg}", i + 1));
        }
    }
    if violations.is_empty() {
        GateOutcome::skipped(
            GateId::G02,
            "No overt raw-graph valence violation detected; see G01 sanitization error",
        )
    } else {
        GateOutcome::fail(
            GateId::G02,
            format!("Valence violation(s): {}", violations.join("; ")),
            "Remove excess covalent bonds or hydrogen atoms so every atom respects standard valence limits (e.g. C<=4, N<=3/4+, O<=2/3+, Cl/Br/I in {1,3,5,7}).",
        )
    }
}

fn eval_g03_formal_charge(mol: &AnalyzedMolecule, ctx: &GateEvalContext) -> GateOutcome {
    let mut issues = Vec::new();

    if mol.net_charge != ctx.expected_net_charge {
        issues.push(format!(
            "net formal charge is {:+} (expected {:+})",
            mol.net_charge, ctx.expected_net_charge
        ));
    }

    for a in &mol.atoms {
        let max_abs_q = match a.atomic_num {
            1 | 5 | 6 | 7 | 8 | 9 | 17 | 35 | 53 => 1,
            14..=16 => 2,
            _ => 4,
        };
        if a.formal_charge.abs() > max_abs_q {
            issues.push(format!(
                "unrealistic formal charge {:+} on {} atom #{} (max |q| = {max_abs_q})",
                a.formal_charge,
                a.symbol,
                a.idx + 1
            ));
        }
    }

    for b in &mol.bonds {
        let qu = mol.atoms[b.u].formal_charge;
        let qv = mol.atoms[b.v].formal_charge;
        if (qu > 0 && qv > 0) || (qu < 0 && qv < 0) {
            issues.push(format!(
                "adjacent like-charged atoms #{}{} ({:+}) and #{}{} ({:+})",
                b.u + 1,
                mol.atoms[b.u].symbol,
                qu,
                b.v + 1,
                mol.atoms[b.v].symbol,
                qv
            ));
        }
    }

    if issues.is_empty() {
        GateOutcome::pass(
            GateId::G03,
            format!(
                "Formal charges are chemically realistic and net charge matches {:+}",
                ctx.expected_net_charge
            ),
        )
    } else {
        GateOutcome::fail(
            GateId::G03,
            format!("Formal-charge issue(s): {}", issues.join("; ")),
            format!(
                "Normalize formal charges and protonation state so net charge is {:+} with no extreme or adjacent like charges.",
                ctx.expected_net_charge
            ),
        )
    }
}

fn eval_g03_raw(raw: &RawSmilesGraph, ctx: &GateEvalContext) -> GateOutcome {
    let mut issues = Vec::new();
    let net: i64 = raw.atoms.iter().map(|a| i64::from(a.formal_charge)).sum();
    if net != i64::from(ctx.expected_net_charge) {
        issues.push(format!(
            "raw SMILES net formal charge is {:+} (expected {:+})",
            net, ctx.expected_net_charge
        ));
    }
    for (i, a) in raw.atoms.iter().enumerate() {
        let max_abs_q = match a.atomic_num {
            1 | 5 | 6 | 7 | 8 | 9 | 17 | 35 | 53 => 1,
            14..=16 => 2,
            _ => 4,
        };
        if a.formal_charge.abs() > max_abs_q {
            issues.push(format!(
                "unrealistic formal charge {:+} on {} atom #{} (max |q| = {max_abs_q})",
                a.formal_charge,
                a.symbol,
                i + 1
            ));
        }
    }
    for b in &raw.bonds {
        let qu = raw.atoms[b.u].formal_charge;
        let qv = raw.atoms[b.v].formal_charge;
        if (qu > 0 && qv > 0) || (qu < 0 && qv < 0) {
            issues.push(format!(
                "adjacent like-charged atoms #{}{} ({:+}) and #{}{} ({:+})",
                b.u + 1,
                raw.atoms[b.u].symbol,
                qu,
                b.v + 1,
                raw.atoms[b.v].symbol,
                qv
            ));
        }
    }
    if !issues.is_empty() {
        return GateOutcome::fail(
            GateId::G03,
            format!("Formal-charge issue(s): {}", issues.join("; ")),
            format!(
                "Normalize formal charges so net charge equals {:+} with no extreme or adjacent like charges.",
                ctx.expected_net_charge
            ),
        );
    }
    GateOutcome::skipped(GateId::G03, "Skipped because G01 sanitization failed")
}

fn eval_g04_radicals(mol: &AnalyzedMolecule, ctx: &GateEvalContext) -> GateOutcome {
    let radical_atoms: Vec<String> = mol
        .atoms
        .iter()
        .filter(|a| a.num_radical_electrons > 0)
        .map(|a| {
            format!(
                "{}#{} ({} e-)",
                a.symbol,
                a.idx + 1,
                a.num_radical_electrons
            )
        })
        .collect();

    if radical_atoms.is_empty() {
        GateOutcome::pass(GateId::G04, "Closed-shell molecule with 0 unpaired radical electrons")
    } else if ctx.allow_radicals {
        GateOutcome::pass(
            GateId::G04,
            format!(
                "Radical species permitted by context ({})",
                radical_atoms.join(", ")
            ),
        )
    } else {
        GateOutcome::fail(
            GateId::G04,
            format!(
                "Unpaired radical electron(s) detected on {}",
                radical_atoms.join(", ")
            ),
            "Complete atom valences with hydrogens or bonds so the candidate is a closed-shell molecule with zero radical electrons.",
        )
    }
}

fn eval_g05_cumulated_small_rings(mol: &AnalyzedMolecule) -> GateOutcome {
    let mut violations = Vec::new();

    // 1. Endocyclic triple bond inside any ring of size <= 7.
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.kind != BondKind::Triple {
            continue;
        }
        if let Some(alt_edges) =
            mol.shortest_path_len(b.u, b.v, Some(bi), None, MAX_STRAINED_RING_SIZE - 1)
        {
            let ring_size = alt_edges + 1;
            if (3..=MAX_STRAINED_RING_SIZE).contains(&ring_size) {
                violations.push(format!(
                    "endocyclic triple bond between #{} and #{} in {ring_size}-membered ring",
                    b.u + 1,
                    b.v + 1
                ));
            }
        }
    }

    // 2. Endocyclic cumulated double bonds (=X=) on linear sp centers (C, N, B with degree 2 and 0 H)
    //    inside any ring of size <= 7 (excluding tetrahedral/non-linear S(VI)/P(V) centers).
    for a in &mol.atoms {
        if !matches!(a.atomic_num, 5..=7)
            || a.num_hs != 0
            || mol.adj[a.idx].len() != 2
        {
            continue;
        }
        let dbl_nbrs: Vec<usize> = mol.adj[a.idx]
            .iter()
            .filter_map(|&(nb, bi)| {
                let bond = &mol.bonds[bi];
                (!bond.aromatic && bond.kind == BondKind::Double).then_some(nb)
            })
            .collect();
        if dbl_nbrs.len() < 2 {
            continue;
        }
        for i in 0..dbl_nbrs.len() {
            for j in (i + 1)..dbl_nbrs.len() {
                let u = dbl_nbrs[i];
                let v = dbl_nbrs[j];
                if u == v {
                    continue;
                }
                if let Some(alt_edges) =
                    mol.shortest_path_len(u, v, None, Some(a.idx), MAX_STRAINED_RING_SIZE - 2)
                {
                    let ring_size = alt_edges + 2;
                    if (3..=MAX_STRAINED_RING_SIZE).contains(&ring_size) {
                        violations.push(format!(
                            "endocyclic cumulated allene/cumulene at {}#{} in {ring_size}-membered ring",
                            a.symbol,
                            a.idx + 1
                        ));
                    }
                }
            }
        }
    }

    if violations.is_empty() {
        GateOutcome::pass(
            GateId::G05,
            "No strained cyclic allenes or cycloalkynes inside rings of size <= 7",
        )
    } else {
        GateOutcome::fail(
            GateId::G05,
            format!("Impossible small-ring linear unsaturation: {}", violations.join("; ")),
            "Relocate cumulated double bonds or triple bonds out of <= 7-membered rings (or expand ring size to >= 8).",
        )
    }
}

fn eval_g05_raw(raw: &RawSmilesGraph) -> GateOutcome {
    for (bi, b) in raw.bonds.iter().enumerate() {
        if b.order == RawBondOrder::Triple
            && let Some(path) =
                raw.shortest_path_avoiding_bond(b.u, b.v, bi, MAX_STRAINED_RING_SIZE - 1)
        {
            let ring_size = path.len();
            if (3..=MAX_STRAINED_RING_SIZE).contains(&ring_size) {
                return GateOutcome::fail(
                    GateId::G05,
                    format!(
                        "Endocyclic triple bond inside {ring_size}-membered ring (atoms #{} and #{})",
                        b.u + 1,
                        b.v + 1
                    ),
                    "Remove the triple bond from the <= 7-membered ring.",
                );
            }
        }
    }
    for (idx, a) in raw.atoms.iter().enumerate() {
        if !matches!(a.atomic_num, 5..=7)
            || raw.neighbors(idx).len() != 2
            || a.bracket_h.unwrap_or(0) != 0
        {
            continue;
        }
        let dbl_nbrs: Vec<usize> = raw
            .neighbors(idx)
            .iter()
            .filter_map(|&(nb, bi)| (raw.bonds[bi].order == RawBondOrder::Double).then_some(nb))
            .collect();
        if dbl_nbrs.len() == 2
            && dbl_nbrs[0] != dbl_nbrs[1]
            && let Some(alt_edges) = raw.shortest_path_avoiding_atom(
                dbl_nbrs[0],
                dbl_nbrs[1],
                idx,
                MAX_STRAINED_RING_SIZE - 2,
            )
        {
            let ring_size = alt_edges + 2;
            if (3..=MAX_STRAINED_RING_SIZE).contains(&ring_size) {
                return GateOutcome::fail(
                    GateId::G05,
                    format!(
                        "Endocyclic cumulated allene/cumulene at {}#{} inside {ring_size}-membered ring",
                        a.symbol,
                        idx + 1
                    ),
                    "Remove the cumulated double bonds from the <= 7-membered ring.",
                );
            }
        }
    }
    GateOutcome::skipped(GateId::G05, "Skipped because G01 sanitization failed")
}

// ============================================================================
// Family 2: Formula, Mass & Unsaturation (G06 - G10)
// ============================================================================

#[derive(Debug, Clone)]
struct ParsedTargetFormula {
    hill_formula: String,
    /// Exact nuclide counts (`"C"`, `"[13C]"`, `"H"`, `"[2H]"`, `"O"`, ...).
    isotope_counts: BTreeMap<String, u32>,
    /// Collapsed base-element counts (`"C"`, `"H"`, `"N"`, `"O"`, ...) for DBE & nominal mass.
    element_counts: BTreeMap<String, u32>,
    has_explicit_isotopes: bool,
}

fn normalize_formula_unicode(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        match ch {
            '₀' => out.push('0'),
            '₁' => out.push('1'),
            '₂' => out.push('2'),
            '₃' => out.push('3'),
            '₄' => out.push('4'),
            '₅' => out.push('5'),
            '₆' => out.push('6'),
            '₇' => out.push('7'),
            '₈' => out.push('8'),
            '₉' => out.push('9'),
            '⁺' => out.push('+'),
            '⁻' => out.push('-'),
            '·' | '•' | '∙' => out.push('.'),
            _ => out.push(ch),
        }
    }
    out
}

fn is_valid_charge_token(tok: &str) -> bool {
    if tok.is_empty() {
        return false;
    }
    if let Some(mag) = tok.strip_suffix('+').or_else(|| tok.strip_suffix('-')) {
        return mag.is_empty()
            || mag.bytes().all(|b| b.is_ascii_digit())
            || (tok.ends_with('+') && mag.bytes().all(|b| b == b'+'))
            || (tok.ends_with('-') && mag.bytes().all(|b| b == b'-'));
    }
    if let Some(mag) = tok.strip_prefix('+').or_else(|| tok.strip_prefix('-')) {
        return !mag.is_empty() && mag.bytes().all(|b| b.is_ascii_digit());
    }
    false
}

/// Strips trailing ionic charge syntax (`C2H3O2-`, `NH4+`, `SO4^2-`, `SO4 2-`, `Ca++`,
/// `[BF4]-`, `[SO4]2-`, `[Fe(CN)6]4-`, `SO4-2`, `Fe+3`, and context-matched `O4S2-`, `CO32-`,
/// `C2O42-`, `Ca2+` when `|expected_net_charge| >= 2`) WITHOUT greedily stripping monovalent
/// element subscript digits (`C2H3O2-` keeps `O2`, `NH4+` keeps `H4`).
fn strip_trailing_charge(s: &str, expected_net_charge: Option<i32>) -> &str {
    let trimmed = s.trim();
    // 1. Explicit caret charge: `SO4^2-`, `Fe^3+`, `NH4^+`, `SO4^-2`, `Fe^+3`
    if let Some((base, suffix)) = trimmed.rsplit_once('^')
        && !base.is_empty()
        && is_valid_charge_token(suffix)
    {
        return base.trim();
    }
    // 2. Whitespace-delimited trailing charge: `SO4 2-`, `NH4 +`, `SO4 -2`, `Fe +3`
    if let Some((base, suffix)) = trimmed.rsplit_once(char::is_whitespace)
        && !base.is_empty()
        && is_valid_charge_token(suffix)
    {
        return base.trim();
    }
    // 3. Unambiguous enclosed ionic bracket charge: `[SO4]2-`, `[Fe(CN)6]4-`, `[BF4]-`, `[SO4]-2`.
    //    Guard against isotope tags (`[13C]2+`) by requiring `[` not followed by a digit.
    if trimmed.starts_with('[')
        && trimmed.len() > 2
        && !trimmed.as_bytes()[1].is_ascii_digit()
        && let Some((head, suffix)) = trimmed.rsplit_once(']')
        && !head.is_empty()
        && !suffix.is_empty()
        && is_valid_charge_token(suffix)
    {
        return &trimmed[..=head.len()];
    }
    // 4. Unambiguous sign-first charge suffix: `SO4-2`, `Fe+3`, `CO3-2`.
    if let Some(sign_pos) = trimmed.rfind(['+', '-'])
        && sign_pos > 0
        && sign_pos + 1 < trimmed.len()
        && trimmed[sign_pos + 1..].bytes().all(|b| b.is_ascii_digit())
    {
        return trimmed[..sign_pos].trim();
    }
    // 5. Context-guided multivalent trailing charge `"{|q|}+"` / `"{|q|}-"` when `|q| >= 2`
    //    (e.g. `O4S2-`, `CO32-`, `C2O42-`, `Ca2+`) without touching monovalent subscripts.
    if let Some(q) = expected_net_charge {
        let mag = q.unsigned_abs();
        if mag >= 2 {
            let sign_char = if q > 0 { '+' } else { '-' };
            let suffix = format!("{mag}{sign_char}");
            if let Some(base) = trimmed.strip_suffix(&suffix) {
                let base_trimmed = base.trim();
                if !base_trimmed.is_empty() {
                    return base_trimmed;
                }
            }
        }
    }
    // 6. Trailing repeated `+` or `-` signs ONLY (never strip preceding element subscripts!).
    if trimmed.ends_with('+') {
        trimmed.trim_end_matches('+').trim()
    } else if trimmed.ends_with('-') {
        trimmed.trim_end_matches('-').trim()
    } else {
        trimmed
    }
}

fn parse_formula_group_recursive(
    bytes: &[u8],
    pos: &mut usize,
    depth: usize,
    iso_counts: &mut BTreeMap<String, u32>,
    elem_counts: &mut BTreeMap<String, u32>,
    has_isotopes: &mut bool,
) -> Option<()> {
    if depth > 8 {
        return None;
    }
    let len = bytes.len();
    let mut parsed_any = false;

    while *pos < len {
        let b = bytes[*pos];
        if b == b')' {
            if depth == 0 {
                return None;
            }
            break;
        }
        if b == b'(' {
            *pos += 1;
            let mut sub_iso = BTreeMap::new();
            let mut sub_elem = BTreeMap::new();
            parse_formula_group_recursive(
                bytes,
                pos,
                depth + 1,
                &mut sub_iso,
                &mut sub_elem,
                has_isotopes,
            )?;
            if *pos >= len || bytes[*pos] != b')' {
                return None;
            }
            *pos += 1;
            let mult = parse_formula_count(bytes, pos)?;
            for (k, v) in sub_iso {
                let add = v.checked_mul(mult)?;
                let entry = iso_counts.entry(k).or_insert(0);
                *entry = entry.checked_add(add)?;
            }
            for (k, v) in sub_elem {
                let add = v.checked_mul(mult)?;
                let entry = elem_counts.entry(k).or_insert(0);
                *entry = entry.checked_add(add)?;
            }
            parsed_any = true;
            continue;
        }
        if b == b'[' {
            // Isotope token `[<mass><Sym>]<count>`, e.g. `[13C]`, `[15N]`, `[2H]2`
            *pos += 1;
            let mass_start = *pos;
            while *pos < len && bytes[*pos].is_ascii_digit() {
                *pos += 1;
            }
            if *pos == mass_start {
                return None;
            }
            let mass: u16 = std::str::from_utf8(&bytes[mass_start..*pos])
                .ok()?
                .parse()
                .ok()?;
            if *pos >= len || !bytes[*pos].is_ascii_uppercase() {
                return None;
            }
            let sym_start = *pos;
            *pos += 1;
            if *pos < len && bytes[*pos].is_ascii_lowercase() {
                *pos += 1;
            }
            let sym = std::str::from_utf8(&bytes[sym_start..*pos]).ok()?;
            let z = symbol_to_z(sym)?;
            if mass == 0 || mass < u16::from(z) || *pos >= len || bytes[*pos] != b']' {
                return None;
            }
            *pos += 1;
            let count = parse_formula_count(bytes, pos)?;
            let base_sym = element_symbol(z)?.to_owned();
            let iso_key = format!("[{mass}{base_sym}]");
            *has_isotopes = true;
            let ie = iso_counts.entry(iso_key).or_insert(0);
            *ie = ie.checked_add(count)?;
            let ee = elem_counts.entry(base_sym).or_insert(0);
            *ee = ee.checked_add(count)?;
            parsed_any = true;
            continue;
        }
        if b.is_ascii_uppercase() {
            let sym_start = *pos;
            *pos += 1;
            if *pos < len && bytes[*pos].is_ascii_lowercase() {
                let two = std::str::from_utf8(&bytes[sym_start..*pos + 1]).ok()?;
                if symbol_to_z(two).is_some() {
                    *pos += 1;
                }
            }
            let sym = std::str::from_utf8(&bytes[sym_start..*pos]).ok()?;
            let z = symbol_to_z(sym)?;
            let count = parse_formula_count(bytes, pos)?;
            let (iso_key, base_sym) = match sym {
                "D" => {
                    *has_isotopes = true;
                    ("[2H]".to_owned(), "H".to_owned())
                }
                "T" => {
                    *has_isotopes = true;
                    ("[3H]".to_owned(), "H".to_owned())
                }
                _ => {
                    let norm = element_symbol(z)?.to_owned();
                    (norm.clone(), norm)
                }
            };
            let ie = iso_counts.entry(iso_key).or_insert(0);
            *ie = ie.checked_add(count)?;
            let ee = elem_counts.entry(base_sym).or_insert(0);
            *ee = ee.checked_add(count)?;
            parsed_any = true;
            continue;
        }
        return None;
    }

    parsed_any.then_some(())
}

fn parse_formula_count(bytes: &[u8], pos: &mut usize) -> Option<u32> {
    let start = *pos;
    while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
        *pos += 1;
    }
    if *pos == start {
        return Some(1);
    }
    let n: u32 = std::str::from_utf8(&bytes[start..*pos]).ok()?.parse().ok()?;
    (n > 0).then_some(n)
}

fn parse_target_formula_composition(
    raw: &str,
    expected_net_charge: i32,
) -> Option<ParsedTargetFormula> {
    let norm = normalize_formula_unicode(raw);
    let trimmed = norm.trim();
    if trimmed.is_empty() {
        return None;
    }

    let mut iso_counts: BTreeMap<String, u32> = BTreeMap::new();
    let mut elem_counts: BTreeMap<String, u32> = BTreeMap::new();
    let mut has_isotopes = false;
    let frag_charge_hint = (!trimmed.contains('.')).then_some(expected_net_charge);

    for raw_frag in trimmed.split('.') {
        let mut frag = strip_trailing_charge(raw_frag, frag_charge_hint);
        // Unwrap enclosing `[...]` ionic bracket (e.g. `[BF4]-` -> `BF4`) only when it is not an
        // isotope token like `[13C]` or `[13C]2H6O`.
        if frag.starts_with('[')
            && frag.ends_with(']')
            && frag.len() > 2
            && !frag.as_bytes()[1].is_ascii_digit()
        {
            let inner = &frag[1..frag.len() - 1];
            if !inner.contains('[') && !inner.contains(']') {
                frag = inner;
            }
        }
        let frag = frag.trim();
        if frag.is_empty() {
            return None;
        }
        let bytes = frag.as_bytes();
        let mut pos = 0usize;
        // Optional leading stoichiometric multiplier on a hydrate/salt fragment (e.g. `2H2O`).
        let coef = if bytes[0].is_ascii_digit() {
            parse_formula_count(bytes, &mut pos)?
        } else {
            1
        };
        let mut frag_iso = BTreeMap::new();
        let mut frag_elem = BTreeMap::new();
        parse_formula_group_recursive(
            bytes,
            &mut pos,
            0,
            &mut frag_iso,
            &mut frag_elem,
            &mut has_isotopes,
        )?;
        if pos != bytes.len() {
            return None;
        }
        for (k, v) in frag_iso {
            let add = v.checked_mul(coef)?;
            let entry = iso_counts.entry(k).or_insert(0);
            *entry = entry.checked_add(add)?;
        }
        for (k, v) in frag_elem {
            let add = v.checked_mul(coef)?;
            let entry = elem_counts.entry(k).or_insert(0);
            *entry = entry.checked_add(add)?;
        }
    }

    if iso_counts.is_empty() {
        return None;
    }
    Some(ParsedTargetFormula {
        hill_formula: hill_from_counts(&iso_counts),
        isotope_counts: iso_counts,
        element_counts: elem_counts,
        has_explicit_isotopes: has_isotopes,
    })
}

fn candidate_isotope_counts(mol: &AnalyzedMolecule) -> BTreeMap<String, u32> {
    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    for (nuc, n) in mol.composition.iter() {
        if n == 0 {
            continue;
        }
        let base = element_symbol(nuc.z).unwrap_or("*");
        let key = if nuc.isotope != 0 {
            format!("[{}{base}]", nuc.isotope)
        } else {
            base.to_owned()
        };
        *counts.entry(key).or_insert(0) += n;
    }
    counts
}

fn candidate_element_counts(mol: &AnalyzedMolecule) -> BTreeMap<String, u32> {
    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    for (nuc, n) in mol.composition.iter() {
        if n == 0 {
            continue;
        }
        let sym = element_symbol(nuc.z).unwrap_or("*");
        *counts.entry(sym.to_owned()).or_insert(0) += n;
    }
    counts
}

fn hill_from_counts(counts: &BTreeMap<String, u32>) -> String {
    let has_c = counts.keys().any(|k| k == "C" || k.ends_with("C]"));
    let mut keys: Vec<&String> = counts.keys().collect();
    keys.sort_by(|a, b| {
        let rank = |s: &str| -> u8 {
            if !has_c || s == "C" {
                0
            } else if s.ends_with("C]") {
                1
            } else if s == "H" {
                2
            } else if s.ends_with("H]") {
                3
            } else {
                4
            }
        };
        (rank(a), a.as_str()).cmp(&(rank(b), b.as_str()))
    });
    let mut out = String::new();
    for k in keys {
        let n = counts[k];
        if n == 0 {
            continue;
        }
        out.push_str(k);
        if n > 1 {
            let _ = write!(out, "{n}");
        }
    }
    out
}

fn formula_diff_description(
    cand: &BTreeMap<String, u32>,
    target: &BTreeMap<String, u32>,
) -> String {
    let mut all_syms: BTreeSet<&str> = BTreeSet::new();
    for k in cand.keys() {
        all_syms.insert(k.as_str());
    }
    for k in target.keys() {
        all_syms.insert(k.as_str());
    }
    let mut diffs = Vec::new();
    for sym in all_syms {
        let c = i64::from(cand.get(sym).copied().unwrap_or(0));
        let t = i64::from(target.get(sym).copied().unwrap_or(0));
        if c != t {
            let delta = c - t;
            diffs.push(format!("{delta:+} {sym}"));
        }
    }
    diffs.join(", ")
}

fn eval_g06_formula_match(
    mol: &AnalyzedMolecule,
    ctx: &GateEvalContext,
    target: Option<&ParsedTargetFormula>,
) -> GateOutcome {
    let Some(raw_target) = ctx
        .target_formula
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    else {
        return GateOutcome::skipped(GateId::G06, "No target molecular formula supplied");
    };

    let Some(target) = target else {
        return GateOutcome::fail(
            GateId::G06,
            format!("Target molecular formula '{raw_target}' could not be parsed"),
            "Provide a valid molecular formula such as C9H8O4, C2H3O2-, or C8[13C]H8O4.",
        );
    };

    let cand_iso = candidate_isotope_counts(mol);
    let cand_hill = hill_from_counts(&cand_iso);
    if cand_iso == target.isotope_counts {
        GateOutcome::pass(
            GateId::G06,
            format!("Formula {cand_hill} matches target {}", target.hill_formula),
        )
    } else {
        let diff = formula_diff_description(&cand_iso, &target.isotope_counts);
        GateOutcome::fail(
            GateId::G06,
            format!(
                "Candidate formula {cand_hill} does not match target {} (delta: {diff})",
                target.hill_formula
            ),
            format!(
                "Adjust elemental/isotopic composition to match exact target formula {} (current discrepancy: {diff}).",
                target.hill_formula
            ),
        )
    }
}

fn eval_g07_hrms_mass(mol: &AnalyzedMolecule, ctx: &GateEvalContext) -> GateOutcome {
    let tol = if ctx.hrms_ppm_tol.is_finite() && ctx.hrms_ppm_tol > 0.0 {
        ctx.hrms_ppm_tol
    } else {
        DEFAULT_HRMS_PPM_TOL
    };

    let Some(neutral_mass) = mol.neutral_mass_da else {
        return GateOutcome::fail(
            GateId::G07,
            "Could not compute monoisotopic mass for candidate (unsupported element or isotope)",
            "Ensure all atoms use standard elements with known monoisotopic masses.",
        );
    };
    let ionic_mass = mol
        .composition
        .monoisotopic_mass()
        .unwrap_or(neutral_mass);

    let mut checks: Vec<(&'static str, f64, f64)> = Vec::new();
    if let Some(target_da) = ctx.target_exact_mass_da.filter(|m| m.is_finite() && *m > 0.0) {
        let (label, calc_mass) = if mol.net_charge != 0 {
            ("ionic exact mass", ionic_mass)
        } else {
            ("neutral exact mass", neutral_mass)
        };
        checks.push((label, target_da, calc_mass));
    }
    if let Some(obs_mh) = ctx.observed_hrms_mh.filter(|m| m.is_finite() && *m > 0.0) {
        let calc_mh = if mol.net_charge == 1 {
            ionic_mass
        } else if mol.net_charge == 0 {
            AdductMasses::for_neutral_mass(neutral_mass).m_plus_h
        } else if mol.net_charge < 0 {
            // Anion [A]^(-z) requires (1 + |z|) protons to reach [A + (1+|z|)H]+.
            ionic_mass + f64::from(1 - mol.net_charge) * PROTON_MASS_DA
        } else {
            ionic_mass / f64::from(mol.net_charge)
        };
        checks.push(("[M+H]+ m/z", obs_mh, calc_mh));
    }

    if checks.is_empty() {
        return GateOutcome::skipped(
            GateId::G07,
            "No target exact mass or observed HRMS [M+H]+ m/z supplied",
        );
    }

    let mut failures = Vec::new();
    let mut rem_parts = Vec::new();
    let mut passes = Vec::new();

    for (label, obs_mass, calc_mass) in checks {
        let raw_ppm = ((obs_mass - calc_mass) / calc_mass.max(1e-9)) * 1.0e6;
        let signed_ppm = if raw_ppm.is_finite() {
            raw_ppm.clamp(-MAX_REPORTED_PPM, MAX_REPORTED_PPM)
        } else if obs_mass >= calc_mass {
            MAX_REPORTED_PPM
        } else {
            -MAX_REPORTED_PPM
        };
        let abs_ppm = signed_ppm.abs();
        let delta_da = calc_mass - obs_mass;
        if abs_ppm <= tol {
            passes.push(format!(
                "calculated {label} {calc_mass:.4} Da matches observed {obs_mass:.4} Da ({signed_ppm:+.2} ppm, within +/-{tol:.1} ppm)"
            ));
        } else {
            failures.push(format!(
                "calculated {label} {calc_mass:.4} Da differs from observed {obs_mass:.4} Da by {delta_da:+.4} Da ({signed_ppm:+.2} ppm; limit +/-{tol:.1} ppm)"
            ));
            rem_parts.push(format!(
                "modify structure composition by {:+.4} Da so {label} agrees with {obs_mass:.4} Da within +/-{tol:.1} ppm",
                -delta_da
            ));
        }
    }

    if failures.is_empty() {
        GateOutcome::pass(GateId::G07, passes.join("; "))
    } else {
        GateOutcome::fail(
            GateId::G07,
            failures.join("; "),
            format!("{}.", rem_parts.join("; ")),
        )
    }
}

/// Computes `2 * DBE` (`2*C + 2 + (N + P + B) - H - X`) from base-element counts.
fn dbe_x2_from_counts(counts: &BTreeMap<String, u32>) -> i64 {
    let get = |sym: &str| -> i64 { i64::from(counts.get(sym).copied().unwrap_or(0)) };
    let tetravalent = get("C") + get("Si");
    let trivalent = get("N") + get("P") + get("B");
    let monovalent =
        get("H") + get("D") + get("T") + get("F") + get("Cl") + get("Br") + get("I");
    2 * tetravalent + 2 + trivalent - monovalent
}

/// Computes structural valence surplus `sum_a (valence_a - standard_min_valence_a)` for hypervalent
/// S(IV/VI), P(V), Cl/Br/I(III/V/VII), noble gases, and formal-charge valence surpluses on
/// B/N/O/Si/F (e.g. Lewis adducts `BF3.OEt2`, `BH3.NH3`, `BH3.NMe3`, `SF5`/`SF6`/`PF5`) so they
/// are not rejected for negative naive formula DBE.
fn hypervalent_dbe_x2_adjustment(mol: &AnalyzedMolecule) -> i64 {
    let mut adj = 0i64;
    for a in &mol.atoms {
        let v = i64::from(mol.bond_order_sum(a.idx) + a.num_hs);
        let bonus = match a.atomic_num {
            5 if v > 3 => v - 3,
            7 if v > 3 => v - 3,
            8 if v > 2 => v - 2,
            9 if v > 1 => v - 1,
            14 if v > 4 => v - 4,
            15 if v > 3 => v - 3,
            16 if v > 2 => v - 2,
            17 | 35 | 53 if v > 1 => v - 1,
            54 if v > 0 => v,
            _ => 0,
        };
        adj += bonus;
    }
    adj
}

fn format_dbe(dbe_x2: i64) -> String {
    if dbe_x2 % 2 == 0 {
        format!("{:.1}", (dbe_x2 / 2) as f64)
    } else {
        format!("{:.1}", (dbe_x2 as f64) / 2.0)
    }
}

fn eval_g08_dbe_parity(
    mol: &AnalyzedMolecule,
    ctx: &GateEvalContext,
    target: Option<&ParsedTargetFormula>,
) -> GateOutcome {
    let cand_counts = candidate_element_counts(mol);
    let cand_dbe_x2 = dbe_x2_from_counts(&cand_counts);

    let Some(target) = target else {
        let has_non_organic_element = mol
            .atoms
            .iter()
            .any(|a| !is_nitrogen_rule_organic_z(a.atomic_num) && a.atomic_num != 54);
        if has_non_organic_element {
            return GateOutcome::skipped(
                GateId::G08,
                "No target formula supplied; organic formula DBE bound skipped for metal/metalloid species",
            );
        }
        let structural_dbe_x2 = cand_dbe_x2 + hypervalent_dbe_x2_adjustment(mol);
        if structural_dbe_x2 < 0 && mol.num_fragments == 1 && mol.net_charge == 0 {
            return GateOutcome::fail(
                GateId::G08,
                format!(
                    "Candidate formula {} has impossible negative DBE ({})",
                    mol.hill_formula,
                    format_dbe(structural_dbe_x2)
                ),
                "Remove excess monovalent atoms or hydrogens so DBE is non-negative.",
            );
        }
        return GateOutcome::skipped(
            GateId::G08,
            format!(
                "No target formula supplied for DBE parity comparison (candidate DBE = {})",
                format_dbe(structural_dbe_x2)
            ),
        );
    };

    let target_dbe_x2 = dbe_x2_from_counts(&target.element_counts);
    if cand_dbe_x2 == target_dbe_x2 {
        GateOutcome::pass(
            GateId::G08,
            format!(
                "Candidate DBE = {} matches target {} (DBE = {})",
                format_dbe(cand_dbe_x2),
                target.hill_formula,
                format_dbe(target_dbe_x2)
            ),
        )
    } else {
        let diff_x2 = target_dbe_x2 - cand_dbe_x2;
        let action = if diff_x2 > 0 {
            format!(
                "add {} ring(s) or pi bond(s) (remove {} H)",
                format_dbe(diff_x2),
                diff_x2
            )
        } else {
            format!(
                "remove {} ring(s) or pi bond(s) (add {} H)",
                format_dbe(-diff_x2),
                -diff_x2
            )
        };
        let _ = ctx;
        GateOutcome::fail(
            GateId::G08,
            format!(
                "Candidate DBE = {} does not match target {} DBE = {}",
                format_dbe(cand_dbe_x2),
                target.hill_formula,
                format_dbe(target_dbe_x2)
            ),
            format!(
                "Adjust unsaturation: {action} so DBE equals {}.",
                format_dbe(target_dbe_x2)
            ),
        )
    }
}

fn is_nitrogen_rule_organic_z(z: u8) -> bool {
    matches!(z, 1 | 5 | 6 | 7 | 8 | 9 | 14 | 15 | 16 | 17 | 35 | 53)
}

fn exact_nominal_mass_from_target(target: &ParsedTargetFormula) -> Option<u64> {
    if target.has_explicit_isotopes {
        return None;
    }
    let mut nom = 0u64;
    for (sym, &count) in &target.element_counts {
        let z = symbol_to_z(sym)?;
        if !is_nitrogen_rule_organic_z(z) {
            return None;
        }
        let iso = u64::from(most_abundant_isotope(z)?);
        nom = nom.checked_add(iso.checked_mul(u64::from(count))?)?;
    }
    Some(nom)
}

fn eval_g09_nitrogen_rule(
    mol: &AnalyzedMolecule,
    ctx: &GateEvalContext,
    target: Option<&ParsedTargetFormula>,
) -> GateOutcome {
    // Nitrogen Rule applies to unlabeled closed-shell CHNOPSFClBrIBSi species.
    let has_heavy_isotope = mol.atoms.iter().any(|a| a.isotope != 0);
    let has_non_organic_metal = mol.atoms.iter().any(|a| !is_nitrogen_rule_organic_z(a.atomic_num));

    if has_heavy_isotope || has_non_organic_metal {
        return GateOutcome::skipped(
            GateId::G09,
            "Nitrogen Rule skipped for isotopically labeled or organometallic species",
        );
    }

    let n_count: u32 = mol.composition.count(7, 0);
    let mut cand_nominal_mass: u64 = 0;
    for (nuc, count) in mol.composition.iter() {
        let mass_num = if nuc.isotope != 0 {
            u64::from(nuc.isotope)
        } else {
            u64::from(most_abundant_isotope(nuc.z).unwrap_or(0))
        };
        cand_nominal_mass += mass_num * u64::from(count);
    }

    let n_odd = (n_count % 2) == 1;
    let cand_mass_odd = (cand_nominal_mass % 2) == 1;

    // 1. Charged species: enforce even-electron ion Nitrogen Rule parity
    //    `(n_count + |net_charge|) % 2 == cand_nominal_mass % 2`.
    if mol.net_charge != 0 || ctx.expected_net_charge != 0 {
        if mol.net_charge != 0 {
            let ion_parity_odd = ((n_count + mol.net_charge.unsigned_abs()) % 2) == 1;
            if !ctx.allow_radicals && ion_parity_odd != cand_mass_odd {
                return GateOutcome::fail(
                    GateId::G09,
                    format!(
                        "Even-electron ion Nitrogen Rule violation: candidate has {n_count} N with net charge {:+} (expected {} ionic nominal mass), but nominal mass is {cand_nominal_mass} Da ({})",
                        mol.net_charge,
                        if ion_parity_odd { "odd" } else { "even" },
                        if cand_mass_odd { "odd" } else { "even" }
                    ),
                    "Repair valence, radical electrons, or formal charge so ionic nominal mass parity obeys the even-electron Nitrogen Rule.",
                );
            }
            if let Some(target_nom) = target.and_then(exact_nominal_mass_from_target)
                && mol.net_charge == ctx.expected_net_charge
            {
                let target_odd = (target_nom % 2) == 1;
                if target_odd != ion_parity_odd {
                    return GateOutcome::fail(
                        GateId::G09,
                        format!(
                            "Even-electron ion Nitrogen Rule mismatch: target ionic nominal mass {target_nom} Da ({}) conflicts with {n_count} N at net charge {:+}",
                            if target_odd { "odd" } else { "even" },
                            mol.net_charge
                        ),
                        format!(
                            "Adjust nitrogen count so (N + |q|) parity matches target ionic nominal mass {target_nom} Da."
                        ),
                    );
                }
            }
            return GateOutcome::pass(
                GateId::G09,
                format!(
                    "Even-electron ion Nitrogen Rule satisfied: {n_count} N ({}) with net charge {:+} is consistent with ionic nominal mass {cand_nominal_mass} Da",
                    if n_odd { "odd" } else { "even" },
                    mol.net_charge
                ),
            );
        }
        // Candidate is neutral while expected charge is non-zero (G03 handles charge mismatch).
        if !ctx.allow_radicals && n_odd != cand_mass_odd {
            return GateOutcome::fail(
                GateId::G09,
                format!(
                    "Nitrogen Rule parity violation: neutral candidate has {n_count} N ({}) but nominal mass {cand_nominal_mass} Da ({})",
                    if n_odd { "odd" } else { "even" },
                    if cand_mass_odd { "odd" } else { "even" }
                ),
                "Fix open-shell radical or valence parity so neutral nominal mass parity matches nitrogen count parity.",
            );
        }
        return GateOutcome::pass(
            GateId::G09,
            format!(
                "Neutral candidate internal Nitrogen Rule satisfied ({n_count} N, nominal mass {cand_nominal_mass} Da); ionic target parity deferred to G03 charge check"
            ),
        );
    }

    // 2. Internal Nitrogen Rule parity check for neutral species.
    if !ctx.allow_radicals && n_odd != cand_mass_odd {
        return GateOutcome::fail(
            GateId::G09,
            format!(
                "Nitrogen Rule parity violation: candidate has {n_count} N ({}) but nominal mass {cand_nominal_mass} Da ({})",
                if n_odd { "odd" } else { "even" },
                if cand_mass_odd { "odd" } else { "even" }
            ),
            "Fix open-shell radical or valence parity so neutral nominal mass parity matches nitrogen count parity.",
        );
    }

    // 3. Cross-check against target neutral nominal mass:
    //    - Prefer exact integer nominal mass from `target_formula` (valid at ANY mass, including
    //      > 500 Da macrolides like Azithromycin/Rapamycin and polyhalogenated species like C6I6).
    //    - When only floating-point mass is supplied, enforce rounded parity ONLY in the
    //      unambiguous low-mass regime (`< 450 Da` and fractional defect `< 0.30 Da`) where mass
    //      defect cannot cross the 0.5 Da rounding boundary.
    let target_neutral_nom: Option<u64> = target
        .and_then(exact_nominal_mass_from_target)
        .or_else(|| {
            let target_da = ctx
                .target_exact_mass_da
                .filter(|m| m.is_finite() && *m > 0.0)
                .or_else(|| {
                    ctx.observed_hrms_mh
                        .filter(|m| m.is_finite() && *m > PROTON_MASS_DA)
                        .map(|mh| mh - PROTON_MASS_DA)
                })?;
            if target_da < 450.0 && (target_da - target_da.round()).abs() < 0.30 {
                Some(target_da.round() as u64)
            } else {
                None
            }
        });

    if let Some(target_nom) = target_neutral_nom {
        let target_odd = (target_nom % 2) == 1;
        if target_odd != n_odd {
            return GateOutcome::fail(
                GateId::G09,
                format!(
                    "Nitrogen Rule parity mismatch: target neutral nominal mass {target_nom} Da is {} (requires {} N count), but candidate has {n_count} N (nominal mass {cand_nominal_mass} Da)",
                    if target_odd { "odd" } else { "even" },
                    if target_odd { "an odd" } else { "an even" }
                ),
                format!(
                    "Propose a structure with {} number of nitrogen atoms to match target neutral nominal mass {target_nom} Da.",
                    if target_odd { "an odd" } else { "an even" }
                ),
            );
        }
        return GateOutcome::pass(
            GateId::G09,
            format!(
                "Nitrogen Rule satisfied: {n_count} N ({}) matches neutral nominal mass {cand_nominal_mass} Da and target {target_nom} Da",
                if n_odd { "odd" } else { "even" }
            ),
        );
    }

    GateOutcome::pass(
        GateId::G09,
        format!(
            "Nitrogen Rule satisfied: {n_count} N ({}) is consistent with neutral nominal mass {cand_nominal_mass} Da",
            if n_odd { "odd" } else { "even" }
        ),
    )
}

fn eval_g10_connected_component(mol: &AnalyzedMolecule, ctx: &GateEvalContext) -> GateOutcome {
    if mol.num_fragments <= 1 {
        GateOutcome::pass(GateId::G10, "Single connected molecular component")
    } else if ctx.allow_multi_component {
        GateOutcome::pass(
            GateId::G10,
            format!(
                "Multi-component structure ({} fragments) permitted by context",
                mol.num_fragments
            ),
        )
    } else {
        GateOutcome::fail(
            GateId::G10,
            format!(
                "Structure has {} disconnected components (salt, solvate, or detached fragment)",
                mol.num_fragments
            ),
            "Remove counterions/salts or connect disconnected fragments into a single neutral molecule.",
        )
    }
}

fn eval_g10_raw(raw: &RawSmilesGraph, ctx: &GateEvalContext) -> GateOutcome {
    let comps = raw.connected_components();
    if comps <= 1 || ctx.allow_multi_component {
        GateOutcome::skipped(GateId::G10, "Skipped because G01 sanitization failed")
    } else {
        GateOutcome::fail(
            GateId::G10,
            format!("Raw SMILES contains {comps} disconnected components"),
            "Provide a single connected neutral structure without '.' fragment separators.",
        )
    }
}

// ============================================================================
// Family 3: Ring Strain, Bredt & Topology (G11 - G15)
// ============================================================================

/// Extracts biconnected components (edge blocks) of the heavy-atom graph via Tarjan's algorithm.
fn biconnected_heavy_blocks(mol: &AnalyzedMolecule) -> Vec<(Vec<usize>, Vec<usize>)> {
    let n = mol.atoms.len();
    let mut disc = vec![0usize; n];
    let mut low = vec![0usize; n];
    let mut timer = 0usize;
    let mut edge_stack: Vec<usize> = Vec::new();
    let mut blocks: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        u: usize,
        parent_edge: Option<usize>,
        mol: &AnalyzedMolecule,
        disc: &mut [usize],
        low: &mut [usize],
        timer: &mut usize,
        edge_stack: &mut Vec<usize>,
        blocks: &mut Vec<(Vec<usize>, Vec<usize>)>,
    ) {
        *timer += 1;
        disc[u] = *timer;
        low[u] = *timer;

        for &(v, bi) in &mol.adj[u] {
            if mol.atoms[v].atomic_num == 1 || parent_edge == Some(bi) {
                continue;
            }
            if disc[v] == 0 {
                edge_stack.push(bi);
                dfs(v, Some(bi), mol, disc, low, timer, edge_stack, blocks);
                low[u] = low[u].min(low[v]);
                if low[v] >= disc[u] {
                    let mut block_edges = Vec::new();
                    let mut verts = BTreeSet::new();
                    while let Some(e) = edge_stack.pop() {
                        block_edges.push(e);
                        verts.insert(mol.bonds[e].u);
                        verts.insert(mol.bonds[e].v);
                        if e == bi {
                            break;
                        }
                    }
                    blocks.push((verts.into_iter().collect(), block_edges));
                }
            } else if disc[v] < disc[u] {
                edge_stack.push(bi);
                low[u] = low[u].min(disc[v]);
            }
        }
    }

    for u in 0..n {
        if mol.atoms[u].atomic_num != 1 && disc[u] == 0 {
            dfs(
                u,
                None,
                mol,
                &mut disc,
                &mut low,
                &mut timer,
                &mut edge_stack,
                &mut blocks,
            );
        }
    }

    blocks
}

/// Checks if bridgehead `bh` (with non-aromatic double bond `bh=other_end`) and second bridgehead
/// `bh2` inside a local radius-bounded subgraph `block_verts` / `block_edges` have 3 internally
/// vertex-disjoint paths of edge length >= 2 (none using a direct edge `bh-bh2`), with path 1
/// starting along `bh -> other_end`. Returns `([L1, L2, L3], [path1, path2, path3])` in global
/// atom indices minimizing total path sum.
fn min_bredt_three_paths(
    block_verts: &[usize],
    block_edges: &[(usize, usize)],
    bh: usize,
    other_end: usize,
    bh2: usize,
) -> Option<([usize; 3], [Vec<usize>; 3])> {
    let v_count = block_verts.len();
    let mut local_of: BTreeMap<usize, usize> = BTreeMap::new();
    for (idx, &v) in block_verts.iter().enumerate() {
        local_of.insert(v, idx);
    }
    let s = *local_of.get(&bh)?;
    let first_step = *local_of.get(&other_end)?;
    let t = *local_of.get(&bh2)?;
    if s == t || first_step == s || first_step == t {
        return None;
    }

    // Vertex-split min-cost flow network:
    // Each local vertex i has in-node `2*i` and out-node `2*i + 1`.
    // Internal vertices (not s, not t) have capacity-1 cost-0 edge `2*i -> 2*i + 1`.
    #[derive(Clone)]
    struct FlowEdge {
        to: usize,
        rev: usize,
        cap: i32,
        cost: i32,
        is_original: bool,
    }

    let num_nodes = 2 * v_count;
    let mut g: Vec<Vec<FlowEdge>> = vec![Vec::new(); num_nodes];

    let add_edge = |g: &mut Vec<Vec<FlowEdge>>, from: usize, to: usize, cap: i32, cost: i32| {
        let rev_from = g[to].len();
        let rev_to = g[from].len();
        g[from].push(FlowEdge {
            to,
            rev: rev_from,
            cap,
            cost,
            is_original: true,
        });
        g[to].push(FlowEdge {
            to: from,
            rev: rev_to,
            cap: 0,
            cost: -cost,
            is_original: false,
        });
    };

    for i in 0..v_count {
        if i != s && i != t && i != first_step {
            add_edge(&mut g, 2 * i, 2 * i + 1, 1, 0);
        }
    }

    for &(u_glob, v_glob) in block_edges {
        let (Some(&u), Some(&v)) = (local_of.get(&u_glob), local_of.get(&v_glob)) else {
            continue;
        };
        // Exclude any direct edge between s and t (fused ring edge, not a bridge of >= 1 internal atom).
        if (u == s && v == t) || (u == t && v == s) {
            continue;
        }
        // Exclude edge entering first_step from s (already forced as Path 1 step 1).
        if (u == s && v == first_step) || (u == first_step && v == s) {
            continue;
        }
        if u == s {
            add_edge(&mut g, 2 * s + 1, 2 * v, 1, 1);
        } else if v == s {
            add_edge(&mut g, 2 * s + 1, 2 * u, 1, 1);
        } else if u == t {
            add_edge(&mut g, 2 * v + 1, 2 * t, 1, 1);
        } else if v == t {
            add_edge(&mut g, 2 * u + 1, 2 * t, 1, 1);
        } else {
            add_edge(&mut g, 2 * u + 1, 2 * v, 1, 1);
            add_edge(&mut g, 2 * v + 1, 2 * u, 1, 1);
        }
    }

    // Helper: augment 1 unit of minimum-cost flow from `src_node` to `dst_node` via SPFA.
    let augment_one = |g: &mut Vec<Vec<FlowEdge>>, src_node: usize, dst_node: usize| -> Option<i32> {
        let mut dist = vec![i32::MAX / 4; num_nodes];
        let mut in_q = vec![false; num_nodes];
        let mut parent_node = vec![usize::MAX; num_nodes];
        let mut parent_edge = vec![usize::MAX; num_nodes];
        let mut q = VecDeque::new();
        dist[src_node] = 0;
        in_q[src_node] = true;
        q.push_back(src_node);

        while let Some(u) = q.pop_front() {
            in_q[u] = false;
            for (ei, e) in g[u].iter().enumerate() {
                if e.cap > 0 && dist[u] + e.cost < dist[e.to] {
                    dist[e.to] = dist[u] + e.cost;
                    parent_node[e.to] = u;
                    parent_edge[e.to] = ei;
                    if !in_q[e.to] {
                        in_q[e.to] = true;
                        q.push_back(e.to);
                    }
                }
            }
        }

        if dist[dst_node] >= i32::MAX / 8 {
            return None;
        }
        let mut cur = dst_node;
        while cur != src_node {
            let p = parent_node[cur];
            let ei = parent_edge[cur];
            let rev = g[p][ei].rev;
            g[p][ei].cap -= 1;
            g[cur][rev].cap += 1;
            cur = p;
        }
        Some(dist[dst_node])
    };

    // Push 1 forced unit from `first_step_out` -> `t_in` (representing path 1 after edge `s -> first_step`),
    // then push 2 units from `s_out` -> `t_in` (representing paths 2 and 3).
    let _c1 = augment_one(&mut g, 2 * first_step + 1, 2 * t)?;
    let _c2 = augment_one(&mut g, 2 * s + 1, 2 * t)?;
    let _c3 = augment_one(&mut g, 2 * s + 1, 2 * t)?;

    // Decompose the 3 flow paths to extract exact edge lengths and vertex sequences.
    let mut trace_path = |start_node: usize, mut path: Vec<usize>| -> Option<(usize, Vec<usize>)> {
        let mut cur = start_node;
        let mut edges = path.len().saturating_sub(1);
        let mut steps = 0usize;
        while cur != 2 * t {
            steps += 1;
            if steps > num_nodes * 2 {
                return None;
            }
            let next = g[cur].iter_mut().find(|e| e.is_original && e.cap == 0)?;
            next.cap = 1; // mark consumed for decomposition
            if next.cost > 0 {
                edges += 1;
                let glob_v = block_verts[next.to / 2];
                path.push(glob_v);
            }
            cur = next.to;
        }
        Some((edges, path))
    };

    let (l1, p1) = trace_path(2 * first_step + 1, vec![bh, other_end])?;
    let (l2, p2) = trace_path(2 * s + 1, vec![bh])?;
    let (l3, p3) = trace_path(2 * s + 1, vec![bh])?;
    Some(([l1, l2, l3], [p1, p2, p3]))
}

/// Returns true when the 3 paths between `bh` and `bh2` describe a non-bridged peri-fused ring
/// system (e.g. cis-fused `[5.4.4]`) where a 2-edge path `[bh, hub, bh2]` passes through a central
/// fusion hub atom directly bonded in the block to an internal vertex of one of the other two paths.
fn is_peri_fused_hub_system(paths: &[Vec<usize>; 3], edge_set: &BTreeSet<(usize, usize)>) -> bool {
    for (idx, p) in paths.iter().enumerate() {
        if p.len() == 3 {
            let hub = p[1];
            for (other_idx, op) in paths.iter().enumerate() {
                if other_idx == idx || op.len() < 3 {
                    continue;
                }
                for &internal in &op[1..op.len() - 1] {
                    let pair = (hub.min(internal), hub.max(internal));
                    if edge_set.contains(&pair) {
                        return true;
                    }
                }
            }
        }
    }
    false
}

fn eval_g11_bredts_rule(mol: &AnalyzedMolecule) -> GateOutcome {
    let blocks = biconnected_heavy_blocks(mol);
    let mut violations = Vec::new();

    for (block_verts, block_edge_ids) in blocks {
        // Only polycyclic biconnected systems (cyclomatic number >= 2) can have bridgeheads.
        if block_edge_ids.len() <= block_verts.len() {
            continue;
        }

        let mut deg_in_block: BTreeMap<usize, usize> = BTreeMap::new();
        let mut block_adj: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut block_edges: Vec<(usize, usize)> = Vec::with_capacity(block_edge_ids.len());
        let mut block_edge_set: BTreeSet<(usize, usize)> = BTreeSet::new();
        for &bi in &block_edge_ids {
            let b = &mol.bonds[bi];
            *deg_in_block.entry(b.u).or_insert(0) += 1;
            *deg_in_block.entry(b.v).or_insert(0) += 1;
            block_adj.entry(b.u).or_default().push(b.v);
            block_adj.entry(b.v).or_default().push(b.u);
            block_edges.push((b.u, b.v));
            block_edge_set.insert((b.u.min(b.v), b.u.max(b.v)));
        }

        let bridgehead_candidates: BTreeSet<usize> = block_verts
            .iter()
            .copied()
            .filter(|v| deg_in_block.get(v).copied().unwrap_or(0) >= 3)
            .collect();
        if bridgehead_candidates.len() < 2 {
            continue;
        }

        for &bi in &block_edge_ids {
            let bond = &mol.bonds[bi];
            if bond.aromatic || bond.kind != BondKind::Double {
                continue;
            }
            for &(bh, other) in &[(bond.u, bond.v), (bond.v, bond.u)] {
                if !bridgehead_candidates.contains(&bh) {
                    continue;
                }
                // Extract local radius-5 neighborhood around `bh` inside the block to prevent
                // O(V^4) flow DoS on large polycyclic cages / sheets while preserving every
                // possible Bredt/Wiseman bridge system (for `n_sys <= 8` or `max_bridge_ring <= 7`,
                // `dist(bh, bh2) <= 3` and every path vertex lies within distance 5 of `bh`).
                const BREDT_LOCAL_BFS_RADIUS: usize = 5;
                const BREDT_MAX_BH2_DIST: usize = 3;
                let mut dist_map: BTreeMap<usize, usize> = BTreeMap::new();
                let mut q = VecDeque::new();
                dist_map.insert(bh, 0);
                q.push_back(bh);
                while let Some(u) = q.pop_front() {
                    let d = dist_map[&u];
                    if d >= BREDT_LOCAL_BFS_RADIUS {
                        continue;
                    }
                    if let Some(nbrs) = block_adj.get(&u) {
                        for &v in nbrs {
                            if let std::collections::btree_map::Entry::Vacant(e) =
                                dist_map.entry(v)
                            {
                                e.insert(d + 1);
                                q.push_back(v);
                            }
                        }
                    }
                }

                let local_verts: Vec<usize> = dist_map.keys().copied().collect();
                let local_edges: Vec<(usize, usize)> = block_edges
                    .iter()
                    .copied()
                    .filter(|(u, v)| dist_map.contains_key(u) && dist_map.contains_key(v))
                    .collect();
                let local_bh2s: Vec<usize> = local_verts
                    .iter()
                    .copied()
                    .filter(|&v| {
                        v != bh
                            && v != other
                            && bridgehead_candidates.contains(&v)
                            && dist_map.get(&v).copied().unwrap_or(usize::MAX) <= BREDT_MAX_BH2_DIST
                    })
                    .collect();

                for bh2 in local_bh2s {
                    if let Some(([l1, l2, l3], paths)) =
                        min_bredt_three_paths(&local_verts, &local_edges, bh, other, bh2)
                    {
                        if is_peri_fused_hub_system(&paths, &block_edge_set) {
                            continue;
                        }
                        let n_sys = l1 + l2 + l3 - 1;
                        let max_bridge_ring = (l1 + l2).max(l1 + l3);
                        if n_sys <= MAX_BREDT_BRIDGED_ATOMS
                            || max_bridge_ring <= MAX_STRAINED_RING_SIZE
                        {
                            violations.push(format!(
                                "bridgehead double bond {}#{}={}#{} in {n_sys}-atom bridged system (bridge lengths {}/{}/{})",
                                mol.atoms[bh].symbol,
                                bh + 1,
                                mol.atoms[other].symbol,
                                other + 1,
                                l1 - 1,
                                l2 - 1,
                                l3 - 1
                            ));
                            break;
                        }
                    }
                }
            }
        }
    }

    if violations.is_empty() {
        GateOutcome::pass(
            GateId::G11,
            "No Bredt's rule bridgehead double-bond violations in bridged rings <= 8 atoms",
        )
    } else {
        GateOutcome::fail(
            GateId::G11,
            format!("Bredt's rule violation: {}", violations.join("; ")),
            "Move the double bond away from the bridged ring bridgehead atom or convert to a saturated bridgehead / larger bridged ring.",
        )
    }
}

/// Resolves the outward stereo direction (`Up` or `Down`) for a specific single-bond neighbor
/// `target_nbr` of double-bond endpoint `center` in the raw SMILES graph.
fn resolve_endocyclic_direction(
    raw: &RawSmilesGraph,
    center: usize,
    double_partner: usize,
    target_nbr: usize,
) -> Option<StereoDir> {
    let mut direct_dir: Option<StereoDir> = None;
    let mut other_single_dir: Option<StereoDir> = None;
    let mut non_double_count = 0usize;

    for &(nb, bi) in raw.neighbors(center) {
        if nb == double_partner {
            continue;
        }
        non_double_count += 1;
        if let Some(dir) = raw.bond_dir_from(bi, center) {
            if nb == target_nbr {
                direct_dir = Some(dir);
            } else {
                other_single_dir = Some(dir);
            }
        }
    }

    if direct_dir.is_some() {
        return direct_dir;
    }
    // If center has an exocyclic substituent with a directional mark, the endocyclic neighbor
    // lies on the opposite side of the double bond plane.
    if non_double_count <= 2 {
        return other_single_dir.map(StereoDir::flip);
    }
    None
}

fn eval_g12_trans_cycloalkene(
    raw: &RawSmilesGraph,
    mol: Option<&AnalyzedMolecule>,
) -> GateOutcome {
    let mut violations = Vec::new();
    let mut raw_checked_cis_small_ring = false;

    // 1. Pre-sanitization raw SMILES inspection (catches trans marks RDKit silently strips,
    //    such as `C1CC/C=C/C1`).
    for (bi, b) in raw.bonds.iter().enumerate() {
        if b.order != RawBondOrder::Double {
            continue;
        }
        let Some(path) =
            raw.shortest_path_avoiding_bond(b.u, b.v, bi, MAX_STRAINED_RING_SIZE - 1)
        else {
            continue;
        };
        let ring_size = path.len();
        if !(3..=MAX_STRAINED_RING_SIZE).contains(&ring_size) || path.len() < 3 {
            continue;
        }
        // `path` is [u, ring_nbr_u, ..., ring_nbr_v, v].
        let ring_nbr_u = path[1];
        let ring_nbr_v = path[path.len() - 2];

        let dir_u = resolve_endocyclic_direction(raw, b.u, b.v, ring_nbr_u);
        let dir_v = resolve_endocyclic_direction(raw, b.v, b.u, ring_nbr_v);
        if let (Some(du), Some(dv)) = (dir_u, dir_v) {
            if du != dv {
                violations.push(format!(
                    "trans-cycloalkene double bond #{}={} inside {ring_size}-membered ring",
                    b.u + 1,
                    b.v + 1
                ));
            } else {
                raw_checked_cis_small_ring = true;
            }
        }
    }

    // 2. Cross-check sanitized RDKit bond stereo (only when both endpoints have strictly 2 heavy
    //    neighbors so the Trans reference atoms are guaranteed to be endocyclic, avoiding false
    //    positives from exocyclic substituents).
    if violations.is_empty()
        && !raw_checked_cis_small_ring
        && let Some(m) = mol
    {
        for (bi, b) in m.bonds.iter().enumerate() {
            if b.aromatic || b.kind != BondKind::Double {
                continue;
            }
            if matches!(b.stereo, BondStereo::Trans)
                && let Some(alt_edges) =
                    m.shortest_path_len(b.u, b.v, Some(bi), None, MAX_STRAINED_RING_SIZE - 1)
            {
                let ring_size = alt_edges + 1;
                let u_heavy_deg = m.adj[b.u]
                    .iter()
                    .filter(|&&(nb, _)| m.atoms[nb].atomic_num != 1)
                    .count();
                let v_heavy_deg = m.adj[b.v]
                    .iter()
                    .filter(|&&(nb, _)| m.atoms[nb].atomic_num != 1)
                    .count();
                if (3..=MAX_STRAINED_RING_SIZE).contains(&ring_size)
                    && u_heavy_deg == 2
                    && v_heavy_deg == 2
                {
                    violations.push(format!(
                        "RDKit-flagged trans double bond #{}={} inside {ring_size}-membered ring",
                        b.u + 1,
                        b.v + 1
                    ));
                }
            }
        }
    }

    if violations.is_empty() {
        GateOutcome::pass(
            GateId::G12,
            "No strained trans-cycloalkene double bonds inside rings of size <= 7",
        )
    } else {
        GateOutcome::fail(
            GateId::G12,
            format!("Strained trans-cycloalkene detected: {}", violations.join("; ")),
            "Change the endocyclic alkene configuration from trans (E) to cis (Z), or enlarge the ring to >= 8 members.",
        )
    }
}

/// Enumerates all unique heavy-atom 3-cycles `(a, b, c)` (`a < b < c`) as `(atoms, bond_indices)`.
fn find_three_rings(mol: &AnalyzedMolecule) -> Vec<([usize; 3], [usize; 3])> {
    let mut edge_map: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (bi, b) in mol.bonds.iter().enumerate() {
        if mol.atoms[b.u].atomic_num != 1 && mol.atoms[b.v].atomic_num != 1 {
            edge_map.insert((b.u.min(b.v), b.u.max(b.v)), bi);
        }
    }
    let mut out = Vec::new();
    let n = mol.atoms.len();
    for a in 0..n {
        if mol.atoms[a].atomic_num == 1 {
            continue;
        }
        let nbrs: Vec<(usize, usize)> = mol.adj[a]
            .iter()
            .copied()
            .filter(|&(v, _)| v > a && mol.atoms[v].atomic_num != 1)
            .collect();
        for i in 0..nbrs.len() {
            for j in (i + 1)..nbrs.len() {
                let (b, eb) = nbrs[i];
                let (c, ec) = nbrs[j];
                let (lo, hi) = if b < c { (b, c) } else { (c, b) };
                if let Some(&ebc) = edge_map.get(&(lo, hi)) {
                    let mut tri = [a, b, c];
                    tri.sort_unstable();
                    out.push((tri, [eb, ec, ebc]));
                }
            }
        }
    }
    out
}

/// Enumerates unique chordless heavy-atom 4-cycles `(atoms, bond_indices)`.
fn find_four_rings(mol: &AnalyzedMolecule) -> Vec<([usize; 4], [usize; 4])> {
    let mut edge_map: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (bi, b) in mol.bonds.iter().enumerate() {
        if mol.atoms[b.u].atomic_num != 1 && mol.atoms[b.v].atomic_num != 1 {
            edge_map.insert((b.u.min(b.v), b.u.max(b.v)), bi);
        }
    }
    let mut seen: BTreeSet<[usize; 4]> = BTreeSet::new();
    let mut out = Vec::new();
    let n = mol.atoms.len();

    for a in 0..n {
        if mol.atoms[a].atomic_num == 1 {
            continue;
        }
        for &(b, eab) in &mol.adj[a] {
            if b <= a || mol.atoms[b].atomic_num == 1 {
                continue;
            }
            for &(c, ebc) in &mol.adj[b] {
                if c <= a || c == a || mol.atoms[c].atomic_num == 1 {
                    continue;
                }
                for &(d, ecd) in &mol.adj[c] {
                    if d <= a || d == b || mol.atoms[d].atomic_num == 1 {
                        continue;
                    }
                    if let Some(&eda) = edge_map.get(&(a.min(d), a.max(d))) {
                        // Enforce chordless 4-cycles: reject cycles with an (a,c) or (b,d) chord.
                        if edge_map.contains_key(&(a.min(c), a.max(c)))
                            || edge_map.contains_key(&(b.min(d), b.max(d)))
                        {
                            continue;
                        }
                        let mut key = [a, b, c, d];
                        key.sort_unstable();
                        if seen.insert(key) {
                            out.push(([a, b, c, d], [eab, ebc, ecd, eda]));
                        }
                    }
                }
            }
        }
    }
    out
}

fn eval_g13_antiaromatic_small_ring(mol: &AnalyzedMolecule) -> GateOutcome {
    let mut violations = Vec::new();

    for (atoms, bonds) in find_three_rings(mol) {
        let double_count = bonds
            .iter()
            .filter(|&&bi| !mol.bonds[bi].aromatic && mol.bonds[bi].kind == BondKind::Double)
            .count();
        if double_count >= 2 {
            violations.push(format!(
                "cyclopropadiene / cumulated 3-membered ring ({double_count} endocyclic double bonds on atoms #{}, #{}, #{})",
                atoms[0] + 1,
                atoms[1] + 1,
                atoms[2] + 1
            ));
        } else if double_count == 1 {
            // Check 4-pi anti-aromatic 3-membered rings: oxirene (C1=CO1), thiirene (C1=CS1),
            // 1H-azirine (C1=CN1 with saturated N lone pair).
            let dbl_bond = bonds
                .iter()
                .copied()
                .find(|&bi| !mol.bonds[bi].aromatic && mol.bonds[bi].kind == BondKind::Double)
                .expect("double_count == 1");
            let apex = atoms
                .iter()
                .copied()
                .find(|&v| v != mol.bonds[dbl_bond].u && v != mol.bonds[dbl_bond].v);
            if let Some(apex_idx) = apex {
                let a = &mol.atoms[apex_idx];
                // Only divalent O/S (lone pair in pi system) or trivalent single-bonded N form
                // 4-pi anti-aromatic 3-rings; S(VI) thiirene 1,1-dioxide (`O=S1(=O)C=C1`) has
                // degree 4 and zero lone pairs, so it is stable and must NOT be flagged.
                let apex_heavy_deg = mol.adj[apex_idx]
                    .iter()
                    .filter(|&&(nb, _)| mol.atoms[nb].atomic_num != 1)
                    .count();
                let is_antiaromatic_heteroatom = match a.atomic_num {
                    8 | 16 if a.formal_charge == 0 && mol.adj[apex_idx].len() == 2 => true,
                    7 if a.formal_charge == 0 && apex_heavy_deg <= 3 => true,
                    _ => false,
                };
                if is_antiaromatic_heteroatom {
                    violations.push(format!(
                        "anti-aromatic 4-pi 3-membered ring ({} at apex #{}, e.g. oxirene/thiirene/1H-azirine)",
                        a.symbol,
                        apex_idx + 1
                    ));
                }
            }
        }
    }

    for (atoms, bonds) in find_four_rings(mol) {
        let non_arom_doubles = bonds
            .iter()
            .filter(|&&bi| !mol.bonds[bi].aromatic && mol.bonds[bi].kind == BondKind::Double)
            .count();
        let all_ring_atoms_non_arom = atoms.iter().all(|&idx| !mol.atoms[idx].aromatic);
        if non_arom_doubles >= 2 && all_ring_atoms_non_arom {
            violations.push(format!(
                "anti-aromatic 4-membered cyclobutadiene-type ring ({non_arom_doubles} endocyclic double bonds on atoms #{}, #{}, #{}, #{})",
                atoms[0] + 1,
                atoms[1] + 1,
                atoms[2] + 1,
                atoms[3] + 1
            ));
        }
    }

    if violations.is_empty() {
        GateOutcome::pass(
            GateId::G13,
            "No cyclopropadiene or unstable anti-aromatic 3-/4-membered double-bond rings",
        )
    } else {
        GateOutcome::fail(
            GateId::G13,
            format!("Unstable small-ring unsaturation: {}", violations.join("; ")),
            "Eliminate cyclopropadiene, oxirene/1H-azirine, or cyclobutadiene anti-aromatic motifs in favor of stable rings.",
        )
    }
}

fn eval_g14_three_membered_junction_strain(mol: &AnalyzedMolecule) -> GateOutcome {
    let three_rings = find_three_rings(mol);
    if three_rings.is_empty() {
        return GateOutcome::pass(
            GateId::G14,
            "No severe spiro or bridged 3-membered ring-junction strain anomalies",
        );
    }

    let mut violations = Vec::new();
    let mut atom_tri_indices: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut bond_tri_indices: BTreeMap<usize, Vec<usize>> = BTreeMap::new();

    for (ti, (atoms, bonds)) in three_rings.iter().enumerate() {
        for &a in atoms {
            atom_tri_indices.entry(a).or_default().push(ti);
        }
        for &bi in bonds {
            bond_tri_indices.entry(bi).or_default().push(ti);
        }
    }

    let tri_has_double = |ti: usize| -> bool {
        three_rings[ti]
            .1
            .iter()
            .any(|&bi| !mol.bonds[bi].aromatic && mol.bonds[bi].kind == BondKind::Double)
    };

    // 1. Tetrahedrane-like cluster: an atom simultaneously in >= 3 distinct 3-membered rings.
    for (&atom_idx, tris) in &atom_tri_indices {
        if tris.len() >= 3 {
            violations.push(format!(
                "atom {}#{} sits at the junction of {} fused/spiro 3-membered rings (tetrahedrane-like strain)",
                mol.atoms[atom_idx].symbol,
                atom_idx + 1,
                tris.len()
            ));
        }
    }

    // 2. Bicyclo[1.1.0]butene-like shared edge between >= 2 3-membered rings with unsaturation.
    for (&bi, tris) in &bond_tri_indices {
        if tris.len() >= 2 {
            let shared_is_double = !mol.bonds[bi].aromatic && mol.bonds[bi].kind == BondKind::Double;
            let any_tri_unsaturated = tris.iter().any(|&ti| tri_has_double(ti));
            if shared_is_double || any_tri_unsaturated {
                violations.push(format!(
                    "unsaturated bicyclo[1.1.0] 3-ring fusion on bond #{}-#{}",
                    mol.bonds[bi].u + 1,
                    mol.bonds[bi].v + 1
                ));
            }
        }
    }

    // 3. Spiro atom joining >= 2 unsaturated 3-membered rings (spiropentadiene) or a double bond
    //    directly at a 3-ring spiro junction.
    for (&atom_idx, tris) in &atom_tri_indices {
        if tris.len() >= 2 {
            let unsat_count = tris.iter().filter(|&&ti| tri_has_double(ti)).count();
            if unsat_count >= 2 {
                violations.push(format!(
                    "spiropentadiene-like junction at {}#{} joining {unsat_count} unsaturated 3-membered rings",
                    mol.atoms[atom_idx].symbol,
                    atom_idx + 1
                ));
            }
        }
    }

    if violations.is_empty() {
        GateOutcome::pass(
            GateId::G14,
            "No severe spiro or bridged 3-membered ring-junction strain anomalies",
        )
    } else {
        GateOutcome::fail(
            GateId::G14,
            format!("Severe 3-membered ring-junction strain: {}", violations.join("; ")),
            "Replace strained tetrahedrane, bicyclo[1.1.0]butene, or spiropentadiene junctions with unstrained ring connectivity.",
        )
    }
}

fn eval_g15_aromaticity_kekule(
    mol: &AnalyzedMolecule,
    rdkit_bridge: Option<&chem_rdkit_bridge::RdkitBridge>,
) -> GateOutcome {
    // Check that no bond was left un-kekulized when RDKit succeeded.
    if mol.used_rdkit {
        let unkekulized: Vec<usize> = mol
            .bonds
            .iter()
            .enumerate()
            .filter_map(|(i, b)| (b.kind == BondKind::Aromatic).then_some(i))
            .collect();
        if !unkekulized.is_empty() {
            return GateOutcome::fail(
                GateId::G15,
                format!(
                    "RDKit could not Kekulize {} aromatic bond(s)",
                    unkekulized.len()
                ),
                "Provide a valid Kekulizable aromatic ring (check heteroatom [nH] hydrogens and Huckel pi-electron counts).",
            );
        }

        if let (Some(rd), Some(canon)) = (rdkit_bridge, mol.canonical_smiles.as_deref()) {
            match rd.from_smiles(canon) {
                Ok(roundtrip) => {
                    if roundtrip.canonical_smiles != canon {
                        return GateOutcome::fail(
                            GateId::G15,
                            format!(
                                "Non-idempotent RDKit canonicalization ('{canon}' -> '{}')",
                                roundtrip.canonical_smiles
                            ),
                            "Rewrite aromatic and tautomeric bonds in standard Kekule form.",
                        );
                    }
                    let arom_atoms = mol.atoms.iter().filter(|a| a.aromatic).count();
                    return GateOutcome::pass(
                        GateId::G15,
                        format!(
                            "Aromaticity and Kekule canonicalization verified ({arom_atoms} aromatic atom(s), canonical SMILES idempotent)"
                        ),
                    );
                }
                Err(e) => {
                    return GateOutcome::fail(
                        GateId::G15,
                        format!("RDKit canonical SMILES round-trip failed: {e}"),
                        "Rewrite the aromatic system with explicit valid Kekule bonds.",
                    );
                }
            }
        }
    }

    GateOutcome::pass(
        GateId::G15,
        "Aromaticity and Kekule topology consistent (pure-Rust fallback)",
    )
}

fn eval_g15_sanitization_failure(raw: &RawSmilesGraph, rdkit_err: Option<&str>) -> GateOutcome {
    let trigger = match rdkit_err {
        Some(err) => {
            let lower = err.to_ascii_lowercase();
            let err_mentions_kekule = lower.contains("kekul") || lower.contains("aromatic");
            let err_mentions_valence = lower.contains("valence");
            err_mentions_kekule && !err_mentions_valence
        }
        None => {
            (raw.atoms.iter().any(|a| a.aromatic)
                || raw.bonds.iter().any(|b| b.order == RawBondOrder::Aromatic))
                && eval_g02_raw(raw).status != GateStatus::Fail
        }
    };
    if trigger {
        GateOutcome::fail(
            GateId::G15,
            format!(
                "Aromaticity / Kekule sanitization failed: {}",
                rdkit_err.unwrap_or("non-Kekulizable aromatic ring")
            ),
            "Fix aromatic ring Kekulization (e.g. specify [nH] on pyrrole/indole nitrogen or check Huckel 4n+2 pi electrons).",
        )
    } else {
        GateOutcome::skipped(GateId::G15, "Skipped because G01 sanitization failed")
    }
}

// ============================================================================
// Family 4: Stereochemistry & Symmetry (G16 - G20)
// ============================================================================

/// Aligns `raw.atoms` to `mol.atoms` by skipping neutral unlabeled degree-1 `[H]` atoms that RDKit
/// or `scene_from_smiles` removed, while preserving explicit `[H]` atoms retained for stereochemistry.
fn align_raw_to_mol_indices(raw: &RawSmilesGraph, mol: &AnalyzedMolecule) -> Option<Vec<usize>> {
    let mut kept = Vec::with_capacity(mol.atoms.len());
    let mut ri = 0usize;
    for ma in &mol.atoms {
        let matches_atom = |ra: &RawAtom| {
            ra.atomic_num == ma.atomic_num
                && ra.isotope == ma.isotope
                && ra.formal_charge == ma.formal_charge
        };
        while ri < raw.atoms.len()
            && !matches_atom(&raw.atoms[ri])
            && raw.atoms[ri].atomic_num == 1
            && raw.atoms[ri].isotope == 0
            && raw.atoms[ri].formal_charge == 0
        {
            ri += 1;
        }
        if ri < raw.atoms.len() && matches_atom(&raw.atoms[ri]) {
            kept.push(ri);
            ri += 1;
        } else {
            return None;
        }
    }
    while ri < raw.atoms.len() {
        let a = &raw.atoms[ri];
        if a.atomic_num == 1 && a.isotope == 0 && a.formal_charge == 0 {
            ri += 1;
        } else {
            return None;
        }
    }
    Some(kept)
}

fn eval_g16_stereocenter_completeness(
    raw: &RawSmilesGraph,
    mol: &AnalyzedMolecule,
    ctx: &GateEvalContext,
) -> GateOutcome {
    let enforce_3d = ctx.require_defined_stereo || !ctx.observed_noesy.is_empty();

    let mut unspecified_atoms = Vec::new();
    let mut unspecified_bonds = Vec::new();
    let mut specified_count = 0usize;

    if mol.used_rdkit {
        for se in &mol.stereo {
            match se.specified {
                StereoSpecified::Specified => specified_count += 1,
                StereoSpecified::Unspecified | StereoSpecified::Unknown => match se.kind {
                    StereoKind::Atom => unspecified_atoms.push(se.index + 1),
                    StereoKind::Bond => unspecified_bonds.push(se.index + 1),
                },
            }
        }
    } else {
        // Pure-Rust fallback: perceive tetrahedral sp3 carbon stereocenters using WL symmetry
        // classes paired with `raw.atoms[ri].has_chiral_tag` instead of silently passing!
        let Some(kept) = align_raw_to_mol_indices(raw, mol) else {
            return GateOutcome::skipped(
                GateId::G16,
                "Stereocenter perception unavailable in pure-Rust fallback without atom alignment",
            );
        };
        let atom_cls = compute_atom_symmetry_classes(mol);
        for (mi, a) in mol.atoms.iter().enumerate() {
            if a.atomic_num != 6 || a.aromatic {
                continue;
            }
            let has_mult = mol.adj[mi]
                .iter()
                .any(|&(_, bi)| mol.bonds[bi].aromatic || mol.bonds[bi].kind != BondKind::Single);
            if has_mult {
                continue;
            }
            let hs = mol.total_attached_hs(mi);
            if hs > 1 {
                continue;
            }
            let mut nbr_cls: Vec<u64> = mol.adj[mi]
                .iter()
                .filter(|&&(nb, _)| mol.atoms[nb].atomic_num != 1)
                .map(|&(nb, _)| atom_cls[nb])
                .collect();
            let total_heavy = nbr_cls.len();
            nbr_cls.sort_unstable();
            nbr_cls.dedup();
            if total_heavy + (hs as usize) == 4 && nbr_cls.len() == total_heavy {
                if raw.atoms[kept[mi]].has_chiral_tag {
                    specified_count += 1;
                } else {
                    unspecified_atoms.push((mi + 1) as u32);
                }
            }
        }
    }

    let total_unspec = unspecified_atoms.len() + unspecified_bonds.len();
    if total_unspec == 0 {
        return GateOutcome::pass(
            GateId::G16,
            if specified_count == 0 {
                "Achiral / stereochemically unambiguous structure (0 unspecified stereocenters)"
                    .to_owned()
            } else {
                format!(
                    "All {specified_count} stereogenic center(s)/bond(s) are explicitly specified"
                )
            },
        );
    }

    if enforce_3d {
        let mut details = Vec::new();
        if !unspecified_atoms.is_empty() {
            details.push(format!("tetrahedral atom(s) {unspecified_atoms:?}"));
        }
        if !unspecified_bonds.is_empty() {
            details.push(format!("double bond(s) {unspecified_bonds:?}"));
        }
        GateOutcome::fail(
            GateId::G16,
            format!(
                "Found {total_unspec} unspecified stereo element(s) ({}) under 3D/NOESY context",
                details.join(", ")
            ),
            "Assign explicit (R)/(S) tetrahedral parity (@/@@) and (E)/(Z) double-bond geometry (/, \\) to all stereogenic elements.",
        )
    } else {
        GateOutcome::skipped(
            GateId::G16,
            format!(
                "{total_unspec} unspecified stereo element(s) present, but 3D/NOESY stereochemical enforcement is not active"
            ),
        )
    }
}

/// Computes canonical Morgan/WL topological equivalence classes for every atom in `mol`.
fn compute_atom_symmetry_classes(mol: &AnalyzedMolecule) -> Vec<u64> {
    let n = mol.atoms.len();
    let mut classes: Vec<u64> = mol
        .atoms
        .iter()
        .map(|a| {
            let mut h = 0xcbf2_9ce4_8422_2325_u64;
            let mix = |h: &mut u64, v: u64| {
                *h ^= v;
                *h = h.wrapping_mul(0x0000_0100_0000_01b3);
            };
            mix(&mut h, u64::from(a.atomic_num));
            mix(&mut h, u64::from(a.isotope));
            mix(&mut h, (a.formal_charge + 16) as u64);
            mix(&mut h, u64::from(a.num_hs));
            mix(&mut h, u64::from(a.aromatic));
            mix(&mut h, mol.adj[a.idx].len() as u64);
            h
        })
        .collect();

    for _ in 0..8 {
        let mut next = Vec::with_capacity(n);
        for i in 0..n {
            let mut nbr_tags: Vec<(u8, u64)> = mol.adj[i]
                .iter()
                .map(|&(nb, bi)| {
                    let bo = if mol.bonds[bi].aromatic {
                        5
                    } else {
                        match mol.bonds[bi].kind {
                            BondKind::Single => 1,
                            BondKind::Double => 2,
                            BondKind::Triple => 3,
                            BondKind::Quadruple => 4,
                            _ => 0,
                        }
                    };
                    (bo, classes[nb])
                })
                .collect();
            nbr_tags.sort_unstable();
            let mut h = classes[i].wrapping_mul(0x9e37_79b9_7f4a_7c15);
            for (bo, cls) in nbr_tags {
                h ^= u64::from(bo).wrapping_mul(0x517c_c1b7_2722_0a95) ^ cls.rotate_left(13);
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
            next.push(h);
        }
        classes = next;
    }
    classes
}

/// Returns true when two symmetric neighbors `u` and `v` of `center` lie on a ring containing
/// at least one other stereogenically tagged atom (e.g. cis/trans 1,4-dimethylcyclohexane),
/// making `center` a valid cyclic diastereomer center in the pure-Rust fallback.
fn cyclic_diastereomer_partner_in_ring(
    mol: &AnalyzedMolecule,
    raw: &RawSmilesGraph,
    kept: &[usize],
    center: usize,
    u: usize,
    v: usize,
) -> bool {
    // BFS from `u` to `v` avoiding `center` up to depth 8, tracking whether a path passes through
    // another atom carrying a chiral tag in `raw`.
    let n = mol.atoms.len();
    let mut visited = vec![false; n];
    let mut parent: Vec<Option<usize>> = vec![None; n];
    let mut q = VecDeque::new();
    visited[center] = true;
    visited[u] = true;
    q.push_back((u, 0usize));

    while let Some((cur, depth)) = q.pop_front() {
        if cur == v {
            let mut node = Some(v);
            while let Some(x) = node {
                if x != center && kept.get(x).is_some_and(|&ri| raw.atoms[ri].has_chiral_tag) {
                    return true;
                }
                node = parent[x];
            }
            return false;
        }
        if depth >= 8 {
            continue;
        }
        for &(nb, _) in &mol.adj[cur] {
            if !visited[nb] && mol.atoms[nb].atomic_num != 1 {
                visited[nb] = true;
                parent[nb] = Some(cur);
                q.push_back((nb, depth + 1));
            }
        }
    }
    false
}

fn eval_g17_spurious_stereo(raw: &RawSmilesGraph, mol: &AnalyzedMolecule) -> GateOutcome {
    let mut violations = Vec::new();
    let atom_classes = compute_atom_symmetry_classes(mol);

    // Align raw SMILES indices to RDKit/fallback molecule indices, handling retained explicit `[H]`.
    let kept_raw_opt = align_raw_to_mol_indices(raw, mol);

    let stereo_atom_set: BTreeSet<usize> = mol
        .stereo
        .iter()
        .filter(|s| s.kind == StereoKind::Atom)
        .map(|s| s.index as usize)
        .collect();

    // 1. Check every `@` / `@@` chiral marker written in the raw SMILES.
    let raw_chiral_indices: Vec<usize> = raw
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| a.has_chiral_tag.then_some(i))
        .collect();

    if let Some(ref kept_raw_indices) = kept_raw_opt {
        let raw_to_mol: BTreeMap<usize, usize> = kept_raw_indices
            .iter()
            .enumerate()
            .map(|(mi, &ri)| (ri, mi))
            .collect();
        for &ri in &raw_chiral_indices {
            let Some(&mi) = raw_to_mol.get(&ri) else {
                violations.push(format!("spurious @/@@ marker on removed H atom #{}", ri + 1));
                continue;
            };
            let ma = &mol.atoms[mi];
            let retained_by_rdkit =
                ma.chiral_tag != ChiralTag::None || stereo_atom_set.contains(&mi);
            if mol.used_rdkit && !retained_by_rdkit {
                violations.push(format!(
                    "spurious @/@@ chiral tag on non-stereogenic {} atom #{}",
                    ma.symbol,
                    mi + 1
                ));
            } else if !mol.used_rdkit {
                // Pure-Rust fallback check: identical substituents or >= 2 H or multiple bond,
                // permitting cyclic diastereomers (e.g. trans-1,4-dimethylcyclohexane) when
                // the ring carries another stereogenic center.
                let hs = mol.total_attached_hs(mi);
                let has_mult = mol.adj[mi]
                    .iter()
                    .any(|&(_, bi)| mol.bonds[bi].aromatic || mol.bonds[bi].kind != BondKind::Single);
                let heavy_nbrs: Vec<(usize, u64)> = mol.adj[mi]
                    .iter()
                    .filter(|&&(nb, _)| mol.atoms[nb].atomic_num != 1)
                    .map(|&(nb, _)| (nb, atom_classes[nb]))
                    .collect();
                let mut distinct_cls: Vec<u64> = heavy_nbrs.iter().map(|&(_, c)| c).collect();
                distinct_cls.sort_unstable();
                distinct_cls.dedup();
                let mut duplicate_is_cyclic_diastereomer = false;
                if distinct_cls.len() + 1 == heavy_nbrs.len() {
                    // Exactly one symmetric pair of neighbors: check if they close a ring with
                    // another tagged stereocenter.
                    'pair: for a in 0..heavy_nbrs.len() {
                        for b in (a + 1)..heavy_nbrs.len() {
                            if heavy_nbrs[a].1 == heavy_nbrs[b].1
                                && cyclic_diastereomer_partner_in_ring(
                                    mol,
                                    raw,
                                    kept_raw_indices,
                                    mi,
                                    heavy_nbrs[a].0,
                                    heavy_nbrs[b].0,
                                )
                            {
                                duplicate_is_cyclic_diastereomer = true;
                                break 'pair;
                            }
                        }
                    }
                }
                if hs >= 2
                    || has_mult
                    || heavy_nbrs.len() < 2
                    || (distinct_cls.len() < heavy_nbrs.len() && !duplicate_is_cyclic_diastereomer)
                {
                    violations.push(format!(
                        "spurious @/@@ chiral tag on non-stereogenic {} atom #{}",
                        ma.symbol,
                        mi + 1
                    ));
                }
            }
        }
    } else if mol.used_rdkit {
        let rdkit_chiral_count = mol
            .atoms
            .iter()
            .enumerate()
            .filter(|&(i, a)| a.chiral_tag != ChiralTag::None || stereo_atom_set.contains(&i))
            .count();
        if raw_chiral_indices.len() > rdkit_chiral_count {
            violations.push(format!(
                "submitted SMILES has {} @/@@ tag(s), but only {rdkit_chiral_count} genuine stereocenter(s) exist",
                raw_chiral_indices.len()
            ));
        }
    }

    // 2. Check every `/` or `\` directional bond written in the raw SMILES.
    let mut double_bonds_with_dir: BTreeSet<usize> = BTreeSet::new();
    for b in &raw.bonds {
        if b.contradictory_dir {
            violations.push(format!(
                "contradictory / and \\ stereo directions on ring-closure bond #{}-#{}",
                b.u + 1,
                b.v + 1
            ));
        }
        if b.dir_u_to_v.is_none() {
            continue;
        }
        if b.order != RawBondOrder::Single {
            violations.push(format!(
                "directional / or \\ stereo marker on non-single bond #{}-#{}",
                b.u + 1,
                b.v + 1
            ));
            continue;
        }
        let adj_doubles: Vec<usize> = raw
            .neighbors(b.u)
            .iter()
            .chain(raw.neighbors(b.v).iter())
            .filter_map(|&(_, nbi)| (raw.bonds[nbi].order == RawBondOrder::Double).then_some(nbi))
            .collect();
        if adj_doubles.is_empty() {
            violations.push(format!(
                "spurious / or \\ stereo marker on bond #{}-#{} not adjacent to any double bond",
                b.u + 1,
                b.v + 1
            ));
        } else {
            for dbi in adj_doubles {
                double_bonds_with_dir.insert(dbi);
            }
        }
    }

    // Pre-collect double bonds marked on BOTH ends (`both_ends_marked`) and the directional single
    // bonds accounted for by them. In conjugated `(E)/(Z)` systems (enones, enals, enoates,
    // cinnamates, fumaric acid, terminal dienes, vinyl sulfones, Kekule stilbenes), a `/` or `\`
    // single bond between the `(E)/(Z)` alkene and a neighboring `C=O`/`S=O`/`=CH2`/Kekule `C=C`
    // is already accounted for by the `both_ends_marked` alkene and must NOT falsely fail the
    // neighboring double bond as one-sided!
    let mut db_side_dirs: BTreeMap<usize, [Vec<(usize, StereoDir)>; 2]> = BTreeMap::new();
    let mut both_ends_marked: BTreeSet<usize> = BTreeSet::new();
    let mut accounted_dir_bonds: BTreeSet<usize> = BTreeSet::new();

    for &dbi in &double_bonds_with_dir {
        let db = &raw.bonds[dbi];
        let mut side_dirs: [Vec<(usize, StereoDir)>; 2] = [Vec::new(), Vec::new()];
        for (side_idx, &endpoint) in [db.u, db.v].iter().enumerate() {
            for &(_, nbi) in raw.neighbors(endpoint) {
                if nbi == dbi {
                    continue;
                }
                if let Some(d) = raw.bond_dir_from(nbi, endpoint) {
                    side_dirs[side_idx].push((nbi, d));
                }
            }
        }
        if !side_dirs[0].is_empty() && !side_dirs[1].is_empty() {
            both_ends_marked.insert(dbi);
            for side in &side_dirs {
                for &(nbi, _) in side {
                    accounted_dir_bonds.insert(nbi);
                }
            }
        }
        db_side_dirs.insert(dbi, side_dirs);
    }

    // Inspect each double bond that received directional markers.
    let stereo_bond_pairs: BTreeSet<(usize, usize)> = mol
        .stereo
        .iter()
        .filter(|s| s.kind == StereoKind::Bond)
        .filter_map(|s| mol.bonds.get(s.index as usize))
        .map(|b| (b.u.min(b.v), b.u.max(b.v)))
        .collect();

    for dbi in double_bonds_with_dir {
        let db = &raw.bonds[dbi];
        let side_dirs = &db_side_dirs[&dbi];
        let is_both_marked = both_ends_marked.contains(&dbi);

        if !is_both_marked {
            // Only flag a one-sided double bond when at least one adjacent directional single
            // bond is NOT accounted for by a `both_ends_marked` double bond.
            let has_unaccounted = side_dirs[0]
                .iter()
                .chain(side_dirs[1].iter())
                .any(|&(nbi, _)| !accounted_dir_bonds.contains(&nbi));
            if has_unaccounted {
                // Also report contradictory identical markers on the marked end if present.
                for (side_idx, &endpoint) in [db.u, db.v].iter().enumerate() {
                    if side_dirs[side_idx].len() >= 2
                        && side_dirs[side_idx][0].1 == side_dirs[side_idx][1].1
                    {
                        violations.push(format!(
                            "contradictory identical / or \\ markers on atom #{} of double bond #{}={}",
                            endpoint + 1,
                            db.u + 1,
                            db.v + 1
                        ));
                    }
                }
                violations.push(format!(
                    "incomplete / or \\ stereo specification on double bond #{}={} (only one end marked)",
                    db.u + 1,
                    db.v + 1
                ));
            }
            continue;
        }

        for (side_idx, &endpoint) in [db.u, db.v].iter().enumerate() {
            if side_dirs[side_idx].len() >= 2
                && side_dirs[side_idx][0].1 == side_dirs[side_idx][1].1
            {
                violations.push(format!(
                    "contradictory identical / or \\ markers on atom #{} of double bond #{}={}",
                    endpoint + 1,
                    db.u + 1,
                    db.v + 1
                ));
            }
        }

        // Terminal =CH2 or =X with >= 2 identical protium H atoms on either end.
        // Isotopically labeled explicit H (e.g. [2H], [3H]) acts as a distinct non-protium
        // substituent so deuterated alkenes like `C/C=C/[2H]` and `[2H]/C=C/[2H]` pass G17.
        let endpoint_protium_and_non_protium = |end: usize| -> (u32, usize) {
            let mut labeled_h = 0usize;
            let mut non_protium = 0usize;
            for &(nb, nbi) in raw.neighbors(end) {
                if nbi == dbi {
                    continue;
                }
                let a = &raw.atoms[nb];
                if a.atomic_num != 1 {
                    non_protium += 1;
                } else if a.isotope != 0 {
                    labeled_h += 1;
                    non_protium += 1;
                }
            }
            let protium_hs = raw.total_h_for_raw_atom(end).saturating_sub(labeled_h as u32);
            (protium_hs, non_protium)
        };
        let (u_protium_hs, u_non_protium) = endpoint_protium_and_non_protium(db.u);
        let (v_protium_hs, v_non_protium) = endpoint_protium_and_non_protium(db.v);
        if (u_protium_hs >= 2 && u_non_protium == 0) || (v_protium_hs >= 2 && v_non_protium == 0) {
            violations.push(format!(
                "spurious / or \\ stereo marker on terminal =CH2 double bond #{}={}",
                db.u + 1,
                db.v + 1
            ));
            continue;
        }

        // Non-stereogenic symmetric double bond (e.g. C/C=C(C)/C) outside <= 7-membered rings
        // (small-ring alkenes are stripped by RDKit and checked by G12 instead).
        let in_small_ring = raw
            .shortest_path_avoiding_bond(db.u, db.v, dbi, MAX_STRAINED_RING_SIZE - 1)
            .is_some_and(|p| (3..=MAX_STRAINED_RING_SIZE).contains(&p.len()));

        if !in_small_ring && let Some(ref kept_raw_indices) = kept_raw_opt {
            let raw_to_mol: BTreeMap<usize, usize> = kept_raw_indices
                .iter()
                .enumerate()
                .map(|(mi, &ri)| (ri, mi))
                .collect();
            if let (Some(&mu), Some(&mv)) = (raw_to_mol.get(&db.u), raw_to_mol.get(&db.v)) {
                let pair = (mu.min(mv), mu.max(mv));
                let has_isotopic_h_on_db = [mu, mv].iter().any(|&end| {
                    let other_end = if end == mu { mv } else { mu };
                    mol.adj[end].iter().any(|&(nb, _)| {
                        nb != other_end
                            && mol.atoms[nb].atomic_num == 1
                            && mol.atoms[nb].isotope != 0
                    })
                });
                let has_identical_substituents = [mu, mv].iter().any(|&end| {
                    let other_end = if end == mu { mv } else { mu };
                    let nbrs: Vec<usize> = mol.adj[end]
                        .iter()
                        .filter_map(|&(nb, _)| {
                            (nb != other_end
                                && (mol.atoms[nb].atomic_num != 1 || mol.atoms[nb].isotope != 0))
                                .then_some(nb)
                        })
                        .collect();
                    nbrs.len() == 2 && atom_classes[nbrs[0]] == atom_classes[nbrs[1]]
                });
                if has_identical_substituents
                    || (mol.used_rdkit
                        && !has_isotopic_h_on_db
                        && !stereo_bond_pairs.contains(&pair))
                {
                    violations.push(format!(
                        "spurious / or \\ stereo marker on non-stereogenic double bond #{}={}",
                        db.u + 1,
                        db.v + 1
                    ));
                }
            }
        }
    }

    if violations.is_empty() {
        GateOutcome::pass(
            GateId::G17,
            "No spurious @/@@ chiral tags or invalid / and \\ double-bond markers",
        )
    } else {
        GateOutcome::fail(
            GateId::G17,
            format!("Spurious stereochemistry marker(s): {}", violations.join("; ")),
            "Remove @/@@ tags from achiral/symmetric atoms and remove / or \\ markers from terminal =CH2 or symmetric double bonds.",
        )
    }
}

#[derive(Debug, Clone)]
struct CarbonSymmetryProfile {
    total_carbons: usize,
    topo_classes: usize,
    diastereotopic_extra: usize,
    max_observable_13c: usize,
    // Per multiplicity: (total_atoms, max_observable_signals)
    ch_atoms: usize,
    ch_max_sig: usize,
    ch2_atoms: usize,
    ch2_max_sig: usize,
    ch3_atoms: usize,
    ch3_max_sig: usize,
    cq_atoms: usize,
    cq_max_sig: usize,
}

/// Checks whether two equivalent aromatic carbons lie on a freely rotating monocyclic
/// para- or mono-substituted 6-membered aromatic ring (whose ortho/meta pairs remain
/// chemically equivalent by rapid 180-deg ring flip even in chiral molecules like Ibuprofen).
fn is_freely_rotating_phenyl_pair(mol: &AnalyzedMolecule, a: usize, b: usize) -> bool {
    if !mol.atoms[a].aromatic || !mol.atoms[b].aromatic {
        return false;
    }
    // Check that both a and b have aromatic degree 2 and no fused aromatic neighbors (simple 6-ring).
    let arom_deg = |u: usize| {
        mol.adj[u]
            .iter()
            .filter(|&&(nb, bi)| mol.bonds[bi].aromatic && mol.atoms[nb].aromatic)
            .count()
    };
    if arom_deg(a) != 2 || arom_deg(b) != 2 {
        return false;
    }
    // Collect the connected aromatic component containing `a`.
    let mut comp = BTreeSet::new();
    let mut q = VecDeque::new();
    comp.insert(a);
    q.push_back(a);
    while let Some(u) = q.pop_front() {
        for &(v, bi) in &mol.adj[u] {
            if mol.bonds[bi].aromatic && mol.atoms[v].aromatic && comp.insert(v) {
                q.push_back(v);
            }
        }
    }
    if comp.len() != 6 || !comp.contains(&b) {
        return false;
    }
    // Count substituted ring positions (non-aromatic heavy neighbors); a freely rotating
    // mono- or para-substituted phenyl has <= 2 substituted ring positions, all non-cyclic
    // single-bond attachments (i.e. not bridged/fused to another ring).
    let substituted: Vec<usize> = comp
        .iter()
        .copied()
        .filter(|&u| {
            mol.adj[u]
                .iter()
                .any(|&(nb, bi)| !mol.bonds[bi].aromatic && mol.atoms[nb].atomic_num != 1)
        })
        .collect();
    if substituted.len() > 2 {
        return false;
    }
    // Verify none of the substituted atoms belongs to a second non-aromatic ring (no fusion/bridge).
    for &u in &substituted {
        for &(nb, bi) in &mol.adj[u] {
            if mol.bonds[bi].aromatic || mol.atoms[nb].atomic_num == 1 {
                continue;
            }
            // If there is another path from nb back to u without bond bi, the substituent is cyclic/fused.
            if mol.shortest_path_len(u, nb, Some(bi), None, 12).is_some() {
                return false;
            }
        }
    }
    true
}

/// Detects carbon symmetry classes whose equivalent members lie across symmetric branches of a
/// tertiary amide, carbamate, or urea (`R-C(=O)-NR'2`, e.g. DEET, DMF) where restricted C-N
/// amide-bond rotation splits syn/anti N-substituent 13C signals at room temperature.
fn amide_rotational_split_carbons(
    mol: &AnalyzedMolecule,
    atom_cls: &[u64],
) -> BTreeSet<usize> {
    let mut split_carbons = BTreeSet::new();
    for a in &mol.atoms {
        if a.atomic_num != 7 || a.aromatic || a.formal_charge != 0 {
            continue;
        }
        let has_carbonyl_nbr = mol.adj[a.idx]
            .iter()
            .any(|&(nb, bi)| mol.bonds[bi].kind == BondKind::Single && is_carbonyl_carbon(mol, nb));
        if !has_carbonyl_nbr {
            continue;
        }
        let alkyl_roots: Vec<usize> = mol.adj[a.idx]
            .iter()
            .filter_map(|&(nb, bi)| {
                (mol.bonds[bi].kind == BondKind::Single
                    && mol.atoms[nb].atomic_num == 6
                    && !is_carbonyl_carbon(mol, nb))
                .then_some(nb)
            })
            .collect();
        if alkyl_roots.len() < 2 {
            continue;
        }
        // Check if at least two N-substituent roots share the same 2D topological class.
        let mut has_equiv_pair = false;
        for i in 0..alkyl_roots.len() {
            for j in (i + 1)..alkyl_roots.len() {
                if atom_cls[alkyl_roots[i]] == atom_cls[alkyl_roots[j]] {
                    has_equiv_pair = true;
                    break;
                }
            }
        }
        if !has_equiv_pair {
            continue;
        }
        // Collect carbons within 3 single-bond hops along each equivalent N-substituent branch
        // without crossing back through the amide nitrogen.
        for &root in &alkyl_roots {
            let mut visited = BTreeSet::new();
            let mut q = VecDeque::new();
            visited.insert(a.idx);
            visited.insert(root);
            q.push_back((root, 0usize));
            while let Some((u, depth)) = q.pop_front() {
                if mol.atoms[u].atomic_num == 6 && !mol.atoms[u].aromatic {
                    split_carbons.insert(u);
                }
                if depth >= 3 {
                    continue;
                }
                for &(v, bi) in &mol.adj[u] {
                    if !visited.contains(&v)
                        && mol.bonds[bi].kind == BondKind::Single
                        && mol.atoms[v].atomic_num == 6
                        && !mol.atoms[v].aromatic
                    {
                        visited.insert(v);
                        q.push_back((v, depth + 1));
                    }
                }
            }
        }
    }
    split_carbons
}

/// Returns true when a symmetry class of even size `>= 2` partitions into geminal prochiral pairs
/// attached to common parent atoms (e.g. the 4 isopropyl methyls in C2-symmetric Diisopropyl
/// L-tartrate, where 2 methyls share each isopropyl methine parent).
fn forms_geminal_prochiral_pairs(mol: &AnalyzedMolecule, members: &[usize]) -> bool {
    if members.len() < 2 || !members.len().is_multiple_of(2) {
        return false;
    }
    let mut parent_counts: BTreeMap<usize, usize> = BTreeMap::new();
    for &c in members {
        let heavy_parents: Vec<usize> = mol.adj[c]
            .iter()
            .filter_map(|&(nb, _)| (mol.atoms[nb].atomic_num != 1).then_some(nb))
            .collect();
        if heavy_parents.len() == 1 {
            *parent_counts.entry(heavy_parents[0]).or_insert(0) += 1;
        }
    }
    !parent_counts.is_empty() && parent_counts.values().all(|&cnt| cnt == 2)
        && parent_counts.values().sum::<usize>() == members.len()
}

fn compute_carbon_symmetry_profile(
    mol: &AnalyzedMolecule,
    prediction: &nmr_dsp::predict::NmrPredictionReport,
) -> CarbonSymmetryProfile {
    let atom_cls = compute_atom_symmetry_classes(mol);
    // Detect whether the molecule has any tetrahedral stereogenic center (specified OR racemic;
    // in achiral solvent, enantiomers in a racemate still exhibit diastereotopic carbon splitting!).
    let has_tetrahedral_stereocenter = if mol.used_rdkit {
        mol.stereo.iter().any(|s| s.kind == StereoKind::Atom)
    } else {
        // Pure-Rust fallback: sp3 carbon with 4 distinct substituents.
        mol.atoms.iter().any(|a| {
            if a.atomic_num != 6 || a.aromatic {
                return false;
            }
            let has_mult = mol.adj[a.idx]
                .iter()
                .any(|&(_, bi)| mol.bonds[bi].kind != BondKind::Single);
            if has_mult {
                return false;
            }
            let hs = mol.total_attached_hs(a.idx);
            if hs > 1 {
                return false;
            }
            let mut nbr_cls: Vec<u64> = mol.adj[a.idx]
                .iter()
                .filter(|&&(nb, _)| mol.atoms[nb].atomic_num != 1)
                .map(|&(nb, _)| atom_cls[nb])
                .collect();
            let total_heavy = nbr_cls.len();
            nbr_cls.sort_unstable();
            nbr_cls.dedup();
            total_heavy + (hs as usize) == 4 && nbr_cls.len() == total_heavy
        })
    };

    let amide_rot_carbons = amide_rotational_split_carbons(mol, &atom_cls);

    // Map carbon atom index -> equivalence group ID from nmr_dsp::predict.
    let mut group_to_carbons: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for s in &prediction.carbon_shifts {
        let idx = (s.atom_id as usize).saturating_sub(1);
        if idx < mol.atoms.len() && mol.atoms[idx].atomic_num == 6 {
            group_to_carbons.entry(s.equivalent_group).or_default().push(idx);
        }
    }

    let mut total_carbons = 0usize;
    let mut topo_classes = 0usize;
    let mut diastereotopic_extra = 0usize;
    let mut ch_atoms = 0usize;
    let mut ch_max_sig = 0usize;
    let mut ch2_atoms = 0usize;
    let mut ch2_max_sig = 0usize;
    let mut ch3_atoms = 0usize;
    let mut ch3_max_sig = 0usize;
    let mut cq_atoms = 0usize;
    let mut cq_max_sig = 0usize;

    for members in group_to_carbons.values() {
        if members.is_empty() {
            continue;
        }
        topo_classes += 1;
        total_carbons += members.len();

        // Determine diastereotopic and restricted-amide rotational splitting allowance.
        let mut extra = 0usize;
        if has_tetrahedral_stereocenter && members.len() >= 2 && members.len().is_multiple_of(2) {
            if members.len() == 2 {
                if !is_freely_rotating_phenyl_pair(mol, members[0], members[1]) {
                    extra = 1;
                }
            } else if forms_geminal_prochiral_pairs(mol, members) {
                extra = 1;
            }
        }
        if extra == 0
            && members.len() >= 2
            && members.iter().all(|c| amide_rot_carbons.contains(c))
        {
            extra = 1;
        }
        diastereotopic_extra += extra;
        let max_sig_for_class = 1 + extra;

        let h_count = mol.total_attached_hs(members[0]);
        match h_count {
            0 => {
                cq_atoms += members.len();
                cq_max_sig += max_sig_for_class;
            }
            1 => {
                ch_atoms += members.len();
                ch_max_sig += max_sig_for_class;
            }
            2 => {
                ch2_atoms += members.len();
                ch2_max_sig += max_sig_for_class;
            }
            _ => {
                ch3_atoms += members.len();
                ch3_max_sig += max_sig_for_class;
            }
        }
    }

    let max_observable_13c = (topo_classes + diastereotopic_extra).min(total_carbons);
    CarbonSymmetryProfile {
        total_carbons,
        topo_classes,
        diastereotopic_extra,
        max_observable_13c,
        ch_atoms,
        ch_max_sig,
        ch2_atoms,
        ch2_max_sig,
        ch3_atoms,
        ch3_max_sig,
        cq_atoms,
        cq_max_sig,
    }
}

fn eval_g18_c13_symmetry(
    mol: &AnalyzedMolecule,
    sym: &CarbonSymmetryProfile,
    raw_13c: &[f64],
    non_solvent_13c: &[f64],
) -> GateOutcome {
    if raw_13c.is_empty() {
        return GateOutcome::skipped(GateId::G18, "No observed 13C NMR peaks supplied");
    }
    if non_solvent_13c.is_empty() {
        return GateOutcome::skipped(
            GateId::G18,
            "All supplied 13C peaks fall inside solvent or TMS exclusion windows",
        );
    }

    let obs = non_solvent_13c.len();
    if obs <= sym.max_observable_13c {
        let dia_note = if sym.diastereotopic_extra > 0 {
            format!(
                " ({} topological class(es) + {} diastereotopic split allowance = max {} signals; {} total C)",
                sym.topo_classes, sym.diastereotopic_extra, sym.max_observable_13c, sym.total_carbons
            )
        } else {
            format!(
                " ({} unique symmetry class(es); {} total C)",
                sym.topo_classes, sym.total_carbons
            )
        };
        GateOutcome::pass(
            GateId::G18,
            format!("Observed {obs} non-solvent 13C peak(s) compatible with {}{dia_note}", mol.hill_formula),
        )
    } else {
        GateOutcome::fail(
            GateId::G18,
            format!(
                "Observed {obs} non-solvent 13C peak(s), exceeding candidate's symmetry limit of {} signal(s) ({} topological class(es), {} diastereotopic allowance, {} total C)",
                sym.max_observable_13c, sym.topo_classes, sym.diastereotopic_extra, sym.total_carbons
            ),
            format!(
                "Propose a less symmetric isomer with at least {obs} chemically distinct carbon environments."
            ),
        )
    }
}

fn eval_g19_h1_integral_parity(mol: &AnalyzedMolecule, ctx: &GateEvalContext) -> GateOutcome {
    let Some(obs_h) = ctx
        .observed_1h_integral_total
        .filter(|v| v.is_finite() && *v >= 0.0)
    else {
        return GateOutcome::skipped(
            GateId::G19,
            "No observed total non-exchangeable 1H integral supplied",
        );
    };

    let tol = if ctx.h1_integral_tolerance.is_finite() && ctx.h1_integral_tolerance >= 0.0 {
        ctx.h1_integral_tolerance
    } else {
        DEFAULT_H1_INTEGRAL_TOL
    };

    let mut non_exchangeable_h: u32 = 0;
    let mut exchangeable_h: u32 = 0;

    for a in &mol.atoms {
        if a.atomic_num == 1 {
            // Skip deuterium ([2H]) and tritium ([3H]): they do not appear in 1H NMR.
            if a.isotope == 2 || a.isotope == 3 {
                continue;
            }
            let on_exchangeable = mol.adj[a.idx]
                .iter()
                .any(|&(nb, _)| matches!(mol.atoms[nb].atomic_num, 7 | 8 | 16));
            if on_exchangeable {
                exchangeable_h += 1;
            } else {
                non_exchangeable_h += 1;
            }
        } else if matches!(a.atomic_num, 7 | 8 | 16) {
            exchangeable_h += a.num_hs;
        } else {
            non_exchangeable_h += a.num_hs;
        }
    }

    let diff = (obs_h - f64::from(non_exchangeable_h)).abs();
    if diff <= tol {
        GateOutcome::pass(
            GateId::G19,
            format!(
                "Observed 1H integral ({obs_h:.1} H) matches candidate's {non_exchangeable_h} non-exchangeable H ({exchangeable_h} exchangeable OH/NH/SH; delta {diff:.1} <= +/-{tol:.1} H)"
            ),
        )
    } else {
        GateOutcome::fail(
            GateId::G19,
            format!(
                "Observed non-exchangeable 1H integral ({obs_h:.1} H) disagrees with candidate's {non_exchangeable_h} non-exchangeable H ({exchangeable_h} exchangeable; delta {diff:.1} > +/-{tol:.1} H)"
            ),
            format!(
                "Adjust hydrogen distribution (C-H vs exchangeable OH/NH or unsaturation) so non-exchangeable 1H count is within +/-{tol:.1} of {obs_h:.1} H."
            ),
        )
    }
}

/// Filters out non-finite HSQC tuples and solvent cross-peaks whose `(h_ppm, c_ppm)`
/// simultaneously fall inside both the 1H and 13C solvent exclusion windows for `solvent`.
fn filter_hsqc_peaks(hsqc: &[(f64, f64, bool)], solvent: Option<&str>) -> Vec<(f64, f64, bool)> {
    let win_1h = solvent_exclusion_windows_for_nucleus(solvent.unwrap_or(""), Some("1H"));
    let win_13c = solvent_exclusion_windows_for_nucleus(solvent.unwrap_or(""), Some("13C"));
    hsqc.iter()
        .copied()
        .filter(|&(h, c, _)| {
            if !h.is_finite() || !c.is_finite() {
                return false;
            }
            let in_1h = win_1h.iter().any(|&(lo, hi)| h >= lo && h <= hi);
            let in_13c = win_13c.iter().any(|&(lo, hi)| c >= lo && c <= hi);
            !(in_1h && in_13c)
        })
        .collect()
}

/// Clusters valid HSQC peaks into distinct carbon counts `(ch2_carbon_clusters, ch_or_ch3_carbon_clusters)`,
/// collapsing diastereotopic CH2 pairs only when their 13C shifts agree within `0.25 ppm` AND their
/// 1H shifts differ by `0.02..=3.5 ppm` so congested aliphatic CH2 chains are not under-counted.
fn cluster_hsqc_carbon_types(hsqc: &[(f64, f64, bool)]) -> (usize, usize) {
    let mut ch2_peaks: Vec<(f64, f64)> = hsqc
        .iter()
        .filter(|&&(h, c, is_ch2)| is_ch2 && h.is_finite() && c.is_finite())
        .map(|&(h, c, _)| (c, h))
        .collect();
    ch2_peaks.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));

    let mut ch2_clusters = 0usize;
    let mut i = 0usize;
    while i < ch2_peaks.len() {
        ch2_clusters += 1;
        if i + 1 < ch2_peaks.len() {
            let c_diff = (ch2_peaks[i + 1].0 - ch2_peaks[i].0).abs();
            let h_diff = (ch2_peaks[i + 1].1 - ch2_peaks[i].1).abs();
            if c_diff <= HSQC_CH2_PAIR_MAX_C_DIFF_PPM
                && (HSQC_CH2_PAIR_MIN_H_DIFF_PPM..=HSQC_CH2_PAIR_MAX_H_DIFF_PPM).contains(&h_diff)
            {
                i += 2;
                continue;
            }
        }
        i += 1;
    }

    let pos_count = hsqc
        .iter()
        .filter(|&&(h, c, is_ch2)| !is_ch2 && h.is_finite() && c.is_finite())
        .count();

    (ch2_clusters, pos_count)
}

fn eval_g20_hsqc_dept_multiplicity(
    mol: &AnalyzedMolecule,
    sym: &CarbonSymmetryProfile,
    ctx: &GateEvalContext,
) -> GateOutcome {
    let has_explicit = ctx
        .observed_carbon_multiplicities
        .as_ref()
        .is_some_and(|m| !m.is_empty());
    let filtered_hsqc = filter_hsqc_peaks(&ctx.observed_hsqc, ctx.solvent.as_deref());
    let has_hsqc = !filtered_hsqc.is_empty();

    if !has_explicit && !has_hsqc {
        return GateOutcome::skipped(
            GateId::G20,
            "No valid non-solvent HSQC or DEPT-135 carbon-type observations supplied",
        );
    }

    let mut issues = Vec::new();

    if has_hsqc {
        let (obs_ch2, obs_pos) = cluster_hsqc_carbon_types(&filtered_hsqc);
        if obs_ch2 > 0 && sym.ch2_atoms == 0 {
            issues.push(format!(
                "HSQC-ED shows {obs_ch2} CH2 carbon(s), but candidate {} has 0 CH2 groups",
                mol.hill_formula
            ));
        } else if obs_ch2 > sym.ch2_max_sig {
            issues.push(format!(
                "HSQC-ED shows {obs_ch2} distinct CH2 signal(s), exceeding candidate limit of {}",
                sym.ch2_max_sig
            ));
        }
        let cand_pos_atoms = sym.ch_atoms + sym.ch3_atoms;
        let cand_pos_max = sym.ch_max_sig + sym.ch3_max_sig;
        if obs_pos > 0 && cand_pos_atoms == 0 {
            issues.push(format!(
                "HSQC-ED shows {obs_pos} CH/CH3 peak(s), but candidate {} has 0 CH/CH3 carbons",
                mol.hill_formula
            ));
        } else if obs_pos > cand_pos_max {
            issues.push(format!(
                "HSQC-ED shows {obs_pos} CH/CH3 peak(s), exceeding candidate limit of {cand_pos_max}"
            ));
        }
    }

    if let Some(ref m) = ctx.observed_carbon_multiplicities {
        let check = |label: &str,
                     obs_opt: Option<usize>,
                     cand_atoms: usize,
                     cand_max: usize,
                     issues: &mut Vec<String>| {
            if let Some(obs) = obs_opt {
                if obs == 0 && cand_atoms > 0 {
                    issues.push(format!(
                        "DEPT/HSQC observes 0 {label} carbons, but candidate has {cand_atoms}"
                    ));
                } else if obs > 0 && cand_atoms == 0 {
                    issues.push(format!(
                        "DEPT/HSQC observes {obs} {label} carbon(s), but candidate has 0"
                    ));
                } else if obs > cand_max {
                    issues.push(format!(
                        "DEPT/HSQC observes {obs} {label} signal(s), exceeding candidate limit of {cand_max}"
                    ));
                }
            }
        };
        check("CH", m.ch, sym.ch_atoms, sym.ch_max_sig, &mut issues);
        check("CH2", m.ch2, sym.ch2_atoms, sym.ch2_max_sig, &mut issues);
        check("CH3", m.ch3, sym.ch3_atoms, sym.ch3_max_sig, &mut issues);
        check("Cq", m.cq, sym.cq_atoms, sym.cq_max_sig, &mut issues);
        check(
            "CH/CH3",
            m.ch_or_ch3,
            sym.ch_atoms + sym.ch3_atoms,
            sym.ch_max_sig + sym.ch3_max_sig,
            &mut issues,
        );
    }

    if issues.is_empty() {
        GateOutcome::pass(
            GateId::G20,
            format!(
                "Carbon multiplicities compatible (candidate: {} CH3, {} CH2, {} CH, {} Cq)",
                sym.ch3_atoms, sym.ch2_atoms, sym.ch_atoms, sym.cq_atoms
            ),
        )
    } else {
        GateOutcome::fail(
            GateId::G20,
            format!("Carbon multiplicity mismatch: {}", issues.join("; ")),
            "Rearrange carbon branching/hydrogen distribution to match the observed HSQC/DEPT-135 CH, CH2, CH3, and Cq counts.",
        )
    }
}

// ============================================================================
// Family 5: Spectral & Functional-Group Consistency (G21 - G25)
// ============================================================================

fn filter_solvent_peaks(peaks: &[f64], solvent: Option<&str>, nucleus: &str) -> Vec<f64> {
    let windows = solvent_exclusion_windows_for_nucleus(solvent.unwrap_or(""), Some(nucleus));
    peaks
        .iter()
        .copied()
        .filter(|p| p.is_finite() && !windows.iter().any(|&(lo, hi)| *p >= lo && *p <= hi))
        .collect()
}

fn is_c_double_o_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    if mol.atoms[idx].atomic_num != 6 {
        return false;
    }
    mol.adj[idx].iter().any(|&(nb, bi)| {
        !mol.bonds[bi].aromatic
            && mol.bonds[bi].kind == BondKind::Double
            && mol.atoms[nb].atomic_num == 8
    })
}

fn is_c_double_s_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    if mol.atoms[idx].atomic_num != 6 {
        return false;
    }
    mol.adj[idx].iter().any(|&(nb, bi)| {
        !mol.bonds[bi].aromatic
            && mol.bonds[bi].kind == BondKind::Double
            && mol.atoms[nb].atomic_num == 16
    })
}

fn is_carbonyl_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    is_c_double_o_carbon(mol, idx) || is_c_double_s_carbon(mol, idx)
}

/// True for a central allene carbon `=C=` (two non-aromatic double bonds to carbons).
fn is_allene_central_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    if mol.atoms[idx].atomic_num != 6 || mol.atoms[idx].aromatic {
        return false;
    }
    let dbl_c = mol.adj[idx]
        .iter()
        .filter(|&&(nb, bi)| {
            !mol.bonds[bi].aromatic
                && mol.bonds[bi].kind == BondKind::Double
                && mol.atoms[nb].atomic_num == 6
        })
        .count();
    dbl_c >= 2
}

/// True for a thioester carbon `R-C(=O)-SR'`.
fn is_thioester_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    if !is_c_double_o_carbon(mol, idx) {
        return false;
    }
    mol.adj[idx].iter().any(|&(nb, bi)| {
        mol.bonds[bi].kind == BondKind::Single && mol.atoms[nb].atomic_num == 16
    })
}

/// True for an aldehyde `-CH=O` (or formaldehyde `H2C=O`), excluding formate esters `RO-CH=O`
/// and formamides `R2N-CH=O` whose 1H (~8.1 ppm) and 13C (~161 ppm) lie outside aldehyde bands.
fn is_aldehyde_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    if mol.atoms[idx].atomic_num != 6 || mol.total_attached_hs(idx) == 0 {
        return false;
    }
    if !is_c_double_o_carbon(mol, idx) {
        return false;
    }
    let has_single_heteroatom = mol.adj[idx].iter().any(|&(nb, bi)| {
        mol.bonds[bi].kind == BondKind::Single
            && matches!(mol.atoms[nb].atomic_num, 7 | 8 | 9 | 16 | 17 | 35 | 53)
    });
    !has_single_heteroatom
}

/// True for a ketone carbon `R-C(=O)-R'` (carbonyl bonded to two carbons).
fn is_ketone_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    if mol.atoms[idx].atomic_num != 6 || mol.total_attached_hs(idx) != 0 {
        return false;
    }
    if !is_c_double_o_carbon(mol, idx) {
        return false;
    }
    let carbon_nbrs = mol.adj[idx]
        .iter()
        .filter(|&&(nb, bi)| mol.bonds[bi].kind == BondKind::Single && mol.atoms[nb].atomic_num == 6)
        .count();
    carbon_nbrs >= 2
}

fn eval_g21_carbonyl_parity(mol: &AnalyzedMolecule, non_solvent_13c: &[f64]) -> GateOutcome {
    if non_solvent_13c.is_empty() {
        return GateOutcome::skipped(
            GateId::G21,
            "No non-solvent 13C peaks supplied for carbonyl parity check",
        );
    }

    let c_o_count = (0..mol.atoms.len())
        .filter(|&i| is_c_double_o_carbon(mol, i))
        .count();
    let c_s_count = (0..mol.atoms.len())
        .filter(|&i| is_c_double_s_carbon(mol, i))
        .count();
    let carbonyl_count = c_o_count + c_s_count;

    // Non-carbonyl motifs with legitimate 13C shifts above 160 ppm:
    // - Ar-F (`160-168`), Ar-O (`160-166`), heteroaromatic C=N / melamine / imines / guanidines
    //   (`160-175`), and central allene `=C=` carbons (`195-220`).
    let has_ar_f = mol.atoms.iter().any(|a| {
        a.atomic_num == 6
            && a.aromatic
            && mol.adj[a.idx].iter().any(|&(nb, _)| mol.atoms[nb].atomic_num == 9)
    });
    let has_ar_o = mol.atoms.iter().any(|a| {
        a.atomic_num == 6
            && a.aromatic
            && mol.adj[a.idx]
                .iter()
                .any(|&(nb, bi)| mol.bonds[bi].kind == BondKind::Single && mol.atoms[nb].atomic_num == 8)
    });
    let has_cn_or_guanidine = mol.atoms.iter().any(|a| {
        if a.atomic_num != 6 {
            return false;
        }
        let het_arom_n = a.aromatic
            && mol.adj[a.idx]
                .iter()
                .any(|&(nb, bi)| mol.bonds[bi].aromatic && mol.atoms[nb].atomic_num == 7);
        let imine = mol.adj[a.idx].iter().any(|&(nb, bi)| {
            !mol.bonds[bi].aromatic
                && mol.bonds[bi].kind == BondKind::Double
                && mol.atoms[nb].atomic_num == 7
        });
        het_arom_n || imine
    });
    let has_allene = (0..mol.atoms.len()).any(|i| is_allene_central_carbon(mol, i));

    if carbonyl_count > 0 {
        // Widen carbonyl support window to 150-225 ppm (covers ureas, carbonates, carbamates,
        // caffeine xanthine carbonyls at 151-156 ppm) and up to 255 ppm for thiocarbonyls (C=S).
        let has_co_peak = c_o_count > 0
            && non_solvent_13c.iter().any(|&p| (150.0..=225.0).contains(&p));
        let has_cs_peak = c_s_count > 0
            && non_solvent_13c.iter().any(|&p| (170.0..=255.0).contains(&p));
        if has_co_peak || has_cs_peak {
            return GateOutcome::pass(
                GateId::G21,
                format!(
                    "Carbonyl parity satisfied: {carbonyl_count} C=O/C=S group(s) supported by observed 13C carbonyl-band resonance"
                ),
            );
        }
        return GateOutcome::fail(
            GateId::G21,
            format!(
                "Candidate contains {carbonyl_count} C=O/C=S carbonyl group(s), but no non-solvent 13C peak was observed in 150-225 ppm (or 170-255 ppm for C=S)"
            ),
            "Remove the unsupported C=O/C=S carbonyl group (e.g. convert to an ether, alcohol, or non-carbonyl isomer).",
        );
    }

    // No C=O / C=S in candidate: check for unexplained 13C peaks in 160-225 ppm.
    let unexplained_peaks: Vec<f64> = non_solvent_13c
        .iter()
        .copied()
        .filter(|&p| {
            if !(160.0..=225.0).contains(&p) {
                return false;
            }
            let explained = (has_ar_f && (160.0..=168.0).contains(&p))
                || (has_ar_o && (160.0..=166.0).contains(&p))
                || (has_cn_or_guanidine && (160.0..=175.0).contains(&p))
                || (has_allene && (195.0..=220.0).contains(&p));
            !explained
        })
        .collect();

    if unexplained_peaks.is_empty() {
        GateOutcome::pass(
            GateId::G21,
            "Carbonyl parity satisfied: no unexplained 13C carbonyl peak in 160-225 ppm",
        )
    } else {
        GateOutcome::fail(
            GateId::G21,
            format!(
                "Observed carbonyl 13C peak(s) at {:?} ppm (160-225 ppm), but candidate has no C=O carbonyl (or matching Ar-F/imine/allene) group",
                unexplained_peaks
            ),
            "Introduce a carbonyl functional group (aldehyde, ketone, ester, amide, or carboxylic acid C=O) consistent with the 160-225 ppm 13C resonance.",
        )
    }
}

/// True for a carboxylic acid `R-C(=O)-OH` or carboxylate `R-C(=O)-[O-]` carbon.
fn is_carboxylic_acid_or_carboxylate_carbon(mol: &AnalyzedMolecule, idx: usize) -> bool {
    if !is_c_double_o_carbon(mol, idx) {
        return false;
    }
    mol.adj[idx].iter().any(|&(nb, bi)| {
        if mol.bonds[bi].kind != BondKind::Single || mol.atoms[nb].atomic_num != 8 {
            return false;
        }
        let o_heavy_nbrs = mol.adj[nb]
            .iter()
            .filter(|&&(n2, _)| mol.atoms[n2].atomic_num != 1)
            .count();
        let has_alkali = mol.adj[nb]
            .iter()
            .any(|&(n2, _)| matches!(mol.atoms[n2].atomic_num, 3 | 11 | 19 | 37 | 55));
        (o_heavy_nbrs == 1 && (mol.total_attached_hs(nb) > 0 || mol.atoms[nb].formal_charge < 0))
            || has_alkali
    })
}

fn eval_g22_aldehyde_parity(
    mol: &AnalyzedMolecule,
    non_solvent_1h: &[f64],
    non_solvent_13c: &[f64],
) -> GateOutcome {
    if non_solvent_1h.is_empty() && non_solvent_13c.is_empty() {
        return GateOutcome::skipped(
            GateId::G22,
            "No non-solvent 1H or 13C peaks supplied for aldehyde parity check",
        );
    }

    let has_aldehyde = (0..mol.atoms.len()).any(|i| is_aldehyde_carbon(mol, i));
    let has_ketone = (0..mol.atoms.len()).any(|i| is_ketone_carbon(mol, i));
    let has_carboxyl = (0..mol.atoms.len())
        .any(|i| is_carboxylic_acid_or_carboxylate_carbon(mol, i));
    let has_thioester_or_cs = (0..mol.atoms.len())
        .any(|i| is_thioester_carbon(mol, i) || is_c_double_s_carbon(mol, i));
    let has_allene = (0..mol.atoms.len()).any(|i| is_allene_central_carbon(mol, i));

    // Legitimate non-aldehyde 1H signals that can resonate in 9.2-10.5 ppm (especially in DMSO-d6):
    // amide/urea/carbamate/indole/pyrrole NH, phenol/acid/enol OH, and strongly electron-deficient
    // heteroaromatic or nitro-aryl CH protons (e.g. pyrimidine H2 = 9.26, 1,3,5-trinitrobenzene 9.36).
    let has_downfield_non_aldehyde_h = mol.atoms.iter().any(|a| {
        let hs = mol.total_attached_hs(a.idx);
        if hs == 0 {
            return false;
        }
        if a.atomic_num == 7 {
            // Amide/urea/carbamate NH or aromatic pyrrole/indole NH.
            return a.aromatic
                || mol.adj[a.idx]
                    .iter()
                    .any(|&(nb, _)| is_carbonyl_carbon(mol, nb) || mol.atoms[nb].aromatic);
        }
        if a.atomic_num == 8 {
            // Phenol, carboxylic acid, or enol OH.
            return mol.adj[a.idx].iter().any(|&(nb, _)| {
                mol.atoms[nb].aromatic
                    || is_carbonyl_carbon(mol, nb)
                    || mol.adj[nb]
                        .iter()
                        .any(|&(_, bi)| mol.bonds[bi].kind == BondKind::Double)
            });
        }
        if a.atomic_num == 6 && a.aromatic {
            // Heteroaromatic CH flanked by aromatic N (e.g. pyrimidine, triazine, azoles)
            // or aromatic CH on a ring bearing a nitro group (`[N+](=O)[O-]`).
            let adj_arom_n = mol.adj[a.idx]
                .iter()
                .filter(|&&(nb, bi)| mol.bonds[bi].aromatic && mol.atoms[nb].atomic_num == 7)
                .count();
            if adj_arom_n >= 1 {
                return true;
            }
            let ring_has_nitro = mol.atoms.iter().any(|n_atom| {
                if n_atom.atomic_num != 7 || n_atom.formal_charge != 1 {
                    return false;
                }
                let o_nbrs = mol.adj[n_atom.idx]
                    .iter()
                    .filter(|&&(nb, _)| mol.atoms[nb].atomic_num == 8)
                    .count();
                let on_arom = mol.adj[n_atom.idx]
                    .iter()
                    .any(|&(nb, _)| mol.atoms[nb].aromatic);
                o_nbrs >= 2 && on_arom
            });
            if ring_has_nitro {
                return true;
            }
        }
        false
    });

    let obs_ald_1h: Vec<f64> = non_solvent_1h
        .iter()
        .copied()
        .filter(|&p| (9.2..=10.5).contains(&p))
        .collect();
    // Widened aldehyde 13C band: 174-210 ppm covers heteroaromatic aldehydes (furfural 177.8,
    // pyrrole-2-carboxaldehyde 179.3, thiophene-2-carboxaldehyde 183.0) plus aliphatic/aryl CHO.
    let obs_ald_13c: Vec<f64> = non_solvent_13c
        .iter()
        .copied()
        .filter(|&p| (174.0..=210.0).contains(&p))
        .collect();
    let obs_ket_ald_13c: Vec<f64> = non_solvent_13c
        .iter()
        .copied()
        .filter(|&p| (185.0..=212.0).contains(&p))
        .collect();

    // Case 1: Observed 9.2-10.5 ppm 1H peak without an aldehyde -CHO.
    // When 13C is supplied and proves no aldehyde carbonyl exists in 174-210 ppm, or when the
    // candidate carries a legitimate downfield NH/OH/electron-poor aryl CH, do not hard-fail!
    if !obs_ald_1h.is_empty() && !has_aldehyde {
        let c13_rules_out_aldehyde = !non_solvent_13c.is_empty() && obs_ald_13c.is_empty();
        if !c13_rules_out_aldehyde && !has_downfield_non_aldehyde_h {
            return GateOutcome::fail(
                GateId::G22,
                format!(
                    "Observed aldehyde 1H peak(s) at {:?} ppm (9.2-10.5 ppm), but candidate lacks an aldehyde -CHO group",
                    obs_ald_1h
                ),
                "Replace the ketone/ester/ether carbonyl motif with an aldehyde (-CH=O) group to explain the 9.2-10.5 ppm 1H peak.",
            );
        }
    }

    // Case 2: Candidate HAS an aldehyde -CHO -> must show 1H (9.1-10.6) and 13C (174-210) when observed.
    if has_aldehyde {
        let has_ald_1h_wide = non_solvent_1h.iter().any(|&p| (9.1..=10.6).contains(&p));
        if !non_solvent_1h.is_empty() && !has_ald_1h_wide {
            return GateOutcome::fail(
                GateId::G22,
                "Candidate contains an aldehyde (-CHO) group, but no non-solvent 1H peak was observed in 9.1-10.6 ppm",
                "Replace the aldehyde -CHO group with a ketone, ester, or non-aldehyde isomer.",
            );
        }
        if !non_solvent_13c.is_empty() && obs_ald_13c.is_empty() {
            return GateOutcome::fail(
                GateId::G22,
                "Candidate contains an aldehyde (-CHO) group, but no non-solvent 13C peak was observed in 174-210 ppm",
                "Replace the aldehyde -CHO group with a functional group matching the observed 13C carbonyl shift.",
            );
        }
        return GateOutcome::pass(
            GateId::G22,
            "Aldehyde -CHO group is consistent with observed 1H (9.1-10.6 ppm) / 13C (174-210 ppm) signals",
        );
    }

    // Case 3: No aldehyde in structure. A 13C peak in 185-212 ppm requires a ketone, thioester,
    // thiocarbonyl, or allene `=C=` carbon (carboxylic acids and carboxylates are exempted in
    // 185-190 ppm, e.g. pivalic acid 185.9 ppm and sodium pivalate ~188 ppm).
    let unexplained_ket_ald_13c: Vec<f64> = obs_ket_ald_13c
        .iter()
        .copied()
        .filter(|&p| !(has_carboxyl && (185.0..=190.0).contains(&p)))
        .collect();
    if !unexplained_ket_ald_13c.is_empty() && !has_ketone && !has_thioester_or_cs && !has_allene {
        return GateOutcome::fail(
            GateId::G22,
            format!(
                "Observed 13C peak(s) at {:?} ppm in the aldehyde/ketone region (185-212 ppm), but candidate has neither an aldehyde -CHO, ketone C=O, thioester, nor allene",
                unexplained_ket_ald_13c
            ),
            "Introduce an aldehyde (-CHO) or ketone (R-CO-R') carbonyl matching the 185-212 ppm 13C peak.",
        );
    }

    GateOutcome::pass(
        GateId::G22,
        "Aldehyde parity satisfied: no unsupported aldehyde 1H or 13C mismatch",
    )
}

fn eval_g23_aromatic_parity(
    mol: &AnalyzedMolecule,
    non_solvent_1h: &[f64],
    non_solvent_13c: &[f64],
) -> GateOutcome {
    if non_solvent_1h.is_empty() && non_solvent_13c.is_empty() {
        return GateOutcome::skipped(
            GateId::G23,
            "No non-solvent 1H or 13C peaks supplied for aromatic region parity check",
        );
    }

    let arom_c_count = mol
        .atoms
        .iter()
        .filter(|a| a.atomic_num == 6 && a.aromatic)
        .count();
    let has_arom_ring = arom_c_count > 0 || mol.atoms.iter().any(|a| a.aromatic);
    let has_arom_h = mol
        .atoms
        .iter()
        .any(|a| a.atomic_num == 6 && a.aromatic && mol.total_attached_hs(a.idx) > 0);

    // Non-aromatic motifs that can legitimately appear in 110-160 (13C):
    // alkenes (C=C), imines (C=N), nitriles (C#N), polyfluorinated CF2/CF3 carbons (~115-130),
    // carbonate/carbamate/urea C=O (~150-160), and acetals/ketals/orthoesters (~100-115).
    let non_arom_sp2_c_count = mol
        .atoms
        .iter()
        .filter(|a| {
            if a.atomic_num != 6 || a.aromatic {
                return false;
            }
            let has_sp2_or_cn = mol.adj[a.idx].iter().any(|&(nb, bi)| {
                !mol.bonds[bi].aromatic
                    && ((mol.bonds[bi].kind == BondKind::Double
                        && matches!(mol.atoms[nb].atomic_num, 6 | 7))
                        || (mol.bonds[bi].kind == BondKind::Triple
                            && mol.atoms[nb].atomic_num == 7))
            });
            let f_count = mol.adj[a.idx]
                .iter()
                .filter(|&&(nb, _)| mol.atoms[nb].atomic_num == 9)
                .count();
            let o_count = mol.adj[a.idx]
                .iter()
                .filter(|&&(nb, bi)| mol.bonds[bi].kind == BondKind::Single && mol.atoms[nb].atomic_num == 8)
                .count();
            let n_or_o_single = mol.adj[a.idx]
                .iter()
                .filter(|&&(nb, bi)| {
                    mol.bonds[bi].kind == BondKind::Single
                        && matches!(mol.atoms[nb].atomic_num, 7 | 8)
                })
                .count();
            let is_carb_urea_carbonate = is_c_double_o_carbon(mol, a.idx) && n_or_o_single >= 2;
            has_sp2_or_cn || f_count >= 2 || o_count >= 2 || is_carb_urea_carbonate
        })
        .count();

    let has_conjugated_non_arom_h = mol.atoms.iter().any(|a| {
        if a.aromatic {
            return false;
        }
        let hs = mol.total_attached_hs(a.idx);
        if hs == 0 {
            return false;
        }
        if a.atomic_num == 7 {
            return mol.adj[a.idx]
                .iter()
                .any(|&(nb, _)| is_carbonyl_carbon(mol, nb));
        }
        if a.atomic_num == 6 {
            let has_c_dbl_n = mol.adj[a.idx]
                .iter()
                .any(|&(nb, bi)| mol.bonds[bi].kind == BondKind::Double && mol.atoms[nb].atomic_num == 7);
            let is_formate_like = mol.adj[a.idx]
                .iter()
                .any(|&(nb, bi)| mol.bonds[bi].kind == BondKind::Double && mol.atoms[nb].atomic_num == 8);
            let is_conj_alkene = mol.adj[a.idx].iter().any(|&(nb, bi)| {
                mol.bonds[bi].kind == BondKind::Double
                    && mol.atoms[nb].atomic_num == 6
                    && mol.adj[a.idx].iter().chain(mol.adj[nb].iter()).any(|&(n2, _)| {
                        if n2 == a.idx || n2 == nb {
                            return false;
                        }
                        let n2_is_nitrile_or_alkene = mol.adj[n2].iter().any(|&(n3, bi3)| {
                            n3 != a.idx
                                && n3 != nb
                                && ((mol.bonds[bi3].kind == BondKind::Triple
                                    && mol.atoms[n3].atomic_num == 7)
                                    || (mol.bonds[bi3].kind == BondKind::Double
                                        && matches!(mol.atoms[n3].atomic_num, 6..=8)))
                        });
                        is_carbonyl_carbon(mol, n2)
                            || n2_is_nitrile_or_alkene
                            || matches!(mol.atoms[n2].atomic_num, 7 | 8 | 16 | 17 | 35)
                    })
            });
            return has_c_dbl_n || is_formate_like || is_conj_alkene;
        }
        false
    });

    if has_arom_ring {
        // Outer physical bounds for aromatic rings: 13C 90-175 ppm (covers electron-rich
        // phloroglucinol/1,3,5-trimethoxybenzene at 93-95 ppm and triazines/melamine at 167 ppm),
        // 1H 5.5-9.5 ppm (covers furans/pyrroles/phloroglucinol at 5.78-6.09 and triazine at 9.25).
        let has_arom_13c_wide = non_solvent_13c.iter().any(|&p| (90.0..=175.0).contains(&p));
        let has_arom_1h_wide = non_solvent_1h.iter().any(|&p| (5.5..=9.5).contains(&p));
        if !non_solvent_13c.is_empty() && !has_arom_13c_wide {
            return GateOutcome::fail(
                GateId::G23,
                format!(
                    "Candidate contains an aromatic ring ({arom_c_count} aromatic C), but no non-solvent 13C peaks were observed in 90-175 ppm"
                ),
                "Remove the aromatic ring and propose an aliphatic/non-aromatic isomer matching the 13C spectrum.",
            );
        }
        if has_arom_h && !non_solvent_1h.is_empty() && !has_arom_1h_wide {
            return GateOutcome::fail(
                GateId::G23,
                "Candidate contains aromatic C-H proton(s), but no non-solvent 1H peaks were observed in 5.5-9.5 ppm",
                "Remove unsupported aromatic C-H ring(s) or check aromatic substitution pattern.",
            );
        }
        return GateOutcome::pass(
            GateId::G23,
            format!(
                "Aromatic region parity satisfied ({arom_c_count} aromatic C consistent with observed 1H/13C aromatic bands)"
            ),
        );
    }

    let obs_arom_1h: Vec<f64> = non_solvent_1h
        .iter()
        .copied()
        .filter(|&p| (6.5..=8.8).contains(&p))
        .collect();
    let obs_arom_13c: Vec<f64> = non_solvent_13c
        .iter()
        .copied()
        .filter(|&p| (110.0..=160.0).contains(&p))
        .collect();

    // Candidate has NO aromatic ring.
    if !obs_arom_1h.is_empty() && !has_conjugated_non_arom_h {
        return GateOutcome::fail(
            GateId::G23,
            format!(
                "Observed aromatic-region 1H peak(s) at {:?} ppm (6.5-8.8 ppm), but candidate has no aromatic ring or conjugated sp2/amide proton",
                obs_arom_1h
            ),
            "Incorporate an aromatic ring (e.g. benzene or heteroaromatic ring) to explain the 6.5-8.8 ppm 1H peaks.",
        );
    }
    if obs_arom_13c.len() > non_arom_sp2_c_count {
        return GateOutcome::fail(
            GateId::G23,
            format!(
                "Observed {} 13C peak(s) in 110-160 ppm, exceeding candidate's {non_arom_sp2_c_count} non-aromatic sp2/CF3/carbonate carbon(s) with no aromatic ring",
                obs_arom_13c.len()
            ),
            "Incorporate an aromatic ring matching the observed 110-160 ppm 13C signals.",
        );
    }

    GateOutcome::pass(
        GateId::G23,
        "Aromatic region parity satisfied: no unsupported aromatic 1H or 13C discrepancy",
    )
}

fn eval_g24_heteroatom_sp3_parity(
    mol: &AnalyzedMolecule,
    non_solvent_1h: &[f64],
    non_solvent_13c: &[f64],
) -> GateOutcome {
    if non_solvent_1h.is_empty() && non_solvent_13c.is_empty() {
        return GateOutcome::skipped(
            GateId::G24,
            "No non-solvent 1H or 13C peaks supplied for oxygenated/heteroatom sp3 parity check",
        );
    }

    // Identify epoxide atoms (sp3 C in a 3-membered ring containing O) and polycyclic ring atoms.
    let mut epoxide_carbons: BTreeSet<usize> = BTreeSet::new();
    for (tri, _) in find_three_rings(mol) {
        if tri.iter().any(|&idx| mol.atoms[idx].atomic_num == 8) {
            for &idx in &tri {
                if mol.atoms[idx].atomic_num == 6 {
                    epoxide_carbons.insert(idx);
                }
            }
        }
    }
    let mut polycyclic_atoms: BTreeSet<usize> = BTreeSet::new();
    for (b_verts, b_edges) in biconnected_heavy_blocks(mol) {
        if b_edges.len() > b_verts.len() {
            for v in b_verts {
                polycyclic_atoms.insert(v);
            }
        }
    }

    let mut has_standard_c_o_sp3 = false;
    let mut has_standard_c_o_sp3_h = false;
    let mut has_alpha_aryl_or_carbonyl_c_o_sp3_h = false;
    let mut has_acetal_c_o_sp3 = false;
    let mut has_acetal_c_o_sp3_h = false;
    let mut has_any_hetero_sp3 = false;
    let mut has_any_hetero_sp3_h = false;
    let mut has_doubly_activated_sp3 = false;
    let mut has_doubly_activated_sp3_h = false;
    let mut has_deshielded_hydrocarbon_sp3_c = false;
    let mut has_alpha_carbonyl_ch = false;
    let mut has_alkene_h = false;
    let mut has_alkyne_c = false;
    let mut has_terminal_alkyne_h = false;
    let mut has_allene_terminal_c = false;
    let mut has_oh_or_nh = false;

    for a in &mol.atoms {
        let hs = mol.total_attached_hs(a.idx);
        if matches!(a.atomic_num, 7 | 8) && hs > 0 {
            has_oh_or_nh = true;
            continue;
        }
        if a.atomic_num != 6 {
            continue;
        }
        let is_sp3 = !a.aromatic
            && mol.adj[a.idx]
                .iter()
                .all(|&(_, bi)| !mol.bonds[bi].aromatic && mol.bonds[bi].kind == BondKind::Single);

        if is_sp3 {
            let mut o_nbrs = 0usize;
            let mut bonded_to_hetero = false;
            let mut deshielding_sp2_neighbors = 0usize;
            let mut bonded_to_carbonyl = false;
            let mut bonded_to_aryl = false;
            let mut heavy_nbrs = 0usize;

            for &(nb, _) in &mol.adj[a.idx] {
                let nb_atom = &mol.atoms[nb];
                if nb_atom.atomic_num != 1 {
                    heavy_nbrs += 1;
                }
                match nb_atom.atomic_num {
                    8 => {
                        o_nbrs += 1;
                        bonded_to_hetero = true;
                    }
                    7 | 9 | 16 | 17 | 35 | 53 => {
                        bonded_to_hetero = true;
                    }
                    6 => {
                        let is_nitrile = mol.adj[nb].iter().any(|&(n2, bi)| {
                            mol.bonds[bi].kind == BondKind::Triple && mol.atoms[n2].atomic_num == 7
                        });
                        if is_carbonyl_carbon(mol, nb) {
                            bonded_to_carbonyl = true;
                            deshielding_sp2_neighbors += 1;
                        } else if nb_atom.aromatic {
                            bonded_to_aryl = true;
                            deshielding_sp2_neighbors += 1;
                        } else if is_nitrile {
                            deshielding_sp2_neighbors += 1;
                        }
                    }
                    _ => {}
                }
            }

            if o_nbrs > 0 && !epoxide_carbons.contains(&a.idx) {
                if o_nbrs >= 2 {
                    has_acetal_c_o_sp3 = true;
                    if hs > 0 {
                        has_acetal_c_o_sp3_h = true;
                    }
                } else {
                    has_standard_c_o_sp3 = true;
                    if hs > 0 {
                        has_standard_c_o_sp3_h = true;
                        if bonded_to_aryl || bonded_to_carbonyl {
                            has_alpha_aryl_or_carbonyl_c_o_sp3_h = true;
                        }
                    }
                }
            }
            if bonded_to_hetero {
                has_any_hetero_sp3 = true;
                if hs > 0 {
                    has_any_hetero_sp3_h = true;
                }
            }
            if deshielding_sp2_neighbors >= 2 {
                has_doubly_activated_sp3 = true;
                if hs > 0 {
                    has_doubly_activated_sp3_h = true;
                }
            }
            // Steroid/terpene ring-junction CH/Cq (e.g. progesterone 53.7/56.1/63.7, camphor 57.7)
            // and branched alpha-carbonyl CH/Cq carbons resonate legitimately up to 66 ppm.
            if (bonded_to_carbonyl && heavy_nbrs >= 3)
                || (polycyclic_atoms.contains(&a.idx) && heavy_nbrs >= 3)
            {
                has_deshielded_hydrocarbon_sp3_c = true;
            }
            if bonded_to_carbonyl && hs > 0 && heavy_nbrs >= 3 {
                has_alpha_carbonyl_ch = true;
            }
        } else if !a.aromatic {
            if mol.adj[a.idx]
                .iter()
                .any(|&(_, bi)| mol.bonds[bi].kind == BondKind::Double)
            {
                if hs > 0 {
                    has_alkene_h = true;
                }
                if mol.adj[a.idx].iter().any(|&(nb, bi)| {
                    mol.bonds[bi].kind == BondKind::Double && is_allene_central_carbon(mol, nb)
                }) {
                    has_allene_terminal_c = true;
                }
            }
            if mol.adj[a.idx]
                .iter()
                .any(|&(nb, bi)| mol.bonds[bi].kind == BondKind::Triple && mol.atoms[nb].atomic_num == 6)
            {
                has_alkyne_c = true;
                if hs > 0 {
                    has_terminal_alkyne_h = true;
                }
            }
        }
    }

    let obs_het_1h: Vec<f64> = non_solvent_1h
        .iter()
        .copied()
        .filter(|&p| (3.2..=5.5).contains(&p))
        .collect();
    let obs_het_13c: Vec<f64> = non_solvent_13c
        .iter()
        .copied()
        .filter(|&p| (50.0..=95.0).contains(&p))
        .collect();

    // 1. Check observed 13C peaks in 50-95 ppm when candidate has no sp3 heteroatom carbon.
    if !obs_het_13c.is_empty() && !has_any_hetero_sp3 {
        let all_explained = obs_het_13c.iter().all(|&p| {
            (has_alkyne_c && (65.0..=95.0).contains(&p))
                || (has_allene_terminal_c && (70.0..=95.0).contains(&p))
                || ((has_doubly_activated_sp3 || has_deshielded_hydrocarbon_sp3_c)
                    && (50.0..=66.0).contains(&p))
        });
        if !all_explained {
            return GateOutcome::fail(
                GateId::G24,
                format!(
                    "Observed sp3 heteroatom-region 13C peak(s) at {:?} ppm (50-95 ppm), but candidate lacks sp3 C-O/C-N/C-X carbons",
                    obs_het_13c
                ),
                "Introduce an sp3 C-O, C-N, or C-X motif (e.g. methoxy, alcohol, ether, or amine) to explain the 50-95 ppm 13C resonance.",
            );
        }
    }

    // 2. Check observed 1H peaks in 3.2-5.5 ppm when candidate has no sp3 heteroatom proton.
    if !obs_het_1h.is_empty() && !has_any_hetero_sp3_h {
        let all_explained = obs_het_1h.iter().all(|&p| {
            ((has_doubly_activated_sp3_h || has_alpha_carbonyl_ch) && (3.2..=4.5).contains(&p))
                || (has_alkene_h && (4.5..=5.5).contains(&p))
                || (has_oh_or_nh && (3.2..=5.5).contains(&p))
                || (has_terminal_alkyne_h && (3.2..=3.5).contains(&p))
        });
        if !all_explained {
            return GateOutcome::fail(
                GateId::G24,
                format!(
                    "Observed heteroatom-sp3 1H peak(s) at {:?} ppm (3.2-5.5 ppm), but candidate lacks sp3 C-O/C-N/C-X protons",
                    obs_het_1h
                ),
                "Introduce an sp3 O-CH/N-CH/X-CH group (e.g. -OCH3, -CH2OH, -CH2N) consistent with the 3.2-5.5 ppm 1H peak.",
            );
        }
    }

    // 3. Check non-epoxide sp3 C-O carbons lacking expected 13C or 1H signals.
    //    Acetals/ketals (O-C-O) resonate up to 115 ppm (e.g. 2,2-dimethoxypropane 100.1,
    //    paraldehyde 98.6), and ketal methoxy sits down to ~47.5 ppm / 3.15 ppm.
    //    Benzylic/alpha-carbonyl O-CH acylates (e.g. 1-phenylethyl benzoate 6.14 ppm,
    //    benzhydryl acetate 6.88 ppm) resonate downfield up to 7.0 ppm.
    let c_o_1h_upper = if has_alpha_aryl_or_carbonyl_c_o_sp3_h {
        7.0
    } else {
        6.5
    };
    let has_c_o_13c_band = non_solvent_13c.iter().any(|&p| (47.0..=105.0).contains(&p));
    let has_acetal_13c_band = non_solvent_13c.iter().any(|&p| (47.0..=115.0).contains(&p));
    let has_c_o_1h_band = non_solvent_1h
        .iter()
        .any(|&p| (3.1..=c_o_1h_upper).contains(&p));
    let has_acetal_1h_band = non_solvent_1h.iter().any(|&p| (3.0..=6.0).contains(&p));

    if has_standard_c_o_sp3 && !non_solvent_13c.is_empty() && !has_c_o_13c_band {
        return GateOutcome::fail(
            GateId::G24,
            "Candidate contains sp3 C-O carbon(s), but no non-solvent 13C peak was observed in 47-105 ppm",
            "Remove unsupported sp3 C-O ether/alcohol/ester-alkyl bond(s) or move oxygen to an aromatic/carbonyl position.",
        );
    }
    if has_acetal_c_o_sp3 && !non_solvent_13c.is_empty() && !has_acetal_13c_band {
        return GateOutcome::fail(
            GateId::G24,
            "Candidate contains acetal/ketal O-C-O carbon(s), but no non-solvent 13C peak was observed in 47-115 ppm",
            "Remove unsupported acetal/ketal O-C-O motif lacking a 13C signal in 47-115 ppm.",
        );
    }
    if has_standard_c_o_sp3_h && !non_solvent_1h.is_empty() && !has_c_o_1h_band {
        return GateOutcome::fail(
            GateId::G24,
            format!(
                "Candidate contains sp3 O-CH proton(s), but no non-solvent 1H peak was observed in 3.1-{c_o_1h_upper:.1} ppm"
            ),
            format!(
                "Remove unsupported sp3 O-CH group(s) (e.g. -OCH3 or -CH2OH) that lack a 3.1-{c_o_1h_upper:.1} ppm 1H signal."
            ),
        );
    }
    if has_acetal_c_o_sp3_h && !non_solvent_1h.is_empty() && !has_acetal_1h_band {
        return GateOutcome::fail(
            GateId::G24,
            "Candidate contains acetal O-CH-O proton(s), but no non-solvent 1H peak was observed in 3.0-6.0 ppm",
            "Remove unsupported acetal O-CH-O motif lacking a 1H signal in 3.0-6.0 ppm.",
        );
    }

    GateOutcome::pass(
        GateId::G24,
        "Oxygenated/heteroatom sp3 1H and 13C parity satisfied",
    )
}

fn eval_g25_inchikey_dedup(
    mol: &AnalyzedMolecule,
    ctx: &GateEvalContext,
    rdkit_bridge: Option<&chem_rdkit_bridge::RdkitBridge>,
) -> GateOutcome {
    let key_owned = mol.dedup_key().unwrap_or_default();
    let key = key_owned.as_str();
    if key.is_empty() {
        return GateOutcome::skipped(
            GateId::G25,
            "No canonical InChIKey or canonical SMILES available for deduplication",
        );
    }

    if ctx.seen_inchikeys.iter().any(|seen| seen == key) {
        return GateOutcome::fail(
            GateId::G25,
            format!(
                "Duplicate structure or mobile-H tautomer detected in cohort (InChIKey {key})"
            ),
            "Discard this duplicate/tautomer entry and propose a structurally distinct constitutional isomer or stereoisomer.",
        );
    }

    if !ctx.cohort_smiles.is_empty() {
        for peer in &ctx.cohort_smiles {
            let peer_trimmed = peer.trim();
            if peer_trimmed.is_empty()
                || peer_trimmed.len() > MAX_SMILES_BYTES
                || parse_raw_smiles(peer_trimmed).is_err()
            {
                continue;
            }
            let peer_key = if let Some(rd) = rdkit_bridge {
                rd.from_smiles(peer_trimmed)
                    .ok()
                    .and_then(|pm| pm.inchikey.or(Some(pm.canonical_smiles)))
            } else {
                fallback_dedup_key_from_smiles(peer_trimmed).or_else(|| Some(peer_trimmed.to_owned()))
            };
            if peer_key.as_deref() == Some(key) {
                return GateOutcome::fail(
                    GateId::G25,
                    format!(
                        "Candidate duplicates cohort peer '{peer_trimmed}' (identical canonical InChIKey {key}; possible Kekule or mobile-H tautomer duplicate)"
                    ),
                    "Replace the duplicate SMILES/tautomer with a structurally distinct candidate.",
                );
            }
        }
    }

    GateOutcome::pass(
        GateId::G25,
        format!("Unique canonical structure identifier ({key})"),
    )
}

// ============================================================================
// 3D Conformer ETKDGv3 + Forward NMR Shift & Karplus 3J Predictor Bridge
// ============================================================================

/// Generates an ETKDGv3/MMFF94s 3D conformer ensemble for `smiles` and runs
/// [`predict_nmr_3d_conformer_ensemble`], returning Boltzmann-averaged 3D shifts (with
/// ring-current, McConnell anisotropy, and gamma-gauche decomposition) and Karplus `3J` couplings.
#[allow(clippy::too_many_arguments)]
pub fn predict_nmr_3d_from_smiles(
    smiles: &str,
    max_confs: usize,
    seed: u32,
    solvent: Solvent,
    temperature_k: f64,
    nuclei: Vec<Nucleus3D>,
    include_couplings: bool,
    include_per_conformer: bool,
) -> Result<(ConformerEnsemble, ForwardNmr3DReport), AiError> {
    let trimmed = smiles.trim();
    if trimmed.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "predict_nmr_3d_forward".to_owned(),
            message: "`smiles` must be non-empty".to_owned(),
        });
    }
    if trimmed.len() > MAX_SMILES_BYTES {
        return Err(AiError::InvalidArgs {
            tool: "predict_nmr_3d_forward".to_owned(),
            message: format!("SMILES exceeds maximum length ({MAX_SMILES_BYTES} bytes)"),
        });
    }
    let raw = parse_raw_smiles(trimmed).map_err(|e| AiError::InvalidArgs {
        tool: "predict_nmr_3d_forward".to_owned(),
        message: format!("invalid SMILES for 3D forward NMR: {e}"),
    })?;
    let heavy_atoms = raw.atoms.iter().filter(|a| a.atomic_num != 1).count();
    if heavy_atoms > MAX_FORWARD_3D_ATOMS || raw.atoms.len() > MAX_FORWARD_3D_ATOMS {
        return Err(AiError::InvalidArgs {
            tool: "predict_nmr_3d_forward".to_owned(),
            message: format!(
                "molecule atom count ({}) exceeds 3D forward NMR limit ({MAX_FORWARD_3D_ATOMS})",
                raw.atoms.len()
            ),
        });
    }
    if raw.bonds.len() > MAX_FORWARD_3D_BONDS {
        return Err(AiError::InvalidArgs {
            tool: "predict_nmr_3d_forward".to_owned(),
            message: format!(
                "molecule bond count ({}) exceeds 3D forward NMR limit ({MAX_FORWARD_3D_BONDS})",
                raw.bonds.len()
            ),
        });
    }
    let clamped_confs = max_confs.clamp(1, MAX_FORWARD_3D_CONFORMERS);
    let ensemble = generate_conformer_ensemble(trimmed, clamped_confs, seed)
        .map_err(|e| AiError::Chemistry(format!("3D conformer generation failed: {e}")))?;

    let first = ensemble
        .conformers
        .first()
        .ok_or_else(|| AiError::Chemistry("conformer ensemble was empty".to_owned()))?;
    if first.atoms.len() > MAX_FORWARD_3D_ATOMS {
        return Err(AiError::InvalidArgs {
            tool: "predict_nmr_3d_forward".to_owned(),
            message: format!(
                "molecule atom count ({}) exceeds 3D forward NMR limit ({MAX_FORWARD_3D_ATOMS})",
                first.atoms.len()
            ),
        });
    }
    if first.bonds.len() > MAX_FORWARD_3D_BONDS {
        return Err(AiError::InvalidArgs {
            tool: "predict_nmr_3d_forward".to_owned(),
            message: format!(
                "molecule bond count ({}) exceeds 3D forward NMR limit ({MAX_FORWARD_3D_BONDS})",
                first.bonds.len()
            ),
        });
    }

    // Recover heavy-atom formal charges from RDKit (or raw SMILES fallback) when heavy-atom
    // order matches the 3D conformer heavy atoms.
    let mut formal_charges = vec![0i8; first.atoms.len()];
    let conf_heavy_indices: Vec<usize> = first
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (a.atomic_num != 1).then_some(i))
        .collect();
    let mut heavy_charges: Option<Vec<(u8, i8)>> = None;
    if let Ok(rd) = chem_rdkit_bridge::bridge()
        && let Ok(mol2d) = rd.from_smiles(trimmed)
    {
        heavy_charges = Some(
            mol2d
                .atoms
                .iter()
                .filter(|a| a.atomic_num != 1)
                .map(|a| {
                    (
                        a.atomic_num,
                        a.formal_charge.clamp(i32::from(i8::MIN), i32::from(i8::MAX)) as i8,
                    )
                })
                .collect(),
        );
    } else if let Ok(raw) = parse_raw_smiles(trimmed) {
        heavy_charges = Some(
            raw.atoms
                .iter()
                .filter(|a| a.atomic_num != 1)
                .map(|a| {
                    (
                        a.atomic_num,
                        a.formal_charge.clamp(i32::from(i8::MIN), i32::from(i8::MAX)) as i8,
                    )
                })
                .collect(),
        );
    }
    if let Some(hc) = heavy_charges
        && hc.len() == conf_heavy_indices.len()
        && hc
            .iter()
            .zip(&conf_heavy_indices)
            .all(|(&(z, _), &ci)| first.atoms[ci].atomic_num == z)
    {
        for (&(_, q), &ci) in hc.iter().zip(&conf_heavy_indices) {
            formal_charges[ci] = q;
        }
    }

    let atoms: Vec<Atom3DNode> = first
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| Atom3DNode {
            id: (a.index as u64) + 1,
            element: a.symbol.clone(),
            formal_charge: formal_charges[i],
        })
        .collect();
    let bonds: Vec<Bond3DEdge> = first
        .bonds
        .iter()
        .map(|b| Bond3DEdge {
            begin_idx: b.begin_idx,
            end_idx: b.end_idx,
            order: b.order,
        })
        .collect();
    let conformers: Vec<Conformer3DFrame> = ensemble
        .conformers
        .iter()
        .take(MAX_FORWARD_3D_CONFORMERS)
        .map(|c| Conformer3DFrame {
            coordinates_angstrom: c.atoms.iter().map(|a| [a.x, a.y, a.z]).collect(),
            boltzmann_weight: None,
            rel_energy_kcal_mol: Some(c.rel_energy_kcal),
        })
        .collect();

    let input = ForwardNmr3DInput {
        atoms,
        bonds,
        conformers,
    };
    let cfg = ForwardNmr3DConfig {
        solvent,
        temperature_k,
        nuclei,
        include_couplings,
        include_per_conformer,
    };
    let report = predict_nmr_3d_conformer_ensemble(&input, &cfg)
        .map_err(|e| AiError::Nmr(format!("3D forward NMR prediction failed: {e}")))?;

    Ok((ensemble, report))
}

/// Optimal order-statistic 1-to-1 nearest matching MAE between `observed` and `predicted` values.
fn nearest_1d_mae(observed: &[f64], predicted: &[f64]) -> Option<f64> {
    if observed.is_empty() || predicted.is_empty() {
        return None;
    }
    let mut obs: Vec<f64> = observed.iter().copied().filter(|v| v.is_finite()).collect();
    let mut pred: Vec<f64> = predicted.iter().copied().filter(|v| v.is_finite()).collect();
    if obs.is_empty() || pred.is_empty() {
        return None;
    }
    obs.sort_by(f64::total_cmp);
    pred.sort_by(f64::total_cmp);

    let mut used = vec![false; pred.len()];
    let mut total_err = 0.0_f64;
    let mut matched = 0usize;
    for &o in &obs {
        let mut best_j: Option<usize> = None;
        let mut best_d = f64::INFINITY;
        for (j, &p) in pred.iter().enumerate() {
            if used[j] {
                continue;
            }
            let d = (o - p).abs();
            if d < best_d {
                best_d = d;
                best_j = Some(j);
            }
        }
        if let Some(j) = best_j {
            used[j] = true;
            total_err += best_d;
            matched += 1;
        } else {
            // If more observed peaks than predicted signals, fall back to nearest predicted value.
            let d = pred
                .iter()
                .map(|&p| (o - p).abs())
                .fold(f64::INFINITY, f64::min);
            if d.is_finite() {
                total_err += d;
                matched += 1;
            }
        }
    }
    (matched > 0).then(|| total_err / (matched as f64))
}

/// Evaluates real 3D forward NMR agreement (`Forward3dScore`) for a candidate SMILES using
/// ETKDGv3 conformers + `nmr_dsp::forward_nmr_3d::predict_nmr_3d_conformer_ensemble`.
fn compute_candidate_forward_3d_score(
    smiles: &str,
    ctx: &GateEvalContext,
    non_solvent_1h: &[f64],
    non_solvent_13c: &[f64],
) -> Option<Forward3dScore> {
    let obs_3j: Vec<f64> = ctx
        .observed_3j_hz
        .iter()
        .copied()
        .filter(|v| v.is_finite() && *v >= 0.0)
        .collect();
    if non_solvent_1h.is_empty() && non_solvent_13c.is_empty() && obs_3j.is_empty() {
        return None;
    }
    let solvent = ctx
        .solvent
        .as_deref()
        .and_then(parse_solvent)
        .unwrap_or(Solvent::CdCl3);
    let (_, rep) = predict_nmr_3d_from_smiles(
        smiles,
        8,
        42,
        solvent,
        nmr_dsp::forward_nmr_3d::DEFAULT_TEMPERATURE_K,
        vec![Nucleus3D::H1, Nucleus3D::C13],
        !obs_3j.is_empty(),
        false,
    )
    .ok()?;

    // Group chemically equivalent predicted shifts by HOSE code so symmetric protons/carbons do
    // not over-weight nearest matching.
    let group_mean = |nucleus: Nucleus3D| -> Vec<f64> {
        let mut buckets: BTreeMap<&str, (f64, usize)> = BTreeMap::new();
        for s in &rep.shifts {
            if s.nucleus != nucleus || (nucleus == Nucleus3D::H1 && s.exchangeable) {
                continue;
            }
            let e = buckets.entry(s.hose_code.as_str()).or_insert((0.0, 0));
            e.0 += s.predicted_ppm;
            e.1 += 1;
        }
        buckets
            .into_values()
            .filter(|&(_, cnt)| cnt > 0)
            .map(|(sum, cnt)| sum / (cnt as f64))
            .collect()
    };

    let pred_1h = group_mean(Nucleus3D::H1);
    let pred_13c = group_mean(Nucleus3D::C13);
    let pred_3j: Vec<f64> = rep
        .couplings
        .iter()
        .filter(|c| c.kind == CouplingKind3D::HH && !c.exchangeable && c.j_hz.is_finite())
        .map(|c| c.j_hz)
        .collect();

    let h1_mae = nearest_1d_mae(non_solvent_1h, &pred_1h);
    let c13_mae = nearest_1d_mae(non_solvent_13c, &pred_13c);
    let j3_mae = nearest_1d_mae(&obs_3j, &pred_3j);

    let mut weighted_sum = 0.0_f64;
    let mut weight_total = 0.0_f64;
    if let Some(m) = h1_mae {
        weighted_sum += 0.45 * (-m / 0.60).exp();
        weight_total += 0.45;
    }
    if let Some(m) = c13_mae {
        weighted_sum += 0.35 * (-m / 5.0).exp();
        weight_total += 0.35;
    }
    if let Some(m) = j3_mae {
        weighted_sum += 0.45 * (-m / 2.0).exp();
        weight_total += 0.45;
    }
    if weight_total <= 0.0 {
        return None;
    }
    let score = (weighted_sum / weight_total).clamp(0.0, 1.0);
    let shift_mae_ppm = h1_mae.or(c13_mae).map(round6);
    let coupling_mae_hz = j3_mae.map(round6);

    Some(Forward3dScore {
        score: round6(score),
        shift_mae_ppm,
        coupling_mae_hz,
    })
}

// ============================================================================
// Closed-Loop Proposer -> Critic -> Verifier -> Repair CASE Engine
// ============================================================================

fn validate_unique_candidate_ids(
    candidates: &[CandidateProposal],
    round_label: &str,
) -> Result<(), AiError> {
    let mut seen_ids: BTreeSet<&str> = BTreeSet::new();
    for cand in candidates {
        let id = cand.id.trim();
        if id.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: "case_verification_loop".to_owned(),
                message: format!("{round_label} contains a candidate with an empty `id`"),
            });
        }
        if !seen_ids.insert(id) {
            return Err(AiError::InvalidArgs {
                tool: "case_verification_loop".to_owned(),
                message: format!("duplicate candidate id `{id}` in {round_label}"),
            });
        }
    }
    Ok(())
}

fn sanitize_score(opt: Option<f64>) -> Option<f64> {
    opt.filter(|s| s.is_finite()).map(|s| s.clamp(0.0, 1.0))
}

fn compare_verified_candidates(a: &VerifiedCandidateScore, b: &VerifiedCandidateScore) -> Ordering {
    a.gate_report
        .failed_count
        .cmp(&b.gate_report.failed_count)
        .then_with(|| b.gate_report.passed_count.cmp(&a.gate_report.passed_count))
        .then_with(|| {
            let sa = a.combined_score.filter(|s| s.is_finite()).unwrap_or(-1.0);
            let sb = b.combined_score.filter(|s| s.is_finite()).unwrap_or(-1.0);
            sb.total_cmp(&sa)
        })
        .then_with(|| {
            let ca = a
                .citations
                .iter()
                .filter(|c| c.support == EvidenceSupport::Contradicting)
                .count();
            let cb = b
                .citations
                .iter()
                .filter(|c| c.support == EvidenceSupport::Contradicting)
                .count();
            ca.cmp(&cb)
        })
        .then_with(|| a.id.cmp(&b.id))
}

/// Runs [`run_closed_loop_case_verification`] directly from a wire-compatible
/// [`CaseVerificationRequest`] (matching `CaseVerificationModal.tsx` 1:1).
pub fn run_case_verification_request<F>(
    req: &CaseVerificationRequest,
    repair_proposer: F,
) -> Result<CaseVerificationLoopReport, AiError>
where
    F: FnMut(&[CriticDefect], &[RepairDirective], usize) -> Vec<CandidateProposal>,
{
    if let Some(ref raw_url) = req.sidecar_url
        && !raw_url.trim().is_empty()
    {
        validate_sidecar_url(raw_url).map_err(|e| AiError::InvalidArgs {
            tool: "case_verification_loop".to_owned(),
            message: format!("invalid loopback `sidecar_url`: {e}"),
        })?;
    }

    let safe_hrms_tol = if req.hrms_ppm_tol.is_finite() && req.hrms_ppm_tol > 0.0 {
        req.hrms_ppm_tol
    } else {
        DEFAULT_HRMS_PPM_TOL
    };

    let sanitized_observed_hrms_mh = req
        .observed
        .observed_hrms_mh
        .filter(|m| m.is_finite() && *m > 0.0);

    let ctx = GateEvalContext {
        expected_net_charge: req
            .observed
            .expected_net_charge
            .unwrap_or(req.expected_net_charge),
        allow_radicals: req.observed.allow_radicals.unwrap_or(req.allow_radicals),
        allow_multi_component: req
            .observed
            .allow_multi_component
            .unwrap_or(req.allow_multi_component),
        require_defined_stereo: req
            .observed
            .require_defined_stereo
            .unwrap_or(req.require_defined_stereo),
        target_formula: req.target_formula.clone(),
        target_exact_mass_da: req.target_exact_mass_da,
        observed_hrms_mh: sanitized_observed_hrms_mh,
        hrms_ppm_tol: safe_hrms_tol,
        solvent: req.observed.solvent.clone(),
        observed_1h_ppm: req.observed.observed_1h_ppm.clone(),
        observed_13c_ppm: req.observed.observed_13c_ppm.clone(),
        observed_hsqc: req.observed.observed_hsqc.clone(),
        observed_carbon_multiplicities: req.observed.observed_carbon_multiplicities.clone(),
        observed_1h_integral_total: req.observed.observed_1h_integral_total,
        h1_integral_tolerance: req
            .observed
            .h1_integral_tolerance
            .unwrap_or(req.h1_integral_tolerance),
        observed_noesy: req.observed.observed_noesy.clone(),
        observed_3j_hz: req.observed.observed_3j_hz.clone(),
        use_forward_nmr_3d: req.use_forward_nmr_3d,
        sidecar_url: req.sidecar_url.clone(),
        cohort_smiles: Vec::new(),
        seen_inchikeys: Vec::new(),
    };

    let referee_template = CaseRefereeRequest {
        candidates: Vec::new(),
        observed_1h_ppm: req.observed.observed_1h_ppm.clone(),
        observed_13c_ppm: req.observed.observed_13c_ppm.clone(),
        observed_hsqc: req.observed.observed_hsqc.clone(),
        observed_hmbc: req.observed.observed_hmbc.clone(),
        observed_noesy: req.observed.observed_noesy.clone(),
        observed_hrms_mh: sanitized_observed_hrms_mh.or_else(|| {
            req.target_exact_mass_da
                .filter(|m| m.is_finite() && *m > 0.0)
                .map(|da| AdductMasses::for_neutral_mass(da).m_plus_h)
        }),
        hrms_tol_ppm: Some(safe_hrms_tol),
    };

    let config = CaseVerificationLoopConfig {
        max_rounds: req.max_rounds,
        target_score: req.target_score,
        min_confidence_margin: req.min_confidence_margin,
    };

    run_closed_loop_case_verification(
        req.candidates.clone(),
        &ctx,
        Some(&referee_template),
        &config,
        repair_proposer,
    )
}

/// Executes up to 4 closed-loop rounds of **Proposer -> 25-Gate Verifier -> CASE Referee ->
/// Critic -> Repair** over a cohort of `1..=64` candidate SMILES structures.
///
/// In each round:
/// 1. Evaluates all 25 orthogonal hard gates (`G01`..`G25`) with cross-round InChIKey dedup.
/// 2. Scores parseable candidates against multimodal spectral evidence via
///    [`crate::case_referee::referee_candidates`] (plus optional 3D conformer forward NMR
///    ring-current & Karplus `3J` scoring when `ctx.use_forward_nmr_3d` is enabled).
/// 3. Ranks candidates with hard-gate clearance strictly dominating spectral score.
/// 4. Generates structured [`CriticDefect`]s and concrete [`RepairDirective`]s from every
///    failed gate, every `Contradicting` spectral citation, or an unmet confidence margin.
/// 5. Stops early once a top-ranked candidate clears all hard gates and reaches
///    `config.target_score` (and `config.min_confidence_margin` over the cumulative runner-up);
///    otherwise invokes `repair_proposer(&defects, &directives, round)` for the next round.
pub fn run_closed_loop_case_verification<F>(
    initial_candidates: Vec<CandidateProposal>,
    ctx: &GateEvalContext,
    referee_template: Option<&CaseRefereeRequest>,
    config: &CaseVerificationLoopConfig,
    mut repair_proposer: F,
) -> Result<CaseVerificationLoopReport, AiError>
where
    F: FnMut(&[CriticDefect], &[RepairDirective], usize) -> Vec<CandidateProposal>,
{
    if initial_candidates.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "case_verification_loop".to_owned(),
            message: "at least 1 initial candidate is required".to_owned(),
        });
    }
    if initial_candidates.len() > MAX_COHORT_CANDIDATES {
        return Err(AiError::InvalidArgs {
            tool: "case_verification_loop".to_owned(),
            message: format!(
                "at most {MAX_COHORT_CANDIDATES} initial candidates are allowed (got {})",
                initial_candidates.len()
            ),
        });
    }
    validate_unique_candidate_ids(&initial_candidates, "initial_candidates")?;

    if let Some(ref raw_url) = ctx.sidecar_url
        && !raw_url.trim().is_empty()
    {
        validate_sidecar_url(raw_url).map_err(|e| AiError::InvalidArgs {
            tool: "case_verification_loop".to_owned(),
            message: format!("invalid loopback `sidecar_url`: {e}"),
        })?;
    }

    if config.max_rounds == 0 || config.max_rounds > MAX_REPAIR_ROUNDS {
        return Err(AiError::InvalidArgs {
            tool: "case_verification_loop".to_owned(),
            message: format!(
                "max_rounds must be in 1..={MAX_REPAIR_ROUNDS} (got {})",
                config.max_rounds
            ),
        });
    }
    if !config.target_score.is_finite() || !(0.0..=1.0).contains(&config.target_score) {
        return Err(AiError::InvalidArgs {
            tool: "case_verification_loop".to_owned(),
            message: "target_score must be finite and within 0.0..=1.0".to_owned(),
        });
    }
    if !config.min_confidence_margin.is_finite()
        || !(0.0..=1.0).contains(&config.min_confidence_margin)
    {
        return Err(AiError::InvalidArgs {
            tool: "case_verification_loop".to_owned(),
            message: "min_confidence_margin must be finite and within 0.0..=1.0".to_owned(),
        });
    }

    // Seed cross-round InChIKey deduplication pool once from `ctx.seen_inchikeys` + `ctx.cohort_smiles`.
    let mut seen_across_rounds: Vec<String> = ctx.seen_inchikeys.clone();
    if !ctx.cohort_smiles.is_empty() {
        let rdkit_bridge = rdkit_bridge_for_gates();
        for peer in &ctx.cohort_smiles {
            let peer_trimmed = peer.trim();
            if peer_trimmed.is_empty()
                || peer_trimmed.len() > MAX_SMILES_BYTES
                || parse_raw_smiles(peer_trimmed).is_err()
            {
                continue;
            }
            let peer_key = if let Some(rd) = rdkit_bridge {
                rd.from_smiles(peer_trimmed)
                    .ok()
                    .and_then(|pm| pm.inchikey.or(Some(pm.canonical_smiles)))
            } else {
                fallback_dedup_key_from_smiles(peer_trimmed).or_else(|| Some(peer_trimmed.to_owned()))
            };
            if let Some(k) = peer_key
                && !seen_across_rounds.iter().any(|s| s == &k)
            {
                seen_across_rounds.push(k);
            }
        }
    }

    let non_solvent_1h = filter_solvent_peaks(&ctx.observed_1h_ppm, ctx.solvent.as_deref(), "1H");
    let non_solvent_13c =
        filter_solvent_peaks(&ctx.observed_13c_ppm, ctx.solvent.as_deref(), "13C");
    let has_spectral_evidence = has_any_spectral_evidence(ctx, referee_template);

    let mut current_candidates = initial_candidates;
    let mut rounds: Vec<LoopRoundRecord> = Vec::with_capacity(config.max_rounds);
    let mut round_digests: Vec<RoundEvidenceDigest> = Vec::with_capacity(config.max_rounds);
    let mut best_by_id: BTreeMap<String, (usize, VerifiedCandidateScore)> = BTreeMap::new();
    let mut total_candidates_evaluated = 0usize;
    let mut total_defects_identified = 0usize;
    let mut total_directives_issued = 0usize;
    let mut stop_reason: Option<String> = None;

    for round in 1..=config.max_rounds {
        if current_candidates.len() > MAX_COHORT_CANDIDATES {
            current_candidates.truncate(MAX_COHORT_CANDIDATES);
        }
        if round > 1 {
            validate_unique_candidate_ids(&current_candidates, &format!("round {round}"))?;
        }

        // Step 1: 25-gate deterministic verification with cumulative cross-round G25 dedup.
        let mut round_ctx = ctx.clone();
        round_ctx.cohort_smiles.clear();
        round_ctx.seen_inchikeys = seen_across_rounds.clone();
        let gate_reports = evaluate_cohort_25_gates(&current_candidates, &round_ctx);
        total_candidates_evaluated += current_candidates.len();

        for rep in &gate_reports {
            let dedup_k = rep
                .inchikey
                .clone()
                .or_else(|| fallback_dedup_key_from_smiles(&rep.input_smiles))
                .or_else(|| rep.canonical_smiles.clone());
            if let Some(ref key) = dedup_k
                && !seen_across_rounds.iter().any(|s| s == key)
            {
                seen_across_rounds.push(key.clone());
            }
        }

        // Step 2: Run CASE multimodal spectral referee on parseable candidates when spectral data exists.
        let referee_scores =
            run_round_referee(&current_candidates, &gate_reports, ctx, referee_template);

        // Step 3: Assemble and deterministically rank round candidates (plus real 3D forward NMR
        // scoring when `ctx.use_forward_nmr_3d` is enabled).
        let mut round_scored: Vec<VerifiedCandidateScore> = current_candidates
            .iter()
            .zip(gate_reports)
            .map(|(cand, gate_report)| {
                let norm_id = cand.id.trim().to_owned();
                let ref_opt = referee_scores.get(&norm_id);
                let g01_ok = gate_report
                    .outcome(GateId::G01)
                    .is_some_and(|o| o.status == GateStatus::Pass);
                let forward_3d = if ctx.use_forward_nmr_3d && g01_ok {
                    compute_candidate_forward_3d_score(
                        &cand.smiles,
                        ctx,
                        &non_solvent_1h,
                        &non_solvent_13c,
                    )
                } else {
                    None
                };
                let base_score = sanitize_score(ref_opt.map(|r| r.overall_score));
                let combined_score = match (base_score, &forward_3d) {
                    (Some(base), Some(f3d)) => {
                        Some(round6((0.85 * base + 0.15 * f3d.score).clamp(0.0, 1.0)))
                    }
                    (Some(base), None) => Some(base),
                    (None, Some(f3d)) => Some(f3d.score),
                    (None, None) => None,
                };
                VerifiedCandidateScore {
                    rank: 0,
                    id: norm_id,
                    label: cand.label.clone(),
                    smiles: cand.smiles.clone(),
                    gate_report,
                    combined_score,
                    hrms: ref_opt.map(|r| r.hrms.clone()),
                    proton_1d: ref_opt.and_then(|r| r.proton_1d.clone()),
                    carbon_13c: ref_opt.and_then(|r| r.carbon_13c.clone()),
                    hsqc: ref_opt.and_then(|r| r.hsqc.clone()),
                    hmbc: ref_opt.and_then(|r| r.hmbc.clone()),
                    noesy: ref_opt.and_then(|r| r.noesy.clone()),
                    forward_3d,
                    citations: ref_opt.map(|r| r.citations.clone()).unwrap_or_default(),
                }
            })
            .collect();

        sort_and_rank_verified_candidates(&mut round_scored);

        // Preserve the strictly superior evaluation when a candidate ID is reused across rounds.
        for cand in &round_scored {
            let id_key = cand.id.trim();
            match best_by_id.get(id_key) {
                Some((_, prev))
                    if compare_verified_candidates(cand, prev) != Ordering::Less => {}
                _ => {
                    best_by_id.insert(id_key.to_owned(), (round, cand.clone()));
                }
            }
        }

        // Build cumulative deduplicated pool so early convergence & margin checks consider prior
        // rounds' runner-ups accurately.
        let cumulative_ranked = build_deduplicated_ranked_pool(&best_by_id);

        // Step 4: Critic emits structured defects and concrete repair directives.
        let (defects, directives) =
            generate_critic_feedback(&round_scored, &cumulative_ranked, config);
        total_defects_identified += defects.len();
        total_directives_issued += directives.len();

        let zero_failure_count = round_scored
            .iter()
            .filter(|c| c.gate_report.failed_count == 0)
            .count();
        let top = round_scored.first();
        round_digests.push(RoundEvidenceDigest {
            round,
            candidate_count: round_scored.len(),
            zero_failure_count,
            defect_count: defects.len(),
            directive_count: directives.len(),
            top_candidate_id: top.map(|c| c.id.clone()),
            top_combined_score: top.and_then(|c| c.combined_score),
            top_passed_gates: top.map_or(0, |c| c.gate_report.passed_count),
            top_failed_gates: top.map_or(0, |c| c.gate_report.failed_count),
        });

        let converged_reason = check_early_convergence(
            &cumulative_ranked,
            round,
            config,
            has_spectral_evidence,
        );

        rounds.push(LoopRoundRecord {
            round,
            candidates: round_scored,
            defects: defects.clone(),
            directives: directives.clone(),
        });

        if let Some(reason) = converged_reason {
            stop_reason = Some(reason);
            break;
        }

        if round == config.max_rounds {
            stop_reason = Some(format!(
                "Reached maximum of {} verification round(s).",
                config.max_rounds
            ));
            break;
        }

        if directives.is_empty() {
            stop_reason = Some(format!(
                "Stopped after round {round}: no repair directives remaining."
            ));
            break;
        }

        let next_candidates = repair_proposer(&defects, &directives, round);
        if next_candidates.is_empty() {
            stop_reason = Some(format!(
                "Stopped after round {round}: repair proposer returned no new candidates."
            ));
            break;
        }
        current_candidates = next_candidates;
    }

    // Build final ranked candidate pool deduplicated by canonical InChIKey / canonical SMILES.
    let ranked_candidates = build_deduplicated_ranked_pool(&best_by_id);

    let winning_candidate_id = ranked_candidates.first().map(|c| c.id.clone());
    let winning_round = winning_candidate_id
        .as_deref()
        .and_then(|id| best_by_id.get(id.trim()).map(|(r, _)| *r));

    let evidence_trail = EvidenceTrail {
        rounds_executed: rounds.len(),
        total_candidates_evaluated,
        total_defects_identified,
        total_directives_issued,
        winning_candidate_id,
        winning_round,
        round_digests,
    };

    let mut report = CaseVerificationLoopReport {
        rounds,
        ranked_candidates,
        stop_reason,
        evidence_trail,
        markdown_summary: String::new(),
    };
    report.markdown_summary = format_verification_markdown(&report);
    Ok(report)
}

fn build_deduplicated_ranked_pool(
    best_by_id: &BTreeMap<String, (usize, VerifiedCandidateScore)>,
) -> Vec<VerifiedCandidateScore> {
    let mut pool: Vec<VerifiedCandidateScore> =
        best_by_id.values().map(|(_, c)| c.clone()).collect();
    sort_and_rank_verified_candidates(&mut pool);
    let mut seen_keys: BTreeSet<String> = BTreeSet::new();
    let mut deduped = Vec::with_capacity(pool.len());
    for cand in pool {
        let key_opt = cand
            .gate_report
            .inchikey
            .clone()
            .or_else(|| fallback_dedup_key_from_smiles(&cand.smiles))
            .or_else(|| cand.gate_report.canonical_smiles.clone())
            .filter(|k| !k.is_empty());
        if let Some(key) = key_opt
            && !seen_keys.insert(key)
        {
            continue;
        }
        deduped.push(cand);
    }
    for (i, cand) in deduped.iter_mut().enumerate() {
        cand.rank = i + 1;
    }
    deduped
}

fn has_any_spectral_evidence(
    ctx: &GateEvalContext,
    template: Option<&CaseRefereeRequest>,
) -> bool {
    let has_ctx_3j = ctx.use_forward_nmr_3d
        && ctx
            .observed_3j_hz
            .iter()
            .any(|v| v.is_finite() && *v >= 0.0);
    if let Some(t) = template {
        t.observed_hrms_mh
            .is_some_and(|m| m.is_finite() && m > 0.0)
            || !t.observed_1h_ppm.is_empty()
            || !t.observed_13c_ppm.is_empty()
            || !t.observed_hsqc.is_empty()
            || !t.observed_hmbc.is_empty()
            || !t.observed_noesy.is_empty()
            || has_ctx_3j
    } else {
        ctx.observed_hrms_mh
            .is_some_and(|m| m.is_finite() && m > 0.0)
            || ctx
                .target_exact_mass_da
                .is_some_and(|m| m.is_finite() && m > 0.0)
            || !ctx.observed_1h_ppm.is_empty()
            || !ctx.observed_13c_ppm.is_empty()
            || !ctx.observed_hsqc.is_empty()
            || !ctx.observed_noesy.is_empty()
            || has_ctx_3j
    }
}

fn run_round_referee(
    candidates: &[CandidateProposal],
    gate_reports: &[Gate25Report],
    ctx: &GateEvalContext,
    template: Option<&CaseRefereeRequest>,
) -> BTreeMap<String, crate::case_referee::CandidateScore> {
    let safe_ctx_tol = if ctx.hrms_ppm_tol.is_finite() && ctx.hrms_ppm_tol > 0.0 {
        ctx.hrms_ppm_tol
    } else {
        DEFAULT_HRMS_PPM_TOL
    };

    let mut base_req = match template {
        Some(t) => {
            let mut cloned = t.clone();
            cloned.observed_hrms_mh = cloned
                .observed_hrms_mh
                .filter(|m| m.is_finite() && *m > 0.0);
            cloned.hrms_tol_ppm = Some(
                cloned
                    .hrms_tol_ppm
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .unwrap_or(safe_ctx_tol),
            );
            cloned
        }
        None => CaseRefereeRequest {
            candidates: Vec::new(),
            observed_1h_ppm: ctx.observed_1h_ppm.clone(),
            observed_13c_ppm: ctx.observed_13c_ppm.clone(),
            observed_hsqc: ctx.observed_hsqc.clone(),
            observed_hmbc: Vec::new(),
            observed_noesy: ctx.observed_noesy.clone(),
            observed_hrms_mh: ctx
                .observed_hrms_mh
                .filter(|m| m.is_finite() && *m > 0.0)
                .or_else(|| {
                    ctx.target_exact_mass_da
                        .filter(|m| m.is_finite() && *m > 0.0)
                        .map(|da| AdductMasses::for_neutral_mass(da).m_plus_h)
                }),
            hrms_tol_ppm: Some(safe_ctx_tol),
        },
    };

    let has_any_evidence = base_req.observed_hrms_mh.is_some()
        || !base_req.observed_1h_ppm.is_empty()
        || !base_req.observed_13c_ppm.is_empty()
        || !base_req.observed_hsqc.is_empty()
        || !base_req.observed_hmbc.is_empty()
        || !base_req.observed_noesy.is_empty();
    if !has_any_evidence {
        return BTreeMap::new();
    }

    // Only submit candidates that parse in scene_from_smiles so one malformed SMILES does not
    // abort spectral scoring for the rest of the cohort.
    let mut ref_candidates = Vec::new();
    for (cand, rep) in candidates.iter().zip(gate_reports) {
        let g01_ok = rep
            .outcome(GateId::G01)
            .is_some_and(|o| o.status == GateStatus::Pass);
        if g01_ok && scene_from_smiles(&cand.smiles, DEFAULT_STYLE_ID, DEFAULT_BOND_LEN_PT).is_some()
        {
            ref_candidates.push(CaseCandidate {
                id: cand.id.trim().to_owned(),
                label: cand.label.clone(),
                smiles: cand.smiles.clone(),
                noe_distances_3d: cand.noe_distances_3d.clone(),
            });
        }
    }

    if ref_candidates.is_empty() {
        return BTreeMap::new();
    }

    base_req.candidates = ref_candidates;
    match referee_candidates(&base_req) {
        Ok(report) => report
            .ranked_candidates
            .into_iter()
            .map(|cs| (cs.id.trim().to_owned(), cs))
            .collect(),
        Err(_) => BTreeMap::new(),
    }
}

fn sort_and_rank_verified_candidates(candidates: &mut [VerifiedCandidateScore]) {
    candidates.sort_by(compare_verified_candidates);
    for (i, cand) in candidates.iter_mut().enumerate() {
        cand.rank = i + 1;
    }
}

fn generate_critic_feedback(
    candidates: &[VerifiedCandidateScore],
    cumulative_ranked: &[VerifiedCandidateScore],
    config: &CaseVerificationLoopConfig,
) -> (Vec<CriticDefect>, Vec<RepairDirective>) {
    let mut defects = Vec::new();
    let mut directives = Vec::new();

    for cand in candidates {
        let mut emitted_for_cand = false;

        for outcome in cand.gate_report.failed_gates() {
            emitted_for_cand = true;
            defects.push(CriticDefect {
                candidate_id: cand.id.clone(),
                gate_id: Some(outcome.gate_id),
                summary: format!(
                    "{} ({}): {}",
                    outcome.gate_id, outcome.name, outcome.message
                ),
            });
            let instruction = outcome.remediation.clone().unwrap_or_else(|| {
                format!(
                    "Resolve {} ({}) failure on candidate '{}'.",
                    outcome.gate_id, outcome.name, cand.label
                )
            });
            directives.push(RepairDirective {
                candidate_id: cand.id.clone(),
                gate_id: Some(outcome.gate_id),
                instruction,
            });
        }

        for cit in cand
            .citations
            .iter()
            .filter(|c| c.support == EvidenceSupport::Contradicting)
        {
            emitted_for_cand = true;
            defects.push(CriticDefect {
                candidate_id: cand.id.clone(),
                gate_id: None,
                summary: format!("{}: {}", cit.tag, cit.detail),
            });
            directives.push(RepairDirective {
                candidate_id: cand.id.clone(),
                gate_id: None,
                instruction: spectral_repair_instruction(cit),
            });
        }

        // If a candidate cleared all hard gates with no explicit contradicting citations, yet its
        // composite spectral agreement remains below `config.target_score`, emit a spectral
        // refinement directive pointing at the largest shift/cardinality residual.
        if !emitted_for_cand
            && let Some(score) = cand.combined_score
            && score < config.target_score
        {
            let mut residual_notes = Vec::new();
            if let Some(ref h1) = cand.proton_1d {
                residual_notes.push(format!(
                    "1H MAE {:.2} ppm ({}/{} obs vs {} pred)",
                    h1.mae_ppm, h1.matched_count, h1.observed_count, h1.predicted_signal_count
                ));
            }
            if let Some(ref c13) = cand.carbon_13c {
                residual_notes.push(format!(
                    "13C MAE {:.1} ppm ({}/{} obs vs {} pred)",
                    c13.mae_ppm, c13.matched_count, c13.observed_count, c13.predicted_signal_count
                ));
            }
            let detail = if residual_notes.is_empty() {
                format!(
                    "Composite spectral score {score:.2} is below target {:.2}",
                    config.target_score
                )
            } else {
                format!(
                    "Composite spectral score {score:.2} is below target {:.2} ({})",
                    config.target_score,
                    residual_notes.join("; ")
                )
            };
            defects.push(CriticDefect {
                candidate_id: cand.id.clone(),
                gate_id: None,
                summary: detail,
            });
            directives.push(RepairDirective {
                candidate_id: cand.id.clone(),
                gate_id: None,
                instruction: format!(
                    "Propose an alternative regioisomer or stereoisomer of '{}' to improve 1H/13C/2D shift agreement above {:.2}.",
                    cand.label, config.target_score
                ),
            });
        }
    }

    // Prevent deadlock when top two 0-failure candidates both exceed `target_score` but their
    // score separation is smaller than `config.min_confidence_margin`: emit a disambiguation
    // directive so `repair_proposer` can propose differentiating isomers or refined stereoisomers.
    if config.min_confidence_margin > 0.0
        && let (Some(best), Some(runner_up)) = (cumulative_ranked.first(), cumulative_ranked.get(1))
        && best.gate_report.failed_count == 0
        && runner_up.gate_report.failed_count == 0
        && let (Some(s1), Some(s2)) = (best.combined_score, runner_up.combined_score)
        && (s1 - s2) < config.min_confidence_margin
    {
        let gap = s1 - s2;
        defects.push(CriticDefect {
            candidate_id: best.id.clone(),
            gate_id: None,
            summary: format!(
                "Top candidate '{}' ({s1:.3}) leads runner-up '{}' ({s2:.3}) by only {gap:.3} (< min_confidence_margin {:.3})",
                best.label, runner_up.label, config.min_confidence_margin
            ),
        });
        directives.push(RepairDirective {
            candidate_id: best.id.clone(),
            gate_id: None,
            instruction: format!(
                "Disambiguate top candidate '{}' from close runner-up '{}' (score gap {gap:.3} < required margin {:.3}) by proposing higher-scoring regioisomers, stereoisomers, or 3D-refined structures.",
                best.label, runner_up.label, config.min_confidence_margin
            ),
        });
    }

    (defects, directives)
}

fn spectral_repair_instruction(cit: &EvidenceCitation) -> String {
    match cit.kind {
        EvidenceKind::Hrms => format!(
            "Adjust molecular formula to satisfy exact-mass evidence: {}",
            cit.detail
        ),
        EvidenceKind::Proton1D => format!(
            "Modify proton chemical environments to resolve 1H shift mismatch: {}",
            cit.detail
        ),
        EvidenceKind::Carbon1D => format!(
            "Modify carbon connectivity or substituents to resolve 13C shift mismatch: {}",
            cit.detail
        ),
        EvidenceKind::Hsqc => format!(
            "Adjust CH/CH2/CH3 connectivity to satisfy HSQC correlation: {}",
            cit.detail
        ),
        EvidenceKind::Hmbc => format!(
            "Reconnect correlated fragments within 2-3 covalent bonds to satisfy HMBC cross-peak: {}",
            cit.detail
        ),
        EvidenceKind::Noesy => format!(
            "Invert or adjust stereochemistry/diastereomer geometry to satisfy through-space NOESY distance: {}",
            cit.detail
        ),
    }
}

fn check_early_convergence(
    cumulative_ranked: &[VerifiedCandidateScore],
    round: usize,
    config: &CaseVerificationLoopConfig,
    has_spectral_evidence: bool,
) -> Option<String> {
    let best = cumulative_ranked.first()?;
    if best.gate_report.failed_count > 0 {
        return None;
    }

    let margin_ok = match cumulative_ranked.get(1) {
        Some(runner_up) if runner_up.gate_report.failed_count == 0 => {
            match (best.combined_score, runner_up.combined_score) {
                (Some(s1), Some(s2)) => (s1 - s2) >= config.min_confidence_margin,
                _ => config.min_confidence_margin <= 0.0,
            }
        }
        _ => true,
    };
    if !margin_ok {
        return None;
    }

    match best.combined_score {
        Some(score) if score >= config.target_score => {
            if best.gate_report.all_25_passed() {
                Some(format!(
                    "Converged in round {round}: '{}' passed 25/25 gates with spectral score {:.2} (>= target {:.2}).",
                    best.label, score, config.target_score
                ))
            } else {
                Some(format!(
                    "Converged in round {round}: '{}' cleared all active gates ({}/25 passed, 0 failed) with spectral score {:.2} (>= target {:.2}).",
                    best.label, best.gate_report.passed_count, score, config.target_score
                ))
            }
        }
        None if !has_spectral_evidence => {
            if best.gate_report.all_25_passed() {
                Some(format!(
                    "Converged in round {round}: '{}' passed 25/25 deterministic gates.",
                    best.label
                ))
            } else {
                Some(format!(
                    "Converged in round {round}: '{}' cleared all active deterministic gates ({}/25 passed, 0 failed).",
                    best.label, best.gate_report.passed_count
                ))
            }
        }
        // When spectral evidence was supplied but `combined_score` is None (e.g. referee could not
        // score this candidate), never silently converge!
        None | Some(_) => None,
    }
}

/// Escapes `\`, `|`, and collapses line breaks so untrusted candidate labels or messages never
/// corrupt Markdown tables or inject unexpected block markup.
fn escape_md_cell(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '|' => out.push_str("\\|"),
            '\r' | '\n' => out.push(' '),
            _ => out.push(ch),
        }
    }
    out
}

/// Escapes backticks and line breaks for inline code spans in Markdown.
fn escape_md_inline_code(raw: &str) -> String {
    raw.replace(['\r', '\n'], " ").replace('`', "'")
}

/// Formats a clean, publication-ready Markdown audit summary (with zero em dashes) for a
/// [`CaseVerificationLoopReport`].
#[must_use]
pub fn format_verification_markdown(report: &CaseVerificationLoopReport) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "### BondSmith 25-Gate CASE Verification Audit");

    if let Some(top) = report.ranked_candidates.first() {
        let score_str = top
            .combined_score
            .map_or_else(|| "n/a".to_owned(), |s| format!("{:.1}%", s * 100.0));
        let _ = writeln!(
            md,
            "**Top candidate (#1):** `{}` (`{}`) - {}/{} gates passed ({} failed, {} skipped), spectral score **{}**",
            escape_md_inline_code(&top.label),
            escape_md_inline_code(&top.smiles),
            top.gate_report.passed_count,
            TOTAL_GATES,
            top.gate_report.failed_count,
            top.gate_report.skipped_count,
            score_str
        );
    } else {
        let _ = writeln!(md, "_No candidates evaluated._");
    }

    if let Some(ref reason) = report.stop_reason {
        let _ = writeln!(md, "**Stop reason:** {}", escape_md_cell(reason));
    }

    let _ = writeln!(md);
    let _ = writeln!(
        md,
        "| Rank | Candidate | Formula | Passed | Failed | Skipped | Spectral Score | Contradictions |"
    );
    let _ = writeln!(md, "|---:|---|---|---:|---:|---:|---:|---:|");

    for cand in &report.ranked_candidates {
        let formula = escape_md_cell(cand.gate_report.formula.as_deref().unwrap_or("-"));
        let score_cell = cand
            .combined_score
            .map_or_else(|| "-".to_owned(), |s| format!("{:.1}%", s * 100.0));
        let contradictions = cand
            .citations
            .iter()
            .filter(|c| c.support == EvidenceSupport::Contradicting)
            .count();
        let _ = writeln!(
            md,
            "| {} | {} | {} | {}/{} | {} | {} | {} | {} |",
            cand.rank,
            escape_md_cell(&cand.label),
            formula,
            cand.gate_report.passed_count,
            TOTAL_GATES,
            cand.gate_report.failed_count,
            cand.gate_report.skipped_count,
            score_cell,
            contradictions
        );
    }

    if !report.rounds.is_empty() {
        let _ = writeln!(md);
        let _ = writeln!(md, "#### Closed-Loop Repair Timeline");
        for rec in &report.rounds {
            let cleared = rec
                .candidates
                .iter()
                .filter(|c| c.gate_report.failed_count == 0)
                .count();
            let _ = writeln!(
                md,
                "- **Round {}:** {} candidate(s), {} cleared all hard gates, {} critic defect(s), {} repair directive(s)",
                rec.round,
                rec.candidates.len(),
                cleared,
                rec.defects.len(),
                rec.directives.len()
            );
            for dir in rec.directives.iter().take(4) {
                let tag = dir
                    .gate_id
                    .map_or_else(|| "Spectral".to_owned(), |g| g.as_str().to_owned());
                let _ = writeln!(
                    md,
                    "  - [{tag}] `{}`: {}",
                    escape_md_inline_code(&dir.candidate_id),
                    escape_md_cell(&dir.instruction)
                );
            }
        }
    }

    if let Some(top) = report.ranked_candidates.first() {
        let supporting: Vec<&EvidenceCitation> = top
            .citations
            .iter()
            .filter(|c| c.support == EvidenceSupport::Supporting)
            .take(6)
            .collect();
        if !supporting.is_empty() {
            let _ = writeln!(md);
            let _ = writeln!(
                md,
                "#### Key Supporting Evidence ({})",
                escape_md_cell(&top.label)
            );
            for cit in supporting {
                let _ = writeln!(
                    md,
                    "- {}: {}",
                    escape_md_cell(&cit.tag),
                    escape_md_cell(&cit.detail)
                );
            }
        }
    }

    md
}

#[inline]
fn round6(v: f64) -> f64 {
    if !v.is_finite() {
        return 0.0;
    }
    let out = (v * 1_000_000.0).round() / 1_000_000.0;
    if out.is_finite() { out } else { v }
}

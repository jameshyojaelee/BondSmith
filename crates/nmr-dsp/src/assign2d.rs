//! Deterministic, graph-consistent **Joint 1D + 2D (`HSQC`/`COSY`/`HMBC`/`NOESY`/`ROESY`)
//! + 3D-Conformer Assignment & Structure Verification Engine**.
//!
//! Builds on [`crate::predict::predict_nmr_1d`] to jointly assign 1D ¹H/¹³C resonances and
//! 2D heteronuclear/homonuclear cross-peaks onto a molecular graph, validate through-bond
//! (`1J`/`2J`/`3J`/`4J`) and through-space (`r^-6` Boltzmann-averaged 3D NOE) constraints,
//! and rank candidate regioisomers and diastereomers with explicit distinguishing evidence.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use serde::{Deserialize, Serialize};

use crate::multiplet::Multiplet1D;
use crate::predict::{NmrPredictionReport, PredictMolecule, PredictedShift, predict_nmr_1d};

// ============================================================================
// Public Input Types
// ============================================================================

/// Distance-calibrated through-space NOE / ROE cross-peak intensity class.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoeIntensityClass {
    /// Strong NOE/ROE cross-peak (typical effective distance `< 3.2 Å`).
    Strong,
    /// Medium NOE/ROE cross-peak (typical effective distance `< 4.2 Å`).
    Medium,
    /// Weak NOE/ROE cross-peak (typical effective distance `< 5.2 Å`).
    Weak,
}

impl NoeIntensityClass {
    /// Upper effective distance threshold (Å) considered satisfied for this intensity class.
    #[must_use]
    pub const fn max_satisfied_angstrom(self) -> f64 {
        match self {
            Self::Strong => 3.2,
            Self::Medium => 4.2,
            Self::Weak => 5.2,
        }
    }

    #[must_use]
    const fn label(self) -> &'static str {
        match self {
            Self::Strong => "strong",
            Self::Medium => "medium",
            Self::Weak => "weak",
        }
    }
}

/// 2D NMR correlation experiment classification.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Experiment2DKind {
    /// One-bond `1J(C,H)` HSQC correlation (`f2 = 1H`, `f1 = 13C`).
    ///
    /// For multiplicity-edited HSQC, set `is_ch2: Some(true)` for `CH2` or
    /// `is_ch2: Some(false)` for `CH`/`CH3`, or leave `is_ch2: None` and encode
    /// inverted `CH2` peaks via [`CrossPeakObs2D::is_negative`].
    Hsqc {
        /// Optional explicit multiplicity-edited `CH2` classification.
        is_ch2: Option<bool>,
    },
    /// Homonuclear `2J/3J(H,H)` COSY correlation (`f2 = 1H`, `f1 = 1H`).
    Cosy,
    /// Long-range `2J/3J(C,H)` HMBC correlation (`f2 = 1H`, `f1 = 13C`).
    Hmbc,
    /// Through-space NOESY correlation (`f2 = 1H`, `f1 = 1H`).
    Noesy {
        /// Intensity class calibrated to an effective inter-proton distance range.
        intensity_class: NoeIntensityClass,
    },
    /// Rotating-frame ROESY through-space correlation (`f2 = 1H`, `f1 = 1H`).
    Roesy {
        /// Intensity class calibrated to an effective inter-proton distance range.
        intensity_class: NoeIntensityClass,
    },
}

impl Experiment2DKind {
    #[must_use]
    fn short_name(self) -> &'static str {
        match self {
            Self::Hsqc { .. } => "HSQC",
            Self::Cosy => "COSY",
            Self::Hmbc => "HMBC",
            Self::Noesy { .. } => "NOESY",
            Self::Roesy { .. } => "ROESY",
        }
    }

    #[must_use]
    fn noe_intensity_class(self) -> Option<NoeIntensityClass> {
        match self {
            Self::Noesy { intensity_class } | Self::Roesy { intensity_class } => {
                Some(intensity_class)
            }
            Self::Hsqc { .. } | Self::Cosy | Self::Hmbc => None,
        }
    }
}

/// Observed 1D ¹H NMR resonance.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProtonSignalObs1D {
    /// Stable caller-assigned signal identifier (e.g. `"H1"`).
    pub id: String,
    /// Observed ¹H chemical shift (ppm).
    pub ppm: f64,
    /// Optional calibrated proton integral count (e.g. `1.0`, `2.0`, `3.0`).
    #[serde(default)]
    pub integral_h: Option<f64>,
    /// Optional first-order multiplicity string (`"s"`, `"d"`, `"t"`, `"q"`, `"dd"`, `"m"`).
    #[serde(default)]
    pub multiplicity: Option<String>,
}

impl From<&Multiplet1D> for ProtonSignalObs1D {
    fn from(m: &Multiplet1D) -> Self {
        Self {
            id: m.id.clone(),
            ppm: m.ppm_center,
            integral_h: m.normalized_h,
            multiplicity: (!m.multiplicity.trim().is_empty()).then(|| m.multiplicity.clone()),
        }
    }
}

/// Observed 1D ¹³C NMR resonance (standard proton-decoupled or DEPT-135/APT).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CarbonSignalObs1D {
    /// Stable caller-assigned signal identifier (e.g. `"C1"`).
    pub id: String,
    /// Observed ¹³C chemical shift (ppm).
    pub ppm: f64,
    /// Optional attached proton count hint (`0` = C, `1` = CH, `2` = CH2, `3` = CH3).
    #[serde(default)]
    pub h_count_hint: Option<u8>,
    /// Optional DEPT-135 / APT polarity (`Some(true)` = CH2, `Some(false)` = CH/CH3).
    #[serde(default)]
    pub is_ch2: Option<bool>,
}

impl CarbonSignalObs1D {
    /// Construct a [`CarbonSignalObs1D`] from a picked 1D [`Multiplet1D`].
    #[must_use]
    pub fn from_multiplet_1d(m: &Multiplet1D, is_dept135: bool) -> Self {
        let is_ch2 = if is_dept135 {
            let low = m.multiplicity.to_ascii_lowercase();
            Some(m.raw_area < 0.0 || low.contains("inv") || low.contains("neg"))
        } else {
            None
        };
        Self {
            id: m.id.clone(),
            ppm: m.ppm_center,
            h_count_hint: None,
            is_ch2,
        }
    }
}

/// Single observed 2D NMR cross-peak (`f2` = direct dimension, `f1` = indirect dimension).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CrossPeakObs2D {
    /// Stable caller-assigned cross-peak identifier (e.g. `"HSQC_1"`, `"HMBC_3"`).
    pub id: String,
    /// 2D experiment kind (`HSQC`, `COSY`, `HMBC`, `NOESY`, `ROESY`).
    pub kind: Experiment2DKind,
    /// Direct dimension (`F2`) chemical shift in ppm (¹H for HSQC/COSY/HMBC/NOESY/ROESY).
    pub f2_ppm: f64,
    /// Indirect dimension (`F1`) chemical shift in ppm (¹³C for HSQC/HMBC; ¹H for COSY/NOESY/ROESY).
    pub f1_ppm: f64,
    /// Peak magnitude / relative intensity (non-negative or signed).
    pub intensity: f64,
    /// Phase sign flag: `true` marks an inverted / negative peak (e.g. `CH2` in multiplicity-edited HSQC).
    pub is_negative: bool,
}

/// Effective 3D inter-atomic distance (Å) derived from a Boltzmann `r^-6` conformer ensemble.
///
/// Atom IDs may reference either heavy-atom IDs (the proton-bearing carbon/heteroatom) or
/// explicit `"H"` atom IDs present in [`PredictMolecule::atoms`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NoeDistance3D {
    /// First atom ID in the pair.
    pub atom_a: u64,
    /// Second atom ID in the pair.
    pub atom_b: u64,
    /// Boltzmann `r^-6`-averaged effective inter-proton distance in Ångströms.
    pub effective_dist_angstrom: f64,
}

/// Canonical prochiral / diastereotopic proton identifier combining a heavy-atom ID with an
/// optional stereospecific proton slot (e.g. `a_4:H_ax`, `a_4:H_eq`, `a_4:H_proR`, `a_4:H_proS`).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct ProtonSiteKey {
    /// Heavy-atom identifier (or explicit `"H"` atom ID prior to graph resolution).
    pub atom_id: u64,
    /// Optional stereospecific proton slot (`"H_ax"`, `"H_eq"`, `"H_proR"`, `"H_proS"`, etc.).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub h_slot: Option<String>,
}

impl ProtonSiteKey {
    /// Construct a heavy-atom-only key (`h_slot = None`).
    #[must_use]
    pub const fn heavy(atom_id: u64) -> Self {
        Self {
            atom_id,
            h_slot: None,
        }
    }

    /// Construct an explicit prochiral proton key (`atom_id` + `h_slot`).
    #[must_use]
    pub fn with_slot(atom_id: u64, h_slot: impl Into<String>) -> Self {
        let trimmed = h_slot.into().trim().to_string();
        Self {
            atom_id,
            h_slot: (!trimmed.is_empty()).then_some(trimmed),
        }
    }

    /// Parse `"a_4:H_ax"`, `"4:H_proR"`, `"a_4"`, or `"4"` into a [`ProtonSiteKey`].
    #[must_use]
    pub fn parse(raw: &str) -> Option<Self> {
        let s = raw.trim();
        if s.is_empty() {
            return None;
        }
        let (atom_part, slot_part) = match s.split_once(':') {
            Some((a, sl)) => (a.trim(), Some(sl.trim())),
            None => (s, None),
        };
        let num_str = atom_part
            .strip_prefix("a_")
            .or_else(|| atom_part.strip_prefix("A_"))
            .unwrap_or(atom_part);
        let atom_id: u64 = num_str.parse().ok()?;
        let h_slot = slot_part
            .filter(|sl| !sl.is_empty())
            .map(ToOwned::to_owned);
        Some(Self { atom_id, h_slot })
    }

    /// Format as `"a_<id>:<slot>"` or `"a_<id>"`.
    #[must_use]
    pub fn canonical_tag(&self) -> String {
        match &self.h_slot {
            Some(sl) => format!("a_{}:{sl}", self.atom_id),
            None => format!("a_{}", self.atom_id),
        }
    }
}

/// Explicit-proton-aware 3D NOE/ROE distance constraint preserving distinct prochiral proton
/// keys (`H_ax` vs `H_eq`, `H_proR` vs `H_proS`) without collapsing onto a single carbon ID.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NoeDistanceConstraint {
    /// First proton (or heavy-atom) site.
    pub site_a: ProtonSiteKey,
    /// Second proton (or heavy-atom) site.
    pub site_b: ProtonSiteKey,
    /// Boltzmann `r^-6`-averaged effective inter-proton distance in Ångströms.
    pub effective_dist_angstrom: f64,
}

impl NoeDistanceConstraint {
    /// Construct a [`NoeDistanceConstraint`] from two [`ProtonSiteKey`]s.
    #[must_use]
    pub const fn new(
        site_a: ProtonSiteKey,
        site_b: ProtonSiteKey,
        effective_dist_angstrom: f64,
    ) -> Self {
        Self {
            site_a,
            site_b,
            effective_dist_angstrom,
        }
    }

    /// Parse string tags (e.g. `"a_1"`, `"a_4:H_ax"`) into a [`NoeDistanceConstraint`].
    #[must_use]
    pub fn from_tags(
        tag_a: &str,
        tag_b: &str,
        effective_dist_angstrom: f64,
    ) -> Option<Self> {
        Some(Self {
            site_a: ProtonSiteKey::parse(tag_a)?,
            site_b: ProtonSiteKey::parse(tag_b)?,
            effective_dist_angstrom,
        })
    }
}

impl From<&NoeDistance3D> for NoeDistanceConstraint {
    fn from(d: &NoeDistance3D) -> Self {
        Self {
            site_a: ProtonSiteKey::heavy(d.atom_a),
            site_b: ProtonSiteKey::heavy(d.atom_b),
            effective_dist_angstrom: d.effective_dist_angstrom,
        }
    }
}

/// 3D vicinal torsion angle constraint (`H–C–C–H` for `3J` COSY or `H–C–C–C`/`H–C–X–C` for `3J` HMBC)
/// used for Karplus $^3J(\phi)$ transfer attenuation and $\phi \approx 90^\circ$ missing-peak gating.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DihedralConstraint {
    /// First site (`H` site for COSY or HMBC).
    pub site_a: ProtonSiteKey,
    /// Second site (`H` site for COSY, or `13C` heavy-atom site for HMBC).
    pub site_b: ProtonSiteKey,
    /// Torsion angle $\phi$ in degrees (signed or unsigned; folded to `[0°, 180°]`).
    pub dihedral_deg: f64,
}

/// Explicitly reported missing / absent 2D `COSY` or `HMBC` correlation used to test Karplus
/// $\phi \approx 90^\circ$ ($\pm 15^\circ$) dihedral nulls vs antiperiplanar contradictions.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AbsentCorrelationObs2D {
    /// Stable caller-assigned identifier (e.g. `"ABSENT_COSY_1_4eq"`).
    pub id: String,
    /// 2D experiment kind (`Experiment2DKind::Cosy` or `Experiment2DKind::Hmbc`).
    pub kind: Experiment2DKind,
    /// Direct-dimension (`F2`, ¹H) chemical shift in ppm.
    pub f2_ppm: f64,
    /// Indirect-dimension (`F1`, ¹H for COSY or ¹³C for HMBC) chemical shift in ppm.
    pub f1_ppm: f64,
}

/// Supplementary stereochemical 3D physics constraints (explicit prochiral proton NOEs + Karplus
/// $^3J(\phi)$ torsion angles + optional absent 2D correlations) for
/// [`solve_joint_1d_2d_with_physics`] and [`rank_candidate_structures_with_physics`].
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StereoPhysics2DInput {
    /// Explicit-proton-keyed 3D NOE/ROE distances (`a_4:H_ax` vs `a_4:H_eq`).
    #[serde(default)]
    pub explicit_noe_constraints: Vec<NoeDistanceConstraint>,
    /// Vicinal 3D dihedral angles for Karplus $^3J(\phi)$ attenuation and $90^\circ$ null gating.
    #[serde(default)]
    pub dihedral_constraints: Vec<DihedralConstraint>,
    /// Explicitly absent `COSY`/`HMBC` cross-peaks audited against Karplus $^3J(\phi)$.
    #[serde(default)]
    pub absent_correlations_2d: Vec<AbsentCorrelationObs2D>,
}

/// Stereo-physics-aware candidate molecular structure input for [`rank_candidate_structures_with_physics`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StereoCandidateStructureInput {
    /// Stable caller-supplied candidate identifier.
    pub id: String,
    /// Human-readable candidate name.
    pub name: String,
    /// Candidate molecular graph.
    pub molecule: PredictMolecule,
    /// Candidate-specific explicit-proton NOEs, Karplus dihedrals, and absent-peak constraints.
    #[serde(default)]
    pub physics: StereoPhysics2DInput,
}

/// Combined 1D + 2D + 3D-conformer NMR experimental dataset for joint assignment and scoring.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct JointNmrDataset {
    /// Observed 1D ¹H NMR signals (optional; proton anchors are also extracted from 2D peaks).
    #[serde(default)]
    pub proton_1d: Vec<ProtonSignalObs1D>,
    /// Observed 1D ¹³C NMR signals (optional; carbon anchors are also extracted from HSQC/HMBC).
    #[serde(default)]
    pub carbon_1d: Vec<CarbonSignalObs1D>,
    /// Observed 2D cross-peaks across `HSQC`, `COSY`, `HMBC`, `NOESY`, and `ROESY`.
    #[serde(default)]
    pub cross_peaks_2d: Vec<CrossPeakObs2D>,
    /// Boltzmann `r^-6` 3D conformer distances used when calling [`solve_joint_1d_2d_assignment`]
    /// directly on a single structure (overridden by [`CandidateStructureInput::noe_distances_3d`]
    /// when non-empty in [`rank_candidate_structures`]).
    #[serde(default)]
    pub noe_distances_3d: Vec<NoeDistance3D>,
    /// Explicitly indicate that HSQC peaks are multiplicity-edited (`is_negative == true` for `CH2`,
    /// `is_negative == false` for `CH`/`CH3`). Automatically inferred if any HSQC peak carries
    /// `is_negative == true` or `is_ch2: Some(_)`.
    #[serde(default)]
    pub hsqc_multiplicity_edited: bool,
}

// ============================================================================
// Public Output Types
// ============================================================================

/// Per-atom joint 1D + 2D NMR chemical shift assignment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct JointAtomAssignment {
    /// Heavy-atom identifier from [`PredictMolecule::atoms`].
    pub atom_id: u64,
    /// Element symbol (e.g. `"C"`, `"O"`, `"N"`).
    pub element: String,
    /// Attached proton count (`0` = quaternary, `1` = CH/OH/NH, `2` = CH2, `3` = CH3).
    pub h_count: u8,
    /// Canonical topological equivalence group ID from [`predict_nmr_1d`].
    pub equivalent_group: u32,
    /// Human-readable chemical environment description.
    pub environment: String,
    /// Predicted ¹H chemical shift (ppm), if proton-bearing.
    pub predicted_h_ppm: Option<f64>,
    /// Assigned experimental ¹H chemical shift (ppm), if matched.
    pub assigned_h_ppm: Option<f64>,
    /// Signed ¹H residual (`assigned_h_ppm - predicted_h_ppm`, ppm).
    pub delta_h_ppm: Option<f64>,
    /// Matched 1D ¹H signal identifier, if any.
    pub proton_1d_id: Option<String>,
    /// Predicted ¹³C chemical shift (ppm), if carbon.
    pub predicted_c_ppm: Option<f64>,
    /// Assigned experimental ¹³C chemical shift (ppm), if matched.
    pub assigned_c_ppm: Option<f64>,
    /// Signed ¹³C residual (`assigned_c_ppm - predicted_c_ppm`, ppm).
    pub delta_c_ppm: Option<f64>,
    /// Matched 1D ¹³C signal identifier, if any.
    pub carbon_1d_id: Option<String>,
    /// Matched one-bond HSQC cross-peak identifier, if any.
    pub hsqc_peak_id: Option<String>,
    /// Multiplicity-edited HSQC `CH2` polarity verification result (`Some(true)` = matched,
    /// `Some(false)` = contradicted, `None` = unedited or no HSQC assigned).
    pub hsqc_ch2_polarity_matched: Option<bool>,
    /// Calibrated per-atom assignment confidence in `0.0..=1.0`.
    pub confidence: f64,
}

/// Verified 2D correlation supporting the molecular structure and assignment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CorrelationEvidence {
    /// Source 2D cross-peak identifier.
    pub peak_id: String,
    /// 2D experiment kind.
    pub kind: Experiment2DKind,
    /// Observed direct-dimension (`F2`) chemical shift (ppm).
    pub f2_ppm: f64,
    /// Observed indirect-dimension (`F1`) chemical shift (ppm).
    pub f1_ppm: f64,
    /// Assigned heavy-atom IDs corresponding to `F2`.
    pub f2_atom_ids: Vec<u64>,
    /// Assigned heavy-atom IDs corresponding to `F1`.
    pub f1_atom_ids: Vec<u64>,
    /// Shortest topological bond distance between the `F2` and `F1` heavy atoms, if within 6 bonds.
    pub bond_distance: Option<u8>,
    /// Effective 3D Boltzmann `r^-6` distance (Å), if evaluated for NOESY/ROESY.
    pub noe_distance_angstrom: Option<f64>,
    /// Positive objective score contribution from this correlation.
    pub score_contribution: f64,
    /// Human-readable explanation of why this correlation is satisfied.
    pub rationale: String,
}

/// 2D correlation or multiplicity-editing observation that contradicts the candidate structure.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CorrelationContradiction {
    /// Source 2D cross-peak identifier.
    pub peak_id: String,
    /// 2D experiment kind.
    pub kind: Experiment2DKind,
    /// Observed direct-dimension (`F2`) chemical shift (ppm).
    pub f2_ppm: f64,
    /// Observed indirect-dimension (`F1`) chemical shift (ppm).
    pub f1_ppm: f64,
    /// Assigned heavy-atom IDs corresponding to `F2` (empty if unmatched).
    pub f2_atom_ids: Vec<u64>,
    /// Assigned heavy-atom IDs corresponding to `F1` (empty if unmatched).
    pub f1_atom_ids: Vec<u64>,
    /// Shortest topological bond distance between the `F2` and `F1` heavy atoms, if within 6 bonds.
    pub bond_distance: Option<u8>,
    /// Effective 3D Boltzmann `r^-6` distance (Å), if evaluated for NOESY/ROESY.
    pub noe_distance_angstrom: Option<f64>,
    /// Positive penalty magnitude subtracted from the joint objective.
    pub penalty: f64,
    /// Human-readable explanation of the contradiction.
    pub reason: String,
}

/// Complete joint 1D + 2D + 3D NMR assignment and structure verification report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct JointAssignmentReport {
    /// Per-atom assignments sorted by `atom_id`.
    pub atom_assignments: Vec<JointAtomAssignment>,
    /// All satisfied `HSQC`, `COSY`, `HMBC`, `NOESY`, and `ROESY` correlations.
    pub satisfied_correlations: Vec<CorrelationEvidence>,
    /// All hard contradictions (`HSQC` polarity mismatches, `dist > 4` `HMBC`,
    /// `dist >= 4` `COSY`, long-distance `> 5.5 Å` / violated `NOESY`/`ROESY`, unexplained HSQC).
    pub contradictions: Vec<CorrelationContradiction>,
    /// Calibrated overall structure consistency score in `0.0..=100.0` (higher is better).
    pub overall_score: f64,
    /// Summary consistency verdict (`"strongly_consistent"`, `"consistent"`, `"ambiguous"`, `"inconsistent"`).
    pub consistency_verdict: String,
}

/// Candidate molecular structure (regioisomer, constitutional isomer, or diastereomer)
/// for ranking against a shared [`JointNmrDataset`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CandidateStructureInput {
    /// Stable caller-supplied candidate identifier (e.g. `"meta-bromoanisole"`, `"cis"`).
    pub id: String,
    /// Human-readable candidate name or label.
    pub name: String,
    /// Candidate molecular graph.
    pub molecule: PredictMolecule,
    /// Candidate-specific 3D conformer Boltzmann `r^-6` distances.
    /// When non-empty, overrides `data.noe_distances_3d` for this candidate.
    #[serde(default)]
    pub noe_distances_3d: Vec<NoeDistance3D>,
}

/// Decisive 2D correlation that separates a candidate structure from its closest competitor.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DistinguishingCorrelation {
    /// Source 2D cross-peak identifier.
    pub peak_id: String,
    /// 2D experiment kind.
    pub kind: Experiment2DKind,
    /// Net correlation score advantage (`candidate_peak_score - comparator_peak_score`).
    pub score_delta: f64,
    /// Human-readable explanation of how this correlation distinguishes the structures.
    pub explanation: String,
}

/// Ranked evaluation result for one candidate structure from [`rank_candidate_structures`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CandidateScoreResult {
    /// 1-based rank (`1` = best matching structure).
    pub rank: usize,
    /// Candidate identifier copied from [`CandidateStructureInput::id`].
    pub candidate_id: String,
    /// Candidate name copied from [`CandidateStructureInput::name`].
    pub candidate_name: String,
    /// Calibrated overall consistency score in `0.0..=100.0`.
    pub overall_score: f64,
    /// Score margin: for rank 1, positive margin above rank 2 (`winner - runner_up`, or `0.0`
    /// for a single candidate); for rank `>= 2`, signed deficit relative to rank 1 (`<= 0.0`).
    pub score_margin: f64,
    /// Number of satisfied HSQC correlations.
    pub matched_hsqc_count: usize,
    /// Number of satisfied COSY correlations.
    pub matched_cosy_count: usize,
    /// Number of satisfied HMBC correlations.
    pub matched_hmbc_count: usize,
    /// Number of satisfied NOESY/ROESY correlations.
    pub matched_noesy_count: usize,
    /// Total number of hard contradictions detected.
    pub contradiction_count: usize,
    /// Decisive 2D correlations separating this candidate from its reference competitor
    /// (rank 2 for the winner; rank 1 for all runner-ups).
    pub distinguishing_evidence: Vec<DistinguishingCorrelation>,
    /// Full underlying joint assignment report for this candidate.
    pub report: JointAssignmentReport,
}

// ============================================================================
// Public Utilities
// ============================================================================

/// Compute the shortest topological bond-distance matrix across heavy atoms in `mol`
/// via breadth-first search up to `max_bonds` (inclusive).
///
/// Explicit hydrogen isotope nodes (`"H"`, `"D"`, `"T"`) are excluded from the heavy-atom
/// graph. Returns deterministic `(atom_a, atom_b) -> bond_count` entries for all heavy-atom
/// pairs with `0 <= dist <= max_bonds`.
#[must_use]
pub fn compute_bond_distance_matrix(
    mol: &PredictMolecule,
    max_bonds: u8,
) -> BTreeMap<(u64, u64), u8> {
    let graph = HeavyGraph::from_molecule(mol, max_bonds);
    let mut out = BTreeMap::new();
    for (i, &id_a) in graph.atom_ids.iter().enumerate() {
        for (j, &id_b) in graph.atom_ids.iter().enumerate() {
            if let Some(d) = graph.dist[i][j] {
                out.insert((id_a, id_b), d);
            }
        }
    }
    out
}

/// Compute the Boltzmann `r^-6`-averaged effective inter-proton NOE distance (Å) from a
/// conformer ensemble slice of `(boltzmann_weight, distance_angstrom)` pairs.
///
/// Uses `r_eff = (sum_i(w_i * r_i^-6) / sum_i(w_i))^(-1/6)`. Returns `None` if no valid
/// positive finite entries are supplied.
#[must_use]
pub fn boltzmann_effective_noe_distance(conformer_weights_and_dists: &[(f64, f64)]) -> Option<f64> {
    let mut w_sum = 0.0_f64;
    let mut inv_r6_sum = 0.0_f64;
    for &(w, r) in conformer_weights_and_dists {
        if w.is_finite() && w > 0.0 && r.is_finite() && r > 0.0 {
            w_sum += w;
            inv_r6_sum += w * r.powi(-6);
        }
    }
    if w_sum <= 0.0 || inv_r6_sum <= 0.0 || !inv_r6_sum.is_finite() {
        return None;
    }
    let avg_inv_r6 = inv_r6_sum / w_sum;
    let r_eff = avg_inv_r6.powf(-1.0 / 6.0);
    r_eff.is_finite().then(|| round3(r_eff))
}

/// Fold any finite torsion angle (degrees) onto its canonical `[0.0, 180.0]` interval.
#[must_use]
pub fn fold_dihedral_deg(dihedral_deg: f64) -> f64 {
    if !dihedral_deg.is_finite() {
        return 90.0;
    }
    let rem = dihedral_deg.rem_euclid(360.0);
    if rem > 180.0 {
        360.0 - rem
    } else {
        rem
    }
}

/// Returns `true` when `dihedral_deg` lies inside the Karplus vicinal coupling null zone
/// ($\phi \approx 90^\circ \pm 15^\circ$, i.e. $|\phi_{\text{folded}} - 90^\circ| \le 15^\circ$).
#[must_use]
pub fn is_karplus_null_dihedral(dihedral_deg: f64) -> bool {
    dihedral_deg.is_finite() && (fold_dihedral_deg(dihedral_deg) - 90.0).abs() <= 15.0
}

/// Estimate homonuclear vicinal $^3J_{HH}(\phi)$ (Hz) via the Karplus equation
/// ($8.50 \cos^2\phi - 0.80 \cos\phi + 0.28\text{ Hz}$).
#[must_use]
pub fn karplus_3j_hh_hz(dihedral_deg: f64) -> f64 {
    let rad = fold_dihedral_deg(dihedral_deg).to_radians();
    let c = rad.cos();
    (8.50 * c * c - 0.80 * c + 0.28).max(0.0)
}

/// Estimate heteronuclear vicinal $^3J_{CH}(\phi)$ (Hz) via the Tvaroska/Aydin–Günther Karplus
/// relation ($7.12 \cos^2\phi - 1.00 \cos\phi + 0.70\text{ Hz}$).
#[must_use]
pub fn karplus_3j_ch_hz(dihedral_deg: f64) -> f64 {
    let rad = fold_dihedral_deg(dihedral_deg).to_radians();
    let c = rad.cos();
    (7.12 * c * c - 1.00 * c + 0.70).max(0.0)
}

/// Normalized 2D `COSY`/`HMBC` coherence-transfer attenuation factor in `[0.05, 1.0]`
/// as a function of vicinal Karplus torsion angle $\phi$.
#[must_use]
pub fn karplus_transfer_attenuation(dihedral_deg: f64, is_hmbc: bool) -> f64 {
    let j = if is_hmbc {
        karplus_3j_ch_hz(dihedral_deg)
    } else {
        karplus_3j_hh_hz(dihedral_deg)
    };
    let j_ref = if is_hmbc { 8.0 } else { 7.5 };
    let sin_arg = (std::f64::consts::FRAC_PI_2 * (j / j_ref)).min(std::f64::consts::FRAC_PI_2);
    sin_arg.sin().powi(2).clamp(0.05, 1.0)
}

/// Build an undirected explicit-proton-preserving NOE distance map from [`NoeDistanceConstraint`]
/// entries on `mol`.
///
/// * Preserves distinct explicit prochiral proton keys (`a_4:H_ax` vs `a_4:H_eq`, `H_proR` vs
///   `H_proS`, or multiple explicit `"H"` atom nodes attached to the same heavy carbon) as
///   separate `(ProtonSiteKey, ProtonSiteKey)` keys without collapsing them onto an averaged
///   heavy-atom ID.
/// * Backwards-compatible when only heavy-atom IDs (`h_slot: None`) are supplied.
/// * Repeated conformer entries sharing the exact same canonical `(ProtonSiteKey, ProtonSiteKey)`
///   key are combined via `r^-6` Boltzmann averaging.
#[must_use]
pub fn build_noe_distance_map(
    mol: &PredictMolecule,
    constraints: &[NoeDistanceConstraint],
) -> BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64> {
    let graph = HeavyGraph::from_molecule(mol, MAX_BFS_BONDS);
    build_explicit_noe_map_with_graph(&graph, constraints)
}

// ============================================================================
// Internal Molecular Graph & Distance Infrastructure
// ============================================================================

const MAX_BFS_BONDS: u8 = 6;
const H_LINK_TOL_PPM: f64 = 0.08;
const C_LINK_TOL_PPM: f64 = 0.60;
const H_MATCH_TOL_2D_PPM: f64 = 0.15;
const C_MATCH_TOL_2D_PPM: f64 = 1.20;
const H_OVERLAP_BAND_PPM: f64 = 0.035;
const C_OVERLAP_BAND_PPM: f64 = 0.30;
const NOE_HARD_CONTRADICTION_ANGSTROM: f64 = 5.5;
const MAX_REFINEMENT_ITERS: usize = 64;
const MAX_3CYCLE_EVALS: usize = 2_000;
const CH2_PARTNER_MAX_DELTA_C_PPM: f64 = 0.08;
const CH2_PARTNER_MIN_DELTA_H_PPM: f64 = 0.04;
const CH2_PARTNER_MAX_DELTA_H_PPM: f64 = 2.50;
const CH2_PARTNER_MAX_PRED_H_ERR_PPM: f64 = 3.00;

fn is_hydrogen_isotope(element: &str) -> bool {
    let e = element.trim();
    e.eq_ignore_ascii_case("h") || e.eq_ignore_ascii_case("d") || e.eq_ignore_ascii_case("t")
}

fn normalize_element(raw: &str) -> String {
    let trimmed = raw.trim();
    let mut chars = trimmed.chars();
    match chars.next() {
        None => String::new(),
        Some(first) => {
            let mut out = String::with_capacity(trimmed.len());
            for c in first.to_uppercase() {
                out.push(c);
            }
            for c in chars {
                for lc in c.to_lowercase() {
                    out.push(lc);
                }
            }
            out
        }
    }
}

#[derive(Clone, Debug)]
struct HeavyGraph {
    atom_ids: Vec<u64>,
    id_to_idx: BTreeMap<u64, usize>,
    explicit_h_to_heavy: BTreeMap<u64, u64>,
    dist: Vec<Vec<Option<u8>>>,
}

impl HeavyGraph {
    fn from_molecule(mol: &PredictMolecule, max_bonds: u8) -> Self {
        let mut raw_is_h: BTreeMap<u64, bool> = BTreeMap::new();
        let mut atom_ids: Vec<u64> = Vec::new();
        let mut id_to_idx: BTreeMap<u64, usize> = BTreeMap::new();

        for a in &mol.atoms {
            let is_h = is_hydrogen_isotope(&a.element);
            raw_is_h.insert(a.id, is_h);
            if !is_h && !id_to_idx.contains_key(&a.id) {
                let idx = atom_ids.len();
                atom_ids.push(a.id);
                id_to_idx.insert(a.id, idx);
            }
        }

        let n = atom_ids.len();
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut explicit_h_to_heavy: BTreeMap<u64, u64> = BTreeMap::new();
        let mut seen_edges: BTreeSet<(usize, usize)> = BTreeSet::new();

        for b in &mol.bonds {
            if b.begin == b.end {
                continue;
            }
            let a_is_h = raw_is_h.get(&b.begin).copied().unwrap_or(false);
            let b_is_h = raw_is_h.get(&b.end).copied().unwrap_or(false);
            if a_is_h && !b_is_h {
                explicit_h_to_heavy.entry(b.begin).or_insert(b.end);
                continue;
            }
            if b_is_h && !a_is_h {
                explicit_h_to_heavy.entry(b.end).or_insert(b.begin);
                continue;
            }
            let (Some(&u), Some(&v)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) else {
                continue;
            };
            let pair = if u < v { (u, v) } else { (v, u) };
            if seen_edges.insert(pair) {
                adj[u].push(v);
                adj[v].push(u);
            }
        }

        let mut dist = vec![vec![None; n]; n];
        let mut queue = VecDeque::with_capacity(n);
        for (start, dist_row) in dist.iter_mut().enumerate() {
            dist_row[start] = Some(0);
            queue.clear();
            queue.push_back(start);
            while let Some(u) = queue.pop_front() {
                let d = dist_row[u].unwrap_or(0);
                if d >= max_bonds {
                    continue;
                }
                for &v in &adj[u] {
                    if dist_row[v].is_none() {
                        dist_row[v] = Some(d + 1);
                        queue.push_back(v);
                    }
                }
            }
        }

        Self {
            atom_ids,
            id_to_idx,
            explicit_h_to_heavy,
            dist,
        }
    }

    fn resolve_proton_site_key(&self, key: &ProtonSiteKey) -> Option<ProtonSiteKey> {
        if self.id_to_idx.contains_key(&key.atom_id) {
            return Some(ProtonSiteKey {
                atom_id: key.atom_id,
                h_slot: key
                    .h_slot
                    .as_deref()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToOwned::to_owned),
            });
        }
        let &parent_heavy = self.explicit_h_to_heavy.get(&key.atom_id)?;
        let slot = key
            .h_slot
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| format!("H{}", key.atom_id));
        Some(ProtonSiteKey {
            atom_id: parent_heavy,
            h_slot: Some(slot),
        })
    }

    fn bond_dist_ids(&self, a: u64, b: u64) -> Option<u8> {
        let &u = self.id_to_idx.get(&a)?;
        let &v = self.id_to_idx.get(&b)?;
        self.dist[u][v]
    }
}

fn build_explicit_noe_map_with_graph(
    graph: &HeavyGraph,
    entries: &[NoeDistanceConstraint],
) -> BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64> {
    let mut acc: BTreeMap<(ProtonSiteKey, ProtonSiteKey), Vec<f64>> = BTreeMap::new();
    for e in entries {
        if !e.effective_dist_angstrom.is_finite() || e.effective_dist_angstrom <= 0.0 {
            continue;
        }
        let (Some(ka), Some(kb)) = (
            graph.resolve_proton_site_key(&e.site_a),
            graph.resolve_proton_site_key(&e.site_b),
        ) else {
            continue;
        };
        let key = if ka <= kb { (ka, kb) } else { (kb, ka) };
        acc.entry(key).or_default().push(e.effective_dist_angstrom);
    }

    let mut out = BTreeMap::new();
    for (key, dists) in acc {
        if dists.len() == 1 {
            out.insert(key, dists[0]);
        } else {
            let weights_and_dists: Vec<(f64, f64)> = dists.into_iter().map(|r| (1.0, r)).collect();
            if let Some(r_eff) = boltzmann_effective_noe_distance(&weights_and_dists) {
                out.insert(key, r_eff);
            }
        }
    }
    out
}

/// Collapse a heavy-atom-only projection of an explicit NOE map for legacy heavy-atom-only pairs
/// (used ONLY when neither endpoint carries resolved prochiral proton slots).
fn build_heavy_fallback_noe_map(
    explicit_map: &BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
) -> BTreeMap<(u64, u64), f64> {
    let mut heavy_acc: BTreeMap<(u64, u64), Vec<f64>> = BTreeMap::new();
    for ((ka, kb), &d) in explicit_map {
        let key = if ka.atom_id <= kb.atom_id {
            (ka.atom_id, kb.atom_id)
        } else {
            (kb.atom_id, ka.atom_id)
        };
        heavy_acc.entry(key).or_default().push(d);
    }
    let mut out = BTreeMap::new();
    for (key, dists) in heavy_acc {
        if dists.len() == 1 {
            out.insert(key, dists[0]);
        } else {
            let weights_and_dists: Vec<(f64, f64)> = dists.into_iter().map(|r| (1.0, r)).collect();
            if let Some(r_eff) = boltzmann_effective_noe_distance(&weights_and_dists) {
                out.insert(key, r_eff);
            }
        }
    }
    out
}

// ============================================================================
// Internal Molecular Site Groups & Observed Spectral Anchors
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SiteRole {
    ProtonatedCarbon,
    QuaternaryCarbon,
    ExchangeableProton,
}

#[derive(Clone, Debug)]
struct SiteGroup {
    group_id: u32,
    role: SiteRole,
    element: String,
    atom_ids: Vec<u64>,
    h_count_per_atom: u8,
    total_h: u8,
    pred_h_ppm: Option<f64>,
    pred_h_mult: Option<String>,
    pred_c_ppm: Option<f64>,
    environment: String,
}

fn build_site_groups(mol: &PredictMolecule, pred: &NmrPredictionReport) -> Vec<SiteGroup> {
    let elem_by_id: BTreeMap<u64, String> = mol
        .atoms
        .iter()
        .map(|a| (a.id, normalize_element(&a.element)))
        .collect();

    let mut h_by_atom: BTreeMap<u64, &PredictedShift> = BTreeMap::new();
    for s in &pred.proton_shifts {
        h_by_atom.insert(s.atom_id, s);
    }

    let mut c_by_atom: BTreeMap<u64, &PredictedShift> = BTreeMap::new();
    for s in &pred.carbon_shifts {
        c_by_atom.insert(s.atom_id, s);
    }

    // Collect all NMR-active heavy atoms grouped by canonical equivalence class.
    let mut grouped: BTreeMap<u32, Vec<u64>> = BTreeMap::new();
    let mut next_fallback_gid: u32 = 100_000;

    let mut active_ids: BTreeSet<u64> = BTreeSet::new();
    for &id in c_by_atom.keys() {
        active_ids.insert(id);
    }
    for &id in h_by_atom.keys() {
        active_ids.insert(id);
    }

    for id in active_ids {
        let gid = c_by_atom
            .get(&id)
            .map(|s| s.equivalent_group)
            .or_else(|| h_by_atom.get(&id).map(|s| s.equivalent_group))
            .unwrap_or(0);
        let key = if gid == 0 {
            let cur = next_fallback_gid;
            next_fallback_gid = next_fallback_gid.saturating_add(1);
            cur
        } else {
            gid
        };
        grouped.entry(key).or_default().push(id);
    }

    let mut groups: Vec<SiteGroup> = Vec::with_capacity(grouped.len());
    for (gid, mut atom_ids) in grouped {
        atom_ids.sort_unstable();
        let first_id = atom_ids[0];
        let element = elem_by_id
            .get(&first_id)
            .cloned()
            .unwrap_or_else(|| "C".to_string());

        let c_members: Vec<&PredictedShift> = atom_ids
            .iter()
            .filter_map(|id| c_by_atom.get(id).copied())
            .collect();
        let h_members: Vec<&PredictedShift> = atom_ids
            .iter()
            .filter_map(|id| h_by_atom.get(id).copied())
            .collect();

        let pred_c_ppm = if c_members.is_empty() {
            None
        } else {
            let sum: f64 = c_members.iter().map(|s| s.shift_ppm).sum();
            Some(sum / c_members.len() as f64)
        };

        let pred_h_ppm = if h_members.is_empty() {
            None
        } else {
            let sum: f64 = h_members.iter().map(|s| s.shift_ppm).sum();
            Some(sum / h_members.len() as f64)
        };

        let h_count_per_atom = c_members
            .first()
            .map(|s| s.h_count)
            .or_else(|| h_members.first().map(|s| s.h_count))
            .unwrap_or(0);

        let total_h = h_members
            .iter()
            .fold(0u8, |acc, s| acc.saturating_add(s.h_count));

        let role = if pred_c_ppm.is_some() {
            if h_count_per_atom > 0 && pred_h_ppm.is_some() {
                SiteRole::ProtonatedCarbon
            } else {
                SiteRole::QuaternaryCarbon
            }
        } else if pred_h_ppm.is_some() {
            SiteRole::ExchangeableProton
        } else {
            continue;
        };

        let environment = c_members
            .first()
            .map(|s| s.environment.clone())
            .or_else(|| h_members.first().map(|s| s.environment.clone()))
            .unwrap_or_default();

        let pred_h_mult = h_members.first().map(|s| s.multiplicity_hint.clone());

        groups.push(SiteGroup {
            group_id: gid,
            role,
            element,
            atom_ids,
            h_count_per_atom,
            total_h,
            pred_h_ppm,
            pred_h_mult,
            pred_c_ppm,
            environment,
        });
    }

    // Deterministic ordering: by first atom ID.
    groups.sort_by_key(|g| g.atom_ids[0]);
    groups
}

#[derive(Clone, Debug)]
struct ObsH {
    id: Option<String>,
    ppm: f64,
    integral_h: Option<f64>,
    multiplicity: Option<String>,
    from_1d: bool,
    hsqc_linked: bool,
}

#[derive(Clone, Debug)]
struct ObsC {
    id: Option<String>,
    ppm: f64,
    h_count_hint: Option<u8>,
    is_ch2: Option<bool>,
    from_1d: bool,
    hsqc_linked: bool,
}

#[derive(Clone, Debug)]
struct HsqcPairObs {
    peak_idx: usize,
    peak_id: String,
    f2_h_ppm: f64,
    f1_c_ppm: f64,
    obs_h_idx: usize,
    obs_c_idx: usize,
    expected_ch2: Option<bool>,
}

#[derive(Clone, Debug)]
struct ParsedDataset {
    obs_h: Vec<ObsH>,
    obs_c: Vec<ObsC>,
    hsqc_pairs: Vec<HsqcPairObs>,
    non_hsqc_peaks: Vec<usize>,
}

fn resolve_hsqc_ch2_expectation(
    peak: &CrossPeakObs2D,
    is_ch2_opt: Option<bool>,
    dataset_is_edited: bool,
) -> Option<bool> {
    if let Some(explicit) = is_ch2_opt {
        return Some(explicit);
    }
    if peak.is_negative {
        return Some(true);
    }
    if dataset_is_edited {
        return Some(false);
    }
    None
}

fn parse_dataset(data: &JointNmrDataset) -> ParsedDataset {
    let dataset_is_edited = data.hsqc_multiplicity_edited
        || data.cross_peaks_2d.iter().any(|p| match p.kind {
            Experiment2DKind::Hsqc { is_ch2 } => is_ch2.is_some() || p.is_negative,
            _ => false,
        });

    let mut obs_h: Vec<ObsH> = data
        .proton_1d
        .iter()
        .filter(|s| s.ppm.is_finite())
        .map(|s| ObsH {
            id: Some(s.id.clone()),
            ppm: s.ppm,
            integral_h: s.integral_h.filter(|v| v.is_finite() && *v > 0.0),
            multiplicity: s.multiplicity.clone(),
            from_1d: true,
            hsqc_linked: false,
        })
        .collect();

    let mut obs_c: Vec<ObsC> = data
        .carbon_1d
        .iter()
        .filter(|s| s.ppm.is_finite())
        .map(|s| ObsC {
            id: Some(s.id.clone()),
            ppm: s.ppm,
            h_count_hint: s.h_count_hint,
            is_ch2: s.is_ch2,
            from_1d: true,
            hsqc_linked: false,
        })
        .collect();

    // Collect valid HSQC peaks and non-HSQC peaks.
    let mut raw_hsqc: Vec<(usize, &CrossPeakObs2D, Option<bool>)> = Vec::new();
    let mut non_hsqc_peaks: Vec<usize> = Vec::new();

    for (idx, p) in data.cross_peaks_2d.iter().enumerate() {
        if !p.f2_ppm.is_finite() || !p.f1_ppm.is_finite() {
            continue;
        }
        match p.kind {
            Experiment2DKind::Hsqc { is_ch2 } => {
                let exp_ch2 = resolve_hsqc_ch2_expectation(p, is_ch2, dataset_is_edited);
                raw_hsqc.push((idx, p, exp_ch2));
            }
            _ => non_hsqc_peaks.push(idx),
        }
    }

    // Link HSQC peaks to 1D 1H signals via 1-to-1 Hungarian within H_LINK_TOL_PPM.
    let hsqc_to_obs_h = link_1d_axis(
        &raw_hsqc.iter().map(|(_, p, _)| p.f2_ppm).collect::<Vec<_>>(),
        &obs_h.iter().map(|h| h.ppm).collect::<Vec<_>>(),
        H_LINK_TOL_PPM,
    );

    // Pre-group confirmed diastereotopic CH2 HSQC pairs sharing the same 13C resonance (within
    // 0.08 ppm) and resolved 1H shifts (0.04..=2.50 ppm) whenever at most one compatible 1D 13C
    // peak sits in that 0.08 ppm window. Restrict hard 2-member pre-grouping to confirmed CH2
    // anchors (`expected_ch2 == Some(true)` or a nearby `obs_c.is_ch2 == Some(true)`) so two
    // distinct unedited aromatic/aliphatic CH peaks with close 13C shifts are never collapsed
    // into a single synthetic CH2 carbon.
    let obs_c_compatible = |oc: &ObsC, exp_ch2: Option<bool>, is_ch2_pair: bool| -> bool {
        if oc.h_count_hint == Some(0) {
            return false;
        }
        if is_ch2_pair {
            return oc.is_ch2 != Some(false) && oc.h_count_hint.is_none_or(|h| h == 2);
        }
        match exp_ch2 {
            Some(true) => oc.is_ch2 != Some(false) && oc.h_count_hint.is_none_or(|h| h == 2),
            Some(false) => oc.is_ch2 != Some(true) && oc.h_count_hint.is_none_or(|h| h != 2),
            None => true,
        }
    };

    let mut pair_cands: Vec<(f64, f64, usize, usize)> = Vec::new();
    for (i, &(_, pi, exp_i)) in raw_hsqc.iter().enumerate() {
        if exp_i == Some(false) {
            continue;
        }
        for (j, &(_, pj, exp_j)) in raw_hsqc.iter().enumerate().skip(i + 1) {
            if exp_j == Some(false) {
                continue;
            }
            let dc = (pi.f1_ppm - pj.f1_ppm).abs();
            let dh = (pi.f2_ppm - pj.f2_ppm).abs();
            if dc <= CH2_PARTNER_MAX_DELTA_C_PPM
                && (CH2_PARTNER_MIN_DELTA_H_PPM..=CH2_PARTNER_MAX_DELTA_H_PPM).contains(&dh)
            {
                let near_compat: Vec<&ObsC> = obs_c
                    .iter()
                    .filter(|oc| {
                        obs_c_compatible(oc, None, true)
                            && ((oc.ppm - pi.f1_ppm).abs() <= CH2_PARTNER_MAX_DELTA_C_PPM
                                || (oc.ppm - pj.f1_ppm).abs() <= CH2_PARTNER_MAX_DELTA_C_PPM)
                    })
                    .collect();
                let confirmed_ch2 = exp_i == Some(true)
                    || exp_j == Some(true)
                    || near_compat.iter().any(|oc| oc.is_ch2 == Some(true));
                if confirmed_ch2 && near_compat.len() <= 1 {
                    pair_cands.push((dc, dh, i, j));
                }
            }
        }
    }
    pair_cands.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then_with(|| a.1.total_cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| a.3.cmp(&b.3))
    });

    struct HsqcCarbonAnchor {
        members: Vec<usize>,
        f1_ppm: f64,
        expected_ch2: Option<bool>,
    }

    let mut grouped_hsqc = vec![false; raw_hsqc.len()];
    let mut anchors: Vec<HsqcCarbonAnchor> = Vec::with_capacity(raw_hsqc.len());
    for (_, _, i, j) in pair_cands {
        if grouped_hsqc[i] || grouped_hsqc[j] {
            continue;
        }
        grouped_hsqc[i] = true;
        grouped_hsqc[j] = true;
        let exp = if raw_hsqc[i].2 == Some(true) || raw_hsqc[j].2 == Some(true) {
            Some(true)
        } else {
            None
        };
        anchors.push(HsqcCarbonAnchor {
            members: vec![i, j],
            f1_ppm: 0.5 * (raw_hsqc[i].1.f1_ppm + raw_hsqc[j].1.f1_ppm),
            expected_ch2: exp,
        });
    }
    for (k, &(_, peak, exp_ch2)) in raw_hsqc.iter().enumerate() {
        if !grouped_hsqc[k] {
            anchors.push(HsqcCarbonAnchor {
                members: vec![k],
                f1_ppm: peak.f1_ppm,
                expected_ch2: exp_ch2,
            });
        }
    }
    anchors.sort_by_key(|a| a.members[0]);

    // 1-to-1 Hungarian linking of carbon anchors against compatible 1D 13C peaks.
    let mut hsqc_to_obs_c: Vec<Option<usize>> = vec![None; raw_hsqc.len()];
    if !anchors.is_empty() && !obs_c.is_empty() {
        const INELIGIBLE: f64 = 1e4;
        let mut costs = vec![vec![INELIGIBLE; obs_c.len()]; anchors.len()];
        for (r, anc) in anchors.iter().enumerate() {
            let is_pair = anc.members.len() == 2;
            for (c, oc) in obs_c.iter().enumerate() {
                let d = (anc.f1_ppm - oc.ppm).abs();
                if d <= C_LINK_TOL_PPM && obs_c_compatible(oc, anc.expected_ch2, is_pair) {
                    costs[r][c] = d;
                }
            }
        }
        for (r, c) in solve_hungarian(&costs) {
            if costs[r][c] <= C_LINK_TOL_PPM {
                obs_c[c].hsqc_linked = true;
                let anc = &anchors[r];
                if obs_c[c].is_ch2.is_none() {
                    obs_c[c].is_ch2 = anc.expected_ch2;
                }
                for &k in &anc.members {
                    hsqc_to_obs_c[k] = Some(c);
                }
            }
        }
    }

    // Create one shared synthetic ObsC per unlinked carbon anchor (e.g. pure 2D dataset).
    for anc in &anchors {
        if hsqc_to_obs_c[anc.members[0]].is_some() {
            continue;
        }
        let ci = obs_c.len();
        obs_c.push(ObsC {
            id: None,
            ppm: anc.f1_ppm,
            h_count_hint: None,
            is_ch2: anc.expected_ch2,
            from_1d: false,
            hsqc_linked: true,
        });
        for &k in &anc.members {
            hsqc_to_obs_c[k] = Some(ci);
        }
    }

    let mut hsqc_pairs: Vec<HsqcPairObs> = Vec::with_capacity(raw_hsqc.len());

    for (k, &(peak_idx, peak, expected_ch2)) in raw_hsqc.iter().enumerate() {
        let obs_h_idx = if let Some(hi) = hsqc_to_obs_h[k] {
            obs_h[hi].hsqc_linked = true;
            hi
        } else {
            let hi = obs_h.len();
            obs_h.push(ObsH {
                id: None,
                ppm: peak.f2_ppm,
                integral_h: None,
                multiplicity: None,
                from_1d: false,
                hsqc_linked: true,
            });
            hi
        };

        let obs_c_idx = hsqc_to_obs_c[k].expect("every HSQC anchor linked or synthesized");

        hsqc_pairs.push(HsqcPairObs {
            peak_idx,
            peak_id: peak.id.clone(),
            f2_h_ppm: peak.f2_ppm,
            f1_c_ppm: peak.f1_ppm,
            obs_h_idx,
            obs_c_idx,
            expected_ch2,
        });
    }

    // Extract any 13C resonances visible only via HMBC F1 (e.g. quaternary carbons when
    // no 1D 13C peak list was supplied) and any 1H resonances visible only via 2D peaks.
    for &idx in &non_hsqc_peaks {
        let p = &data.cross_peaks_2d[idx];
        if !obs_h.iter().any(|h| (h.ppm - p.f2_ppm).abs() <= 0.10) {
            obs_h.push(ObsH {
                id: None,
                ppm: p.f2_ppm,
                integral_h: None,
                multiplicity: None,
                from_1d: false,
                hsqc_linked: false,
            });
        }
        match p.kind {
            Experiment2DKind::Hmbc => {
                // Use tight 0.20 ppm dedup against HSQC-linked carbons so a nearby quaternary
                // carbon (e.g. C-Br at 115.3 ppm next to aryl CH at 115.7 ppm) is never
                // swallowed by a protonated carbon when no 1D 13C peak list was supplied.
                let matched_existing = obs_c.iter().any(|c| {
                    let tol = if c.hsqc_linked { 0.20 } else { 0.60 };
                    (c.ppm - p.f1_ppm).abs() <= tol
                });
                if !matched_existing {
                    obs_c.push(ObsC {
                        id: None,
                        ppm: p.f1_ppm,
                        h_count_hint: None,
                        is_ch2: None,
                        from_1d: false,
                        hsqc_linked: false,
                    });
                }
            }
            Experiment2DKind::Cosy
            | Experiment2DKind::Noesy { .. }
            | Experiment2DKind::Roesy { .. } => {
                if !obs_h.iter().any(|h| (h.ppm - p.f1_ppm).abs() <= 0.10) {
                    obs_h.push(ObsH {
                        id: None,
                        ppm: p.f1_ppm,
                        integral_h: None,
                        multiplicity: None,
                        from_1d: false,
                        hsqc_linked: false,
                    });
                }
            }
            Experiment2DKind::Hsqc { .. } => {}
        }
    }

    ParsedDataset {
        obs_h,
        obs_c,
        hsqc_pairs,
        non_hsqc_peaks,
    }
}

/// Optimal 1-to-1 coordinate linking between `lhs` and `rhs` shifts within `tol_ppm`.
fn link_1d_axis(lhs: &[f64], rhs: &[f64], tol_ppm: f64) -> Vec<Option<usize>> {
    let mut out = vec![None; lhs.len()];
    if lhs.is_empty() || rhs.is_empty() {
        return out;
    }
    const INELIGIBLE: f64 = 1e4;
    let mut costs = vec![vec![INELIGIBLE; rhs.len()]; lhs.len()];
    for (r, &lv) in lhs.iter().enumerate() {
        for (c, &rv) in rhs.iter().enumerate() {
            let d = (lv - rv).abs();
            if d <= tol_ppm {
                costs[r][c] = d;
            }
        }
    }
    for (r, c) in solve_hungarian(&costs) {
        if (lhs[r] - rhs[c]).abs() <= tol_ppm {
            out[r] = Some(c);
        }
    }
    out
}

// ============================================================================
// Exact O(N^3) Rectangular Hungarian (Kuhn-Munkres) Solver
// ============================================================================

fn solve_hungarian(costs: &[Vec<f64>]) -> Vec<(usize, usize)> {
    let n_rows = costs.len();
    if n_rows == 0 {
        return Vec::new();
    }
    let n_cols = costs[0].len();
    if n_cols == 0 {
        return Vec::new();
    }

    let n = n_rows.max(n_cols);
    let mut a = vec![vec![0.0_f64; n + 1]; n + 1];
    for (r, row) in costs.iter().enumerate() {
        for (c, &val) in row.iter().enumerate() {
            a[r + 1][c + 1] = if val.is_finite() { val } else { 1e6 };
        }
    }

    let mut u = vec![0.0_f64; n + 1];
    let mut v = vec![0.0_f64; n + 1];
    let mut p = vec![0usize; n + 1];
    let mut way = vec![0usize; n + 1];

    for i in 1..=n {
        p[0] = i;
        let mut j0 = 0usize;
        let mut minv = vec![f64::INFINITY; n + 1];
        let mut used = vec![false; n + 1];

        loop {
            used[j0] = true;
            let i0 = p[j0];
            let mut delta = f64::INFINITY;
            let mut j1 = 0usize;

            for j in 1..=n {
                if !used[j] {
                    let cur = a[i0][j] - u[i0] - v[j];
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

            for j in 0..=n {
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

    let mut result = Vec::with_capacity(n_rows.min(n_cols));
    for (col_1, &row_1) in p.iter().enumerate().skip(1) {
        if row_1 >= 1 && row_1 <= n_rows && col_1 <= n_cols {
            result.push((row_1 - 1, col_1 - 1));
        }
    }
    result.sort_by_key(|&(r, _)| r);
    result
}

// ============================================================================
// Joint Assignment State & Objective Evaluation
// ============================================================================

#[derive(Clone, Debug)]
struct AssignmentState {
    /// Per-`SiteGroup` assigned HSQC pair index (only for `ProtonatedCarbon`).
    hsqc_of_group: Vec<Option<usize>>,
    /// Per-`SiteGroup` assigned `obs_h` index.
    h_of_group: Vec<Option<usize>>,
    /// Per-`SiteGroup` assigned `obs_c` index.
    c_of_group: Vec<Option<usize>>,
}

impl AssignmentState {
    fn new(n_groups: usize) -> Self {
        Self {
            hsqc_of_group: vec![None; n_groups],
            h_of_group: vec![None; n_groups],
            c_of_group: vec![None; n_groups],
        }
    }

    fn assign_hsqc(&mut self, g: usize, hsqc_idx: usize, pair: &HsqcPairObs) {
        self.hsqc_of_group[g] = Some(hsqc_idx);
        self.h_of_group[g] = Some(pair.obs_h_idx);
        self.c_of_group[g] = Some(pair.obs_c_idx);
    }

    fn swap_bundles(&mut self, a: usize, b: usize) {
        self.hsqc_of_group.swap(a, b);
        self.h_of_group.swap(a, b);
        self.c_of_group.swap(a, b);
    }

    fn rotate3_bundles(&mut self, a: usize, b: usize, c: usize) {
        // a <- c, b <- a, c <- b
        let ha = self.hsqc_of_group[a];
        let hb = self.hsqc_of_group[b];
        let hc = self.hsqc_of_group[c];
        self.hsqc_of_group[a] = hc;
        self.hsqc_of_group[b] = ha;
        self.hsqc_of_group[c] = hb;

        let oa = self.h_of_group[a];
        let ob = self.h_of_group[b];
        let oc = self.h_of_group[c];
        self.h_of_group[a] = oc;
        self.h_of_group[b] = oa;
        self.h_of_group[c] = ob;

        let ca = self.c_of_group[a];
        let cb = self.c_of_group[b];
        let cc = self.c_of_group[c];
        self.c_of_group[a] = cc;
        self.c_of_group[b] = ca;
        self.c_of_group[c] = cb;
    }
}

struct SolverContext<'a> {
    groups: &'a [SiteGroup],
    noe_map: &'a BTreeMap<(u64, u64), f64>,
    explicit_noe_map: &'a BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
    dihedral_map: &'a BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
    absent_peaks: &'a [AbsentCorrelationObs2D],
    data: &'a JointNmrDataset,
    parsed: &'a ParsedDataset,
    /// Precomputed shortest heavy-atom bond distance between `groups[i]` and `groups[j]`.
    /// For `i == j` with multiple equivalent atoms (e.g. ortho pair `{C2, C6}`), stores the
    /// minimum inter-atom distance `u != v` inside the group; for a single-atom group stores `Some(0)`.
    group_bond_dist: Vec<Vec<Option<u8>>>,
    /// Precomputed effective 3D NOE distance (Å) between `groups[i]` and `groups[j]` (heavy-atom fallback).
    group_noe_dist: Vec<Vec<Option<f64>>>,
    /// Sorted explicit prochiral proton slot names (`["H_ax", "H_eq"]`, `["H_proR", "H_proS"]`) per `SiteGroup`.
    group_slots: Vec<Vec<String>>,
    /// Indices of `SiteGroup`s carrying `>= 2` explicit prochiral slots (or 1 explicit slot on a `CH2` group).
    slotted_groups: Vec<usize>,
    prot_c_indices: Vec<usize>,
    quat_c_indices: Vec<usize>,
    hetero_h_indices: Vec<usize>,
}

impl<'a> SolverContext<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        groups: &'a [SiteGroup],
        graph: &'a HeavyGraph,
        noe_map: &'a BTreeMap<(u64, u64), f64>,
        explicit_noe_map: &'a BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
        dihedral_map: &'a BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64>,
        absent_peaks: &'a [AbsentCorrelationObs2D],
        data: &'a JointNmrDataset,
        parsed: &'a ParsedDataset,
    ) -> Self {
        let ng = groups.len();
        let mut group_bond_dist = vec![vec![None; ng]; ng];
        let mut group_noe_dist = vec![vec![None; ng]; ng];

        let mut noe_scratch: Vec<(f64, f64)> = Vec::new();
        for i in 0..ng {
            for j in 0..ng {
                let mut min_d: Option<u8> = None;
                noe_scratch.clear();

                for &ua in &groups[i].atom_ids {
                    for &vb in &groups[j].atom_ids {
                        if i == j && groups[i].atom_ids.len() > 1 && ua == vb {
                            continue;
                        }
                        if let Some(d) = graph.bond_dist_ids(ua, vb) {
                            min_d = Some(min_d.map_or(d, |cur| cur.min(d)));
                        }
                        let key = if ua <= vb { (ua, vb) } else { (vb, ua) };
                        if let Some(&r) = noe_map.get(&key) {
                            noe_scratch.push((1.0, r));
                        }
                    }
                }
                group_bond_dist[i][j] = min_d;
                group_noe_dist[i][j] = match noe_scratch.len() {
                    0 => None,
                    1 => Some(noe_scratch[0].1),
                    _ => boltzmann_effective_noe_distance(&noe_scratch),
                };
            }
        }

        // Discover explicit prochiral proton slots per SiteGroup from both explicit_noe_map and dihedral_map.
        let mut group_slots: Vec<Vec<String>> = vec![Vec::new(); ng];
        let mut slotted_groups: Vec<usize> = Vec::new();
        for (gi, g) in groups.iter().enumerate() {
            let mut slots_set: BTreeSet<String> = BTreeSet::new();
            for ((ka, kb), _) in explicit_noe_map.iter().chain(dihedral_map.iter()) {
                if g.atom_ids.contains(&ka.atom_id)
                    && let Some(sl) = &ka.h_slot
                {
                    slots_set.insert(sl.clone());
                }
                if g.atom_ids.contains(&kb.atom_id)
                    && let Some(sl) = &kb.h_slot
                {
                    slots_set.insert(sl.clone());
                }
            }
            if !slots_set.is_empty() {
                let mut v: Vec<String> = slots_set.into_iter().collect();
                if v.len() == 1 && g.h_count_per_atom >= 2 {
                    // Add an implicit complementary prochiral slot so Ha and Hb cannot both claim `v[0]`.
                    v.push(format!("__other_{}", v[0]));
                }
                if v.len() >= 2 {
                    slotted_groups.push(gi);
                }
                group_slots[gi] = v;
            }
        }

        let mut prot_c_indices = Vec::new();
        let mut quat_c_indices = Vec::new();
        let mut hetero_h_indices = Vec::new();
        for (idx, g) in groups.iter().enumerate() {
            match g.role {
                SiteRole::ProtonatedCarbon => prot_c_indices.push(idx),
                SiteRole::QuaternaryCarbon => quat_c_indices.push(idx),
                SiteRole::ExchangeableProton => hetero_h_indices.push(idx),
            }
        }

        Self {
            groups,
            noe_map,
            explicit_noe_map,
            dihedral_map,
            absent_peaks,
            data,
            parsed,
            group_bond_dist,
            group_noe_dist,
            group_slots,
            slotted_groups,
            prot_c_indices,
            quat_c_indices,
            hetero_h_indices,
        }
    }

    fn slot_for_sub_proton(&self, g: usize, sub_h: u8, orient_mask: u64) -> Option<&str> {
        let slots = &self.group_slots[g];
        if slots.is_empty() {
            return None;
        }
        if slots.len() == 1 {
            return Some(slots[0].as_str());
        }
        let bit_pos = self.slotted_groups.iter().position(|&sg| sg == g);
        let flipped = bit_pos.is_some_and(|bp| bp < 63 && ((orient_mask >> bp) & 1) == 1);
        let idx = match (sub_h == 1, flipped) {
            (false, false) | (true, true) => 0,
            (true, false) | (false, true) => 1,
        };
        slots.get(idx).map(String::as_str)
    }

    /// Resolve effective 3D NOE distance (Å) between `(g_a, sub_a)` and `(g_b, sub_b)`
    /// preserving explicit prochiral proton slots without collapsing distinct `H_ax` vs `H_eq`
    /// slots onto an averaged carbon ID.
    fn lookup_noe_distance(
        &self,
        g_a: usize,
        sub_a: u8,
        g_b: usize,
        sub_b: u8,
        ch2_partners: &[Option<usize>],
        orient_mask: u64,
    ) -> Option<f64> {
        let slots_a = &self.group_slots[g_a];
        let slots_b = &self.group_slots[g_b];
        if slots_a.is_empty() && slots_b.is_empty() {
            return self.group_noe_dist[g_a][g_b];
        }

        // Determine candidate h_slots for endpoint A and endpoint B.
        // Whenever `slots_a.len() >= 2` (or `ch2_partners[g_a].is_some()`), bind `(g_a, sub_a)`
        // strictly 1-to-1 to its oriented prochiral slot so two distinct protons (or two NOEs
        // to the same resolved CH2 proton) NEVER average or cherry-pick across `H_ax` and `H_eq`!
        let chosen_a: Option<&str> = if slots_a.len() >= 2
            || (slots_a.len() == 1 && ch2_partners.get(g_a).copied().flatten().is_some())
        {
            self.slot_for_sub_proton(g_a, sub_a, orient_mask)
        } else {
            slots_a.first().map(String::as_str)
        };

        let chosen_b: Option<&str> = if slots_b.len() >= 2
            || (slots_b.len() == 1 && ch2_partners.get(g_b).copied().flatten().is_some())
        {
            self.slot_for_sub_proton(g_b, sub_b, orient_mask)
        } else {
            slots_b.first().map(String::as_str)
        };

        let mut samples: Vec<(f64, f64)> = Vec::new();
        for &ua in &self.groups[g_a].atom_ids {
            for &vb in &self.groups[g_b].atom_ids {
                if g_a == g_b && self.groups[g_a].atom_ids.len() > 1 && ua == vb {
                    continue;
                }
                // Try exact (ua, chosen_a) <-> (vb, chosen_b) first, then fallback to heavy-only
                // key ONLY for whichever endpoint did NOT specify prochiral slots!
                let ka_cands: [Option<ProtonSiteKey>; 2] = match chosen_a {
                    Some(sl) => [
                        Some(ProtonSiteKey {
                            atom_id: ua,
                            h_slot: Some(sl.to_owned()),
                        }),
                        None,
                    ],
                    None => [Some(ProtonSiteKey::heavy(ua)), None],
                };
                let kb_cands: [Option<ProtonSiteKey>; 2] = match chosen_b {
                    Some(sl) => [
                        Some(ProtonSiteKey {
                            atom_id: vb,
                            h_slot: Some(sl.to_owned()),
                        }),
                        None,
                    ],
                    None => [Some(ProtonSiteKey::heavy(vb)), None],
                };
                for ka in ka_cands.iter().flatten() {
                    for kb in kb_cands.iter().flatten() {
                        let key = if ka <= kb {
                            (ka.clone(), kb.clone())
                        } else {
                            (kb.clone(), ka.clone())
                        };
                        if let Some(&d) = self.explicit_noe_map.get(&key) {
                            samples.push((1.0, d));
                        }
                    }
                }
            }
        }
        match samples.len() {
            0 => {
                // Only fall back to heavy-atom average if neither endpoint carries explicit slots!
                if slots_a.is_empty() && slots_b.is_empty() {
                    self.group_noe_dist[g_a][g_b]
                } else {
                    None
                }
            }
            1 => Some(samples[0].1),
            _ => boltzmann_effective_noe_distance(&samples),
        }
    }

    fn lookup_dihedral_deg(
        &self,
        g_a: usize,
        sub_a: u8,
        g_b: usize,
        sub_b: u8,
        is_hmbc: bool,
        orient_mask: u64,
    ) -> Option<f64> {
        if self.dihedral_map.is_empty() {
            return None;
        }
        let slot_a = self.slot_for_sub_proton(g_a, sub_a, orient_mask);
        let slot_b = if is_hmbc {
            None
        } else {
            self.slot_for_sub_proton(g_b, sub_b, orient_mask)
        };
        for &ua in &self.groups[g_a].atom_ids {
            for &vb in &self.groups[g_b].atom_ids {
                let mut ka_opts = Vec::with_capacity(2);
                if let Some(sa) = slot_a {
                    ka_opts.push(ProtonSiteKey::with_slot(ua, sa));
                }
                ka_opts.push(ProtonSiteKey::heavy(ua));

                let mut kb_opts = Vec::with_capacity(2);
                if let Some(sb) = slot_b {
                    kb_opts.push(ProtonSiteKey::with_slot(vb, sb));
                }
                kb_opts.push(ProtonSiteKey::heavy(vb));

                for ka in &ka_opts {
                    for kb in &kb_opts {
                        let key = if ka <= kb {
                            (ka.clone(), kb.clone())
                        } else {
                            (kb.clone(), ka.clone())
                        };
                        if let Some(&phi) = self.dihedral_map.get(&key) {
                            return Some(phi);
                        }
                    }
                }
            }
        }
        None
    }

    fn assigned_h_ppm(&self, state: &AssignmentState, g: usize) -> Option<f64> {
        if let Some(hsqc_idx) = state.hsqc_of_group[g] {
            Some(self.parsed.hsqc_pairs[hsqc_idx].f2_h_ppm)
        } else {
            state.h_of_group[g].map(|hi| self.parsed.obs_h[hi].ppm)
        }
    }

    fn assigned_c_ppm(&self, state: &AssignmentState, g: usize) -> Option<f64> {
        if let Some(hsqc_idx) = state.hsqc_of_group[g] {
            Some(self.parsed.hsqc_pairs[hsqc_idx].f1_c_ppm)
        } else {
            state.c_of_group[g].map(|ci| self.parsed.obs_c[ci].ppm)
        }
    }

    /// Find all assigned proton groups matching a 2D ¹H axis coordinate within tolerance
    /// (recording `sub_h = 0` for primary `Ha` and `sub_h = 1` for diastereotopic `CH2` partner `Hb`),
    /// writing `(group_idx, sub_h, dist_ppm)` into `out`.
    fn match_h_groups_into(
        &self,
        state: &AssignmentState,
        ch2_partners: &[Option<usize>],
        ppm: f64,
        out: &mut Vec<(usize, u8, f64)>,
    ) {
        out.clear();
        let mut best_d = f64::INFINITY;
        for g in 0..self.groups.len() {
            let d_primary = self
                .assigned_h_ppm(state, g)
                .map_or(f64::INFINITY, |obs_ppm| (obs_ppm - ppm).abs());
            let d_partner = ch2_partners
                .get(g)
                .copied()
                .flatten()
                .map_or(f64::INFINITY, |p_idx| {
                    (self.parsed.hsqc_pairs[p_idx].f2_h_ppm - ppm).abs()
                });

            let (d, sub_h) = if d_partner < d_primary {
                (d_partner, 1u8)
            } else {
                (d_primary, 0u8)
            };
            if d <= H_MATCH_TOL_2D_PPM {
                if d < best_d {
                    best_d = d;
                }
                out.push((g, sub_h, d));
            }
        }
        if out.is_empty() {
            return;
        }
        let cutoff = H_MATCH_TOL_2D_PPM.min(best_d + H_OVERLAP_BAND_PPM);
        out.retain(|&(_, _, d)| d <= cutoff);
        out.sort_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.0.cmp(&b.0)));
    }

    /// Find all assigned carbon groups matching a 2D ¹³C axis coordinate within tolerance,
    /// writing `(group_idx, 0, dist_ppm)` into `out`.
    fn match_c_groups_into(
        &self,
        state: &AssignmentState,
        ppm: f64,
        out: &mut Vec<(usize, u8, f64)>,
    ) {
        out.clear();
        let mut best_d = f64::INFINITY;
        for g in 0..self.groups.len() {
            if let Some(obs_ppm) = self.assigned_c_ppm(state, g) {
                let d = (obs_ppm - ppm).abs();
                if d <= C_MATCH_TOL_2D_PPM {
                    if d < best_d {
                        best_d = d;
                    }
                    out.push((g, 0u8, d));
                }
            }
        }
        if out.is_empty() {
            return;
        }
        let cutoff = C_MATCH_TOL_2D_PPM.min(best_d + C_OVERLAP_BAND_PPM);
        out.retain(|&(_, _, d)| d <= cutoff);
        out.sort_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.0.cmp(&b.0)));
    }
}

/// Smooth 1D chemical shift agreement term in `(-∞, +2.4]`.
/// Gentle within empirical shift uncertainty, steep linear penalty across chemical regions.
#[inline]
fn shift_agreement_term(abs_delta: f64, scale: f64) -> f64 {
    let z = (abs_delta / scale).clamp(0.0, 1e6);
    let gauss = 2.4 * (-0.5 * z * z).exp();
    let excess = (z - 1.5).max(0.0);
    gauss - 1.5 * excess
}

fn normalize_mult_token(raw: &str) -> String {
    raw.trim()
        .to_ascii_lowercase()
        .replace("(neg)", "")
        .replace("(inv)", "")
        .trim()
        .to_string()
}

fn multiplicity_penalty(exp_mult: &str, pred_mult: &str) -> f64 {
    let e = normalize_mult_token(exp_mult);
    let p = normalize_mult_token(pred_mult);
    if e.is_empty() || p.is_empty() {
        return 0.0;
    }
    if e == p {
        return 0.0;
    }
    if e == "m" || p == "m" {
        return 0.08;
    }
    if (p == "br s" && e == "s") || (e == "br s" && p == "s") {
        return 0.03;
    }
    if (p == "dd" && matches!(e.as_str(), "d" | "t" | "dd" | "dt"))
        || (e == "dd" && matches!(p.as_str(), "d" | "t" | "dd" | "dt"))
    {
        return 0.12;
    }
    0.40
}

#[derive(Clone, Debug)]
enum PeakOutcome {
    Satisfied {
        f2_group: usize,
        f1_group: usize,
        bond_distance: Option<u8>,
        noe_distance: Option<f64>,
        score: f64,
        rationale: String,
    },
    Contradiction {
        f2_group: Option<usize>,
        f1_group: Option<usize>,
        bond_distance: Option<u8>,
        noe_distance: Option<f64>,
        penalty: f64,
        reason: String,
    },
    Neutral {
        score: f64,
        note: String,
    },
}

fn eval_cosy_pair(
    ctx: &SolverContext<'_>,
    g_f2: usize,
    sub_f2: u8,
    g_f1: usize,
    sub_f1: u8,
    peak: &CrossPeakObs2D,
    orient_mask: u64,
) -> PeakOutcome {
    // Diagonal peak check for single-atom self-match.
    if g_f2 == g_f1 && (peak.f2_ppm - peak.f1_ppm).abs() < 0.03 {
        return PeakOutcome::Neutral {
            score: 0.0,
            note: "diagonal COSY peak".to_string(),
        };
    }
    // Geminal 2J(H,H) COSY applies to both single-atom and symmetry-equivalent CH2 groups.
    if g_f2 == g_f1 && ctx.groups[g_f2].h_count_per_atom == 2 {
        return PeakOutcome::Satisfied {
            f2_group: g_f2,
            f1_group: g_f1,
            bond_distance: Some(0),
            noe_distance: None,
            score: 1.60,
            rationale: "Geminal 2J(H,H) COSY on diastereotopic CH2".to_string(),
        };
    }
    let d = ctx.group_bond_dist[g_f2][g_f1];
    if g_f2 == g_f1 && ctx.groups[g_f2].atom_ids.len() == 1 {
        return PeakOutcome::Neutral {
            score: -0.40,
            note: "off-diagonal COSY on non-CH2 single site".to_string(),
        };
    }
    match d {
        Some(1) => {
            if let Some(phi) =
                ctx.lookup_dihedral_deg(g_f2, sub_f2, g_f1, sub_f1, false, orient_mask)
            {
                let j_est = karplus_3j_hh_hz(phi);
                let atten = karplus_transfer_attenuation(phi, false);
                let score = 1.80 * (0.20 + 0.80 * atten);
                PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: Some(1),
                    noe_distance: None,
                    score,
                    rationale: format!(
                        "Vicinal 3J(H,H) COSY (1 heavy-atom bond; Karplus φ = {:.1}°, ^3J ≈ {:.2} Hz)",
                        fold_dihedral_deg(phi),
                        j_est
                    ),
                }
            } else {
                PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: Some(1),
                    noe_distance: None,
                    score: 1.80,
                    rationale: "Vicinal 3J(H,H) COSY (1 heavy-atom bond)".to_string(),
                }
            }
        }
        Some(2) => PeakOutcome::Satisfied {
            f2_group: g_f2,
            f1_group: g_f1,
            bond_distance: Some(2),
            noe_distance: None,
            score: 0.65,
            rationale: "Long-range 4J(H,H) COSY (2 heavy-atom bonds)".to_string(),
        },
        Some(3) => PeakOutcome::Satisfied {
            f2_group: g_f2,
            f1_group: g_f1,
            bond_distance: Some(3),
            noe_distance: None,
            score: 0.20,
            rationale: "Weak 5J(H,H) COSY (3 heavy-atom bonds)".to_string(),
        },
        other => {
            let dist_desc = other.map_or_else(|| ">6".to_string(), |v| v.to_string());
            PeakOutcome::Contradiction {
                f2_group: Some(g_f2),
                f1_group: Some(g_f1),
                bond_distance: other,
                noe_distance: None,
                penalty: 2.80,
                reason: format!(
                    "COSY cross-peak contradicts molecular graph: heavy-atom distance {dist_desc} bonds (expected 1..=3)"
                ),
            }
        }
    }
}

fn eval_hmbc_pair(
    ctx: &SolverContext<'_>,
    g_f2: usize,
    sub_f2: u8,
    g_f1: usize,
    orient_mask: u64,
) -> PeakOutcome {
    let d = ctx.group_bond_dist[g_f2][g_f1];
    match d {
        Some(2) => {
            if let Some(phi) =
                ctx.lookup_dihedral_deg(g_f2, sub_f2, g_f1, 0, true, orient_mask)
            {
                let j_est = karplus_3j_ch_hz(phi);
                let atten = karplus_transfer_attenuation(phi, true);
                let score = 2.40 * (0.20 + 0.80 * atten);
                PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: Some(2),
                    noe_distance: None,
                    score,
                    rationale: format!(
                        "3J(C,H) HMBC correlation (2 heavy-atom bonds; Karplus φ = {:.1}°, ^3J ≈ {:.2} Hz)",
                        fold_dihedral_deg(phi),
                        j_est
                    ),
                }
            } else {
                PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: Some(2),
                    noe_distance: None,
                    score: 2.40,
                    rationale: "3J(C,H) HMBC correlation (2 heavy-atom bonds)".to_string(),
                }
            }
        }
        Some(1) => PeakOutcome::Satisfied {
            f2_group: g_f2,
            f1_group: g_f1,
            bond_distance: Some(1),
            noe_distance: None,
            score: 1.85,
            rationale: "2J(C,H) HMBC correlation (1 heavy-atom bond)".to_string(),
        },
        Some(3) => PeakOutcome::Satisfied {
            f2_group: g_f2,
            f1_group: g_f1,
            bond_distance: Some(3),
            noe_distance: None,
            score: 0.30,
            rationale: "Weak 4J(C,H) HMBC correlation (3 heavy-atom bonds)".to_string(),
        },
        Some(0) => PeakOutcome::Neutral {
            score: -0.80,
            note: "1J(C,H) direct carbon breakthrough in HMBC (0 heavy-atom bonds)".to_string(),
        },
        Some(4) => PeakOutcome::Neutral {
            score: -1.40,
            note: "5J(C,H) unsupported HMBC distance (4 heavy-atom bonds)".to_string(),
        },
        other => {
            let dist_desc = other.map_or_else(|| ">6".to_string(), |v| v.to_string());
            PeakOutcome::Contradiction {
                f2_group: Some(g_f2),
                f1_group: Some(g_f1),
                bond_distance: other,
                noe_distance: None,
                penalty: 3.50,
                reason: format!(
                    "HMBC cross-peak contradicts molecular graph: heavy-atom distance {dist_desc} bonds (> 4 bonds)"
                ),
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn eval_noesy_pair(
    ctx: &SolverContext<'_>,
    g_f2: usize,
    sub_f2: u8,
    g_f1: usize,
    sub_f1: u8,
    ch2_partners: &[Option<usize>],
    orient_mask: u64,
    peak: &CrossPeakObs2D,
    intensity_class: NoeIntensityClass,
) -> PeakOutcome {
    if g_f2 == g_f1 && (peak.f2_ppm - peak.f1_ppm).abs() < 0.03 {
        return PeakOutcome::Neutral {
            score: 0.0,
            note: "diagonal NOESY/ROESY peak".to_string(),
        };
    }
    let kind_name = peak.kind.short_name();
    let bond_d = ctx.group_bond_dist[g_f2][g_f1];
    let Some(r_eff) =
        ctx.lookup_noe_distance(g_f2, sub_f2, g_f1, sub_f1, ch2_partners, orient_mask)
    else {
        if ctx.noe_map.is_empty() && ctx.explicit_noe_map.is_empty() {
            // No 3D distances supplied at all: fall back cautiously to short-range topology.
            return match bond_d {
                Some(0..=2) => PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: bond_d,
                    noe_distance: None,
                    score: 0.60,
                    rationale: format!(
                        "{kind_name} ({}) supported by short topological proximity ({} bonds; no 3D conformer distances)",
                        intensity_class.label(),
                        bond_d.unwrap_or(0)
                    ),
                },
                _ => PeakOutcome::Neutral {
                    score: 0.0,
                    note: "no 3D conformer distances available".to_string(),
                },
            };
        }
        // 3D distances were provided for the molecule, but this pair has no entry (unconfirmed / > cutoff).
        let unconfirmed_pen = match intensity_class {
            NoeIntensityClass::Strong => -2.00,
            NoeIntensityClass::Medium => -1.80,
            NoeIntensityClass::Weak => -1.60,
        };
        return PeakOutcome::Neutral {
            score: unconfirmed_pen,
            note: "pair absent from 3D NOE distance table".to_string(),
        };
    };

    if r_eff > NOE_HARD_CONTRADICTION_ANGSTROM {
        return PeakOutcome::Contradiction {
            f2_group: Some(g_f2),
            f1_group: Some(g_f1),
            bond_distance: bond_d,
            noe_distance: Some(round3(r_eff)),
            penalty: 3.50,
            reason: format!(
                "{kind_name} ({}) contradicted by 3D conformer distance {r_eff:.2} Å (> {NOE_HARD_CONTRADICTION_ANGSTROM:.1} Å cutoff)",
                intensity_class.label()
            ),
        };
    }

    let limit = intensity_class.max_satisfied_angstrom();
    match intensity_class {
        NoeIntensityClass::Strong => {
            if r_eff < limit {
                let closeness = ((limit - r_eff) / 1.4).clamp(0.0, 1.0);
                let score = 2.40 + 0.60 * closeness;
                PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: bond_d,
                    noe_distance: Some(round3(r_eff)),
                    score,
                    rationale: format!(
                        "Strong {kind_name} satisfied by 3D distance {r_eff:.2} Å (< {limit:.1} Å)"
                    ),
                }
            } else if r_eff > 4.2 {
                PeakOutcome::Contradiction {
                    f2_group: Some(g_f2),
                    f1_group: Some(g_f1),
                    bond_distance: bond_d,
                    noe_distance: Some(round3(r_eff)),
                    penalty: 2.20,
                    reason: format!(
                        "Strong {kind_name} contradicted by 3D distance {r_eff:.2} Å (expected < {limit:.1} Å)"
                    ),
                }
            } else {
                PeakOutcome::Neutral {
                    score: -1.00,
                    note: format!("Strong {kind_name} 3D distance {r_eff:.2} Å exceeds {limit:.1} Å limit"),
                }
            }
        }
        NoeIntensityClass::Medium => {
            if r_eff < limit {
                let fit = 1.0 - ((r_eff - 3.0).abs() / 2.2).clamp(0.0, 1.0);
                let score = 1.80 + 0.40 * fit;
                PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: bond_d,
                    noe_distance: Some(round3(r_eff)),
                    score,
                    rationale: format!(
                        "Medium {kind_name} satisfied by 3D distance {r_eff:.2} Å (< {limit:.1} Å)"
                    ),
                }
            } else {
                PeakOutcome::Neutral {
                    score: -1.20,
                    note: format!("Medium {kind_name} 3D distance {r_eff:.2} Å exceeds {limit:.1} Å limit"),
                }
            }
        }
        NoeIntensityClass::Weak => {
            if r_eff < limit {
                let fit = 1.0 - ((r_eff - 4.0).abs() / 2.5).clamp(0.0, 1.0);
                let score = 1.20 + 0.30 * fit;
                PeakOutcome::Satisfied {
                    f2_group: g_f2,
                    f1_group: g_f1,
                    bond_distance: bond_d,
                    noe_distance: Some(round3(r_eff)),
                    score,
                    rationale: format!(
                        "Weak {kind_name} satisfied by 3D distance {r_eff:.2} Å (< {limit:.1} Å)"
                    ),
                }
            } else {
                PeakOutcome::Neutral {
                    score: -0.60,
                    note: format!("Weak {kind_name} 3D distance {r_eff:.2} Å exceeds {limit:.1} Å limit"),
                }
            }
        }
    }
}

fn outcome_net_score(outcome: &PeakOutcome) -> f64 {
    match outcome {
        PeakOutcome::Satisfied { score, .. } => *score,
        PeakOutcome::Contradiction { penalty, .. } => -*penalty,
        PeakOutcome::Neutral { score, .. } => *score,
    }
}

#[derive(Default)]
struct ObjScratch {
    used_hsqc: Vec<bool>,
    used_obs_h: Vec<bool>,
    used_obs_c: Vec<bool>,
    ch2_partners: Vec<Option<usize>>,
    ch2_cands: Vec<(f64, f64, usize, usize)>,
    f2_cands: Vec<(usize, u8, f64)>,
    f1_cands: Vec<(usize, u8, f64)>,
}

/// Match unassigned diastereotopic `CH2` partner HSQC peaks (`Hb`) to assigned `CH2` groups,
/// picking closest `|Δf1_c|` first and enforcing proton shift plausibility bounds.
fn resolve_ch2_partners(
    ctx: &SolverContext<'_>,
    state: &AssignmentState,
    used_hsqc: &[bool],
    ch2_partners: &mut Vec<Option<usize>>,
    ch2_cands: &mut Vec<(f64, f64, usize, usize)>,
) {
    ch2_partners.clear();
    ch2_partners.resize(ctx.groups.len(), None);
    ch2_cands.clear();

    for (hsqc_idx, &used) in used_hsqc.iter().enumerate() {
        if used {
            continue;
        }
        let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
        if pair.expected_ch2 == Some(false) {
            continue;
        }
        for (g_idx, g) in ctx.groups.iter().enumerate() {
            if g.h_count_per_atom != 2 {
                continue;
            }
            let Some(assigned_hsqc) = state.hsqc_of_group[g_idx] else {
                continue;
            };
            let partner = &ctx.parsed.hsqc_pairs[assigned_hsqc];
            if partner.expected_ch2 == Some(false) {
                continue;
            }
            let dc = (partner.f1_c_ppm - pair.f1_c_ppm).abs();
            let dh_gem = (partner.f2_h_ppm - pair.f2_h_ppm).abs();
            if dc > CH2_PARTNER_MAX_DELTA_C_PPM
                || !(CH2_PARTNER_MIN_DELTA_H_PPM..=CH2_PARTNER_MAX_DELTA_H_PPM).contains(&dh_gem)
            {
                continue;
            }
            let pred_err = g
                .pred_h_ppm
                .map_or(0.0, |p| (pair.f2_h_ppm - p).abs());
            if pred_err > CH2_PARTNER_MAX_PRED_H_ERR_PPM {
                continue;
            }
            ch2_cands.push((dc, pred_err, g_idx, hsqc_idx));
        }
    }

    ch2_cands.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then_with(|| a.1.total_cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| a.3.cmp(&b.3))
    });

    for &(_, _, g_idx, hsqc_idx) in ch2_cands.iter() {
        if ch2_partners[g_idx].is_none() && !ch2_partners.contains(&Some(hsqc_idx)) {
            ch2_partners[g_idx] = Some(hsqc_idx);
        }
    }
}

fn evaluate_non_hsqc_peak(
    ctx: &SolverContext<'_>,
    state: &AssignmentState,
    ch2_partners: &[Option<usize>],
    orient_mask: u64,
    peak: &CrossPeakObs2D,
    f2_cands: &mut Vec<(usize, u8, f64)>,
    f1_cands: &mut Vec<(usize, u8, f64)>,
) -> PeakOutcome {
    // Support zero-intensity missing-correlation gates when Karplus dihedrals are supplied.
    if peak.intensity == 0.0
        && !ctx.dihedral_map.is_empty()
        && matches!(peak.kind, Experiment2DKind::Cosy | Experiment2DKind::Hmbc)
    {
        let absent = AbsentCorrelationObs2D {
            id: peak.id.clone(),
            kind: peak.kind,
            f2_ppm: peak.f2_ppm,
            f1_ppm: peak.f1_ppm,
        };
        return evaluate_absent_2d_peak(
            ctx,
            state,
            ch2_partners,
            orient_mask,
            &absent,
            f2_cands,
            f1_cands,
        );
    }

    ctx.match_h_groups_into(state, ch2_partners, peak.f2_ppm, f2_cands);
    match peak.kind {
        Experiment2DKind::Hmbc => ctx.match_c_groups_into(state, peak.f1_ppm, f1_cands),
        Experiment2DKind::Cosy
        | Experiment2DKind::Noesy { .. }
        | Experiment2DKind::Roesy { .. } => {
            ctx.match_h_groups_into(state, ch2_partners, peak.f1_ppm, f1_cands);
        }
        Experiment2DKind::Hsqc { .. } => {
            return PeakOutcome::Neutral {
                score: 0.0,
                note: String::new(),
            };
        }
    }

    if f2_cands.is_empty() || f1_cands.is_empty() {
        return PeakOutcome::Neutral {
            score: -1.20,
            note: "unmatched 2D cross-peak (no assigned site within chemical-shift tolerance)".to_string(),
        };
    }

    let mut best_outcome: Option<PeakOutcome> = None;
    let mut best_rank_key = f64::NEG_INFINITY;

    for &(g2, sub2, df2) in f2_cands.iter() {
        for &(g1, sub1, df1) in f1_cands.iter() {
            let has_resolved_ch2_pair = ctx.groups[g2].h_count_per_atom == 2
                && ch2_partners.get(g2).copied().flatten().is_some();
            if !matches!(peak.kind, Experiment2DKind::Hmbc)
                && g2 == g1
                && !has_resolved_ch2_pair
                && (f2_cands.len() > 1 || f1_cands.len() > 1)
                && (peak.f2_ppm - peak.f1_ppm).abs() >= 0.03
            {
                continue;
            }
            let outcome = match peak.kind {
                Experiment2DKind::Cosy => {
                    eval_cosy_pair(ctx, g2, sub2, g1, sub1, peak, orient_mask)
                }
                Experiment2DKind::Hmbc => eval_hmbc_pair(ctx, g2, sub2, g1, orient_mask),
                Experiment2DKind::Noesy { intensity_class }
                | Experiment2DKind::Roesy { intensity_class } => eval_noesy_pair(
                    ctx,
                    g2,
                    sub2,
                    g1,
                    sub1,
                    ch2_partners,
                    orient_mask,
                    peak,
                    intensity_class,
                ),
                Experiment2DKind::Hsqc { .. } => PeakOutcome::Neutral {
                    score: 0.0,
                    note: String::new(),
                },
            };
            let f1_scale = if matches!(peak.kind, Experiment2DKind::Hmbc) {
                0.50
            } else {
                0.06
            };
            let coord_tiebreak = -0.15 * ((df2 / 0.06).powi(2) + (df1 / f1_scale).powi(2));
            let rank_key = outcome_net_score(&outcome) + coord_tiebreak;
            if rank_key > best_rank_key {
                best_rank_key = rank_key;
                best_outcome = Some(outcome);
            }
        }
    }

    best_outcome.unwrap_or_else(|| PeakOutcome::Neutral {
        score: -1.20,
        note: "unmatched 2D cross-peak".to_string(),
    })
}

fn evaluate_absent_2d_peak(
    ctx: &SolverContext<'_>,
    state: &AssignmentState,
    ch2_partners: &[Option<usize>],
    orient_mask: u64,
    absent: &AbsentCorrelationObs2D,
    f2_cands: &mut Vec<(usize, u8, f64)>,
    f1_cands: &mut Vec<(usize, u8, f64)>,
) -> PeakOutcome {
    let is_hmbc = matches!(absent.kind, Experiment2DKind::Hmbc);
    if !matches!(absent.kind, Experiment2DKind::Cosy | Experiment2DKind::Hmbc) {
        return PeakOutcome::Neutral {
            score: 0.0,
            note: String::new(),
        };
    }

    ctx.match_h_groups_into(state, ch2_partners, absent.f2_ppm, f2_cands);
    if is_hmbc {
        ctx.match_c_groups_into(state, absent.f1_ppm, f1_cands);
    } else {
        ctx.match_h_groups_into(state, ch2_partners, absent.f1_ppm, f1_cands);
    }

    if f2_cands.is_empty() || f1_cands.is_empty() {
        return PeakOutcome::Neutral {
            score: 0.0,
            note: "absent 2D correlation outside assigned shift window".to_string(),
        };
    }

    let &(g2, sub2, _) = &f2_cands[0];
    let &(g1, sub1, _) = &f1_cands[0];
    let bond_d = ctx.group_bond_dist[g2][g1];
    let expected_vicinal_d = if is_hmbc { 2 } else { 1 };
    let exp_name = absent.kind.short_name();

    if bond_d != Some(expected_vicinal_d) {
        // Long-range (>3J) absence is naturally expected even without a Karplus null.
        return PeakOutcome::Satisfied {
            f2_group: g2,
            f1_group: g1,
            bond_distance: bond_d,
            noe_distance: None,
            score: 0.60,
            rationale: format!("Expected absent {exp_name} beyond vicinal 3J coupling range"),
        };
    }

    if let Some(phi) = ctx.lookup_dihedral_deg(g2, sub2, g1, sub1, is_hmbc, orient_mask) {
        let folded = fold_dihedral_deg(phi);
        let j_hz = if is_hmbc {
            karplus_3j_ch_hz(folded)
        } else {
            karplus_3j_hh_hz(folded)
        };
        if is_karplus_null_dihedral(folded) {
            return PeakOutcome::Satisfied {
                f2_group: g2,
                f1_group: g1,
                bond_distance: bond_d,
                noe_distance: None,
                score: 1.60,
                rationale: format!(
                    "Missing 3J {exp_name} peak expected by Karplus dihedral attenuation (φ = {folded:.1}° within 90° ± 15° null; ^3J ≈ {j_hz:.2} Hz)"
                ),
            };
        }
        if j_hz >= 5.0 {
            return PeakOutcome::Contradiction {
                f2_group: Some(g2),
                f1_group: Some(g1),
                bond_distance: bond_d,
                noe_distance: None,
                penalty: 2.40,
                reason: format!(
                    "Missing 3J {exp_name} peak contradicts non-orthogonal dihedral φ = {folded:.1}° (Karplus ^3J ≈ {j_hz:.2} Hz expects strong transfer)"
                ),
            };
        }
    }

    PeakOutcome::Neutral {
        score: 0.0,
        note: format!("absent 3J {exp_name} without decisive Karplus angle"),
    }
}

/// Optimize 1-to-1 prochiral `CH2` proton slot orientations (`orient_mask`) for `(state, ch2_partners)`.
fn resolve_best_prochiral_orientation(
    ctx: &SolverContext<'_>,
    state: &AssignmentState,
    ch2_partners: &[Option<usize>],
    f2_cands: &mut Vec<(usize, u8, f64)>,
    f1_cands: &mut Vec<(usize, u8, f64)>,
) -> u64 {
    let n_slotted = ctx.slotted_groups.len();
    if n_slotted == 0 {
        return 0;
    }
    let enum_bits = n_slotted.min(6);
    let max_mask = 1u64 << enum_bits;
    let mut best_mask = 0u64;
    let mut best_score = f64::NEG_INFINITY;

    for mask in 0..max_mask {
        let mut s = 0.0_f64;
        for &peak_idx in &ctx.parsed.non_hsqc_peaks {
            let peak = &ctx.data.cross_peaks_2d[peak_idx];
            let out =
                evaluate_non_hsqc_peak(ctx, state, ch2_partners, mask, peak, f2_cands, f1_cands);
            s += outcome_net_score(&out);
        }
        for absent in ctx.absent_peaks {
            let out =
                evaluate_absent_2d_peak(ctx, state, ch2_partners, mask, absent, f2_cands, f1_cands);
            s += outcome_net_score(&out);
        }
        if s > best_score {
            best_score = s;
            best_mask = mask;
        }
    }
    best_mask
}

/// Evaluate total joint objective (higher is better) for a candidate [`AssignmentState`],
/// reusing caller-owned scratch buffers to avoid per-evaluation heap allocations.
fn evaluate_joint_objective_with_scratch(
    ctx: &SolverContext<'_>,
    state: &AssignmentState,
    scratch: &mut ObjScratch,
) -> f64 {
    let mut total = 0.0_f64;

    scratch.used_hsqc.clear();
    scratch.used_hsqc.resize(ctx.parsed.hsqc_pairs.len(), false);
    scratch.used_obs_h.clear();
    scratch.used_obs_h.resize(ctx.parsed.obs_h.len(), false);
    scratch.used_obs_c.clear();
    scratch.used_obs_c.resize(ctx.parsed.obs_c.len(), false);

    for (g_idx, g) in ctx.groups.iter().enumerate() {
        // 1D 1H agreement
        if let Some(pred_h) = g.pred_h_ppm {
            if let Some(obs_h_ppm) = ctx.assigned_h_ppm(state, g_idx) {
                let h_scale = if g.role == SiteRole::ExchangeableProton {
                    1.50
                } else {
                    0.50
                };
                total += shift_agreement_term((obs_h_ppm - pred_h).abs(), h_scale);

                if let Some(hi) = state.h_of_group[g_idx] {
                    scratch.used_obs_h[hi] = true;
                    let oh = &ctx.parsed.obs_h[hi];
                    if let Some(int_h) = oh.integral_h {
                        let int_err = (int_h - f64::from(g.total_h)).abs();
                        total += 0.60 * (-0.5 * (int_err / 0.65).powi(2)).exp() - 0.85 * int_err;
                    }
                    if let (Some(exp_m), Some(pred_m)) = (&oh.multiplicity, &g.pred_h_mult) {
                        let m_pen = multiplicity_penalty(exp_m, pred_m);
                        total += if m_pen == 0.0 { 0.25 } else { -m_pen };
                    }
                }
            } else if !ctx.parsed.obs_h.is_empty() && g.role == SiteRole::ProtonatedCarbon {
                // Mild penalty for missing expected protonated site when proton spectrum is present.
                total -= 0.45;
            }
        }

        // 1D 13C agreement (prevent two distinct SiteGroups from double-collecting 1D 13C credit
        // on the same shared `obs_c_idx`).
        if let Some(pred_c) = g.pred_c_ppm {
            if let Some(obs_c_ppm) = ctx.assigned_c_ppm(state, g_idx) {
                let duplicate_c_claim = state.c_of_group[g_idx].is_some_and(|ci| scratch.used_obs_c[ci]);
                if duplicate_c_claim {
                    total -= 2.50;
                } else {
                    total += shift_agreement_term((obs_c_ppm - pred_c).abs(), 5.0);
                    if let Some(ci) = state.c_of_group[g_idx] {
                        scratch.used_obs_c[ci] = true;
                        let oc = &ctx.parsed.obs_c[ci];
                        if let Some(hint_h) = oc.h_count_hint {
                            if hint_h == g.h_count_per_atom {
                                total += 0.80;
                            } else {
                                total -= 4.00;
                            }
                        }
                        if let Some(c_is_ch2) = oc.is_ch2 {
                            let pred_ch2 = g.h_count_per_atom == 2;
                            if g.h_count_per_atom == 0 || c_is_ch2 != pred_ch2 {
                                total -= 5.00;
                            } else {
                                total += 0.60;
                            }
                        }
                    }
                }
            } else if !ctx.parsed.obs_c.is_empty() {
                total -= 0.45;
            }
        }

        // HSQC one-bond & CH2 polarity score
        if let Some(hsqc_idx) = state.hsqc_of_group[g_idx] {
            scratch.used_hsqc[hsqc_idx] = true;
            let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
            match pair.expected_ch2 {
                Some(exp_ch2) => {
                    let pred_ch2 = g.h_count_per_atom == 2;
                    if exp_ch2 == pred_ch2 {
                        total += 2.50;
                    } else {
                        total -= 12.00;
                    }
                }
                None => {
                    total += 2.00;
                }
            }
        }
    }

    // Resolve diastereotopic CH2 second-proton HSQC partners (closest |Δf1_c| + 1H shift bound)
    // before evaluating COSY/HMBC/NOESY/ROESY so Hb correlations are visible to the solver.
    resolve_ch2_partners(
        ctx,
        state,
        &scratch.used_hsqc,
        &mut scratch.ch2_partners,
        &mut scratch.ch2_cands,
    );

    for (g_idx, &opt_partner) in scratch.ch2_partners.iter().enumerate() {
        if let Some(hsqc_idx) = opt_partner {
            scratch.used_hsqc[hsqc_idx] = true;
            let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
            total += if pair.expected_ch2 == Some(true) {
                2.50
            } else {
                2.00
            };
            if let Some(pred_h) = ctx.groups[g_idx].pred_h_ppm {
                total += shift_agreement_term((pair.f2_h_ppm - pred_h).abs(), 0.50);
            }
            scratch.used_obs_h[pair.obs_h_idx] = true;
            scratch.used_obs_c[pair.obs_c_idx] = true;
        }
    }

    // Penalize unexplained observed HSQC peaks and unexplained 1D signals.
    for &used in &scratch.used_hsqc {
        if !used {
            total -= 4.50;
        }
    }
    for (hi, oh) in ctx.parsed.obs_h.iter().enumerate() {
        if oh.from_1d && !scratch.used_obs_h[hi] {
            total -= 1.60;
        }
    }
    for (ci, oc) in ctx.parsed.obs_c.iter().enumerate() {
        if oc.from_1d && !scratch.used_obs_c[ci] {
            total -= 1.60;
        }
    }

    // Evaluate all COSY, HMBC, NOESY, ROESY cross-peaks with both Ha and Hb visible
    // and optimal 1-to-1 prochiral proton orientation.
    let orient_mask = resolve_best_prochiral_orientation(
        ctx,
        state,
        &scratch.ch2_partners,
        &mut scratch.f2_cands,
        &mut scratch.f1_cands,
    );
    for &peak_idx in &ctx.parsed.non_hsqc_peaks {
        let peak = &ctx.data.cross_peaks_2d[peak_idx];
        let outcome = evaluate_non_hsqc_peak(
            ctx,
            state,
            &scratch.ch2_partners,
            orient_mask,
            peak,
            &mut scratch.f2_cands,
            &mut scratch.f1_cands,
        );
        total += outcome_net_score(&outcome);
    }
    for absent in ctx.absent_peaks {
        let outcome = evaluate_absent_2d_peak(
            ctx,
            state,
            &scratch.ch2_partners,
            orient_mask,
            absent,
            &mut scratch.f2_cands,
            &mut scratch.f1_cands,
        );
        total += outcome_net_score(&outcome);
    }

    total
}

// ============================================================================
// Stage 1 (Hungarian Initialization) & Stage 2 (Joint Refinement)
// ============================================================================

fn build_initial_hungarian_assignment(ctx: &SolverContext<'_>) -> AssignmentState {
    let mut state = AssignmentState::new(ctx.groups.len());
    let mut used_h = vec![false; ctx.parsed.obs_h.len()];
    let mut used_c = vec![false; ctx.parsed.obs_c.len()];

    // Step 1A: Match protonated carbons to HSQC pairs (1J C-H + CH2 polarity).
    // When two confirmed diastereotopic CH2 HSQC peaks share the same `obs_c_idx`, offer only one
    // primary representative per confirmed-CH2 `obs_c_idx` to Stage 1 Hungarian so two distinct
    // SiteGroups never split one confirmed CH2 carbon; the partner Hb is resolved via
    // `resolve_ch2_partners`.
    if !ctx.prot_c_indices.is_empty() && !ctx.parsed.hsqc_pairs.is_empty() {
        let mut seen_ch2_obs_c: BTreeSet<usize> = BTreeSet::new();
        let primary_hsqc_indices: Vec<usize> = (0..ctx.parsed.hsqc_pairs.len())
            .filter(|&idx| {
                let pair = &ctx.parsed.hsqc_pairs[idx];
                let is_confirmed_ch2 = pair.expected_ch2 == Some(true)
                    || ctx.parsed.obs_c[pair.obs_c_idx].is_ch2 == Some(true);
                !is_confirmed_ch2 || seen_ch2_obs_c.insert(pair.obs_c_idx)
            })
            .collect();

        const INELIGIBLE: f64 = 1_000.0;
        let mut costs =
            vec![vec![INELIGIBLE; primary_hsqc_indices.len()]; ctx.prot_c_indices.len()];

        for (r, &g_idx) in ctx.prot_c_indices.iter().enumerate() {
            let g = &ctx.groups[g_idx];
            let pred_h = g.pred_h_ppm.unwrap_or(0.0);
            let pred_c = g.pred_c_ppm.unwrap_or(0.0);

            for (c, &hsqc_idx) in primary_hsqc_indices.iter().enumerate() {
                let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
                let dh = (pair.f2_h_ppm - pred_h).abs();
                let dc = (pair.f1_c_ppm - pred_c).abs();
                if dh > 4.0 && dc > 45.0 {
                    continue;
                }
                let mut cost = dh / 0.65 + dc / 6.0;
                let oh = &ctx.parsed.obs_h[pair.obs_h_idx];
                let oc = &ctx.parsed.obs_c[pair.obs_c_idx];

                if let Some(int_h) = oh.integral_h {
                    cost += (int_h - f64::from(g.total_h)).abs() * 0.60;
                }
                if let (Some(exp_m), Some(pred_m)) = (&oh.multiplicity, &g.pred_h_mult) {
                    cost += multiplicity_penalty(exp_m, pred_m);
                }
                if let Some(exp_ch2) = pair.expected_ch2
                    && exp_ch2 != (g.h_count_per_atom == 2)
                {
                    cost += 50.0;
                }
                if let Some(hint_h) = oc.h_count_hint
                    && hint_h != g.h_count_per_atom
                {
                    cost += 25.0;
                }
                costs[r][c] = cost;
            }
        }

        for (r, c) in solve_hungarian(&costs) {
            if costs[r][c] >= INELIGIBLE * 0.5 {
                continue;
            }
            let g_idx = ctx.prot_c_indices[r];
            let hsqc_idx = primary_hsqc_indices[c];
            let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
            state.assign_hsqc(g_idx, hsqc_idx, pair);
            used_h[pair.obs_h_idx] = true;
            used_c[pair.obs_c_idx] = true;
        }
    }

    // Step 1B: Assign remaining protonated carbons (when HSQC absent or incomplete) from 1D H & C.
    let unassigned_prot_c: Vec<usize> = ctx
        .prot_c_indices
        .iter()
        .copied()
        .filter(|&g| state.hsqc_of_group[g].is_none())
        .collect();
    if !unassigned_prot_c.is_empty() {
        let free_h: Vec<usize> = (0..ctx.parsed.obs_h.len())
            .filter(|&hi| !used_h[hi] && !ctx.parsed.obs_h[hi].hsqc_linked)
            .collect();
        if !free_h.is_empty() {
            const INELIGIBLE: f64 = 1_000.0;
            let mut costs = vec![vec![INELIGIBLE; free_h.len()]; unassigned_prot_c.len()];
            for (r, &g_idx) in unassigned_prot_c.iter().enumerate() {
                let g = &ctx.groups[g_idx];
                let pred_h = g.pred_h_ppm.unwrap_or(0.0);
                for (c, &hi) in free_h.iter().enumerate() {
                    let oh = &ctx.parsed.obs_h[hi];
                    let dh = (oh.ppm - pred_h).abs();
                    if dh > 3.5 {
                        continue;
                    }
                    let mut cost = dh / 0.65;
                    if let Some(int_h) = oh.integral_h {
                        cost += (int_h - f64::from(g.total_h)).abs() * 0.55;
                    }
                    if let (Some(exp_m), Some(pred_m)) = (&oh.multiplicity, &g.pred_h_mult) {
                        cost += multiplicity_penalty(exp_m, pred_m);
                    }
                    costs[r][c] = cost;
                }
            }
            for (r, c) in solve_hungarian(&costs) {
                if costs[r][c] < INELIGIBLE * 0.5 {
                    let g_idx = unassigned_prot_c[r];
                    let hi = free_h[c];
                    state.h_of_group[g_idx] = Some(hi);
                    used_h[hi] = true;
                }
            }
        }

        let free_c: Vec<usize> = (0..ctx.parsed.obs_c.len())
            .filter(|&ci| !used_c[ci] && !ctx.parsed.obs_c[ci].hsqc_linked)
            .collect();
        if !free_c.is_empty() {
            const INELIGIBLE: f64 = 1_000.0;
            let mut costs = vec![vec![INELIGIBLE; free_c.len()]; unassigned_prot_c.len()];
            for (r, &g_idx) in unassigned_prot_c.iter().enumerate() {
                let g = &ctx.groups[g_idx];
                let pred_c = g.pred_c_ppm.unwrap_or(0.0);
                for (c, &ci) in free_c.iter().enumerate() {
                    let oc = &ctx.parsed.obs_c[ci];
                    let dc = (oc.ppm - pred_c).abs();
                    if dc > 35.0 {
                        continue;
                    }
                    let mut cost = dc / 6.0;
                    if let Some(hint_h) = oc.h_count_hint
                        && hint_h != g.h_count_per_atom
                    {
                        cost += 25.0;
                    }
                    if let Some(is_ch2) = oc.is_ch2
                        && is_ch2 != (g.h_count_per_atom == 2)
                    {
                        cost += 40.0;
                    }
                    costs[r][c] = cost;
                }
            }
            for (r, c) in solve_hungarian(&costs) {
                if costs[r][c] < INELIGIBLE * 0.5 {
                    let g_idx = unassigned_prot_c[r];
                    let ci = free_c[c];
                    state.c_of_group[g_idx] = Some(ci);
                    used_c[ci] = true;
                }
            }
        }
    }

    // Step 1C: Match quaternary carbons to non-HSQC 13C resonances.
    if !ctx.quat_c_indices.is_empty() {
        let free_quat_c: Vec<usize> = (0..ctx.parsed.obs_c.len())
            .filter(|&ci| !used_c[ci] && !ctx.parsed.obs_c[ci].hsqc_linked)
            .collect();
        if !free_quat_c.is_empty() {
            const INELIGIBLE: f64 = 1_000.0;
            let mut costs = vec![vec![INELIGIBLE; free_quat_c.len()]; ctx.quat_c_indices.len()];
            for (r, &g_idx) in ctx.quat_c_indices.iter().enumerate() {
                let g = &ctx.groups[g_idx];
                let pred_c = g.pred_c_ppm.unwrap_or(0.0);
                for (c, &ci) in free_quat_c.iter().enumerate() {
                    let oc = &ctx.parsed.obs_c[ci];
                    let dc = (oc.ppm - pred_c).abs();
                    if dc > 40.0 {
                        continue;
                    }
                    let mut cost = dc / 6.0;
                    if let Some(hint_h) = oc.h_count_hint
                        && hint_h != 0
                    {
                        cost += 40.0;
                    }
                    if oc.is_ch2 == Some(true) {
                        cost += 50.0;
                    }
                    costs[r][c] = cost;
                }
            }
            for (r, c) in solve_hungarian(&costs) {
                if costs[r][c] < INELIGIBLE * 0.5 {
                    let g_idx = ctx.quat_c_indices[r];
                    let ci = free_quat_c[c];
                    state.c_of_group[g_idx] = Some(ci);
                    used_c[ci] = true;
                }
            }
        }
    }

    // Step 1D: Match exchangeable heteroatom protons (OH, NH, SH) to remaining non-HSQC 1H peaks.
    if !ctx.hetero_h_indices.is_empty() {
        let free_exch_h: Vec<usize> = (0..ctx.parsed.obs_h.len())
            .filter(|&hi| !used_h[hi] && !ctx.parsed.obs_h[hi].hsqc_linked)
            .collect();
        if !free_exch_h.is_empty() {
            const INELIGIBLE: f64 = 1_000.0;
            let mut costs = vec![vec![INELIGIBLE; free_exch_h.len()]; ctx.hetero_h_indices.len()];
            for (r, &g_idx) in ctx.hetero_h_indices.iter().enumerate() {
                let g = &ctx.groups[g_idx];
                let pred_h = g.pred_h_ppm.unwrap_or(0.0);
                for (c, &hi) in free_exch_h.iter().enumerate() {
                    let oh = &ctx.parsed.obs_h[hi];
                    let dh = (oh.ppm - pred_h).abs();
                    if dh > 4.5 {
                        continue;
                    }
                    let mut cost = dh / 1.5;
                    if let Some(int_h) = oh.integral_h {
                        cost += (int_h - f64::from(g.total_h)).abs() * 0.40;
                    }
                    costs[r][c] = cost;
                }
            }
            for (r, c) in solve_hungarian(&costs) {
                if costs[r][c] < INELIGIBLE * 0.5 {
                    let g_idx = ctx.hetero_h_indices[r];
                    let hi = free_exch_h[c];
                    state.h_of_group[g_idx] = Some(hi);
                    used_h[hi] = true;
                }
            }
        }
    }

    state
}

#[derive(Clone, Copy, Debug)]
enum RefinementMove {
    SwapProtBundle(usize, usize),
    SwapProtHOnly(usize, usize),
    SwapProtCOnly(usize, usize),
    SwapQuatC(usize, usize),
    SwapHeteroH(usize, usize),
    AssignUnusedHsqc(usize, usize),
    AssignUnusedQuatC(usize, usize),
    Rotate3ProtBundle(usize, usize, usize),
}

fn apply_move(ctx: &SolverContext<'_>, state: &mut AssignmentState, mv: RefinementMove) {
    match mv {
        RefinementMove::SwapProtBundle(a, b) => state.swap_bundles(a, b),
        RefinementMove::SwapProtHOnly(a, b) => state.h_of_group.swap(a, b),
        RefinementMove::SwapProtCOnly(a, b) => state.c_of_group.swap(a, b),
        RefinementMove::SwapQuatC(a, b) => state.c_of_group.swap(a, b),
        RefinementMove::SwapHeteroH(a, b) => state.h_of_group.swap(a, b),
        RefinementMove::AssignUnusedHsqc(g, hsqc_idx) => {
            state.assign_hsqc(g, hsqc_idx, &ctx.parsed.hsqc_pairs[hsqc_idx]);
        }
        RefinementMove::AssignUnusedQuatC(g, ci) => {
            state.c_of_group[g] = Some(ci);
        }
        RefinementMove::Rotate3ProtBundle(a, b, c) => state.rotate3_bundles(a, b, c),
    }
}

fn refine_joint_assignment(ctx: &SolverContext<'_>, state: &mut AssignmentState) {
    if ctx.parsed.non_hsqc_peaks.is_empty() && ctx.parsed.hsqc_pairs.is_empty() {
        return;
    }

    let mut scratch = ObjScratch::default();
    let mut current_obj = evaluate_joint_objective_with_scratch(ctx, state, &mut scratch);
    let mut trial = state.clone();

    for _iter in 0..MAX_REFINEMENT_ITERS {
        let mut best_move: Option<RefinementMove> = None;
        let mut best_obj = current_obj + 1e-9;

        // 1. Pairwise swaps among protonated carbon groups.
        for ii in 0..ctx.prot_c_indices.len() {
            let a = ctx.prot_c_indices[ii];
            for jj in (ii + 1)..ctx.prot_c_indices.len() {
                let b = ctx.prot_c_indices[jj];
                if state.hsqc_of_group[a].is_some() || state.hsqc_of_group[b].is_some() {
                    trial.clone_from(state);
                    trial.swap_bundles(a, b);
                    let obj = evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                    if obj > best_obj {
                        best_obj = obj;
                        best_move = Some(RefinementMove::SwapProtBundle(a, b));
                    }
                } else {
                    // Without HSQC locking, H and C assignments can also refine independently.
                    if state.h_of_group[a] != state.h_of_group[b] {
                        trial.clone_from(state);
                        trial.h_of_group.swap(a, b);
                        let obj = evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                        if obj > best_obj {
                            best_obj = obj;
                            best_move = Some(RefinementMove::SwapProtHOnly(a, b));
                        }
                    }
                    if state.c_of_group[a] != state.c_of_group[b] {
                        trial.clone_from(state);
                        trial.c_of_group.swap(a, b);
                        let obj = evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                        if obj > best_obj {
                            best_obj = obj;
                            best_move = Some(RefinementMove::SwapProtCOnly(a, b));
                        }
                    }
                }
            }
        }

        // 2. Pairwise swaps among quaternary carbon groups.
        for ii in 0..ctx.quat_c_indices.len() {
            let a = ctx.quat_c_indices[ii];
            for jj in (ii + 1)..ctx.quat_c_indices.len() {
                let b = ctx.quat_c_indices[jj];
                if state.c_of_group[a] == state.c_of_group[b] {
                    continue;
                }
                trial.clone_from(state);
                trial.c_of_group.swap(a, b);
                let obj = evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                if obj > best_obj {
                    best_obj = obj;
                    best_move = Some(RefinementMove::SwapQuatC(a, b));
                }
            }
        }

        // 3. Pairwise swaps among exchangeable heteroatom protons.
        for ii in 0..ctx.hetero_h_indices.len() {
            let a = ctx.hetero_h_indices[ii];
            for jj in (ii + 1)..ctx.hetero_h_indices.len() {
                let b = ctx.hetero_h_indices[jj];
                if state.h_of_group[a] == state.h_of_group[b] {
                    continue;
                }
                trial.clone_from(state);
                trial.h_of_group.swap(a, b);
                let obj = evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                if obj > best_obj {
                    best_obj = obj;
                    best_move = Some(RefinementMove::SwapHeteroH(a, b));
                }
            }
        }

        // 4. Single-site coordinate ascent into unused HSQC pairs or unused quaternary 13C peaks.
        if !ctx.parsed.hsqc_pairs.is_empty() {
            let mut used_hsqc = vec![false; ctx.parsed.hsqc_pairs.len()];
            for &opt in &state.hsqc_of_group {
                if let Some(idx) = opt {
                    used_hsqc[idx] = true;
                }
            }
            for (hsqc_idx, &used) in used_hsqc.iter().enumerate() {
                if used {
                    continue;
                }
                let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
                let pair_c = pair.obs_c_idx;
                let is_confirmed_ch2 = pair.expected_ch2 == Some(true)
                    || ctx.parsed.obs_c[pair_c].is_ch2 == Some(true);
                for &g in &ctx.prot_c_indices {
                    // Never let a different SiteGroup steal the second diastereotopic HSQC peak
                    // of a confirmed CH2 carbon already owned by another SiteGroup.
                    let c_claimed_by_other = is_confirmed_ch2
                        && state
                            .c_of_group
                            .iter()
                            .enumerate()
                            .any(|(other_g, &oc)| other_g != g && oc == Some(pair_c));
                    if c_claimed_by_other {
                        continue;
                    }
                    trial.clone_from(state);
                    trial.assign_hsqc(g, hsqc_idx, &ctx.parsed.hsqc_pairs[hsqc_idx]);
                    let obj = evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                    if obj > best_obj {
                        best_obj = obj;
                        best_move = Some(RefinementMove::AssignUnusedHsqc(g, hsqc_idx));
                    }
                }
            }
        }

        if !ctx.quat_c_indices.is_empty() {
            let mut used_c = vec![false; ctx.parsed.obs_c.len()];
            for &opt in &state.c_of_group {
                if let Some(ci) = opt {
                    used_c[ci] = true;
                }
            }
            for (ci, oc) in ctx.parsed.obs_c.iter().enumerate() {
                if used_c[ci] || oc.hsqc_linked {
                    continue;
                }
                for &g in &ctx.quat_c_indices {
                    trial.clone_from(state);
                    trial.c_of_group[g] = Some(ci);
                    let obj = evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                    if obj > best_obj {
                        best_obj = obj;
                        best_move = Some(RefinementMove::AssignUnusedQuatC(g, ci));
                    }
                }
            }
        }

        // 5. If no 2-swap or single-site move improved the objective, check chemically plausible
        //    3-cycle rotations among protonated carbons touching an unsatisfied/contradicted 2D
        //    correlation, bounded deterministically by `MAX_3CYCLE_EVALS`.
        if best_move.is_none() && ctx.prot_c_indices.len() >= 3 {
            let mut troubled = vec![false; ctx.groups.len()];
            // Refresh current state's ch2_partners into scratch.
            scratch.used_hsqc.clear();
            scratch.used_hsqc.resize(ctx.parsed.hsqc_pairs.len(), false);
            for (g_idx, g) in ctx.groups.iter().enumerate() {
                if let Some(hsqc_idx) = state.hsqc_of_group[g_idx] {
                    scratch.used_hsqc[hsqc_idx] = true;
                    let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
                    if pair
                        .expected_ch2
                        .is_some_and(|exp| exp != (g.h_count_per_atom == 2))
                    {
                        troubled[g_idx] = true;
                    }
                } else if g.role == SiteRole::ProtonatedCarbon && !ctx.parsed.hsqc_pairs.is_empty() {
                    troubled[g_idx] = true;
                }
            }
            resolve_ch2_partners(
                ctx,
                state,
                &scratch.used_hsqc,
                &mut scratch.ch2_partners,
                &mut scratch.ch2_cands,
            );
            let mut cur_partners = Vec::new();
            std::mem::swap(&mut cur_partners, &mut scratch.ch2_partners);
            let cur_orient = resolve_best_prochiral_orientation(
                ctx,
                state,
                &cur_partners,
                &mut scratch.f2_cands,
                &mut scratch.f1_cands,
            );
            for &peak_idx in &ctx.parsed.non_hsqc_peaks {
                let peak = &ctx.data.cross_peaks_2d[peak_idx];
                let outcome = evaluate_non_hsqc_peak(
                    ctx,
                    state,
                    &cur_partners,
                    cur_orient,
                    peak,
                    &mut scratch.f2_cands,
                    &mut scratch.f1_cands,
                );
                match outcome {
                    PeakOutcome::Contradiction {
                        f2_group, f1_group, ..
                    } => {
                        if let Some(g) = f2_group {
                            troubled[g] = true;
                        }
                        if let Some(g) = f1_group {
                            troubled[g] = true;
                        }
                    }
                    PeakOutcome::Neutral { score, .. } if score < 0.0 => {
                        for &(g, _, _) in &scratch.f2_cands {
                            troubled[g] = true;
                        }
                        for &(g, _, _) in &scratch.f1_cands {
                            troubled[g] = true;
                        }
                    }
                    PeakOutcome::Satisfied {
                        f2_group,
                        f1_group,
                        score,
                        ..
                    } if score < 1.50 => {
                        troubled[f2_group] = true;
                        troubled[f1_group] = true;
                    }
                    _ => {}
                }
            }

            let np = ctx.prot_c_indices.len();
            let mut evals = 0usize;
            'cycles: for ii in 0..np {
                let a = ctx.prot_c_indices[ii];
                let ca = ctx.groups[a].pred_c_ppm.unwrap_or(0.0);
                let ha = ctx.groups[a].pred_h_ppm.unwrap_or(0.0);
                for jj in (ii + 1)..np {
                    let b = ctx.prot_c_indices[jj];
                    let cb = ctx.groups[b].pred_c_ppm.unwrap_or(0.0);
                    let hb = ctx.groups[b].pred_h_ppm.unwrap_or(0.0);
                    if (ca - cb).abs() > 12.0 || (ha - hb).abs() > 1.2 {
                        continue;
                    }
                    for kk in (jj + 1)..np {
                        let c = ctx.prot_c_indices[kk];
                        if !troubled[a] && !troubled[b] && !troubled[c] {
                            continue;
                        }
                        let cc = ctx.groups[c].pred_c_ppm.unwrap_or(0.0);
                        let hc = ctx.groups[c].pred_h_ppm.unwrap_or(0.0);
                        if ((ca - cc).abs() > 12.0 || (ha - hc).abs() > 1.2)
                            && ((cb - cc).abs() > 12.0 || (hb - hc).abs() > 1.2)
                        {
                            continue;
                        }
                        for (x, y, z) in [(a, b, c), (a, c, b)] {
                            if evals >= MAX_3CYCLE_EVALS {
                                break 'cycles;
                            }
                            evals += 1;
                            trial.clone_from(state);
                            trial.rotate3_bundles(x, y, z);
                            let obj =
                                evaluate_joint_objective_with_scratch(ctx, &trial, &mut scratch);
                            if obj > best_obj {
                                best_obj = obj;
                                best_move = Some(RefinementMove::Rotate3ProtBundle(x, y, z));
                            }
                        }
                    }
                }
            }
        }

        if let Some(mv) = best_move {
            apply_move(ctx, state, mv);
            current_obj = best_obj;
        } else {
            break;
        }
    }
}

// ============================================================================
// Report Construction & Calibrated Scoring
// ============================================================================

type PeakScoreSummary = BTreeMap<String, (Experiment2DKind, f64, String)>;

fn build_report(
    ctx: &SolverContext<'_>,
    state: &AssignmentState,
) -> (JointAssignmentReport, f64, PeakScoreSummary) {
    let mut satisfied_correlations: Vec<CorrelationEvidence> = Vec::new();
    let mut contradictions: Vec<CorrelationContradiction> = Vec::new();
    let mut peak_summaries: PeakScoreSummary = BTreeMap::new();
    let mut used_hsqc = vec![false; ctx.parsed.hsqc_pairs.len()];

    // Record HSQC evidence and polarity contradictions.
    for (g_idx, g) in ctx.groups.iter().enumerate() {
        let Some(hsqc_idx) = state.hsqc_of_group[g_idx] else {
            continue;
        };
        used_hsqc[hsqc_idx] = true;
        let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
        let peak = &ctx.data.cross_peaks_2d[pair.peak_idx];
        let pred_is_ch2 = g.h_count_per_atom == 2;

        match pair.expected_ch2 {
            Some(exp_ch2) if exp_ch2 != pred_is_ch2 => {
                let exp_label = if exp_ch2 {
                    "CH2 (inverted/negative)"
                } else {
                    "CH/CH3 (positive)"
                };
                let pred_label = match g.h_count_per_atom {
                    1 => "CH",
                    2 => "CH2",
                    3 => "CH3",
                    _ => "quaternary C",
                };
                let reason = format!(
                    "Multiplicity-edited HSQC polarity contradiction: peak expects {exp_label}, assigned site is {pred_label}"
                );
                peak_summaries.insert(peak.id.clone(), (peak.kind, -12.0, reason.clone()));
                contradictions.push(CorrelationContradiction {
                    peak_id: peak.id.clone(),
                    kind: peak.kind,
                    f2_ppm: peak.f2_ppm,
                    f1_ppm: peak.f1_ppm,
                    f2_atom_ids: g.atom_ids.clone(),
                    f1_atom_ids: g.atom_ids.clone(),
                    bond_distance: Some(0),
                    noe_distance_angstrom: None,
                    penalty: 12.0,
                    reason,
                });
            }
            Some(exp_ch2) => {
                let pol_label = if exp_ch2 {
                    "CH2 inverted parity matched"
                } else {
                    "CH/CH3 positive parity matched"
                };
                let rationale = format!("1J(C,H) HSQC match (dist = 0; {pol_label})");
                peak_summaries.insert(peak.id.clone(), (peak.kind, 2.50, rationale.clone()));
                satisfied_correlations.push(CorrelationEvidence {
                    peak_id: peak.id.clone(),
                    kind: peak.kind,
                    f2_ppm: peak.f2_ppm,
                    f1_ppm: peak.f1_ppm,
                    f2_atom_ids: g.atom_ids.clone(),
                    f1_atom_ids: g.atom_ids.clone(),
                    bond_distance: Some(0),
                    noe_distance_angstrom: None,
                    score_contribution: 2.50,
                    rationale,
                });
            }
            None => {
                let rationale = "1J(C,H) HSQC one-bond match (dist = 0)".to_string();
                peak_summaries.insert(peak.id.clone(), (peak.kind, 2.00, rationale.clone()));
                satisfied_correlations.push(CorrelationEvidence {
                    peak_id: peak.id.clone(),
                    kind: peak.kind,
                    f2_ppm: peak.f2_ppm,
                    f1_ppm: peak.f1_ppm,
                    f2_atom_ids: g.atom_ids.clone(),
                    f1_atom_ids: g.atom_ids.clone(),
                    bond_distance: Some(0),
                    noe_distance_angstrom: None,
                    score_contribution: 2.00,
                    rationale,
                });
            }
        }
    }

    // Resolve diastereotopic CH2 partners once so both HSQC reporting and COSY/HMBC/NOESY/ROESY
    // evaluation see the exact same Hb assignments as `evaluate_joint_objective_with_scratch`.
    let mut ch2_partners = Vec::new();
    let mut ch2_cands = Vec::new();
    resolve_ch2_partners(ctx, state, &used_hsqc, &mut ch2_partners, &mut ch2_cands);

    for (g_idx, &opt_partner) in ch2_partners.iter().enumerate() {
        if let Some(hsqc_idx) = opt_partner {
            used_hsqc[hsqc_idx] = true;
            let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
            let peak = &ctx.data.cross_peaks_2d[pair.peak_idx];
            let g = &ctx.groups[g_idx];
            let (score, rationale) = if pair.expected_ch2 == Some(true) {
                (
                    2.50,
                    "Diastereotopic CH2 1J(C,H) HSQC partner match (dist = 0; CH2 inverted parity matched)".to_string(),
                )
            } else {
                (
                    2.00,
                    "Diastereotopic CH2 1J(C,H) HSQC partner match (dist = 0; unedited HSQC)".to_string(),
                )
            };
            peak_summaries.insert(peak.id.clone(), (peak.kind, score, rationale.clone()));
            satisfied_correlations.push(CorrelationEvidence {
                peak_id: peak.id.clone(),
                kind: peak.kind,
                f2_ppm: peak.f2_ppm,
                f1_ppm: peak.f1_ppm,
                f2_atom_ids: g.atom_ids.clone(),
                f1_atom_ids: g.atom_ids.clone(),
                bond_distance: Some(0),
                noe_distance_angstrom: None,
                score_contribution: score,
                rationale,
            });
        }
    }

    for (hsqc_idx, &used) in used_hsqc.iter().enumerate() {
        if !used {
            let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
            let peak = &ctx.data.cross_peaks_2d[pair.peak_idx];
            let reason = format!(
                "Unexplained HSQC cross-peak ({:.2} / {:.1} ppm): no available protonated carbon site in structure",
                peak.f2_ppm, peak.f1_ppm
            );
            peak_summaries.insert(peak.id.clone(), (peak.kind, -4.50, reason.clone()));
            contradictions.push(CorrelationContradiction {
                peak_id: peak.id.clone(),
                kind: peak.kind,
                f2_ppm: peak.f2_ppm,
                f1_ppm: peak.f1_ppm,
                f2_atom_ids: Vec::new(),
                f1_atom_ids: Vec::new(),
                bond_distance: None,
                noe_distance_angstrom: None,
                penalty: 4.5,
                reason,
            });
        }
    }

    // Record COSY, HMBC, NOESY, ROESY outcomes (with both Ha and Hb visible + prochiral orientation).
    let mut group_support_count = vec![0usize; ctx.groups.len()];
    let mut group_contradiction_count = vec![0usize; ctx.groups.len()];
    let mut f2_cands = Vec::new();
    let mut f1_cands = Vec::new();
    let orient_mask = resolve_best_prochiral_orientation(
        ctx,
        state,
        &ch2_partners,
        &mut f2_cands,
        &mut f1_cands,
    );

    for &peak_idx in &ctx.parsed.non_hsqc_peaks {
        let peak = &ctx.data.cross_peaks_2d[peak_idx];
        match evaluate_non_hsqc_peak(
            ctx,
            state,
            &ch2_partners,
            orient_mask,
            peak,
            &mut f2_cands,
            &mut f1_cands,
        ) {
            PeakOutcome::Satisfied {
                f2_group,
                f1_group,
                bond_distance,
                noe_distance,
                score,
                rationale,
            } => {
                group_support_count[f2_group] += 1;
                group_support_count[f1_group] += 1;
                let s = round3(score);
                peak_summaries.insert(peak.id.clone(), (peak.kind, s, rationale.clone()));
                satisfied_correlations.push(CorrelationEvidence {
                    peak_id: peak.id.clone(),
                    kind: peak.kind,
                    f2_ppm: peak.f2_ppm,
                    f1_ppm: peak.f1_ppm,
                    f2_atom_ids: ctx.groups[f2_group].atom_ids.clone(),
                    f1_atom_ids: ctx.groups[f1_group].atom_ids.clone(),
                    bond_distance,
                    noe_distance_angstrom: noe_distance,
                    score_contribution: s,
                    rationale,
                });
            }
            PeakOutcome::Contradiction {
                f2_group,
                f1_group,
                bond_distance,
                noe_distance,
                penalty,
                reason,
            } => {
                if let Some(g2) = f2_group {
                    group_contradiction_count[g2] += 1;
                }
                if let Some(g1) = f1_group {
                    group_contradiction_count[g1] += 1;
                }
                let p = round3(penalty);
                peak_summaries.insert(peak.id.clone(), (peak.kind, -p, reason.clone()));
                contradictions.push(CorrelationContradiction {
                    peak_id: peak.id.clone(),
                    kind: peak.kind,
                    f2_ppm: peak.f2_ppm,
                    f1_ppm: peak.f1_ppm,
                    f2_atom_ids: f2_group
                        .map(|g| ctx.groups[g].atom_ids.clone())
                        .unwrap_or_default(),
                    f1_atom_ids: f1_group
                        .map(|g| ctx.groups[g].atom_ids.clone())
                        .unwrap_or_default(),
                    bond_distance,
                    noe_distance_angstrom: noe_distance,
                    penalty: p,
                    reason,
                });
            }
            PeakOutcome::Neutral { score, note } => {
                peak_summaries.insert(peak.id.clone(), (peak.kind, round3(score), note));
            }
        }
    }

    for absent in ctx.absent_peaks {
        match evaluate_absent_2d_peak(
            ctx,
            state,
            &ch2_partners,
            orient_mask,
            absent,
            &mut f2_cands,
            &mut f1_cands,
        ) {
            PeakOutcome::Satisfied {
                f2_group,
                f1_group,
                bond_distance,
                noe_distance,
                score,
                rationale,
            } => {
                group_support_count[f2_group] += 1;
                group_support_count[f1_group] += 1;
                let s = round3(score);
                peak_summaries.insert(absent.id.clone(), (absent.kind, s, rationale.clone()));
                satisfied_correlations.push(CorrelationEvidence {
                    peak_id: absent.id.clone(),
                    kind: absent.kind,
                    f2_ppm: absent.f2_ppm,
                    f1_ppm: absent.f1_ppm,
                    f2_atom_ids: ctx.groups[f2_group].atom_ids.clone(),
                    f1_atom_ids: ctx.groups[f1_group].atom_ids.clone(),
                    bond_distance,
                    noe_distance_angstrom: noe_distance,
                    score_contribution: s,
                    rationale,
                });
            }
            PeakOutcome::Contradiction {
                f2_group,
                f1_group,
                bond_distance,
                noe_distance,
                penalty,
                reason,
            } => {
                if let Some(g2) = f2_group {
                    group_contradiction_count[g2] += 1;
                }
                if let Some(g1) = f1_group {
                    group_contradiction_count[g1] += 1;
                }
                let p = round3(penalty);
                peak_summaries.insert(absent.id.clone(), (absent.kind, -p, reason.clone()));
                contradictions.push(CorrelationContradiction {
                    peak_id: absent.id.clone(),
                    kind: absent.kind,
                    f2_ppm: absent.f2_ppm,
                    f1_ppm: absent.f1_ppm,
                    f2_atom_ids: f2_group
                        .map(|g| ctx.groups[g].atom_ids.clone())
                        .unwrap_or_default(),
                    f1_atom_ids: f1_group
                        .map(|g| ctx.groups[g].atom_ids.clone())
                        .unwrap_or_default(),
                    bond_distance,
                    noe_distance_angstrom: noe_distance,
                    penalty: p,
                    reason,
                });
            }
            PeakOutcome::Neutral { score, note } => {
                peak_summaries.insert(absent.id.clone(), (absent.kind, round3(score), note));
            }
        }
    }

    // Build per-atom assignments.
    let mut atom_assignments: Vec<JointAtomAssignment> = Vec::new();
    for (g_idx, g) in ctx.groups.iter().enumerate() {
        let assigned_h = ctx.assigned_h_ppm(state, g_idx);
        let assigned_c = ctx.assigned_c_ppm(state, g_idx);
        let delta_h = match (assigned_h, g.pred_h_ppm) {
            (Some(a), Some(p)) => Some(round3(a - p)),
            _ => None,
        };
        let delta_c = match (assigned_c, g.pred_c_ppm) {
            (Some(a), Some(p)) => Some(round3(a - p)),
            _ => None,
        };

        let proton_1d_id = state.h_of_group[g_idx].and_then(|hi| ctx.parsed.obs_h[hi].id.clone());
        let carbon_1d_id = state.c_of_group[g_idx]
            .and_then(|ci| ctx.parsed.obs_c[ci].id.clone())
            .or_else(|| {
                ch2_partners[g_idx].and_then(|p_idx| {
                    ctx.parsed.obs_c[ctx.parsed.hsqc_pairs[p_idx].obs_c_idx]
                        .id
                        .clone()
                })
            });
        let (hsqc_peak_id, hsqc_ch2_polarity_matched) =
            if let Some(hsqc_idx) = state.hsqc_of_group[g_idx] {
                let pair = &ctx.parsed.hsqc_pairs[hsqc_idx];
                let pol = pair
                    .expected_ch2
                    .map(|exp| exp == (g.h_count_per_atom == 2));
                (Some(pair.peak_id.clone()), pol)
            } else {
                (None, None)
            };

        let confidence = compute_site_confidence(
            g,
            delta_h,
            delta_c,
            hsqc_peak_id.is_some(),
            hsqc_ch2_polarity_matched,
            group_support_count[g_idx],
            group_contradiction_count[g_idx],
        );

        for &atom_id in &g.atom_ids {
            atom_assignments.push(JointAtomAssignment {
                atom_id,
                element: g.element.clone(),
                h_count: g.h_count_per_atom,
                equivalent_group: g.group_id,
                environment: g.environment.clone(),
                predicted_h_ppm: g.pred_h_ppm.map(round3),
                assigned_h_ppm: assigned_h.map(round3),
                delta_h_ppm: delta_h,
                proton_1d_id: proton_1d_id.clone(),
                predicted_c_ppm: g.pred_c_ppm.map(round3),
                assigned_c_ppm: assigned_c.map(round3),
                delta_c_ppm: delta_c,
                carbon_1d_id: carbon_1d_id.clone(),
                hsqc_peak_id: hsqc_peak_id.clone(),
                hsqc_ch2_polarity_matched,
                confidence,
            });
        }
    }
    atom_assignments.sort_by_key(|a| a.atom_id);

    // Compute calibrated 0..=100 overall score using observed-data fidelity + coverage penalty.
    let mut obj_scratch = ObjScratch::default();
    let raw_obj = evaluate_joint_objective_with_scratch(ctx, state, &mut obj_scratch);
    let overall_score =
        compute_calibrated_score(ctx, state, raw_obj, contradictions.len(), &ch2_partners);

    let consistency_verdict = if !contradictions.is_empty() {
        "inconsistent".to_string()
    } else if ctx.groups.is_empty()
        || (ctx.parsed.obs_h.is_empty()
            && ctx.parsed.obs_c.is_empty()
            && ctx.parsed.hsqc_pairs.is_empty()
            && ctx.parsed.non_hsqc_peaks.is_empty())
    {
        "ambiguous".to_string()
    } else if overall_score >= 80.0 {
        "strongly_consistent".to_string()
    } else if overall_score >= 60.0 {
        "consistent".to_string()
    } else {
        "ambiguous".to_string()
    };

    let report = JointAssignmentReport {
        atom_assignments,
        satisfied_correlations,
        contradictions,
        overall_score,
        consistency_verdict,
    };
    (report, raw_obj, peak_summaries)
}

fn compute_site_confidence(
    g: &SiteGroup,
    delta_h: Option<f64>,
    delta_c: Option<f64>,
    has_hsqc: bool,
    hsqc_pol_match: Option<bool>,
    support_2d: usize,
    contradictions_2d: usize,
) -> f64 {
    if delta_h.is_none() && delta_c.is_none() {
        return 0.0;
    }
    let mut sum_sim = 0.0;
    let mut count = 0.0;
    if let Some(dh) = delta_h {
        let scale = if g.role == SiteRole::ExchangeableProton {
            1.80
        } else {
            0.85
        };
        sum_sim += (-(dh / scale).powi(2)).exp();
        count += 1.0;
    }
    if let Some(dc) = delta_c {
        sum_sim += (-(dc / 8.0).powi(2)).exp();
        count += 1.0;
    }
    let mut conf = if count > 0.0 { sum_sim / count } else { 0.0 };
    if has_hsqc {
        conf = (conf + 0.12).min(1.0);
    }
    if hsqc_pol_match == Some(true) {
        conf = (conf + 0.08).min(1.0);
    } else if hsqc_pol_match == Some(false) {
        conf *= 0.25;
    }
    if support_2d > 0 {
        let boost = (0.06 * support_2d.min(4) as f64).min(0.20);
        conf = (conf + boost).min(1.0);
    }
    if contradictions_2d > 0 {
        conf *= 0.40_f64.powi(contradictions_2d.min(3) as i32);
    }
    round3(conf.clamp(0.0, 1.0))
}

fn compute_calibrated_score(
    ctx: &SolverContext<'_>,
    state: &AssignmentState,
    raw_obj: f64,
    contradiction_count: usize,
    ch2_partners: &[Option<usize>],
) -> f64 {
    let has_any_obs = !ctx.parsed.obs_h.is_empty()
        || !ctx.parsed.obs_c.is_empty()
        || !ctx.parsed.hsqc_pairs.is_empty()
        || !ctx.parsed.non_hsqc_peaks.is_empty();
    if ctx.groups.is_empty() || !has_any_obs {
        return 0.0;
    }

    // Separate missing-site deductions from observed-data fidelity so partial spectra
    // (e.g. diagnostic HSQC + NOESY subsets on a large ring) never saturate to 0.0,
    // while symmetry/completeness differences still create a clear coverage penalty.
    let mut missing_h_sites = 0usize;
    let mut missing_c_sites = 0usize;
    let mut assigned_h_sites = 0usize;
    let mut assigned_c_sites = 0usize;
    let mut total_expected_sites = 0usize;
    let mut assigned_sites = 0usize;

    for (g_idx, g) in ctx.groups.iter().enumerate() {
        let has_h = ctx.assigned_h_ppm(state, g_idx).is_some();
        let has_c = ctx.assigned_c_ppm(state, g_idx).is_some();
        if g.role == SiteRole::ProtonatedCarbon {
            total_expected_sites += 1;
            if has_h || has_c {
                assigned_sites += 1;
            }
            if has_h {
                assigned_h_sites += 1;
            } else if !ctx.parsed.obs_h.is_empty() {
                missing_h_sites += 1;
            }
        } else if g.role == SiteRole::QuaternaryCarbon {
            total_expected_sites += 1;
            if has_c {
                assigned_sites += 1;
            }
        } else if g.role == SiteRole::ExchangeableProton && has_h {
            assigned_h_sites += 1;
        }

        if g.pred_c_ppm.is_some() {
            if has_c {
                assigned_c_sites += 1;
            } else if !ctx.parsed.obs_c.is_empty() {
                missing_c_sites += 1;
            }
        }
    }

    let missing_deduction = 0.45 * (missing_h_sites + missing_c_sites) as f64;
    let active_obj = raw_obj + missing_deduction;

    // Observed-data theoretical maximum (fixed across equal-size datasets, penalizing
    // unexplained extra peaks in `active_obj` without double-penalizing partial spectra).
    let ch2_partner_count = ch2_partners.iter().filter(|p| p.is_some()).count();
    let n_obs_h_1d = ctx.parsed.obs_h.iter().filter(|h| h.from_1d).count();
    let h_slots = (assigned_h_sites + ch2_partner_count)
        .max(n_obs_h_1d)
        .max(ctx.parsed.hsqc_pairs.len());

    let n_obs_c_1d = ctx.parsed.obs_c.iter().filter(|c| c.from_1d).count();
    let unique_hsqc_c: BTreeSet<usize> = ctx
        .parsed
        .hsqc_pairs
        .iter()
        .enumerate()
        .filter(|&(idx, _)| !ch2_partners.contains(&Some(idx)))
        .map(|(_, p)| p.obs_c_idx)
        .collect();
    let c_slots = assigned_c_sites
        .max(n_obs_c_1d)
        .max(unique_hsqc_c.len());

    let mut active_max_ref = 0.0_f64;
    let has_integrals = ctx.parsed.obs_h.iter().any(|h| h.integral_h.is_some());
    let has_mults = ctx.parsed.obs_h.iter().any(|h| h.multiplicity.is_some());
    let per_h_max =
        2.4 + if has_integrals { 0.60 } else { 0.0 } + if has_mults { 0.25 } else { 0.0 };
    if !ctx.parsed.obs_h.is_empty() {
        active_max_ref += h_slots as f64 * per_h_max;
    }

    let has_c_hints = ctx.parsed.obs_c.iter().any(|c| c.h_count_hint.is_some());
    let has_c_ch2 = ctx.parsed.obs_c.iter().any(|c| c.is_ch2.is_some());
    let per_c_max =
        2.4 + if has_c_hints { 0.80 } else { 0.0 } + if has_c_ch2 { 0.60 } else { 0.0 };
    if !ctx.parsed.obs_c.is_empty() {
        active_max_ref += c_slots as f64 * per_c_max;
    }

    if !ctx.parsed.hsqc_pairs.is_empty() {
        let edited = ctx
            .parsed
            .hsqc_pairs
            .iter()
            .any(|p| p.expected_ch2.is_some());
        let hsqc_unit = if edited { 2.50 } else { 2.00 };
        active_max_ref += ctx.parsed.hsqc_pairs.len() as f64 * hsqc_unit;
    }

    for &idx in &ctx.parsed.non_hsqc_peaks {
        let p = &ctx.data.cross_peaks_2d[idx];
        active_max_ref += match p.kind {
            Experiment2DKind::Cosy => 1.80,
            Experiment2DKind::Hmbc => 2.40,
            Experiment2DKind::Noesy { intensity_class }
            | Experiment2DKind::Roesy { intensity_class } => match intensity_class {
                NoeIntensityClass::Strong => 3.00,
                NoeIntensityClass::Medium => 2.20,
                NoeIntensityClass::Weak => 1.50,
            },
            Experiment2DKind::Hsqc { .. } => 0.0,
        };
    }

    active_max_ref += ctx.absent_peaks.len() as f64 * 1.60;

    let denom = active_max_ref.max(1.0);
    let fidelity_pct = 100.0 * (active_obj / denom);
    let coverage_ratio = if total_expected_sites > 0 {
        assigned_sites as f64 / total_expected_sites as f64
    } else {
        1.0
    };
    let coverage_penalty = 18.0 * (1.0 - coverage_ratio);
    let contradiction_penalty = 4.0 * contradiction_count as f64;
    round2((fidelity_pct - coverage_penalty - contradiction_penalty).clamp(0.0, 100.0))
}

#[inline]
fn round2(v: f64) -> f64 {
    if !v.is_finite() {
        return 0.0;
    }
    if v.abs() >= 1e15 {
        return v;
    }
    (v * 100.0).round() / 100.0
}

#[inline]
fn round3(v: f64) -> f64 {
    if !v.is_finite() {
        return 0.0;
    }
    if v.abs() >= 1e15 {
        return v;
    }
    (v * 1000.0).round() / 1000.0
}

// ============================================================================
// Public Solver & Candidate Structure Ranker Entry Points
// ============================================================================

/// Solve the deterministic joint 1D (`¹H` / `¹³C`) + 2D (`HSQC` / `COSY` / `HMBC` /
/// `NOESY` / `ROESY`) + 3D-conformer (`NoeDistance3D`) assignment problem for `mol`.
///
/// Pipeline:
/// 1. Predicts offline 1D ¹H and ¹³C chemical shifts and topological symmetry groups via
///    [`predict_nmr_1d`].
/// 2. Computes the all-pairs heavy-atom shortest bond-distance matrix via BFS (up to 6 bonds).
/// 3. Links `HSQC` (`1J C-H`, `dist == 0`) pairs to protonated carbons while enforcing
///    multiplicity-edited `CH2` polarity (`is_negative == true` / `is_ch2 == Some(true)`).
/// 4. Initializes the assignment with the exact O(N³) Hungarian algorithm, then refines it
///    via deterministic coordinate ascent, pairwise swaps, and chemically bounded 3-cycles
///    to optimize the full joint `1D + HSQC + COSY + HMBC + NOESY/ROESY` objective.
#[must_use]
pub fn solve_joint_1d_2d_assignment(
    mol: &PredictMolecule,
    data: &JointNmrDataset,
) -> JointAssignmentReport {
    let empty_phys = StereoPhysics2DInput::default();
    solve_joint_internal(mol, data, &data.noe_distances_3d, &empty_phys).0
}

/// Solve the joint 1D + 2D + 3D NMR assignment problem with explicit prochiral proton NOE keys
/// (`a_4:H_ax` vs `a_4:H_eq`) and Karplus $^3J(\phi)$ dihedral attenuation / $90^\circ$ missing-peak gating.
#[must_use]
pub fn solve_joint_1d_2d_with_physics(
    mol: &PredictMolecule,
    data: &JointNmrDataset,
    physics: &StereoPhysics2DInput,
) -> JointAssignmentReport {
    solve_joint_internal(mol, data, &data.noe_distances_3d, physics).0
}

fn build_dihedral_map_with_graph(
    graph: &HeavyGraph,
    dihedrals: &[DihedralConstraint],
) -> BTreeMap<(ProtonSiteKey, ProtonSiteKey), f64> {
    let mut out = BTreeMap::new();
    for d in dihedrals {
        if !d.dihedral_deg.is_finite() {
            continue;
        }
        let (Some(ka), Some(kb)) = (
            graph.resolve_proton_site_key(&d.site_a),
            graph.resolve_proton_site_key(&d.site_b),
        ) else {
            continue;
        };
        let key = if ka <= kb { (ka, kb) } else { (kb, ka) };
        out.insert(key, d.dihedral_deg);
    }
    out
}

fn solve_joint_internal(
    mol: &PredictMolecule,
    data: &JointNmrDataset,
    noe_distances: &[NoeDistance3D],
    physics: &StereoPhysics2DInput,
) -> (JointAssignmentReport, f64, PeakScoreSummary) {
    let pred = predict_nmr_1d(mol);
    let graph = HeavyGraph::from_molecule(mol, MAX_BFS_BONDS);

    let mut all_noe_constraints: Vec<NoeDistanceConstraint> =
        noe_distances.iter().map(NoeDistanceConstraint::from).collect();
    all_noe_constraints.extend(physics.explicit_noe_constraints.iter().cloned());

    let explicit_noe_map = build_explicit_noe_map_with_graph(&graph, &all_noe_constraints);
    let noe_map = build_heavy_fallback_noe_map(&explicit_noe_map);
    let dihedral_map = build_dihedral_map_with_graph(&graph, &physics.dihedral_constraints);
    let groups = build_site_groups(mol, &pred);
    let parsed = parse_dataset(data);

    let ctx = SolverContext::new(
        &groups,
        &graph,
        &noe_map,
        &explicit_noe_map,
        &dihedral_map,
        &physics.absent_correlations_2d,
        data,
        &parsed,
    );
    let mut state = build_initial_hungarian_assignment(&ctx);
    refine_joint_assignment(&ctx, &mut state);

    build_report(&ctx, &state)
}

/// Score and rank candidate structures with explicit prochiral proton NOEs (`a_4:H_ax` vs `a_4:H_eq`)
/// and Karplus $^3J(\phi)$ dihedral attenuation against a shared [`JointNmrDataset`].
#[must_use]
pub fn rank_candidate_structures_with_physics(
    candidates: &[StereoCandidateStructureInput],
    data: &JointNmrDataset,
) -> Vec<CandidateScoreResult> {
    if candidates.is_empty() {
        return Vec::new();
    }

    struct RawStereoEval<'a> {
        input: &'a StereoCandidateStructureInput,
        report: JointAssignmentReport,
        raw_obj: f64,
        peak_scores: PeakScoreSummary,
    }

    let mut evals: Vec<RawStereoEval<'_>> = candidates
        .iter()
        .map(|cand| {
            let noe_slice = if cand.physics.explicit_noe_constraints.is_empty() {
                data.noe_distances_3d.as_slice()
            } else {
                &[]
            };
            let (report, raw_obj, peak_scores) =
                solve_joint_internal(&cand.molecule, data, noe_slice, &cand.physics);
            RawStereoEval {
                input: cand,
                report,
                raw_obj,
                peak_scores,
            }
        })
        .collect();

    evals.sort_by(|a, b| {
        b.report
            .overall_score
            .total_cmp(&a.report.overall_score)
            .then_with(|| b.raw_obj.total_cmp(&a.raw_obj))
            .then_with(|| {
                a.report
                    .contradictions
                    .len()
                    .cmp(&b.report.contradictions.len())
            })
            .then_with(|| a.input.id.cmp(&b.input.id))
    });

    let top_score = evals[0].report.overall_score;
    let second_score = evals.get(1).map_or(top_score, |e| e.report.overall_score);

    let mut results = Vec::with_capacity(evals.len());
    for (idx, ev) in evals.iter().enumerate() {
        let score_margin = if evals.len() == 1 {
            0.0
        } else if idx == 0 {
            round2(top_score - second_score)
        } else {
            round2(ev.report.overall_score - top_score)
        };

        let mut matched_hsqc_count = 0usize;
        let mut matched_cosy_count = 0usize;
        let mut matched_hmbc_count = 0usize;
        let mut matched_noesy_count = 0usize;
        for c in &ev.report.satisfied_correlations {
            match c.kind {
                Experiment2DKind::Hsqc { .. } => matched_hsqc_count += 1,
                Experiment2DKind::Cosy => matched_cosy_count += 1,
                Experiment2DKind::Hmbc => matched_hmbc_count += 1,
                Experiment2DKind::Noesy { .. } | Experiment2DKind::Roesy { .. } => {
                    matched_noesy_count += 1;
                }
            }
        }

        let cmp_idx = if idx == 0 { 1 } else { 0 };
        let distinguishing_evidence = if evals.len() >= 2 {
            extract_distinguishing_evidence_with_absent(
                data,
                &ev.input.physics.absent_correlations_2d,
                &ev.input.name,
                &ev.peak_scores,
                &evals[cmp_idx].input.name,
                &evals[cmp_idx].peak_scores,
                idx == 0,
            )
        } else {
            Vec::new()
        };

        results.push(CandidateScoreResult {
            rank: idx + 1,
            candidate_id: ev.input.id.clone(),
            candidate_name: ev.input.name.clone(),
            overall_score: ev.report.overall_score,
            score_margin,
            matched_hsqc_count,
            matched_cosy_count,
            matched_hmbc_count,
            matched_noesy_count,
            contradiction_count: ev.report.contradictions.len(),
            distinguishing_evidence,
            report: ev.report.clone(),
        });
    }

    results
}

/// Score and rank candidate regioisomers, constitutional isomers, or diastereomers against
/// a shared [`JointNmrDataset`].
///
/// Each candidate's [`CandidateStructureInput::noe_distances_3d`] (if non-empty) overrides
/// `data.noe_distances_3d`, enabling direct `cis` vs `trans` diastereomer discrimination
/// from conformer-specific Boltzmann `r^-6` 3D NOE distances.
///
/// Results are sorted best-first with calibrated `overall_score`, `score_margin`,
/// per-experiment matched correlation counts, and decisive `distinguishing_evidence`.
#[must_use]
pub fn rank_candidate_structures(
    candidates: &[CandidateStructureInput],
    data: &JointNmrDataset,
) -> Vec<CandidateScoreResult> {
    if candidates.is_empty() {
        return Vec::new();
    }

    struct RawEval<'a> {
        input: &'a CandidateStructureInput,
        report: JointAssignmentReport,
        raw_obj: f64,
        peak_scores: PeakScoreSummary,
    }

    let empty_phys = StereoPhysics2DInput::default();
    let mut evals: Vec<RawEval<'_>> = candidates
        .iter()
        .map(|cand| {
            let noe_slice = if cand.noe_distances_3d.is_empty() {
                data.noe_distances_3d.as_slice()
            } else {
                cand.noe_distances_3d.as_slice()
            };
            let (report, raw_obj, peak_scores) =
                solve_joint_internal(&cand.molecule, data, noe_slice, &empty_phys);
            RawEval {
                input: cand,
                report,
                raw_obj,
                peak_scores,
            }
        })
        .collect();

    // Deterministic best-first ordering: higher overall_score, higher raw_obj,
    // fewer contradictions, then lexicographical candidate_id tiebreak.
    evals.sort_by(|a, b| {
        b.report
            .overall_score
            .total_cmp(&a.report.overall_score)
            .then_with(|| b.raw_obj.total_cmp(&a.raw_obj))
            .then_with(|| {
                a.report
                    .contradictions
                    .len()
                    .cmp(&b.report.contradictions.len())
            })
            .then_with(|| a.input.id.cmp(&b.input.id))
    });

    let top_score = evals[0].report.overall_score;
    let second_score = evals.get(1).map_or(top_score, |e| e.report.overall_score);

    let mut results = Vec::with_capacity(evals.len());
    for (idx, ev) in evals.iter().enumerate() {
        let score_margin = if evals.len() == 1 {
            0.0
        } else if idx == 0 {
            round2(top_score - second_score)
        } else {
            round2(ev.report.overall_score - top_score)
        };

        let mut matched_hsqc_count = 0usize;
        let mut matched_cosy_count = 0usize;
        let mut matched_hmbc_count = 0usize;
        let mut matched_noesy_count = 0usize;
        for c in &ev.report.satisfied_correlations {
            match c.kind {
                Experiment2DKind::Hsqc { .. } => matched_hsqc_count += 1,
                Experiment2DKind::Cosy => matched_cosy_count += 1,
                Experiment2DKind::Hmbc => matched_hmbc_count += 1,
                Experiment2DKind::Noesy { .. } | Experiment2DKind::Roesy { .. } => {
                    matched_noesy_count += 1;
                }
            }
        }

        let distinguishing_evidence = if evals.len() >= 2 {
            let cmp_idx = if idx == 0 { 1 } else { 0 };
            extract_distinguishing_evidence(
                data,
                &ev.input.name,
                &ev.peak_scores,
                &evals[cmp_idx].input.name,
                &evals[cmp_idx].peak_scores,
                idx == 0,
            )
        } else {
            Vec::new()
        };

        results.push(CandidateScoreResult {
            rank: idx + 1,
            candidate_id: ev.input.id.clone(),
            candidate_name: ev.input.name.clone(),
            overall_score: ev.report.overall_score,
            score_margin,
            matched_hsqc_count,
            matched_cosy_count,
            matched_hmbc_count,
            matched_noesy_count,
            contradiction_count: ev.report.contradictions.len(),
            distinguishing_evidence,
            report: ev.report.clone(),
        });
    }

    results
}

fn extract_distinguishing_evidence(
    data: &JointNmrDataset,
    cand_name: &str,
    cand_peaks: &BTreeMap<String, (Experiment2DKind, f64, String)>,
    cmp_name: &str,
    cmp_peaks: &BTreeMap<String, (Experiment2DKind, f64, String)>,
    prefer_positive: bool,
) -> Vec<DistinguishingCorrelation> {
    extract_distinguishing_evidence_with_absent(
        data,
        &[],
        cand_name,
        cand_peaks,
        cmp_name,
        cmp_peaks,
        prefer_positive,
    )
}

fn extract_distinguishing_evidence_with_absent(
    data: &JointNmrDataset,
    absent_peaks: &[AbsentCorrelationObs2D],
    cand_name: &str,
    cand_peaks: &BTreeMap<String, (Experiment2DKind, f64, String)>,
    cmp_name: &str,
    cmp_peaks: &BTreeMap<String, (Experiment2DKind, f64, String)>,
    prefer_positive: bool,
) -> Vec<DistinguishingCorrelation> {
    let mut out = Vec::new();
    let mut seen_ids = BTreeSet::new();

    let all_items = data
        .cross_peaks_2d
        .iter()
        .map(|p| (p.id.as_str(), p.kind))
        .chain(absent_peaks.iter().map(|a| (a.id.as_str(), a.kind)));

    for (peak_id, kind) in all_items {
        if !seen_ids.insert(peak_id.to_owned()) {
            continue;
        }
        let (s_cand, desc_cand) = cand_peaks
            .get(peak_id)
            .map_or((0.0, "unmatched/neutral".to_string()), |(_, s, d)| {
                (*s, d.clone())
            });
        let (s_cmp, desc_cmp) = cmp_peaks
            .get(peak_id)
            .map_or((0.0, "unmatched/neutral".to_string()), |(_, s, d)| {
                (*s, d.clone())
            });
        let delta = round3(s_cand - s_cmp);
        if delta.abs() < 0.25 {
            continue;
        }
        let kind_label = match kind.noe_intensity_class() {
            Some(cls) => format!("{} ({})", kind.short_name(), cls.label()),
            None => kind.short_name().to_string(),
        };
        let explanation = format!(
            "{kind_label} peak {peak_id}: {cand_name} [{desc_cand}] vs {cmp_name} [{desc_cmp}] (Δscore = {delta:+.2})"
        );
        out.push(DistinguishingCorrelation {
            peak_id: peak_id.to_owned(),
            kind,
            score_delta: delta,
            explanation,
        });
    }

    out.sort_by(|a, b| {
        if prefer_positive {
            let a_pos = a.score_delta > 0.0;
            let b_pos = b.score_delta > 0.0;
            b_pos
                .cmp(&a_pos)
                .then_with(|| b.score_delta.abs().total_cmp(&a.score_delta.abs()))
                .then_with(|| a.peak_id.cmp(&b.peak_id))
        } else {
            b.score_delta
                .abs()
                .total_cmp(&a.score_delta.abs())
                .then_with(|| a.peak_id.cmp(&b.peak_id))
        }
    });
    out
}

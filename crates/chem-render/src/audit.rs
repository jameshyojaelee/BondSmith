//! Reviewer #2 Pre-Submission Spectroscopic & Characterization Integrity Auditor.
//!
//! Pure-Rust, zero-hallucination study auditor ([`run_pre_submission_audit`]) separating strict
//! submission-blocking characterization defects (`hard_blockers`, designed for 0% false positives
//! on legitimate organofluorine, rotameric, and dilute samples) from non-blocking physical organic
//! & NMR physics advisories (`physics_advisories`, with chemist override logging) and a clean
//! bench-friendly `"Raw-FID Provenance"` Markdown summary (`audit_summary_markdown`).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use chem_model::stoich::calculate_scene_formula;
use chem_model::{
    AssignmentLink, AtomId, BondOrder, BondStereo, ChemTargetId, Compound, SceneGraph,
    SpectralTargetId, Study,
};

/// Cosine threshold above which two solvent-masked 1D spectra are flagged as duplicate FIDs.
pub const DUPLICATE_FID_COSINE_THRESHOLD: f64 = 0.995;

/// Maximum permissible experimental HRMS relative mass error (`|Δppm|`) before blocking.
pub const MAX_HRMS_ERROR_PPM: f64 = 5.0;

/// Minimum repetition-to-relaxation ratio `(D1 + AQ) / T1` required for quantitative NMR (99.3% recovery).
pub const MIN_QNMR_REPETITION_T1_MULTIPLE: f64 = 5.0;

/// Minimum integrated proton equivalent (`n_H`) for flagging an undisclosed Fulmer trace solvent.
pub const FULMER_TRACE_IMPURITY_THRESHOLD_H: f64 = 0.05;

// =================================================================================================
// Audit Input Model
// =================================================================================================

/// Quantitative NMR (`qNMR`) acquisition parameters attached when a spectrum is used to claim
/// assay yield or weight-percent purity.
#[derive(Clone, Debug, PartialEq)]
pub struct QnmrAcquisitionClaim {
    /// Inter-scan relaxation delay `D1` in seconds.
    pub d1_s: f64,
    /// FID acquisition time `AQ` in seconds.
    pub aq_s: f64,
    /// Longest spin-lattice relaxation time `T1` (analyte or calibrant) in seconds.
    pub longest_t1_s: f64,
    /// Optional internal calibrant name (e.g., `"1,3,5-trimethoxybenzene"`).
    pub internal_standard: Option<String>,
}

/// Pair of spin-coupled 1D multiplets checked for reciprocal *J*-coupling closure.
#[derive(Clone, Debug, PartialEq)]
pub struct CoupledMultipletPair {
    pub multiplet_a_id: String,
    pub label_a: String,
    pub j_a_hz: f64,
    pub multiplet_b_id: String,
    pub label_b: String,
    pub j_b_hz: f64,
}

/// Simplified 1D multiplet or peak cluster inspected by the pre-submission auditor.
#[derive(Clone, Debug, PartialEq)]
pub struct AuditMultiplet {
    pub id: String,
    pub ppm_center: f64,
    pub ppm_high: f64,
    pub ppm_low: f64,
    pub n_h: Option<f64>,
    pub multiplicity: String,
    pub j_hz: Vec<f64>,
    pub label: Option<String>,
}

/// One 1D or 2D NMR spectrum submitted for pre-submission integrity verification.
#[derive(Clone, Debug, PartialEq)]
pub struct AuditSpectrumInput {
    pub spectrum_id: String,
    /// Nucleus or 2D experiment tag (`"1H"`, `"13C"`, `"19F"`, `"31P"`, `"HSQC"`, `"COSY"`, ...).
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub solvent: Option<String>,
    pub vendor: String,
    pub raw_ref: Option<String>,
    /// Lowercase SHA-256 hex digest of the raw spectrometer FID bytes (empty if unavailable).
    pub raw_sha256: String,
    /// Optional 1D chemical shift axis (ppm) for solvent-masked spectral cosine duplicate detection.
    pub ppm_axis: Vec<f64>,
    /// Optional 1D real phased intensities parallel to `ppm_axis`.
    pub intensities: Vec<f64>,
    /// FID digital resolution (`SW_Hz / TD`) in Hz; defaults to `0.20 Hz` when omitted.
    pub digital_res_hz: Option<f64>,
    pub multiplets: Vec<AuditMultiplet>,
    /// Explicit 1D peak identifiers valid for [`SpectralTargetId::Peak`].
    pub peak_ids: Vec<String>,
    /// Explicit 2D cross-peak identifiers valid for [`SpectralTargetId::CrossPeak`].
    pub cross_peak_ids: Vec<String>,
    /// Present when this spectrum backs a quantitative NMR yield or purity claim.
    pub qnmr_claim: Option<QnmrAcquisitionClaim>,
    /// Explicitly declared coupled multiplet pairs for reciprocal *J* closure checks.
    pub coupled_pairs: Vec<CoupledMultipletPair>,
}

impl Default for AuditSpectrumInput {
    fn default() -> Self {
        Self {
            spectrum_id: String::new(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".to_owned()),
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
        }
    }
}

/// Complete characterization bundle for one compound in [`StudyAuditInput`].
#[derive(Clone, Debug, PartialEq)]
pub struct AuditCompoundInput {
    pub compound_id: String,
    pub display_label: String,
    pub name: String,
    /// Molecular formula (e.g., `"C13H12O"`, `"C8H7F3O"`). Derived automatically from `structure`
    /// when `None` or blank.
    pub formula: Option<String>,
    pub structure: SceneGraph,
    /// Theoretical exact *m*/*z* of the target ion adduct.
    pub hrms_calcd_mz: Option<f64>,
    /// Experimentally observed high-resolution *m*/*z* (`None` if not yet measured).
    pub hrms_found_mz: Option<f64>,
    /// Whether specific optical rotation `[α]_D` is reported for this compound.
    pub optical_rotation_provided: bool,
    /// Whether independent chiral authentication (chiral HPLC/SFC or Flack X-ray) is reported.
    pub chiral_authentication_provided: bool,
    /// Residual solvents / trace impurities already disclosed in the experimental text
    /// (e.g., `["EtOAc", "hexanes"]`).
    pub disclosed_impurities: Vec<String>,
    pub assignments: Vec<AssignmentLink>,
    pub spectra: Vec<AuditSpectrumInput>,
}

impl AuditCompoundInput {
    /// Converts a canonical [`chem_model::Compound`] into an [`AuditCompoundInput`] baseline.
    #[must_use]
    pub fn from_study_compound(compound: &Compound) -> Self {
        let spectra = compound
            .spectra
            .values()
            .map(|rec| AuditSpectrumInput {
                spectrum_id: rec.meta.id.clone(),
                nucleus: rec.meta.nucleus.clone(),
                spectrometer_mhz: rec.meta.spectrometer_mhz,
                solvent: rec.meta.solvent.clone(),
                vendor: rec.meta.vendor.clone(),
                raw_ref: rec.meta.raw_ref.clone(),
                raw_sha256: rec.meta.raw_sha256.clone(),
                ppm_axis: Vec::new(),
                intensities: Vec::new(),
                digital_res_hz: None,
                multiplets: rec
                    .multiplets
                    .iter()
                    .map(|m| AuditMultiplet {
                        id: m.id.to_string(),
                        ppm_center: m.ppm_center,
                        ppm_high: m.ppm_high,
                        ppm_low: m.ppm_low,
                        n_h: m.n_h,
                        multiplicity: m.multiplicity.clone(),
                        j_hz: m.j_hz.clone(),
                        label: m.label.clone(),
                    })
                    .collect(),
                peak_ids: Vec::new(),
                cross_peak_ids: Vec::new(),
                qnmr_claim: None,
                coupled_pairs: Vec::new(),
            })
            .collect();

        Self {
            compound_id: compound.meta.id.clone(),
            display_label: compound.meta.display_label.clone(),
            name: compound.meta.name.clone().unwrap_or_default(),
            formula: compound.meta.formula.clone(),
            structure: compound.structure.clone(),
            hrms_calcd_mz: compound.meta.exact_mass,
            hrms_found_mz: None,
            optical_rotation_provided: false,
            chiral_authentication_provided: false,
            disclosed_impurities: Vec::new(),
            assignments: compound.assignments.clone(),
            spectra,
        }
    }
}

/// Logged chemist override for a non-blocking [`PhysicsAdvisoryKind`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AdvisoryOverride {
    pub compound_id: String,
    pub kind: PhysicsAdvisoryKind,
    pub author: String,
    pub rationale: String,
}

/// Complete study input passed to [`run_pre_submission_audit`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StudyAuditInput {
    pub study_title: String,
    pub compounds: Vec<AuditCompoundInput>,
    pub advisory_overrides: Vec<AdvisoryOverride>,
}

impl StudyAuditInput {
    /// Builds an audit input from a persisted [`chem_model::Study`] following `manifest.compound_order`.
    #[must_use]
    pub fn from_study(study: &Study) -> Self {
        let mut seen = BTreeSet::new();
        let mut compounds = Vec::with_capacity(study.compounds.len());
        for cid in &study.manifest.compound_order {
            if let Some(c) = study.compounds.get(cid)
                && seen.insert(cid.clone())
            {
                compounds.push(AuditCompoundInput::from_study_compound(c));
            }
        }
        for (cid, c) in &study.compounds {
            if seen.insert(cid.clone()) {
                compounds.push(AuditCompoundInput::from_study_compound(c));
            }
        }
        Self {
            study_title: study.manifest.title.clone(),
            compounds,
            advisory_overrides: Vec::new(),
        }
    }
}

// =================================================================================================
// Audit Report Output Model
// =================================================================================================

/// Submission-blocking defect categories (designed for 0% false positives on clean controls).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum HardBlockerKind {
    /// Identical `raw_sha256` OR solvent-masked 1D spectral cosine `> 0.995`.
    DuplicateFid,
    /// `hrms_found_mz` missing (never passes on calculated mass alone!) or `|Δppm| > 5.0`.
    MissingOrOutOfSpecHrms,
    /// Missing mandatory `19F` or `31P` NMR spectrum when `F` or `P` is in the molecular formula.
    MissingMandatoryHeteronucleusNmr,
    /// `AssignmentLink` points to a deleted atom, superatom sub-atom, spectrum, or multiplet/peak.
    StaleOrBrokenAssignmentLink,
    /// qNMR claim violates `D1 + AQ >= 5.0 * T1` longitudinal relaxation recovery.
    QnmrRelaxationSaturation,
}

/// One hard pre-submission blocker.
#[derive(Clone, Debug, PartialEq)]
pub struct HardBlocker {
    pub kind: HardBlockerKind,
    pub compound_id: String,
    pub compound_label: String,
    pub spectrum_id: Option<String>,
    pub peer_compound_id: Option<String>,
    pub peer_spectrum_id: Option<String>,
    pub measured_value: Option<f64>,
    pub threshold_value: Option<f64>,
    pub message: String,
}

/// Non-blocking physical organic & NMR spectroscopy advisories (never block submission; support
/// logged chemist overrides).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PhysicsAdvisoryKind {
    /// Rotamer-, tautomer-, heteronuclear-coupling-, and symmetry-aware `13C` signal count note.
    CarbonCountMismatch,
    /// Protic deuterated solvent (`D2O`, `CD3OD`) `Σ n_H` shortfall from exchangeable `OH`/`NH`.
    ProticSolventProtonShortfall,
    /// Undisclosed Fulmer trace solvent or grease peak integrating above `0.05 H`.
    UndisclosedFulmerImpurity,
    /// Resolution-aware reciprocal *J* coupling mismatch `|J_a - J_b| > max(0.3, 1.5 * digital_res_hz)`.
    ReciprocalJClosureMismatch,
    /// Chiral wedges / `(R)`/`(S)` labels drawn without optical rotation or chiral authentication.
    AchiralEnantiomerRelativity,
    /// Heavy-atom spin-orbit (`SO-HALA` / `ZORA`) relativistic `13C` shift advisory (`C–Br`, `C–I`, `Pd–C`).
    HeavyAtomRelativisticSpinOrbit,
}

/// One non-blocking physics advisory with optional logged chemist override metadata.
#[derive(Clone, Debug, PartialEq)]
pub struct PhysicsAdvisory {
    pub kind: PhysicsAdvisoryKind,
    pub compound_id: String,
    pub compound_label: String,
    pub spectrum_id: Option<String>,
    pub message: String,
    pub overridden: bool,
    pub override_author: Option<String>,
    pub override_rationale: Option<String>,
}

/// Bench-friendly raw spectrometer dataset provenance row.
#[derive(Clone, Debug, PartialEq)]
pub struct FidProvenanceRecord {
    pub compound_id: String,
    pub compound_label: String,
    pub spectrum_id: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub solvent: Option<String>,
    pub vendor: String,
    pub raw_ref: Option<String>,
    pub raw_sha256: String,
}

/// Complete output of [`run_pre_submission_audit`].
#[derive(Clone, Debug, PartialEq)]
pub struct StudyAuditReport {
    /// `true` iff `hard_blockers` is empty (`physics_advisories` never block submission).
    pub is_submittable: bool,
    pub hard_blockers: Vec<HardBlocker>,
    pub physics_advisories: Vec<PhysicsAdvisory>,
    pub applied_overrides: Vec<AdvisoryOverride>,
    pub provenance_records: Vec<FidProvenanceRecord>,
    /// Human-readable pre-submission report including a `"Raw-FID Provenance"` summary block free
    /// of pharmaceutical compliance jargon.
    pub audit_summary_markdown: String,
}

// =================================================================================================
// Public Entry Point
// =================================================================================================

/// Runs the self-contained Reviewer #2 Pre-Submission Integrity Auditor across all compounds and
/// spectra in `input`.
#[must_use]
pub fn run_pre_submission_audit(input: &StudyAuditInput) -> StudyAuditReport {
    let mut hard_blockers: Vec<HardBlocker> = Vec::new();
    let mut physics_advisories: Vec<PhysicsAdvisory> = Vec::new();
    let mut provenance_records: Vec<FidProvenanceRecord> = Vec::new();

    // Collect provenance records in deterministic compound -> spectrum order.
    for cmpd in &input.compounds {
        let lbl = effective_label(cmpd);
        for spec in &cmpd.spectra {
            provenance_records.push(FidProvenanceRecord {
                compound_id: cmpd.compound_id.clone(),
                compound_label: lbl.clone(),
                spectrum_id: spec.spectrum_id.clone(),
                nucleus: spec.nucleus.trim().to_owned(),
                spectrometer_mhz: spec.spectrometer_mhz,
                solvent: spec.solvent.clone(),
                vendor: spec.vendor.trim().to_owned(),
                raw_ref: spec.raw_ref.clone(),
                raw_sha256: spec.raw_sha256.trim().to_ascii_lowercase(),
            });
        }
    }

    // 1. All-pairs Duplicate FID check (exact `raw_sha256` OR solvent-masked spectral cosine > 0.995).
    check_duplicate_fids(&input.compounds, &mut hard_blockers);

    // 2. Per-compound hard blockers and physics advisories.
    for cmpd in &input.compounds {
        let lbl = effective_label(cmpd);
        let elements = resolve_element_counts(cmpd);

        // Hard Blocker 2: Experimental HRMS (`hrms_found_mz` mandatory & `|Δppm| <= 5.0`).
        check_experimental_hrms(cmpd, &lbl, &mut hard_blockers);

        // Hard Blocker 3: Mandatory `19F` / `31P` NMR whenever `F` / `P` is in formula.
        check_mandatory_heteronuclei(cmpd, &lbl, &elements, &mut hard_blockers);

        // Hard Blocker 4: Stale or broken `AssignmentLink`s.
        check_assignment_links(cmpd, &lbl, &mut hard_blockers);

        // Hard Blocker 5: qNMR `D1 + AQ < 5.0 * T1` relaxation saturation.
        check_qnmr_saturation(cmpd, &lbl, &mut hard_blockers);

        // Physics Advisory 1: Rotamer/tautomer/heterocoupling/symmetry-aware `13C` count mismatch.
        check_13c_count_advisory(cmpd, &lbl, &elements, &mut physics_advisories);

        // Physics Advisory 2: Protic-solvent (`D2O`, `CD3OD`) `Σ n_H` shortfall from exchangeable OH/NH.
        check_protic_solvent_proton_shortfall(cmpd, &lbl, &elements, &mut physics_advisories);

        // Physics Advisory 3: Undisclosed Fulmer trace solvent / grease impurities (`> 0.05 H`).
        check_fulmer_impurities(cmpd, &lbl, &mut physics_advisories);

        // Physics Advisory 4: Resolution-aware reciprocal `J` coupling closure.
        check_reciprocal_j_closure(cmpd, &lbl, &mut physics_advisories);

        // Physics Advisory 5: Achiral enantiomer-relativity disclaimer & `C-Br`/`C-I`/`Pd-C` SO-HALA/ZORA.
        check_stereochemical_and_relativistic_advisories(
            cmpd,
            &lbl,
            &elements,
            &mut physics_advisories,
        );
    }

    // Apply logged chemist overrides to non-blocking physics advisories.
    let mut applied_overrides: Vec<AdvisoryOverride> = Vec::new();
    for adv in &mut physics_advisories {
        if let Some(ov) = input
            .advisory_overrides
            .iter()
            .find(|o| o.compound_id == adv.compound_id && o.kind == adv.kind)
        {
            adv.overridden = true;
            adv.override_author = Some(ov.author.clone());
            adv.override_rationale = Some(ov.rationale.clone());
            if !applied_overrides
                .iter()
                .any(|a| a.compound_id == ov.compound_id && a.kind == ov.kind)
            {
                applied_overrides.push(ov.clone());
            }
        }
    }

    let is_submittable = hard_blockers.is_empty();
    let audit_summary_markdown = build_audit_summary_markdown(
        &input.study_title,
        is_submittable,
        &hard_blockers,
        &physics_advisories,
        &provenance_records,
    );

    StudyAuditReport {
        is_submittable,
        hard_blockers,
        physics_advisories,
        applied_overrides,
        provenance_records,
        audit_summary_markdown,
    }
}

// =================================================================================================
// Hard Blocker 1: Duplicate FID (`raw_sha256` + Solvent-Masked Spectral Cosine > 0.995)
// =================================================================================================

#[derive(Clone, Copy)]
struct SpectrumRef<'a> {
    cmpd: &'a AuditCompoundInput,
    lbl: &'a str,
    spec: &'a AuditSpectrumInput,
    canonical_nuc: &'static str,
}

fn canonical_nucleus(raw: &str) -> &'static str {
    let up = raw.trim().to_ascii_uppercase();
    if up.contains("HSQC") {
        "2D_HSQC"
    } else if up.contains("HMBC") {
        "2D_HMBC"
    } else if up.contains("COSY") {
        "2D_COSY"
    } else if up.contains("NOESY") || up.contains("ROESY") {
        "2D_NOESY"
    } else if up.contains("19F") || up == "F19" || up.contains("¹⁹F") {
        "19F"
    } else if up.contains("31P") || up == "P31" || up.contains("³¹P") {
        "31P"
    } else if up.contains("13C") || up == "C13" || up.contains("¹³C") {
        "13C"
    } else if up.contains("1H") || up == "H1" || up.contains("¹H") || up == "H" {
        "1H"
    } else {
        "OTHER"
    }
}

/// Returns standard residual-solvent, water, and reference (`TMS`/`DSS`) chemical-shift exclusion
/// windows `(low_ppm, high_ppm)` so dilute spectra in `CDCl3` / `DMSO-d6` never collide on
/// `CHCl3` (`7.26 ppm`), `DMSO-d5` (`2.50 ppm`), `H2O` (`1.56` / `3.33 ppm`), or `TMS` (`0.00 ppm`).
fn solvent_mask_windows(canonical_nuc: &str, solvent_a: Option<&str>, solvent_b: Option<&str>) -> Vec<(f64, f64)> {
    let mut masks = Vec::new();
    let combined = format!(
        "{} {}",
        solvent_a.unwrap_or("CDCl3"),
        solvent_b.unwrap_or("CDCl3")
    )
    .to_ascii_lowercase();

    match canonical_nuc {
        "1H" => {
            // Always mask TMS/DSS/silicone grease around 0 ppm plus ubiquitous CDCl3 & DMSO-d6
            // residual/water bands (including inner Lorentzian knees) for dilute organic spectra.
            masks.extend([
                (-0.24, 0.24), // TMS / DSS / grease (0.07 ppm)
                (7.10, 7.42),  // CHCl3 in CDCl3 (7.26 ppm) + 13C satellites
                (1.42, 1.70),  // H2O in CDCl3 (1.56 ppm)
                (2.38, 2.62),  // DMSO-d5 (2.50 ppm) + 13C satellites
                (3.22, 3.44),  // H2O in DMSO-d6 (3.33 ppm)
            ]);
            if combined.contains("cd3od") || combined.contains("methanol") || combined.contains("meod") {
                masks.extend([(3.22, 3.40), (4.74, 5.00)]);
            }
            if combined.contains("d2o") || combined.contains("water") {
                masks.push((4.65, 4.92));
            }
            if combined.contains("cd2cl2") || combined.contains("dichloromethane") {
                masks.extend([(5.22, 5.42), (1.44, 1.60)]);
            }
            if combined.contains("acetone") || combined.contains("cd3cocd3") {
                masks.extend([(1.96, 2.14), (2.75, 2.93)]);
            }
            if combined.contains("cd3cn") || combined.contains("acetonitrile") {
                masks.extend([(1.86, 2.02), (2.06, 2.22)]);
            }
            if combined.contains("c6d6") || combined.contains("benzene") {
                masks.extend([(7.06, 7.26), (0.32, 0.48)]);
            }
            if combined.contains("thf") {
                masks.extend([(1.70, 1.86), (3.50, 3.66), (2.38, 2.54)]);
            }
        }
        "13C" => {
            masks.extend([
                (-1.0, 1.0),   // TMS
                (76.2, 78.2),  // CDCl3 triplet (77.16 ppm)
                (38.5, 40.6),  // DMSO-d6 septet (39.52 ppm)
            ]);
            if combined.contains("cd3od") || combined.contains("methanol") {
                masks.push((47.8, 50.2));
            }
            if combined.contains("cd2cl2") {
                masks.push((53.0, 54.7));
            }
            if combined.contains("acetone") {
                masks.extend([(28.8, 30.8), (205.4, 207.1)]);
            }
            if combined.contains("c6d6") || combined.contains("benzene") {
                masks.push((127.2, 129.0));
            }
        }
        _ => {}
    }
    masks
}

fn sorted_finite_trace(ppm: &[f64], intensities: &[f64]) -> Vec<(f64, f64)> {
    if ppm.len() != intensities.len() || ppm.len() < 16 {
        return Vec::new();
    }
    let mut pts: Vec<(f64, f64)> = ppm
        .iter()
        .zip(intensities)
        .filter_map(|(&p, &y)| (p.is_finite() && y.is_finite()).then_some((p, y)))
        .collect();
    pts.sort_by(|a, b| a.0.total_cmp(&b.0));
    pts
}

fn interp_sorted_asc(pts: &[(f64, f64)], x: f64) -> f64 {
    let idx = pts.partition_point(|&(p, _)| p < x);
    if idx == 0 {
        return pts[0].1;
    }
    if idx >= pts.len() {
        return pts[pts.len() - 1].1;
    }
    let (x0, y0) = pts[idx - 1];
    let (x1, y1) = pts[idx];
    let dx = x1 - x0;
    if dx.abs() <= 1e-15 {
        y0
    } else {
        let t = ((x - x0) / dx).clamp(0.0, 1.0);
        (1.0 - t) * y0 + t * y1
    }
}

/// High-pass rolling-median baseline subtraction applied independently within each contiguous
/// unmasked ppm segment (`radius = 20` grid bins). Preserves sharp positive & negative analyte
/// multiplets while stripping broad `1/Δδ²` Lorentzian solvent skirts leaking from towering
/// residual solvent/water/TMS peaks in dilute samples.
fn subtract_segment_rolling_median(segment: &[f64], radius: usize) -> Vec<f64> {
    let n = segment.len();
    if n == 0 {
        return Vec::new();
    }
    let mut buf = Vec::with_capacity(2 * radius + 1);
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let lo = i.saturating_sub(radius);
        let hi = (i + radius + 1).min(n);
        buf.clear();
        buf.extend_from_slice(&segment[lo..hi]);
        let mid = buf.len() / 2;
        let (_, &mut med, _) = buf.select_nth_unstable_by(mid, f64::total_cmp);
        out.push(segment[i] - med);
    }
    out
}

/// Computes solvent-masked, local-wing-detrended spectral cosine similarity on a shared `2048`-point
/// ppm grid. Returns `None` if the two traces do not overlap or carry no above-baseline analyte peaks.
#[must_use]
pub fn masked_spectral_cosine(
    spec_a: &AuditSpectrumInput,
    spec_b: &AuditSpectrumInput,
    canonical_nuc: &str,
) -> Option<f64> {
    let pts_a = sorted_finite_trace(&spec_a.ppm_axis, &spec_a.intensities);
    let pts_b = sorted_finite_trace(&spec_b.ppm_axis, &spec_b.intensities);
    if pts_a.len() < 16 || pts_b.len() < 16 {
        return None;
    }

    let lo = pts_a.first()?.0.max(pts_b.first()?.0);
    let hi = pts_a.last()?.0.min(pts_b.last()?.0);
    if !lo.is_finite() || !hi.is_finite() || hi - lo < 0.5 {
        return None;
    }

    let masks = solvent_mask_windows(
        canonical_nuc,
        spec_a.solvent.as_deref(),
        spec_b.solvent.as_deref(),
    );
    let is_masked = |p: f64| masks.iter().any(|&(mlo, mhi)| p >= mlo && p <= mhi);

    const GRID_N: usize = 2048;
    const ROLLING_RADIUS: usize = 20;

    let mut u = Vec::with_capacity(GRID_N);
    let mut v = Vec::with_capacity(GRID_N);
    let mut seg_u = Vec::new();
    let mut seg_v = Vec::new();

    let flush_segment = |seg_u: &mut Vec<f64>,
                         seg_v: &mut Vec<f64>,
                         u: &mut Vec<f64>,
                         v: &mut Vec<f64>| {
        if !seg_u.is_empty() {
            u.extend(subtract_segment_rolling_median(seg_u, ROLLING_RADIUS));
            v.extend(subtract_segment_rolling_median(seg_v, ROLLING_RADIUS));
            seg_u.clear();
            seg_v.clear();
        }
    };

    for k in 0..GRID_N {
        let p = lo + (hi - lo) * (k as f64) / ((GRID_N - 1) as f64);
        if is_masked(p) {
            flush_segment(&mut seg_u, &mut seg_v, &mut u, &mut v);
            continue;
        }
        seg_u.push(interp_sorted_asc(&pts_a, p));
        seg_v.push(interp_sorted_asc(&pts_b, p));
    }
    flush_segment(&mut seg_u, &mut seg_v, &mut u, &mut v);

    if u.len() < 64 {
        return None;
    }

    // Scale by max |y| to prevent overflow/underflow and ensure non-trivial analyte signal exists.
    let max_u = u.iter().fold(0.0_f64, |m, y| m.max(y.abs()));
    let max_v = v.iter().fold(0.0_f64, |m, y| m.max(y.abs()));
    if max_u <= 1e-12 || max_v <= 1e-12 {
        return None;
    }

    let (mut dot, mut norm_u2, mut norm_v2) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (&yu, &yv) in u.iter().zip(&v) {
        let nu = yu / max_u;
        let nv = yv / max_v;
        dot += nu * nv;
        norm_u2 += nu * nu;
        norm_v2 += nv * nv;
    }
    let denom = (norm_u2 * norm_v2).sqrt();
    if denom <= 1e-12 || !denom.is_finite() {
        None
    } else {
        Some((dot / denom).clamp(-1.0, 1.0))
    }
}

fn check_duplicate_fids(compounds: &[AuditCompoundInput], blockers: &mut Vec<HardBlocker>) {
    let labels: Vec<String> = compounds.iter().map(effective_label).collect();
    let mut flat: Vec<SpectrumRef<'_>> = Vec::new();
    for (idx, cmpd) in compounds.iter().enumerate() {
        for spec in &cmpd.spectra {
            flat.push(SpectrumRef {
                cmpd,
                lbl: &labels[idx],
                spec,
                canonical_nuc: canonical_nucleus(&spec.nucleus),
            });
        }
    }

    for i in 0..flat.len() {
        for j in (i + 1)..flat.len() {
            let a = flat[i];
            let b = flat[j];

            let sha_a = a.spec.raw_sha256.trim();
            let sha_b = b.spec.raw_sha256.trim();
            if !sha_a.is_empty() && sha_a.eq_ignore_ascii_case(sha_b) {
                let short_sha: String = sha_a.chars().take(12).collect();
                blockers.push(HardBlocker {
                    kind: HardBlockerKind::DuplicateFid,
                    compound_id: b.cmpd.compound_id.clone(),
                    compound_label: b.lbl.to_owned(),
                    spectrum_id: Some(b.spec.spectrum_id.clone()),
                    peer_compound_id: Some(a.cmpd.compound_id.clone()),
                    peer_spectrum_id: Some(a.spec.spectrum_id.clone()),
                    measured_value: Some(1.0),
                    threshold_value: Some(DUPLICATE_FID_COSINE_THRESHOLD),
                    message: format!(
                        "Duplicate raw FID detected between {} ({}) and {} ({}): identical SHA-256 `{short_sha}…`.",
                        a.lbl, a.spec.spectrum_id, b.lbl, b.spec.spectrum_id
                    ),
                });
                continue;
            }

            // Cross-compound (or distinct same-nucleus) solvent-masked spectral cosine check
            // catches renamed / re-saved copy-paste FIDs whose container bytes/SHA-256 changed.
            let is_1d = matches!(a.canonical_nuc, "1H" | "13C" | "19F" | "31P");
            if is_1d
                && a.canonical_nuc == b.canonical_nuc
                && let Some(cos) = masked_spectral_cosine(a.spec, b.spec, a.canonical_nuc)
                && cos > DUPLICATE_FID_COSINE_THRESHOLD
            {
                blockers.push(HardBlocker {
                    kind: HardBlockerKind::DuplicateFid,
                    compound_id: b.cmpd.compound_id.clone(),
                    compound_label: b.lbl.to_owned(),
                    spectrum_id: Some(b.spec.spectrum_id.clone()),
                    peer_compound_id: Some(a.cmpd.compound_id.clone()),
                    peer_spectrum_id: Some(a.spec.spectrum_id.clone()),
                    measured_value: Some(cos),
                    threshold_value: Some(DUPLICATE_FID_COSINE_THRESHOLD),
                    message: format!(
                        "Likely duplicate/renamed {} FID between {} ({}) and {} ({}): solvent-masked spectral cosine {:.4} > {:.3}.",
                        a.canonical_nuc,
                        a.lbl,
                        a.spec.spectrum_id,
                        b.lbl,
                        b.spec.spectrum_id,
                        cos,
                        DUPLICATE_FID_COSINE_THRESHOLD
                    ),
                });
            }
        }
    }
}

// =================================================================================================
// Hard Blockers 2–5
// =================================================================================================

fn check_experimental_hrms(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    blockers: &mut Vec<HardBlocker>,
) {
    let calcd = cmpd.hrms_calcd_mz.filter(|v| v.is_finite() && *v > 0.0);
    let found = cmpd.hrms_found_mz.filter(|v| v.is_finite() && *v > 0.0);

    match (calcd, found) {
        (_, None) => {
            let note = if calcd.is_some() {
                "calculated m/z is present, but experimental observed m/z (`hrms_found_mz`) is missing"
            } else {
                "both calculated and experimental HRMS m/z values are missing"
            };
            blockers.push(HardBlocker {
                kind: HardBlockerKind::MissingOrOutOfSpecHrms,
                compound_id: cmpd.compound_id.clone(),
                compound_label: lbl.to_owned(),
                spectrum_id: None,
                peer_compound_id: None,
                peer_spectrum_id: None,
                measured_value: None,
                threshold_value: Some(MAX_HRMS_ERROR_PPM),
                message: format!("Compound {lbl}: missing experimental HRMS ({note})."),
            });
        }
        (None, Some(_)) => {
            blockers.push(HardBlocker {
                kind: HardBlockerKind::MissingOrOutOfSpecHrms,
                compound_id: cmpd.compound_id.clone(),
                compound_label: lbl.to_owned(),
                spectrum_id: None,
                peer_compound_id: None,
                peer_spectrum_id: None,
                measured_value: None,
                threshold_value: Some(MAX_HRMS_ERROR_PPM),
                message: format!(
                    "Compound {lbl}: experimental HRMS found m/z provided without valid calculated ion m/z."
                ),
            });
        }
        (Some(c), Some(f)) => {
            let delta_ppm = ((f - c) / c) * 1.0e6;
            if !delta_ppm.is_finite() || delta_ppm.abs() > MAX_HRMS_ERROR_PPM {
                blockers.push(HardBlocker {
                    kind: HardBlockerKind::MissingOrOutOfSpecHrms,
                    compound_id: cmpd.compound_id.clone(),
                    compound_label: lbl.to_owned(),
                    spectrum_id: None,
                    peer_compound_id: None,
                    peer_spectrum_id: None,
                    measured_value: Some(delta_ppm.abs()),
                    threshold_value: Some(MAX_HRMS_ERROR_PPM),
                    message: format!(
                        "Compound {lbl}: HRMS mass error |Δ| = {:.2} ppm exceeds {:.1} ppm tolerance (calcd {:.4}, found {:.4}).",
                        delta_ppm.abs(),
                        MAX_HRMS_ERROR_PPM,
                        c,
                        f
                    ),
                });
            }
        }
    }
}

fn check_mandatory_heteronuclei(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    elements: &BTreeMap<String, u32>,
    blockers: &mut Vec<HardBlocker>,
) {
    let has_nuc = |wanted: &str| {
        cmpd.spectra
            .iter()
            .any(|s| canonical_nucleus(&s.nucleus) == wanted)
    };
    let n_f = elements.get("F").copied().unwrap_or(0);
    if n_f > 0 && !has_nuc("19F") {
        blockers.push(HardBlocker {
            kind: HardBlockerKind::MissingMandatoryHeteronucleusNmr,
            compound_id: cmpd.compound_id.clone(),
            compound_label: lbl.to_owned(),
            spectrum_id: None,
            peer_compound_id: None,
            peer_spectrum_id: None,
            measured_value: Some(f64::from(n_f)),
            threshold_value: Some(1.0),
            message: format!(
                "Compound {lbl} contains {n_f} fluorine atom(s) in its formula but is missing a mandatory 19F NMR spectrum."
            ),
        });
    }
    let n_p = elements.get("P").copied().unwrap_or(0);
    if n_p > 0 && !has_nuc("31P") {
        blockers.push(HardBlocker {
            kind: HardBlockerKind::MissingMandatoryHeteronucleusNmr,
            compound_id: cmpd.compound_id.clone(),
            compound_label: lbl.to_owned(),
            spectrum_id: None,
            peer_compound_id: None,
            peer_spectrum_id: None,
            measured_value: Some(f64::from(n_p)),
            threshold_value: Some(1.0),
            message: format!(
                "Compound {lbl} contains {n_p} phosphorus atom(s) in its formula but is missing a mandatory 31P NMR spectrum."
            ),
        });
    }
}

fn check_assignment_links(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    blockers: &mut Vec<HardBlocker>,
) {
    let atom_ids: BTreeSet<AtomId> = cmpd.structure.atoms.iter().map(|a| a.id).collect();
    let superatom_subatoms: BTreeMap<_, BTreeSet<AtomId>> = cmpd
        .structure
        .superatoms
        .iter()
        .map(|s| {
            (
                s.id,
                s.internal_subgraph.atoms.iter().map(|a| a.id).collect(),
            )
        })
        .collect();
    let spectra_by_id: BTreeMap<&str, &AuditSpectrumInput> = cmpd
        .spectra
        .iter()
        .map(|s| (s.spectrum_id.as_str(), s))
        .collect();

    for link in &cmpd.assignments {
        let mut broken_reasons = Vec::new();
        if link.targets.is_empty() {
            broken_reasons.push("empty structure target list".to_owned());
        }
        for target in &link.targets {
            match *target {
                ChemTargetId::HeavyAtom { atom_id } => {
                    if !atom_ids.contains(&atom_id) {
                        broken_reasons.push(format!("deleted atom `{atom_id}`"));
                    }
                }
                ChemTargetId::AttachedHydrogens { parent, .. } => {
                    if !atom_ids.contains(&parent) {
                        broken_reasons.push(format!("deleted parent atom `{parent}`"));
                    }
                }
                ChemTargetId::SuperatomSubAtom { sup_id, internal } => {
                    match superatom_subatoms.get(&sup_id) {
                        None => broken_reasons.push(format!("deleted superatom `{sup_id}`")),
                        Some(subs) if !subs.contains(&internal) => broken_reasons
                            .push(format!("deleted sub-atom `{internal}` in `{sup_id}`")),
                        Some(_) => {}
                    }
                }
            }
        }

        match spectra_by_id.get(link.spectrum_id.as_str()) {
            None => {
                broken_reasons.push(format!("missing spectrum `{}`", link.spectrum_id));
            }
            Some(spec) => match &link.spectral_target {
                SpectralTargetId::Multiplet { multiplet_id } => {
                    if !spec.multiplets.iter().any(|m| m.id == *multiplet_id) {
                        broken_reasons.push(format!(
                            "deleted multiplet `{multiplet_id}` in `{}`",
                            spec.spectrum_id
                        ));
                    }
                }
                SpectralTargetId::Peak { peak_id } => {
                    let exists = spec.peak_ids.iter().any(|p| p == peak_id)
                        || spec.multiplets.iter().any(|m| m.id == *peak_id);
                    if !exists {
                        broken_reasons.push(format!(
                            "deleted peak `{peak_id}` in `{}`",
                            spec.spectrum_id
                        ));
                    }
                }
                SpectralTargetId::CrossPeak { cross_peak_id } => {
                    if !spec.cross_peak_ids.iter().any(|c| c == cross_peak_id) {
                        broken_reasons.push(format!(
                            "deleted 2D cross-peak `{cross_peak_id}` in `{}`",
                            spec.spectrum_id
                        ));
                    }
                }
            },
        }

        if !broken_reasons.is_empty() {
            blockers.push(HardBlocker {
                kind: HardBlockerKind::StaleOrBrokenAssignmentLink,
                compound_id: cmpd.compound_id.clone(),
                compound_label: lbl.to_owned(),
                spectrum_id: Some(link.spectrum_id.clone()),
                peer_compound_id: None,
                peer_spectrum_id: None,
                measured_value: None,
                threshold_value: None,
                message: format!(
                    "Compound {lbl}: stale assignment link `{}` references {}.",
                    link.id,
                    broken_reasons.join(", ")
                ),
            });
        }
    }
}

fn check_qnmr_saturation(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    blockers: &mut Vec<HardBlocker>,
) {
    for spec in &cmpd.spectra {
        let Some(ref q) = spec.qnmr_claim else {
            continue;
        };
        let valid_params = q.d1_s.is_finite()
            && q.aq_s.is_finite()
            && q.longest_t1_s.is_finite()
            && q.d1_s >= 0.0
            && q.aq_s > 0.0
            && q.longest_t1_s > 0.0;
        if !valid_params {
            blockers.push(HardBlocker {
                kind: HardBlockerKind::QnmrRelaxationSaturation,
                compound_id: cmpd.compound_id.clone(),
                compound_label: lbl.to_owned(),
                spectrum_id: Some(spec.spectrum_id.clone()),
                peer_compound_id: None,
                peer_spectrum_id: None,
                measured_value: None,
                threshold_value: None,
                message: format!(
                    "Compound {lbl} ({}): qNMR claim has invalid non-positive D1/AQ/T1 parameters.",
                    spec.spectrum_id
                ),
            });
            continue;
        }
        let tr = q.d1_s + q.aq_s;
        let required = MIN_QNMR_REPETITION_T1_MULTIPLE * q.longest_t1_s;
        if tr + 1e-9 < required {
            let recovery_pct = (1.0 - (-tr / q.longest_t1_s).exp()) * 100.0;
            blockers.push(HardBlocker {
                kind: HardBlockerKind::QnmrRelaxationSaturation,
                compound_id: cmpd.compound_id.clone(),
                compound_label: lbl.to_owned(),
                spectrum_id: Some(spec.spectrum_id.clone()),
                peer_compound_id: None,
                peer_spectrum_id: None,
                measured_value: Some(tr),
                threshold_value: Some(required),
                message: format!(
                    "Compound {lbl} ({}): qNMR relaxation saturation violation — D1 + AQ = {:.2} s < 5.0 × T1 ({:.2} s; only {:.1}% longitudinal recovery).",
                    spec.spectrum_id, tr, required, recovery_pct
                ),
            });
        }
    }
}

// =================================================================================================
// Non-Blocking Physics Advisories 1–5
// =================================================================================================

fn has_rotamer_motif(cmpd: &AuditCompoundInput) -> bool {
    let name_low = cmpd.name.to_ascii_lowercase();
    for kw in ["boc", "cbz", "fmoc", "alloc", "amide", "carbamate", "formamide", "proline", "rotamer"] {
        if name_low.contains(kw) {
            return true;
        }
    }
    for sup in &cmpd.structure.superatoms {
        let f = sup.display_formula.to_ascii_lowercase();
        if matches!(
            f.as_str(),
            "boc" | "nhboc" | "nboc" | "cbz" | "nhcbz" | "fmoc" | "nhfmoc" | "ac" | "nhac"
        ) || f.contains("boc")
            || f.contains("cbz")
            || f.contains("fmoc")
        {
            return true;
        }
    }
    // Check skeletal `N - C(=O)` amide / carbamate / urea connectivity in `SceneGraph`.
    let atom_elem: BTreeMap<AtomId, &str> = cmpd
        .structure
        .atoms
        .iter()
        .map(|a| (a.id, a.element.trim()))
        .collect();
    let mut carbonyl_carbons = BTreeSet::new();
    for b in &cmpd.structure.bonds {
        if b.order == BondOrder::Double {
            match (atom_elem.get(&b.begin).copied(), atom_elem.get(&b.end).copied()) {
                (Some("C"), Some("O" | "S")) => {
                    carbonyl_carbons.insert(b.begin);
                }
                (Some("O" | "S"), Some("C")) => {
                    carbonyl_carbons.insert(b.end);
                }
                _ => {}
            }
        }
    }
    cmpd.structure.bonds.iter().any(|b| {
        (carbonyl_carbons.contains(&b.begin) && atom_elem.get(&b.end) == Some(&"N"))
            || (carbonyl_carbons.contains(&b.end) && atom_elem.get(&b.begin) == Some(&"N"))
    })
}

fn has_tautomer_motif(cmpd: &AuditCompoundInput) -> bool {
    let name_low = cmpd.name.to_ascii_lowercase();
    for kw in [
        "tautomer",
        "diketone",
        "keto",
        "enol",
        "imidazole",
        "pyrazole",
        "triazol",
        "tetrazol",
        "pyridone",
        "pyrimidone",
    ] {
        if name_low.contains(kw) {
            return true;
        }
    }
    false
}

fn check_13c_count_advisory(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    elements: &BTreeMap<String, u32>,
    advisories: &mut Vec<PhysicsAdvisory>,
) {
    let expected_c = elements.get("C").copied().unwrap_or(0) as usize;
    if expected_c == 0 {
        return;
    }
    let has_f_or_p = elements.get("F").copied().unwrap_or(0) > 0
        || elements.get("P").copied().unwrap_or(0) > 0;
    let rotamer = has_rotamer_motif(cmpd);
    let tautomer = has_tautomer_motif(cmpd);

    for spec in &cmpd.spectra {
        if canonical_nucleus(&spec.nucleus) != "13C" || spec.multiplets.is_empty() {
            continue;
        }
        // Exclude multiplets explicitly tagged as deuterated solvent.
        let masks = solvent_mask_windows("13C", spec.solvent.as_deref(), None);
        let observed_c = spec
            .multiplets
            .iter()
            .filter(|m| {
                let is_solv_lbl = m.label.as_deref().is_some_and(|l| {
                    let low = l.to_ascii_lowercase();
                    low.contains("solvent") || low.contains("cdcl3") || low.contains("dmso")
                });
                let in_solv_band = m.j_hz.is_empty()
                    && m.label.is_none()
                    && masks
                        .iter()
                        .any(|&(lo, hi)| m.ppm_center >= lo && m.ppm_center <= hi)
                    && spec.multiplets.len() > expected_c;
                !is_solv_lbl && !in_solv_band
            })
            .count();

        if observed_c == expected_c {
            continue;
        }

        let explanation = if observed_c > expected_c {
            if rotamer && tautomer {
                "consistent with restricted amide/carbamate C–N bond rotation (Boc/amide rotamer peak doubling) or tautomeric equilibrium at ambient temperature"
            } else if rotamer {
                "consistent with restricted amide/carbamate C–N bond rotation (Boc/amide rotamer peak doubling at ambient temperature; VT-NMR or coalescence check optional)"
            } else if tautomer {
                "consistent with slow-exchange tautomeric doubling in solution"
            } else if has_f_or_p {
                "likely reflects ungrouped C–F / C–P heteronuclear spin–spin multiplets (1J/2J/3J splitting) in proton-decoupled 13C NMR"
            } else {
                "more 13C resonances than molecular formula carbons; check for diastereomers, conformational rotamers, or minor co-eluting species"
            }
        } else {
            "fewer distinct 13C resonances than formula carbons; common for topologically symmetric groups (para-aryl, t-Bu, i-Pr) or coincident quaternary signals"
        };

        advisories.push(PhysicsAdvisory {
            kind: PhysicsAdvisoryKind::CarbonCountMismatch,
            compound_id: cmpd.compound_id.clone(),
            compound_label: lbl.to_owned(),
            spectrum_id: Some(spec.spectrum_id.clone()),
            message: format!(
                "Compound {lbl} ({}): observed {observed_c} 13C signal(s) vs {expected_c} formula carbon(s) — {explanation}.",
                spec.spectrum_id
            ),
            overridden: false,
            override_author: None,
            override_rationale: None,
        });
    }
}

fn is_protic_deuterated_solvent(solvent: Option<&str>) -> bool {
    let Some(s) = solvent else {
        return false;
    };
    let low = s.to_ascii_lowercase();
    low.contains("d2o")
        || low.contains("cd3od")
        || low.contains("meod")
        || low.contains("methanol-d4")
        || low.contains("tfa-d")
        || low.contains("cf3cood")
}

fn count_exchangeable_protons(scene: &SceneGraph) -> u32 {
    let mut count = 0u32;
    for atom in &scene.atoms {
        let el = atom.element.trim();
        if matches!(el, "O" | "N" | "S") {
            count += u32::from(atom.implicit_h) + u32::from(atom.explicit_h);
        }
    }
    for sup in &scene.superatoms {
        let f = sup.display_formula.trim();
        match f {
            "OH" | "SH" | "NHBoc" | "NHCbz" | "NHFmoc" | "NHAc" | "COOH" | "CO2H" | "SO3H" => {
                count += 1;
            }
            "NH2" | "CONH2" | "SO2NH2" | "B(OH)2" | "PO3H2" => {
                count += 2;
            }
            "NH3+" => {
                count += 3;
            }
            _ => {}
        }
    }
    count
}

fn check_protic_solvent_proton_shortfall(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    elements: &BTreeMap<String, u32>,
    advisories: &mut Vec<PhysicsAdvisory>,
) {
    let expected_h = f64::from(elements.get("H").copied().unwrap_or(0));
    if expected_h <= 0.0 {
        return;
    }
    let exchangeable = count_exchangeable_protons(&cmpd.structure);

    for spec in &cmpd.spectra {
        if canonical_nucleus(&spec.nucleus) != "1H"
            || !is_protic_deuterated_solvent(spec.solvent.as_deref())
        {
            continue;
        }
        let integrals: Vec<f64> = spec
            .multiplets
            .iter()
            .filter_map(|m| m.n_h.filter(|v| v.is_finite() && *v > 0.0))
            .collect();
        if integrals.is_empty() {
            continue;
        }
        let sum_h: f64 = integrals.iter().sum();
        if sum_h + 0.45 < expected_h {
            let shortfall = expected_h - sum_h;
            let solv_name = spec.solvent.as_deref().unwrap_or("protic solvent");
            advisories.push(PhysicsAdvisory {
                kind: PhysicsAdvisoryKind::ProticSolventProtonShortfall,
                compound_id: cmpd.compound_id.clone(),
                compound_label: lbl.to_owned(),
                spectrum_id: Some(spec.spectrum_id.clone()),
                message: format!(
                    "Compound {lbl} ({}): 1H integral sum Σ n_H = {sum_h:.2} H vs {:.0} formula H in {solv_name} (shortfall {shortfall:.2} H; {exchangeable} exchangeable OH/NH/SH proton(s) undergo H/D exchange).",
                    spec.spectrum_id, expected_h
                ),
                overridden: false,
                override_author: None,
                override_rationale: None,
            });
        }
    }
}

/// Canonical Fulmer 2010 (*Organometallics* 2010, **29**, 2176) trace solvent & grease table.
fn fulmer_1h_table(solvent: Option<&str>) -> &'static [(&'static str, &'static [f64])] {
    let low = solvent.unwrap_or("CDCl3").to_ascii_lowercase();
    if low.contains("dmso") {
        &[
            ("EtOAc", &[4.03, 1.99, 1.17]),
            ("CH2Cl2", &[5.76]),
            ("acetone", &[2.09]),
            ("Et2O", &[3.38, 1.09]),
            ("hexanes", &[1.25, 0.86]),
            ("silicone grease", &[0.07]),
            ("MeOH", &[3.16]),
            ("THF", &[3.60, 1.76]),
            ("DMF", &[7.95, 2.89, 2.73]),
            ("toluene", &[2.30]),
        ]
    } else if low.contains("cd3od") || low.contains("methanol") {
        &[
            ("EtOAc", &[4.10, 2.01, 1.24]),
            ("CH2Cl2", &[5.49]),
            ("acetone", &[2.15]),
            ("Et2O", &[3.49, 1.18]),
            ("hexanes", &[1.29, 0.90]),
            ("silicone grease", &[0.07]),
            ("THF", &[3.71, 1.87]),
        ]
    } else {
        // Default `CDCl3` Fulmer 2010 chemical shifts.
        &[
            ("EtOAc", &[4.12, 2.05, 1.26]),
            ("CH2Cl2", &[5.30]),
            ("acetone", &[2.17]),
            ("Et2O", &[3.48, 1.21]),
            ("hexanes", &[1.26, 0.88]),
            ("silicone grease", &[0.07]),
            ("MeOH", &[3.49]),
            ("EtOH", &[3.72, 1.25]),
            ("THF", &[3.76, 1.85]),
            ("DMF", &[8.02, 2.96, 2.88]),
            ("toluene", &[2.36]),
        ]
    }
}

fn check_fulmer_impurities(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    advisories: &mut Vec<PhysicsAdvisory>,
) {
    let assigned_multiplets: BTreeSet<&str> = cmpd
        .assignments
        .iter()
        .filter_map(|a| match &a.spectral_target {
            SpectralTargetId::Multiplet { multiplet_id } => Some(multiplet_id.as_str()),
            _ => None,
        })
        .collect();
    let disclosed_lower: Vec<String> = cmpd
        .disclosed_impurities
        .iter()
        .map(|s| s.trim().to_ascii_lowercase())
        .filter(|s| !s.is_empty())
        .collect();

    for spec in &cmpd.spectra {
        if canonical_nucleus(&spec.nucleus) != "1H" {
            continue;
        }
        let table = fulmer_1h_table(spec.solvent.as_deref());
        for mult in &spec.multiplets {
            if assigned_multiplets.contains(mult.id.as_str()) {
                continue;
            }
            let Some(nh) = mult.n_h.filter(|v| v.is_finite()) else {
                continue;
            };
            // Trace impurity window: strictly above 0.05 H and fractional (< 0.85 H unless labelled impurity).
            let explicit_imp = mult.label.as_deref().is_some_and(|l| {
                let low = l.to_ascii_lowercase();
                table
                    .iter()
                    .any(|(imp, _)| low.contains(&imp.to_ascii_lowercase()))
            });
            if nh <= FULMER_TRACE_IMPURITY_THRESHOLD_H || (nh >= 0.85 && !explicit_imp) {
                continue;
            }

            if let Some((imp_name, _)) = table.iter().find(|(imp, shifts)| {
                let imp_low = imp.to_ascii_lowercase();
                let already_disclosed = disclosed_lower
                    .iter()
                    .any(|d| d.contains(&imp_low) || imp_low.contains(d));
                !already_disclosed
                    && shifts
                        .iter()
                        .any(|&s| (mult.ppm_center - s).abs() <= 0.035)
            }) {
                advisories.push(PhysicsAdvisory {
                    kind: PhysicsAdvisoryKind::UndisclosedFulmerImpurity,
                    compound_id: cmpd.compound_id.clone(),
                    compound_label: lbl.to_owned(),
                    spectrum_id: Some(spec.spectrum_id.clone()),
                    message: format!(
                        "Compound {lbl} ({}): unassigned trace peak at δ {:.2} ppm ({nh:.2} H > 0.05 H) matches Fulmer residual {imp_name}; disclose trace solvent or correct net yield.",
                        spec.spectrum_id, mult.ppm_center
                    ),
                    overridden: false,
                    override_author: None,
                    override_rationale: None,
                });
            }
        }
    }
}

fn check_reciprocal_j_closure(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    advisories: &mut Vec<PhysicsAdvisory>,
) {
    for spec in &cmpd.spectra {
        let dig_res = spec
            .digital_res_hz
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(0.20);
        let threshold_hz = 0.3_f64.max(1.5 * dig_res);

        for pair in &spec.coupled_pairs {
            if !pair.j_a_hz.is_finite() || !pair.j_b_hz.is_finite() {
                continue;
            }
            let diff = (pair.j_a_hz - pair.j_b_hz).abs();
            if diff > threshold_hz {
                advisories.push(PhysicsAdvisory {
                    kind: PhysicsAdvisoryKind::ReciprocalJClosureMismatch,
                    compound_id: cmpd.compound_id.clone(),
                    compound_label: lbl.to_owned(),
                    spectrum_id: Some(spec.spectrum_id.clone()),
                    message: format!(
                        "Compound {lbl} ({}): reciprocal J mismatch between {} (J = {:.2} Hz) and {} (J = {:.2} Hz): |ΔJ| = {diff:.2} Hz > {:.2} Hz (max(0.30, 1.5 × {:.2} Hz digital res)).",
                        spec.spectrum_id,
                        pair.label_a,
                        pair.j_a_hz,
                        pair.label_b,
                        pair.j_b_hz,
                        threshold_hz,
                        dig_res
                    ),
                    overridden: false,
                    override_author: None,
                    override_rationale: None,
                });
            }
        }
    }
}

fn check_stereochemical_and_relativistic_advisories(
    cmpd: &AuditCompoundInput,
    lbl: &str,
    elements: &BTreeMap<String, u32>,
    advisories: &mut Vec<PhysicsAdvisory>,
) {
    // 5a. Achiral enantiomer-relativity disclaimer when stereocenters are drawn without optical rotation / chiral HPLC.
    let has_defined_chiral_center = cmpd.structure.bonds.iter().any(|b| {
        matches!(b.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge)
    }) || cmpd.structure.atoms.iter().any(|a| {
        a.cip
            .as_deref()
            .is_some_and(|c| matches!(c.trim(), "R" | "S" | "(R)" | "(S)"))
    });
    if has_defined_chiral_center
        && !cmpd.optical_rotation_provided
        && !cmpd.chiral_authentication_provided
    {
        advisories.push(PhysicsAdvisory {
            kind: PhysicsAdvisoryKind::AchiralEnantiomerRelativity,
            compound_id: cmpd.compound_id.clone(),
            compound_label: lbl.to_owned(),
            spectrum_id: None,
            message: format!(
                "Compound {lbl}: stereogenic wedge/CIP configuration is drawn without [α]_D or chiral HPLC/SFC data; verify whether relative `(±)` / `rel-` stereochemistry disclaimer is needed."
            ),
            overridden: false,
            override_author: None,
            override_rationale: None,
        });
    }

    // 5b. Heavy-atom relativistic spin-orbit (`SO-HALA` / `ZORA`) advisory for `C–Br`, `C–I`, `Pd–C`.
    let atom_elem: BTreeMap<AtomId, &str> = cmpd
        .structure
        .atoms
        .iter()
        .map(|a| (a.id, a.element.trim()))
        .collect();
    let mut heavy_bonds: BTreeSet<&'static str> = BTreeSet::new();
    for b in &cmpd.structure.bonds {
        match (atom_elem.get(&b.begin).copied(), atom_elem.get(&b.end).copied()) {
            (Some("C"), Some("Br")) | (Some("Br"), Some("C")) => {
                heavy_bonds.insert("C–Br");
            }
            (Some("C"), Some("I")) | (Some("I"), Some("C")) => {
                heavy_bonds.insert("C–I");
            }
            (Some("C"), Some("Pd")) | (Some("Pd"), Some("C")) => {
                heavy_bonds.insert("Pd–C");
            }
            _ => {}
        }
    }
    if elements.get("C").copied().unwrap_or(0) > 0 {
        if elements.get("Br").copied().unwrap_or(0) > 0 {
            heavy_bonds.insert("C–Br");
        }
        if elements.get("I").copied().unwrap_or(0) > 0 {
            heavy_bonds.insert("C–I");
        }
        if elements.get("Pd").copied().unwrap_or(0) > 0 {
            heavy_bonds.insert("Pd–C");
        }
    }
    if !heavy_bonds.is_empty() {
        let motifs = heavy_bonds.into_iter().collect::<Vec<_>>().join(", ");
        advisories.push(PhysicsAdvisory {
            kind: PhysicsAdvisoryKind::HeavyAtomRelativisticSpinOrbit,
            compound_id: cmpd.compound_id.clone(),
            compound_label: lbl.to_owned(),
            spectrum_id: None,
            message: format!(
                "Compound {lbl}: contains {motifs} motif(s) subject to relativistic Spin-Orbit Heavy-Atom on the Light Atom (SO-HALA) 13C shielding; use two-component SO-ZORA DFT rather than non-relativistic GIAO when comparing calculated shifts."
            ),
            overridden: false,
            override_author: None,
            override_rationale: None,
        });
    }
}

// =================================================================================================
// Formula Element Parser & Human-Readable Raw-FID Provenance Summary
// =================================================================================================

fn effective_label(cmpd: &AuditCompoundInput) -> String {
    let dl = cmpd.display_label.trim();
    if !dl.is_empty() {
        dl.to_owned()
    } else if !cmpd.compound_id.trim().is_empty() {
        cmpd.compound_id.trim().to_owned()
    } else {
        "Unnumbered".to_owned()
    }
}

fn resolve_element_counts(cmpd: &AuditCompoundInput) -> BTreeMap<String, u32> {
    if let Some(ref f) = cmpd.formula
        && !f.trim().is_empty()
    {
        let parsed = parse_molecular_formula_counts(f);
        if !parsed.is_empty() {
            return parsed;
        }
    }
    if !cmpd.structure.atoms.is_empty() {
        return calculate_scene_formula(&cmpd.structure).element_counts;
    }
    BTreeMap::new()
}

/// Parses an IUPAC/Hill condensed molecular formula (including parenthesized groups and dotted
/// salts/solvates such as `"C8H7F3O"`, `"(C6H5)3PO"`, `"C13H12O·HCl"`, `"C12H10Cl2Pd"`) into
/// exact element counts without false substring matches (`Fe` ≠ `F`, `Pd` ≠ `P`, `Cl` ≠ `C`).
#[must_use]
pub fn parse_molecular_formula_counts(formula: &str) -> BTreeMap<String, u32> {
    let mut total = BTreeMap::new();
    for part in formula.split(['·', '•', '.']) {
        let trimmed = part.trim();
        if trimmed.is_empty() {
            continue;
        }
        let chars: Vec<char> = trimmed.chars().collect();
        let mut idx = 0usize;
        // Optional leading stoichiometric coefficient (e.g. `2H2O`).
        let mut coeff = 0u32;
        while idx < chars.len() && chars[idx].is_ascii_digit() {
            coeff = coeff
                .saturating_mul(10)
                .saturating_add(chars[idx] as u32 - '0' as u32);
            idx += 1;
        }
        let mult = if coeff == 0 { 1 } else { coeff.min(1000) };
        let sub = parse_formula_group(&chars, &mut idx, 0);
        for (el, c) in sub {
            *total.entry(el).or_insert(0) += c.saturating_mul(mult);
        }
    }
    total
}

fn parse_formula_group(
    chars: &[char],
    idx: &mut usize,
    depth: usize,
) -> BTreeMap<String, u32> {
    let mut counts = BTreeMap::new();
    if depth > 8 {
        return counts;
    }
    while *idx < chars.len() {
        let ch = chars[*idx];
        if ch == ')' || ch == ']' {
            *idx += 1;
            break;
        }
        if ch == '(' || ch == '[' {
            *idx += 1;
            let inner = parse_formula_group(chars, idx, depth + 1);
            let mult = read_formula_count(chars, idx);
            for (el, c) in inner {
                *counts.entry(el).or_insert(0) += c.saturating_mul(mult);
            }
            continue;
        }
        if ch.is_ascii_uppercase() {
            let mut sym = String::from(ch);
            *idx += 1;
            while *idx < chars.len() && chars[*idx].is_ascii_lowercase() && sym.len() < 3 {
                sym.push(chars[*idx]);
                *idx += 1;
            }
            let mult = read_formula_count(chars, idx);
            *counts.entry(sym).or_insert(0) += mult;
            continue;
        }
        // Skip subscript digits, charge signs (`+`, `-`), or whitespace.
        *idx += 1;
    }
    counts
}

fn read_formula_count(chars: &[char], idx: &mut usize) -> u32 {
    let mut val = 0u32;
    let mut any = false;
    while *idx < chars.len() {
        let digit = match chars[*idx] {
            c @ '0'..='9' => Some(c as u32 - '0' as u32),
            c @ '\u{2080}'..='\u{2089}' => Some(c as u32 - 0x2080),
            _ => None,
        };
        if let Some(d) = digit {
            any = true;
            val = val.saturating_mul(10).saturating_add(d).min(10_000);
            *idx += 1;
        } else {
            break;
        }
    }
    if any { val.max(1) } else { 1 }
}

fn build_audit_summary_markdown(
    study_title: &str,
    is_submittable: bool,
    hard_blockers: &[HardBlocker],
    physics_advisories: &[PhysicsAdvisory],
    provenance_records: &[FidProvenanceRecord],
) -> String {
    let mut md = String::with_capacity(1024);
    let title = if study_title.trim().is_empty() {
        "Supporting Information Study"
    } else {
        study_title.trim()
    };
    let _ = writeln!(md, "# Pre-Submission Characterization Check — {title}\n");
    if is_submittable {
        let _ = writeln!(
            md,
            "**Status:** Ready for manuscript & SI export (`0` blockers, `{}` spectroscopy note(s)).\n",
            physics_advisories.len()
        );
    } else {
        let _ = writeln!(
            md,
            "**Status:** Action required before SI export (`{}` must-fix blocker(s), `{}` spectroscopy note(s)).\n",
            hard_blockers.len(),
            physics_advisories.len()
        );
    }

    md.push_str("## Raw-FID Provenance\n\n");
    if provenance_records.is_empty() {
        md.push_str("No spectrometer datasets attached to this study yet.\n\n");
    } else {
        let linked = provenance_records
            .iter()
            .filter(|r| !r.raw_sha256.is_empty())
            .count();
        let _ = writeln!(
            md,
            "{linked} of {} spectrum dataset(s) linked to hashed raw spectrometer files:\n",
            provenance_records.len()
        );
        md.push_str("| Compound | Spectrum | Acquisition | Raw Dataset | SHA-256 Fingerprint |\n");
        md.push_str("| :--- | :--- | :--- | :--- | :--- |\n");
        for r in provenance_records {
            let solv = r.solvent.as_deref().unwrap_or("—");
            let vendor = if r.vendor.is_empty() { "NMR" } else { &r.vendor };
            let raw_path = r.raw_ref.as_deref().unwrap_or("in-memory");
            let fp = if r.raw_sha256.is_empty() {
                "unhashed".to_owned()
            } else {
                let prefix: String = r.raw_sha256.chars().take(12).collect();
                format!("`{prefix}…`")
            };
            let _ = writeln!(
                md,
                "| **{}** (`{}`) | `{}` ({}) | {:.0} MHz, {}, {} | `{}` | {} |",
                r.compound_label,
                r.compound_id,
                r.spectrum_id,
                r.nucleus,
                r.spectrometer_mhz,
                solv,
                vendor,
                raw_path,
                fp
            );
        }
        md.push('\n');
    }

    if !hard_blockers.is_empty() {
        md.push_str("## Must-Fix Blockers\n\n");
        for b in hard_blockers {
            let _ = writeln!(md, "- **[Blocker]** {}", b.message);
        }
        md.push('\n');
    }

    if !physics_advisories.is_empty() {
        md.push_str("## Spectroscopy & Physics Advisories (Non-Blocking)\n\n");
        for a in physics_advisories {
            if a.overridden {
                let who = a.override_author.as_deref().unwrap_or("author");
                let why = a.override_rationale.as_deref().unwrap_or("verified experimentally");
                let _ = writeln!(
                    md,
                    "- **[Noted — Overridden by {who}: {why}]** {}",
                    a.message
                );
            } else {
                let _ = writeln!(md, "- **[Advisory]** {}", a.message);
            }
        }
    }

    md
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formula_parser_distinguishes_fe_pd_cl_from_f_p_c() {
        let ferrocene = parse_molecular_formula_counts("C10H10Fe");
        assert_eq!(ferrocene.get("C"), Some(&10));
        assert_eq!(ferrocene.get("H"), Some(&10));
        assert_eq!(ferrocene.get("Fe"), Some(&1));
        assert_eq!(ferrocene.get("F"), None);

        let pd_cat = parse_molecular_formula_counts("C12H10Cl2Pd");
        assert_eq!(pd_cat.get("Pd"), Some(&1));
        assert_eq!(pd_cat.get("Cl"), Some(&2));
        assert_eq!(pd_cat.get("C"), Some(&12));
        assert_eq!(pd_cat.get("P"), None);

        let pph3_o = parse_molecular_formula_counts("(C6H5)3PO");
        assert_eq!(pph3_o.get("C"), Some(&18));
        assert_eq!(pph3_o.get("H"), Some(&15));
        assert_eq!(pph3_o.get("P"), Some(&1));
        assert_eq!(pph3_o.get("O"), Some(&1));
    }
}

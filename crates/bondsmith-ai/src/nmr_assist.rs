//! Pure-Rust Bruker 1D NMR processing, peak picking, heuristic structure-consistency checking,
//! and publication Experimental Section drafting (ACS / RSC / Nature).
//!
//! Scientific rigor guardrail: chemical-shift matching uses transparent literature shift windows
//! and Fulmer (2010) residual solvent tables — it is ALWAYS labeled as heuristic shift-window
//! analysis, NEVER as quantum-chemical (DFT) shift prediction.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use chem_rdkit_bridge::{BondKind, Molecule2D};
use nmr_dsp::{
    AutoPhaseMethod, BaselineMethod, DspRecipe1D, FULMER_SOLVENT_TABLE, Pipeline1D,
    Solvent, d2o_hod_ppm, haar_mad_sigma, is_phase_edited_pulprog, parse_solvent, solvent_entry,
};

fn solvent_display_name(s: Solvent) -> &'static str {
    match s {
        Solvent::CdCl3 => "CDCl3",
        Solvent::DmsoD6 => "DMSO-d6",
        Solvent::Cd3Od => "CD3OD",
        Solvent::D2O => "D2O",
        Solvent::AcetoneD6 => "Acetone-d6",
        Solvent::C6D6 => "C6D6",
        Solvent::Cd2Cl2 => "CD2Cl2",
        Solvent::Cd3Cn => "CD3CN",
        Solvent::ThfD8 => "THF-d8",
        Solvent::DmfD7 => "DMF-d7",
        Solvent::TolueneD8 => "Toluene-d8",
        Solvent::PyridineD5 => "Pyridine-d5",
    }
}
use serde::{Deserialize, Serialize};
use spectra_io::Bruker1D;

use crate::error::AiError;

/// One picked 1D NMR peak.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmrPeak {
    pub ppm: f64,
    /// Relative intensity normalized so the tallest picked peak has `|rel_intensity| == 1.0`.
    pub rel_intensity: f64,
    /// `"positive"` (CH3/CH in DEPT-135 or standard absorption) or `"negative"` (CH2 in DEPT-135).
    pub polarity: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub multiplicity: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub integral: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub j_hz: Option<Vec<f64>>,
}

/// Structured result of `process_bruker_1d_nmr`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ProcessedNmrSummary {
    pub folder: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub pulse_program: String,
    pub is_dept_or_phase_edited: bool,
    pub solvent: String,
    pub num_points: usize,
    pub sw_ppm: f64,
    pub offset_ppm: f64,
    pub ph0_deg: f64,
    pub ph1_deg: f64,
    pub auto_phase_method: String,
    pub arpls_lambda: f64,
    pub solvent_lock_matched: bool,
    pub solvent_ref_ppm: Option<f64>,
    pub noise_sigma: f64,
    pub snr: f64,
    pub fid_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_k: Option<f64>,
    pub peaks: Vec<NmrPeak>,
}

/// Returns true when a nucleus string denotes carbon-13 (`"13C"`, `"C13"`, `"C"`).
#[must_use]
pub(crate) fn is_carbon_nucleus(nucleus: &str) -> bool {
    let norm = nucleus.trim().trim_matches(['<', '>']).to_ascii_uppercase();
    norm == "C" || norm.contains("13C") || norm.contains("C13")
}

/// Reads and processes a Bruker 1D experiment folder (`fid` + `acqus`) via `spectra-io` +
/// `nmr-dsp`, returning metadata, phase/baseline/solvent diagnostics, SNR, and picked top peaks.
pub fn process_bruker_1d(dir: &Path, max_peaks: usize) -> Result<ProcessedNmrSummary, AiError> {
    let exp = Bruker1D::read(dir)
        .map_err(|e| AiError::Nmr(format!("failed to read Bruker 1D at {}: {e}", dir.display())))?;
    let mut pipeline = Pipeline1D::new();
    let is_dept = is_phase_edited_pulprog(&exp.acqus.pulprog);
    let is_c13 = is_carbon_nucleus(&exp.acqus.nuc1);
    let mut recipe = DspRecipe1D::for_experiment(&exp);
    if is_dept || is_c13 {
        recipe.baseline = BaselineMethod::None;
    }
    let proc = pipeline
        .process_bruker(&exp, &recipe)
        .map_err(|e| AiError::Nmr(format!("nmr-dsp processing failed: {e}")))?;

    let sigma = haar_mad_sigma(&proc.real).max(1e-12);
    let max_abs = proc
        .real
        .iter()
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max);
    let snr = max_abs / sigma;

    let peaks = pick_peaks_1d(
        &proc.real,
        proc.offset_ppm,
        proc.sw_ppm,
        sigma,
        is_dept,
        max_peaks.clamp(5, 200),
    );

    let auto_phase_method = match proc.auto_phase.map(|a| a.method) {
        Some(AutoPhaseMethod::WingSymmetry) => "wing_symmetry",
        Some(AutoPhaseMethod::HighPassAcme) => "high_pass_acme",
        None => "manual",
    };

    Ok(ProcessedNmrSummary {
        folder: dir.display().to_string(),
        nucleus: exp.acqus.nuc1.clone(),
        spectrometer_mhz: proc.sf_mhz,
        pulse_program: exp.acqus.pulprog.clone(),
        is_dept_or_phase_edited: is_dept,
        solvent: exp.acqus.solvent.clone(),
        num_points: proc.real.len(),
        sw_ppm: proc.sw_ppm,
        offset_ppm: proc.offset_ppm,
        ph0_deg: proc.phase.ph0_deg,
        ph1_deg: proc.phase.ph1_deg,
        auto_phase_method: auto_phase_method.to_owned(),
        arpls_lambda: proc.baseline.lambda,
        solvent_lock_matched: proc.solvent_ref.is_some(),
        solvent_ref_ppm: proc.solvent_ref.as_ref().map(|s| s.target_ppm),
        noise_sigma: sigma,
        snr,
        fid_sha256: exp.digests.fid_sha256.clone(),
        temperature_k: exp.acqus.te_kelvin,
        peaks,
    })
}

fn pick_peaks_1d(
    real: &[f64],
    offset_ppm: f64,
    sw_ppm: f64,
    sigma: f64,
    allow_negative: bool,
    max_peaks: usize,
) -> Vec<NmrPeak> {
    let n = real.len();
    if n < 5 {
        return Vec::new();
    }
    let max_abs = real.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if max_abs <= 1e-12 {
        return Vec::new();
    }
    let threshold = (sigma * 6.0).max(max_abs * 0.025);
    let min_sep_pts = (n / 1500).max(3);

    let mut raw: Vec<(usize, f64)> = Vec::new();
    for i in 2..(n - 2) {
        let v = real[i];
        let is_pos_max = v >= threshold
            && v >= real[i - 1]
            && v >= real[i + 1]
            && v > real[i - 2]
            && v > real[i + 2];
        let is_neg_min = allow_negative
            && (-v) >= threshold
            && v <= real[i - 1]
            && v <= real[i + 1]
            && v < real[i - 2]
            && v < real[i + 2];
        if is_pos_max || is_neg_min {
            raw.push((i, v));
        }
    }

    // Greedy non-maximum suppression by magnitude so multiplet shoulders don't duplicate
    raw.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    let mut kept: Vec<(usize, f64)> = Vec::new();
    for (idx, val) in raw {
        if kept.iter().all(|&(k, _)| k.abs_diff(idx) >= min_sep_pts) {
            kept.push((idx, val));
            if kept.len() >= max_peaks {
                break;
            }
        }
    }

    let norm = kept
        .iter()
        .map(|(_, v)| v.abs())
        .fold(0.0_f64, f64::max)
        .max(1e-12);

    let mut peaks: Vec<NmrPeak> = kept
        .into_iter()
        .map(|(idx, val)| {
            // 3-point parabolic vertex refinement
            let denom = real[idx - 1] - 2.0 * real[idx] + real[idx + 1];
            let frac_shift = if denom.abs() > 1e-12 {
                (0.5 * (real[idx - 1] - real[idx + 1]) / denom).clamp(-0.5, 0.5)
            } else {
                0.0
            };
            let ppm = offset_ppm - ((idx as f64 + frac_shift) / (n as f64)) * sw_ppm;
            NmrPeak {
                ppm: (ppm * 1000.0).round() / 1000.0,
                rel_intensity: ((val / norm) * 1000.0).round() / 1000.0,
                polarity: if val >= 0.0 {
                    "positive".to_owned()
                } else {
                    "negative".to_owned()
                },
                multiplicity: None,
                integral: None,
                j_hz: None,
            }
        })
        .collect();

    // Standard NMR convention: descending chemical shift (high ppm -> low ppm).
    peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
    peaks
}

// ============================================================================
// Heuristic Structure-Consistency Check (NOT DFT shift prediction)
// ============================================================================

/// Peak-to-solvent match found using the Fulmer (2010) table.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SolventPeakMatch {
    pub ppm: f64,
    pub matched_species: String,
    pub literature_ppm: f64,
    pub delta_ppm: f64,
}

/// Tentative shift-window match between an observed peak and a structural motif in the SMILES.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TentativeRegionMatch {
    pub ppm: f64,
    pub region_label: String,
    pub window_ppm: [f64; 2],
    pub motif_present_in_structure: bool,
}

/// Structured output of `check_nmr_structure_consistency`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ConsistencyReport {
    pub analysis_type: String,
    pub disclaimer: String,
    pub canonical_smiles: String,
    pub formula: String,
    pub nucleus: String,
    pub solvent: Option<String>,
    pub structure_counts: StructureFeatureCounts,
    pub observed_peak_count: usize,
    pub non_solvent_peak_count: usize,
    pub solvent_matches: Vec<SolventPeakMatch>,
    pub tentative_matches: Vec<TentativeRegionMatch>,
    pub findings: Vec<String>,
}

/// Coarse topological counts extracted from RDKit `Molecule2D` for consistency checks.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct StructureFeatureCounts {
    pub total_carbons: usize,
    pub aromatic_carbons: usize,
    pub aliphatic_carbons: usize,
    #[serde(default)]
    pub sp3_carbons: usize,
    #[serde(default)]
    pub olefinic_carbons: usize,
    #[serde(default)]
    pub heteroatom_adjacent_sp3_carbons: usize,
    pub carbonyl_carbons: usize,
    pub total_hydrogens: usize,
    pub aromatic_hydrogens: usize,
    pub exchangeable_hydrogens: usize,
    pub heteroatoms: usize,
}

/// Performs transparent, heuristic literature shift-window consistency checks between a SMILES
/// structure and observed 1H or 13C NMR peaks, cross-checking Fulmer (2010) solvent peaks.
pub fn check_nmr_structure_consistency(
    mol: &Molecule2D,
    peaks: &[NmrPeak],
    nucleus: &str,
    solvent: Option<&str>,
) -> Result<ConsistencyReport, AiError> {
    check_nmr_structure_consistency_with_temp(mol, peaks, nucleus, solvent, None)
}

/// Same as [`check_nmr_structure_consistency`], with an optional acquisition temperature (K)
/// for temperature-corrected `D2O` HOD chemical shift matching.
pub fn check_nmr_structure_consistency_with_temp(
    mol: &Molecule2D,
    peaks: &[NmrPeak],
    nucleus: &str,
    solvent: Option<&str>,
    temperature_k: Option<f64>,
) -> Result<ConsistencyReport, AiError> {
    let props = mol
        .properties()
        .map_err(|e| AiError::Chemistry(e.to_string()))?;
    let counts = extract_structure_counts(mol);
    let is_c13 = is_carbon_nucleus(nucleus);

    // Cross-check Fulmer (2010) solvent & H2O residual peaks.
    let mut solvent_matches = Vec::new();
    let mut solvent_peak_indices = BTreeSet::new();
    if let Some(sv_name) = solvent
        && let Some(sv) = parse_solvent(sv_name)
    {
        let entry = solvent_entry(sv);
        let cname = solvent_display_name(entry.solvent);
        let tol = if is_c13 { 0.8 } else { 0.025 };
        for (i, pk) in peaks.iter().enumerate() {
            let mut matched = false;
            if is_c13 {
                if let Some(c13) = entry.c13_ppm
                    && (pk.ppm - c13).abs() <= tol
                {
                    solvent_matches.push(SolventPeakMatch {
                        ppm: pk.ppm,
                        matched_species: format!("{cname} residual 13C"),
                        literature_ppm: c13,
                        delta_ppm: pk.ppm - c13,
                    });
                    matched = true;
                }
            } else if sv == Solvent::D2O {
                let hod_ppm = d2o_hod_ppm(temperature_k.unwrap_or(298.15));
                if (pk.ppm - hod_ppm).abs() <= 0.05 {
                    solvent_matches.push(SolventPeakMatch {
                        ppm: pk.ppm,
                        matched_species: "HOD in D2O".to_owned(),
                        literature_ppm: (hod_ppm * 1000.0).round() / 1000.0,
                        delta_ppm: pk.ppm - hod_ppm,
                    });
                    matched = true;
                }
            } else if (pk.ppm - entry.h1_ppm).abs() <= tol {
                solvent_matches.push(SolventPeakMatch {
                    ppm: pk.ppm,
                    matched_species: format!("{cname} residual 1H"),
                    literature_ppm: entry.h1_ppm,
                    delta_ppm: pk.ppm - entry.h1_ppm,
                });
                matched = true;
            } else if (pk.ppm - entry.h1_water_ppm).abs() <= 0.08 {
                solvent_matches.push(SolventPeakMatch {
                    ppm: pk.ppm,
                    matched_species: format!("H2O/HOD in {cname}"),
                    literature_ppm: entry.h1_water_ppm,
                    delta_ppm: pk.ppm - entry.h1_water_ppm,
                });
                matched = true;
            }
            if matched {
                solvent_peak_indices.insert(i);
            }
        }
    }

    let mut tentative_matches = Vec::new();
    let mut findings = Vec::new();
    let mut non_solvent_count = 0usize;

    for (i, pk) in peaks.iter().enumerate() {
        if solvent_peak_indices.contains(&i) {
            continue;
        }
        non_solvent_count += 1;
        let (region, window, present) = if is_c13 {
            classify_c13_window(pk.ppm, &counts)
        } else {
            classify_h1_window(pk.ppm, &counts)
        };
        if !present {
            findings.push(format!(
                "Peak at {:.2} ppm falls in {} window ({:.1}–{:.1} ppm), which is not obviously present in {}.",
                pk.ppm, region, window[0], window[1], props.hill_formula
            ));
        }
        tentative_matches.push(TentativeRegionMatch {
            ppm: pk.ppm,
            region_label: region.to_owned(),
            window_ppm: window,
            motif_present_in_structure: present,
        });
    }

    if non_solvent_count == 0 {
        findings.push(format!(
            "Warning: no non-solvent {} peaks were observed for {}; structure consistency cannot be verified.",
            if is_c13 { "13C" } else { "1H" },
            props.hill_formula
        ));
    } else {
        if is_c13 && non_solvent_count > counts.total_carbons {
            findings.push(format!(
                "Observed {non_solvent_count} non-solvent 13C peaks, exceeding total carbon count ({}) in {} (possible impurity, rotamers, or C–F/C–P splitting).",
                counts.total_carbons, props.hill_formula
            ));
        }
        if !is_c13 && counts.aromatic_hydrogens > 0 {
            let has_arom = tentative_matches
                .iter()
                .any(|m| m.ppm >= 6.4 && m.ppm <= 9.2);
            if !has_arom {
                findings.push(format!(
                    "Structure has {} aromatic H atom(s), but no non-solvent 1H peaks were detected in 6.4–9.2 ppm.",
                    counts.aromatic_hydrogens
                ));
            }
        }
        if findings.is_empty() {
            findings.push(format!(
                "Observed {non_solvent_count} non-solvent peak(s) are broadly consistent with literature shift windows for {} (heuristic check only).",
                props.hill_formula
            ));
        }
    }

    Ok(ConsistencyReport {
        analysis_type: "heuristic_shift_window_check".to_owned(),
        disclaimer:
            "Heuristic literature chemical-shift window analysis only — NOT a quantum-chemical (DFT) shift prediction."
                .to_owned(),
        canonical_smiles: props.canonical_smiles,
        formula: props.hill_formula,
        nucleus: if is_c13 { "13C" } else { "1H" }.to_owned(),
        solvent: solvent.map(ToOwned::to_owned),
        structure_counts: counts,
        observed_peak_count: peaks.len(),
        non_solvent_peak_count: non_solvent_count,
        solvent_matches,
        tentative_matches,
        findings,
    })
}

fn extract_structure_counts(mol: &Molecule2D) -> StructureFeatureCounts {
    let mut total_carbons = 0usize;
    let mut aromatic_carbons = 0usize;
    let mut sp3_carbons = 0usize;
    let mut olefinic_carbons = 0usize;
    let mut heteroatom_adjacent_sp3_carbons = 0usize;
    let mut carbonyl_carbons = 0usize;
    let mut total_hydrogens = 0usize;
    let mut aromatic_hydrogens = 0usize;
    let mut exchangeable_hydrogens = 0usize;
    let mut heteroatoms = 0usize;

    let atom_by_idx: BTreeMap<u32, &chem_rdkit_bridge::Atom2D> =
        mol.atoms.iter().map(|a| (a.idx, a)).collect();

    let mut adj: BTreeMap<u32, Vec<(BondKind, bool, u32)>> = BTreeMap::new();
    for b in &mol.bonds {
        adj.entry(b.begin).or_default().push((b.kind, b.aromatic, b.end));
        adj.entry(b.end).or_default().push((b.kind, b.aromatic, b.begin));
    }

    for a in &mol.atoms {
        let hs = a.num_hs as usize;
        if a.atomic_num == 1 {
            total_hydrogens += 1;
            if let Some(neighbors) = adj.get(&a.idx) {
                for &(_, _, nb_idx) in neighbors {
                    if let Some(nb) = atom_by_idx.get(&nb_idx) {
                        if nb.atomic_num == 6 && nb.aromatic {
                            aromatic_hydrogens += 1;
                        } else if matches!(nb.atomic_num, 7 | 8 | 16) {
                            exchangeable_hydrogens += 1;
                        }
                    }
                }
            }
            continue;
        }
        total_hydrogens += hs;
        if a.atomic_num == 6 {
            total_carbons += 1;
            let neighbors = adj.get(&a.idx).map(Vec::as_slice).unwrap_or(&[]);
            let mut has_carbonyl = false;
            let mut has_olefinic = false;
            let mut has_multiple_bond = a.aromatic;
            let mut bonded_to_heteroatom = false;

            for &(bkind, barom, nb_idx) in neighbors {
                let nb_z = atom_by_idx.get(&nb_idx).map_or(0, |nb| nb.atomic_num);
                if barom || matches!(bkind, BondKind::Double | BondKind::Triple | BondKind::Quadruple | BondKind::Aromatic) {
                    has_multiple_bond = true;
                }
                if bkind == BondKind::Double && nb_z == 8 {
                    has_carbonyl = true;
                }
                if bkind == BondKind::Double && !barom && !a.aromatic && nb_z == 6 {
                    let nb_arom = atom_by_idx.get(&nb_idx).is_some_and(|nb| nb.aromatic);
                    if !nb_arom {
                        has_olefinic = true;
                    }
                }
                if nb_z != 6 && nb_z != 1 && nb_z != 0 {
                    bonded_to_heteroatom = true;
                }
            }

            if has_carbonyl {
                carbonyl_carbons += 1;
            }
            if has_olefinic {
                olefinic_carbons += 1;
            }
            if a.aromatic {
                aromatic_carbons += 1;
                aromatic_hydrogens += hs;
            } else if !has_multiple_bond {
                sp3_carbons += 1;
                if bonded_to_heteroatom {
                    heteroatom_adjacent_sp3_carbons += 1;
                }
            }
        } else {
            heteroatoms += 1;
            if matches!(a.atomic_num, 7 | 8 | 16) {
                exchangeable_hydrogens += hs;
            }
        }
    }

    StructureFeatureCounts {
        total_carbons,
        aromatic_carbons,
        aliphatic_carbons: sp3_carbons,
        sp3_carbons,
        olefinic_carbons,
        heteroatom_adjacent_sp3_carbons,
        carbonyl_carbons,
        total_hydrogens,
        aromatic_hydrogens,
        exchangeable_hydrogens,
        heteroatoms,
    }
}

fn classify_h1_window(ppm: f64, c: &StructureFeatureCounts) -> (&'static str, [f64; 2], bool) {
    if ppm >= 9.2 {
        (
            "carboxylic acid / aldehyde / exchangeable NH/OH",
            [9.2, 14.0],
            c.carbonyl_carbons > 0 || c.exchangeable_hydrogens > 0,
        )
    } else if ppm >= 6.4 {
        (
            "aromatic / heteroaromatic CH (or amide NH)",
            [6.4, 9.2],
            c.aromatic_carbons > 0 || c.exchangeable_hydrogens > 0,
        )
    } else if ppm >= 4.5 {
        (
            "alkenyl / anomeric / O-CH / exchangeable",
            [4.5, 6.4],
            c.olefinic_carbons > 0
                || c.heteroatom_adjacent_sp3_carbons > 0
                || c.exchangeable_hydrogens > 0,
        )
    } else if ppm >= 2.8 {
        (
            "heteroatom-adjacent aliphatic (O-CH / N-CH)",
            [2.8, 4.5],
            c.heteroatom_adjacent_sp3_carbons > 0,
        )
    } else {
        (
            "aliphatic / allylic / benzylic CH",
            [-0.5, 2.8],
            c.sp3_carbons > 0,
        )
    }
}

fn classify_c13_window(ppm: f64, c: &StructureFeatureCounts) -> (&'static str, [f64; 2], bool) {
    if ppm >= 160.0 {
        (
            "carbonyl / carboxyl / amide C=O",
            [160.0, 225.0],
            c.carbonyl_carbons > 0,
        )
    } else if ppm >= 100.0 {
        (
            "aromatic / olefinic sp2 C",
            [100.0, 160.0],
            c.aromatic_carbons > 0 || c.olefinic_carbons > 0,
        )
    } else if ppm >= 45.0 {
        (
            "heteroatom-bound sp3 C (C-O / C-N)",
            [45.0, 100.0],
            c.heteroatom_adjacent_sp3_carbons > 0,
        )
    } else {
        (
            "aliphatic sp3 C",
            [-5.0, 45.0],
            c.sp3_carbons > 0,
        )
    }
}

// ============================================================================
// Publication Experimental Section Drafter (ACS / RSC / Nature)
// ============================================================================

/// Journal house style for Experimental Section formatting.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExperimentalJournalStyle {
    #[default]
    Acs,
    Rsc,
    Nature,
}

/// Request payload for `draft_experimental_section`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ExperimentalDraftRequest {
    pub smiles: String,
    pub compound_name: String,
    #[serde(default)]
    pub journal: ExperimentalJournalStyle,
    #[serde(default = "default_h1_nucleus")]
    pub nucleus: String,
    #[serde(default = "default_mhz")]
    pub spectrometer_mhz: f64,
    #[serde(default = "default_solvent_cdcl3")]
    pub solvent: String,
    #[serde(default)]
    pub peaks: Vec<NmrPeak>,
    #[serde(default)]
    pub yield_text: Option<String>,
    #[serde(default)]
    pub appearance: Option<String>,
}

fn default_h1_nucleus() -> String {
    "1H".to_owned()
}
const fn default_mhz() -> f64 {
    400.0
}
fn default_solvent_cdcl3() -> String {
    "CDCl3".to_owned()
}

/// Generated copy-ready Experimental Section paragraph + calculated HRMS breakdown.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ExperimentalDraft {
    pub journal: ExperimentalJournalStyle,
    pub compound_name: String,
    pub formula: String,
    pub inchikey: Option<String>,
    pub hrms_m_plus_h: Option<f64>,
    pub hrms_m_plus_na: Option<f64>,
    pub hrms_m_minus_h: Option<f64>,
    pub plain_text: String,
    pub markdown: String,
}

/// Drafts an ACS / RSC / Nature style Experimental Section NMR + calculated HRMS paragraph.
pub fn draft_experimental_section(
    req: &ExperimentalDraftRequest,
    mol: &Molecule2D,
) -> Result<ExperimentalDraft, AiError> {
    let props = mol
        .properties()
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let mut sorted_peaks = req.peaks.clone();
    sorted_peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));

    let is_c13 = is_carbon_nucleus(&req.nucleus);
    let decimals = if is_c13 { 1 } else { 2 };

    let peak_items: Vec<String> = sorted_peaks
        .iter()
        .map(|p| {
            let mut s = format!("{:.*}", decimals, p.ppm);
            let mut details = Vec::new();
            if let Some(ref m) = p.multiplicity {
                details.push(m.clone());
            }
            if let Some(ref js) = p.j_hz
                && !js.is_empty()
            {
                let j_str: Vec<String> = js.iter().map(|j| format!("{j:.1}")).collect();
                details.push(format!("J = {} Hz", j_str.join(", ")));
            }
            if !is_c13
                && let Some(integ) = p.integral
                && integ.is_finite()
                && integ > 0.0
            {
                details.push(format_proton_integral(integ));
            }
            if !details.is_empty() {
                s.push_str(&format!(" ({})", details.join(", ")));
            }
            s
        })
        .collect();

    let peaks_joined = if peak_items.is_empty() {
        "[insert peak list]".to_owned()
    } else {
        peak_items.join(", ")
    };

    let (m_plus_h, m_plus_na, m_minus_h) = match &props.adducts {
        Some(a) => (Some(a.m_plus_h), Some(a.m_plus_na), Some(a.m_minus_h)),
        None => (None, None, None),
    };

    let mh_formula = protonated_hill_formula(mol);
    let hrms_text = if let Some(mh) = m_plus_h {
        match req.journal {
            ExperimentalJournalStyle::Acs => format!(
                "HRMS (ESI-TOF) m/z: [M + H]+ Calcd for {mh_formula} {mh:.4}; Found [insert observed]."
            ),
            ExperimentalJournalStyle::Rsc => format!(
                "HRMS (ESI+) calcd for [M + H]+ ({mh_formula}): {mh:.4}; found [insert observed]."
            ),
            ExperimentalJournalStyle::Nature => format!(
                "HRMS (ESI): m/z calculated for [M + H]+ ({mh_formula}) {mh:.4}, found [insert observed]."
            ),
        }
    } else {
        format!(
            "HRMS (ESI) m/z: Calcd monoisotopic mass for {} {:.4}.",
            props.hill_formula, props.monoisotopic_mass
        )
    };

    let nuc_label = if is_c13 { "13C NMR" } else { "1H NMR" };
    let nmr_clause = match req.journal {
        ExperimentalJournalStyle::Acs => format!(
            "{nuc_label} ({:.0} MHz, {}): δ {peaks_joined}.",
            req.spectrometer_mhz, req.solvent
        ),
        ExperimentalJournalStyle::Rsc => format!(
            "δ{} ({:.0} MHz, {}): {peaks_joined}.",
            if is_c13 { "C" } else { "H" },
            req.spectrometer_mhz,
            req.solvent
        ),
        ExperimentalJournalStyle::Nature => format!(
            "{nuc_label} ({:.0} MHz, {}) δ {peaks_joined}.",
            req.spectrometer_mhz, req.solvent
        ),
    };

    let mut intro = format!("{}.", req.compound_name.trim());
    if let Some(ref app) = req.appearance {
        intro.push_str(&format!(" {app}"));
    }
    if let Some(ref y) = req.yield_text {
        intro.push_str(&format!(" ({y})"));
    }
    if req.appearance.is_some() || req.yield_text.is_some() {
        intro.push('.');
    }

    let plain_text = format!("{intro} {nmr_clause} {hrms_text}");
    let markdown = format!(
        "**{}**{}\n\n{} {}",
        req.compound_name.trim(),
        match (&req.appearance, &req.yield_text) {
            (Some(a), Some(y)) => format!(" ({a}, {y})"),
            (Some(a), None) => format!(" ({a})"),
            (None, Some(y)) => format!(" ({y})"),
            (None, None) => String::new(),
        },
        nmr_clause.replace("J =", "*J* ="),
        hrms_text.replace("m/z", "*m*/*z*")
    );

    Ok(ExperimentalDraft {
        journal: req.journal,
        compound_name: req.compound_name.clone(),
        formula: props.hill_formula,
        inchikey: props.inchikey,
        hrms_m_plus_h: m_plus_h,
        hrms_m_plus_na: m_plus_na,
        hrms_m_minus_h: m_minus_h,
        plain_text,
        markdown,
    })
}

/// Computes the true protonated `[M + H]+` Hill formula via `chem_rdkit_bridge::Composition`
/// (e.g. Aspirin `C9H8O4` -> `C9H9O4+`, never `C9H8O4H+`).
fn protonated_hill_formula(mol: &Molecule2D) -> String {
    let mut comp = mol.composition();
    comp.add(1, 0, 1);
    comp.set_net_charge(comp.net_charge() + 1);
    comp.hill_formula()
}

fn format_proton_integral(integ: f64) -> String {
    let rounded = integ.round();
    if rounded >= 1.0 && (integ - rounded).abs() < 0.05 {
        format!("{}H", rounded as i64)
    } else if integ >= 0.1 {
        format!("{integ:.1}H")
    } else {
        format!("{integ:.2}H")
    }
}

/// Returns the Fulmer (2010) solvent reference table serialized as JSON for MCP resources.
#[must_use]
pub fn fulmer_solvents_json() -> serde_json::Value {
    let entries: Vec<serde_json::Value> = FULMER_SOLVENT_TABLE
        .iter()
        .map(|s| {
            serde_json::json!({
                "name": solvent_display_name(s.solvent),
                "h1_ppm": s.h1_ppm,
                "h1_mult": s.h1_mult,
                "h1_j_hz": s.h1_j_hz,
                "h1_water_ppm": s.h1_water_ppm,
                "c13_ppm": s.c13_ppm,
                "c13_mult": s.c13_mult,
                "c13_j_hz": s.c13_j_hz,
            })
        })
        .collect();
    serde_json::json!({
        "source": "Fulmer et al., Organometallics 2010, 29, 2176–2179",
        "solvents": entries
    })
}

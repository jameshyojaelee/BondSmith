//! Pure-Rust Bruker 1D NMR processing, peak picking, heuristic structure-consistency checking,
//! and publication Experimental Section drafting (ACS / RSC / Nature).
//!
//! Scientific rigor guardrail: chemical-shift matching uses transparent literature shift windows
//! and Fulmer (2010) residual solvent tables — it is ALWAYS labeled as heuristic shift-window
//! analysis, NEVER as quantum-chemical (DFT) shift prediction.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

use chem_rdkit_bridge::{BondKind, Molecule2D};
use nmr_dsp::{
    AutoPhaseMethod, BaselineMethod, DspRecipe1D, FULMER_SOLVENT_TABLE, Pipeline1D,
    Solvent, d2o_hod_ppm, is_phase_edited_pulprog, parse_solvent, solvent_entry,
    stride4_mad_sigma,
};

/// Unified default maximum picked 1D NMR peaks shared across `process_bruker_1d_nmr`,
/// `check_nmr_structure_consistency`, and `draft_experimental_section`.
pub const DEFAULT_NMR_MAX_PEAKS: usize = 50;

/// Returns the process-wide persistent `Pipeline1D` DSP cache shared by direct `nmr_assist` callers.
#[must_use]
pub fn shared_nmr_pipeline() -> Arc<Mutex<Pipeline1D>> {
    static PIPELINE: OnceLock<Arc<Mutex<Pipeline1D>>> = OnceLock::new();
    Arc::clone(PIPELINE.get_or_init(|| Arc::new(Mutex::new(Pipeline1D::new()))))
}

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
use spectra_io::{Bruker1D, sha256_hex};

use crate::error::AiError;

/// One picked 1D NMR peak or clustered first-order multiplet.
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ppm_range: Option<[f64; 2]>,
}

/// Snapshot of the live processed 1D NMR spectrum currently displayed on screen
/// (reflecting exact user phasing, referencing, shift delta, and baseline settings).
///
/// To halve `/api/nmr` payload size over the Live Bridge, `ppm_axis` may be omitted/empty when
/// `offset_ppm` and `sw_ppm` are provided; [`Self::resolved_ppm_axis`] reconstructs the linear
/// axis `offset_ppm - k * (sw_ppm / n)` matching `Processed1D::ppm_at`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LiveNmrSnapshot {
    #[serde(default)]
    pub ppm_axis: Vec<f64>,
    pub intensity: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub offset_ppm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sw_ppm: Option<f64>,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub solvent: String,
    #[serde(default)]
    pub ph0_deg: f64,
    #[serde(default)]
    pub ph1_deg: f64,
    #[serde(default)]
    pub manual_shift_delta_ppm: f64,
    #[serde(default)]
    pub baseline_applied: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub experiment_title: Option<String>,
    #[serde(default)]
    pub is_dept_or_phase_edited: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_k: Option<f64>,
}

impl LiveNmrSnapshot {
    /// Returns the explicit `ppm_axis` if non-empty, or computes a linear chemical-shift axis
    /// `offset_ppm - k * (sw_ppm / n)` from `offset_ppm` and `sw_ppm` (matching `Processed1D::ppm_at`).
    #[must_use]
    pub fn resolved_ppm_axis(&self) -> Vec<f64> {
        if !self.ppm_axis.is_empty() {
            return self.ppm_axis.clone();
        }
        let n = self.intensity.len();
        if n == 0 {
            return Vec::new();
        }
        let (Some(offset), Some(sw)) = (self.offset_ppm, self.sw_ppm) else {
            return Vec::new();
        };
        if !offset.is_finite() || !sw.is_finite() {
            return Vec::new();
        }
        if n == 1 {
            return vec![offset];
        }
        let step = sw / (n as f64);
        (0..n).map(|k| offset - (k as f64) * step).collect()
    }
}

/// Structured result of `process_bruker_1d_nmr` (from disk or live desktop spectrum).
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fid_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub acqus_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tree_manifest_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_k: Option<f64>,
    pub peaks: Vec<NmrPeak>,
    /// First-order clustered multiplets (`s`, `d`, `t`, `q`, `p`, `dd`, `m` with `J` to `0.1 Hz`
    /// and `ppm_range` for `m`), excluding DSS/TMS (`0.00 ppm`) and solvent residual peaks.
    #[serde(default)]
    pub multiplets: Vec<NmrPeak>,
    /// DSS/TMS reference and solvent/HOD residual peaks excluded from analyte multiplets.
    #[serde(default)]
    pub excluded_peaks: Vec<SolventPeakMatch>,
    /// Quantitative multiplet region-overlap, valley-saddle, and local baseline-roll QC diagnostics.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub multiplet_qc: Option<nmr_dsp::MultipletQcReport>,
    /// Origin of processed data (`"bruker_disk"` or `"live_window"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// Returns true when a nucleus string denotes carbon-13 (`"13C"`, `"C13"`, `"C"`).
#[must_use]
pub(crate) fn is_carbon_nucleus(nucleus: &str) -> bool {
    let norm = nucleus.trim().trim_matches(['<', '>']).to_ascii_uppercase();
    norm == "C" || norm.contains("13C") || norm.contains("C13")
}

/// Reads and processes a Bruker 1D experiment folder (`fid` + `acqus`) via `spectra-io` +
/// `nmr-dsp` using the shared persistent [`Pipeline1D`] cache, returning metadata,
/// phase/baseline/solvent diagnostics, SNR, unrounded parabolic peaks, and clustered
/// first-order multiplets.
pub fn process_bruker_1d(dir: &Path, max_peaks: usize) -> Result<ProcessedNmrSummary, AiError> {
    let shared = shared_nmr_pipeline();
    let mut pipeline = shared
        .lock()
        .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
    process_bruker_1d_with_pipeline(dir, max_peaks, &mut pipeline)
}

/// Reads and processes a Bruker 1D experiment folder (`fid` + `acqus`) using a caller-owned
/// persistent [`Pipeline1D`] cache so repeated calls reuse memoized FFT/DSP stages.
pub fn process_bruker_1d_with_pipeline(
    dir: &Path,
    max_peaks: usize,
    pipeline: &mut Pipeline1D,
) -> Result<ProcessedNmrSummary, AiError> {
    let exp = Bruker1D::read(dir)
        .map_err(|e| AiError::Nmr(format!("failed to read Bruker 1D at {}: {e}", dir.display())))?;
    let is_dept = is_phase_edited_pulprog(&exp.acqus.pulprog);
    let is_c13 = is_carbon_nucleus(&exp.acqus.nuc1);
    let mut recipe = DspRecipe1D::for_experiment(&exp);
    if is_dept || is_c13 {
        recipe.baseline = BaselineMethod::None;
    }
    let proc = pipeline
        .process_bruker(&exp, &recipe)
        .map_err(|e| AiError::Nmr(format!("nmr-dsp processing failed: {e}")))?;

    let sigma = stride4_mad_sigma(&proc.real).max(1e-12);
    let max_abs = proc
        .real
        .iter()
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max);
    let snr = (max_abs / sigma).min(nmr_dsp::MAX_FINITE_SNR);

    let n = proc.real.len();
    let ppm_axis: Vec<f64> = (0..n)
        .map(|i| proc.offset_ppm - (i as f64 / n.max(1) as f64) * proc.sw_ppm)
        .collect();

    let (peaks, multiplets, excluded_peaks) = analyze_1d_peaks_and_multiplets(
        &ppm_axis,
        &proc.real,
        sigma,
        proc.sf_mhz,
        &exp.acqus.nuc1,
        Some(&exp.acqus.solvent),
        exp.acqus.te_kelvin,
        is_dept,
        max_peaks.clamp(5, 200),
    );
    let dsp_mult_cfg =
        nmr_dsp::MultipletConfig::for_experiment(&exp.acqus.nuc1, &exp.acqus.pulprog);
    let dsp_mults = nmr_dsp::analyze_multiplets(
        &proc.real,
        proc.offset_ppm,
        proc.sw_hz,
        proc.sf_mhz,
        &exp.acqus.solvent,
        &dsp_mult_cfg,
    );
    let multiplet_qc = Some(nmr_dsp::audit_multiplet_qc(
        &proc.real,
        proc.offset_ppm,
        proc.sw_hz,
        proc.sf_mhz,
        &dsp_mults,
        is_dept,
    ));

    let auto_phase_method = match proc.auto_phase.map(|a| a.method) {
        Some(AutoPhaseMethod::WingSymmetry) => "wing_symmetry",
        Some(AutoPhaseMethod::HighPassAcme) => "high_pass_acme",
        None => "manual",
    };

    let manifest_payload = format!(
        "acqus:{}\nfid:{}\n",
        exp.digests.acqus_sha256, exp.digests.fid_sha256
    );
    let tree_manifest_sha256 = sha256_hex(manifest_payload.as_bytes());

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
        fid_sha256: Some(exp.digests.fid_sha256.clone()),
        acqus_sha256: Some(exp.digests.acqus_sha256.clone()),
        tree_manifest_sha256: Some(tree_manifest_sha256),
        temperature_k: exp.acqus.te_kelvin,
        peaks,
        multiplets,
        excluded_peaks,
        multiplet_qc,
        source: Some("bruker_disk".to_owned()),
    })
}

/// Processes a [`LiveNmrSnapshot`] (exact user-phased, user-referenced on-screen spectrum)
/// with unrounded parabolic Hz interpolation, DSS/TMS + solvent residual exclusion, and
/// first-order multiplet clustering.
pub fn process_live_nmr_snapshot(
    snap: &LiveNmrSnapshot,
    max_peaks: usize,
) -> Result<ProcessedNmrSummary, AiError> {
    let n = snap.intensity.len();
    let ppm_axis = snap.resolved_ppm_axis();
    if n < 5 || ppm_axis.len() != n {
        return Err(AiError::Nmr(format!(
            "live NMR snapshot has invalid axis/intensity lengths ({} vs {})",
            ppm_axis.len(),
            n
        )));
    }
    if !snap.spectrometer_mhz.is_finite() || snap.spectrometer_mhz <= 0.0 {
        return Err(AiError::Nmr(
            "live NMR snapshot missing positive finite `spectrometer_mhz`".to_owned(),
        ));
    }

    let sigma = stride4_mad_sigma(&snap.intensity).max(1e-12);
    let max_abs = snap
        .intensity
        .iter()
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max);
    let snr = (max_abs / sigma).min(nmr_dsp::MAX_FINITE_SNR);

    let ppm_min = ppm_axis
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let ppm_max = ppm_axis
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let sw_ppm = (ppm_max - ppm_min).abs();

    let (peaks, multiplets, excluded_peaks) = analyze_1d_peaks_and_multiplets(
        &ppm_axis,
        &snap.intensity,
        sigma,
        snap.spectrometer_mhz,
        &snap.nucleus,
        Some(&snap.solvent),
        snap.temperature_k,
        snap.is_dept_or_phase_edited,
        max_peaks.clamp(5, 200),
    );
    let sw_hz = sw_ppm * snap.spectrometer_mhz;
    let offset_ppm_first = ppm_axis.first().copied().unwrap_or(ppm_max);
    let multiplet_qc = if sw_hz.is_finite() && sw_hz > 0.0 {
        let mut dsp_mult_cfg = nmr_dsp::MultipletConfig::for_experiment(
            &snap.nucleus,
            if snap.is_dept_or_phase_edited { "dept135" } else { "zg30" },
        );
        if snap.is_dept_or_phase_edited {
            dsp_mult_cfg.pulprog = Some("dept135".to_owned());
        }
        let dsp_mults = nmr_dsp::analyze_multiplets(
            &snap.intensity,
            offset_ppm_first,
            sw_hz,
            snap.spectrometer_mhz,
            &snap.solvent,
            &dsp_mult_cfg,
        );
        Some(nmr_dsp::audit_multiplet_qc(
            &snap.intensity,
            offset_ppm_first,
            sw_hz,
            snap.spectrometer_mhz,
            &dsp_mults,
            snap.is_dept_or_phase_edited,
        ))
    } else {
        None
    };

    Ok(ProcessedNmrSummary {
        folder: snap
            .experiment_title
            .clone()
            .unwrap_or_else(|| "live_window_spectrum".to_owned()),
        nucleus: snap.nucleus.clone(),
        spectrometer_mhz: snap.spectrometer_mhz,
        pulse_program: "live_window".to_owned(),
        is_dept_or_phase_edited: snap.is_dept_or_phase_edited,
        solvent: snap.solvent.clone(),
        num_points: n,
        sw_ppm,
        offset_ppm: ppm_max,
        ph0_deg: snap.ph0_deg,
        ph1_deg: snap.ph1_deg,
        auto_phase_method: "live_window".to_owned(),
        arpls_lambda: if snap.baseline_applied { 1.0 } else { 0.0 },
        solvent_lock_matched: snap.manual_shift_delta_ppm.abs() > 0.0,
        solvent_ref_ppm: None,
        noise_sigma: sigma,
        snr,
        fid_sha256: None,
        acqus_sha256: None,
        tree_manifest_sha256: None,
        temperature_k: snap.temperature_k,
        peaks,
        multiplets,
        excluded_peaks,
        multiplet_qc,
        source: Some("live_window".to_owned()),
    })
}

#[derive(Clone, Debug)]
struct RawPickedPeak {
    /// Unrounded parabolic chemical shift in ppm.
    ppm: f64,
    /// Unrounded parabolic frequency in Hz (`ppm * sf_mhz`).
    hz: f64,
    /// Raw signed intensity.
    intensity: f64,
}

fn round6(v: f64) -> f64 {
    (v * 1_000_000.0).round() / 1_000_000.0
}

fn round3(v: f64) -> f64 {
    (v * 1_000.0).round() / 1_000.0
}

fn round1(v: f64) -> f64 {
    (v * 10.0).round() / 10.0
}

/// Checks if a peak position matches DSS/TMS (`0.00 ppm`) or a Fulmer (2010) solvent / HOD peak.
fn match_reference_or_solvent_peak(
    ppm: f64,
    is_c13: bool,
    solvent: Option<&str>,
    temperature_k: Option<f64>,
) -> Option<SolventPeakMatch> {
    if !is_c13 && ppm.abs() <= 0.04 {
        return Some(SolventPeakMatch {
            ppm: round6(ppm),
            matched_species: "DSS/TMS reference (0.00 ppm)".to_owned(),
            literature_ppm: 0.0,
            delta_ppm: round6(ppm),
        });
    }
    let sv_name = solvent?;
    let sv = parse_solvent(sv_name)?;
    let entry = solvent_entry(sv);
    let cname = solvent_display_name(entry.solvent);
    if is_c13 {
        if let Some(c13) = entry.c13_ppm
            && (ppm - c13).abs() <= 0.8
        {
            return Some(SolventPeakMatch {
                ppm: round6(ppm),
                matched_species: format!("{cname} residual 13C"),
                literature_ppm: c13,
                delta_ppm: round6(ppm - c13),
            });
        }
        return None;
    }

    if sv == Solvent::D2O {
        let hod_ppm = d2o_hod_ppm(temperature_k.unwrap_or(298.15));
        if (ppm - hod_ppm).abs() <= 0.08 {
            return Some(SolventPeakMatch {
                ppm: round6(ppm),
                matched_species: "HOD in D2O".to_owned(),
                literature_ppm: round3(hod_ppm),
                delta_ppm: round6(ppm - hod_ppm),
            });
        }
        return None;
    }

    if (ppm - entry.h1_ppm).abs() <= 0.025 {
        return Some(SolventPeakMatch {
            ppm: round6(ppm),
            matched_species: format!("{cname} residual 1H"),
            literature_ppm: entry.h1_ppm,
            delta_ppm: round6(ppm - entry.h1_ppm),
        });
    }
    // Only exclude dissolved H2O/HOD unconditionally in protic/hygroscopic solvents where water
    // dominates (D2O handled above, plus DMSO-d6 and CD3OD). Avoid unconditionally deleting
    // analyte peaks near 1.56 ppm (CDCl3) or 2.13 ppm (CD3CN).
    if matches!(sv, Solvent::DmsoD6 | Solvent::Cd3Od)
        && (ppm - entry.h1_water_ppm).abs() <= 0.08
    {
        return Some(SolventPeakMatch {
            ppm: round6(ppm),
            matched_species: format!("H2O/HOD in {cname}"),
            literature_ppm: entry.h1_water_ppm,
            delta_ppm: round6(ppm - entry.h1_water_ppm),
        });
    }
    None
}

/// Picks 1D NMR peaks with unrounded 3-point parabolic Hz interpolation, filters out DSS/TMS
/// (`0.00 ppm`) and solvent residual peaks (including temperature-corrected HOD in D2O), and
/// clusters first-order `1H` multiplets (`s`/`d`/`t`/`q`/`p`/`dd`/`m`).
#[allow(clippy::too_many_arguments)]
fn analyze_1d_peaks_and_multiplets(
    ppm_axis: &[f64],
    real: &[f64],
    sigma: f64,
    sf_mhz: f64,
    nucleus: &str,
    solvent: Option<&str>,
    temperature_k: Option<f64>,
    allow_negative: bool,
    max_peaks: usize,
) -> (Vec<NmrPeak>, Vec<NmrPeak>, Vec<SolventPeakMatch>) {
    let n = real.len();
    if n < 5 || ppm_axis.len() != n {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let is_c13 = is_carbon_nucleus(nucleus);

    // Compute analyte max magnitude ignoring DSS/TMS and solvent residual bands so an intense
    // HOD or CDCl3 peak does not mask weaker analyte multiplet lines.
    let mut analyte_max_abs = 0.0_f64;
    let mut global_max_abs = 0.0_f64;
    for (&ppm, &v) in ppm_axis.iter().zip(real.iter()) {
        let av = v.abs();
        if av > global_max_abs {
            global_max_abs = av;
        }
        if av > analyte_max_abs
            && match_reference_or_solvent_peak(ppm, is_c13, solvent, temperature_k).is_none()
        {
            analyte_max_abs = av;
        }
    }
    if global_max_abs <= 1e-12 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let effective_max = if analyte_max_abs > sigma * 6.0 {
        analyte_max_abs
    } else {
        global_max_abs
    };

    let rel_floor = if is_c13 { 0.025 } else { 0.012 };
    let threshold = (sigma * 6.0).max(effective_max * rel_floor);

    let step_ppm = ((ppm_axis[n - 1] - ppm_axis[0]).abs() / (n.saturating_sub(1).max(1) as f64))
        .max(1e-9);
    let hz_per_pt = (step_ppm * sf_mhz.max(1.0)).max(1e-6);
    let min_sep_pts = if is_c13 {
        (n / 1500).max(3)
    } else {
        // Resolve fine 1H couplings down to ~1.0 Hz while rejecting adjacent noise ripples.
        ((0.75 / hz_per_pt).floor() as usize).clamp(2, 12)
    };

    let mut raw_candidates: Vec<(usize, f64)> = Vec::new();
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
            raw_candidates.push((i, v));
        }
    }

    // Greedy non-maximum suppression by magnitude so line shoulders do not duplicate.
    raw_candidates.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    let pick_cap = max_peaks.saturating_mul(4).clamp(60, 600);
    let mut kept_indices: Vec<(usize, f64)> = Vec::new();
    for (idx, val) in raw_candidates {
        if kept_indices
            .iter()
            .all(|&(k, _)| k.abs_diff(idx) >= min_sep_pts)
        {
            kept_indices.push((idx, val));
            if kept_indices.len() >= pick_cap {
                break;
            }
        }
    }

    let mut analyte_raw: Vec<RawPickedPeak> = Vec::new();
    let mut excluded_peaks: Vec<SolventPeakMatch> = Vec::new();

    for (idx, val) in kept_indices {
        // Unrounded 3-point parabolic vertex interpolation in bin coordinates.
        let denom = real[idx - 1] - 2.0 * real[idx] + real[idx + 1];
        let frac_shift = if denom.abs() > 1e-12 {
            (0.5 * (real[idx - 1] - real[idx + 1]) / denom).clamp(-0.5, 0.5)
        } else {
            0.0
        };
        // Local signed ppm derivative handles both descending and ascending axes accurately.
        let local_dppm = 0.5 * (ppm_axis[idx + 1] - ppm_axis[idx - 1]);
        let exact_ppm = ppm_axis[idx] + frac_shift * local_dppm;
        let exact_hz = exact_ppm * sf_mhz;

        if let Some(m) = match_reference_or_solvent_peak(exact_ppm, is_c13, solvent, temperature_k)
        {
            excluded_peaks.push(m);
            continue;
        }
        analyte_raw.push(RawPickedPeak {
            ppm: exact_ppm,
            hz: exact_hz,
            intensity: val,
        });
    }

    // Keep top `max_peaks` analyte peaks by magnitude for raw peak reporting.
    analyte_raw.sort_by(|a, b| b.intensity.abs().total_cmp(&a.intensity.abs()));
    let top_analyte: Vec<RawPickedPeak> = analyte_raw.into_iter().take(max_peaks).collect();
    let norm = top_analyte
        .iter()
        .map(|p| p.intensity.abs())
        .fold(0.0_f64, f64::max)
        .max(1e-12);

    let mut peaks: Vec<NmrPeak> = top_analyte
        .iter()
        .map(|p| NmrPeak {
            ppm: round6(p.ppm),
            rel_intensity: round3(p.intensity / norm),
            polarity: if p.intensity >= 0.0 {
                "positive".to_owned()
            } else {
                "negative".to_owned()
            },
            multiplicity: None,
            integral: None,
            j_hz: None,
            ppm_range: None,
        })
        .collect();
    peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));

    excluded_peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));

    let multiplets = if is_c13 {
        peaks.clone()
    } else {
        cluster_first_order_multiplets_raw(&top_analyte, sf_mhz)
    };

    (peaks, multiplets, excluded_peaks)
}

/// Clusters unrounded `1H` picked lines into first-order multiplets (`s`, `d`, `t`, `q`, `p`,
/// `dd`, `m`) with `J` couplings accurate to `0.1 Hz` and `ppm_range` for complex multiplets.
pub fn cluster_first_order_multiplets(lines: &[NmrPeak], sf_mhz: f64) -> Vec<NmrPeak> {
    let raw: Vec<RawPickedPeak> = lines
        .iter()
        .map(|p| RawPickedPeak {
            ppm: p.ppm,
            hz: p.ppm * sf_mhz,
            intensity: p.rel_intensity,
        })
        .collect();
    cluster_first_order_multiplets_raw(&raw, sf_mhz)
}

fn cluster_first_order_multiplets_raw(lines: &[RawPickedPeak], sf_mhz: f64) -> Vec<NmrPeak> {
    if lines.is_empty() {
        return Vec::new();
    }
    let mut sorted = lines.to_vec();
    // Descending frequency (high ppm -> low ppm).
    sorted.sort_by(|a, b| b.hz.total_cmp(&a.hz));

    let max_link_hz = if sf_mhz > 10.0 { 18.5 } else { 0.05 * sf_mhz.max(1.0) };

    let mut clusters: Vec<Vec<RawPickedPeak>> = Vec::new();
    for pk in sorted {
        let should_join = clusters.last().is_some_and(|cl| {
            let prev = cl.last().expect("non-empty cluster");
            let gap_hz = (prev.hz - pk.hz).abs();
            let same_sign = (prev.intensity >= 0.0) == (pk.intensity >= 0.0);
            let ratio = prev.intensity.abs().max(pk.intensity.abs())
                / prev.intensity.abs().min(pk.intensity.abs()).max(1e-12);
            same_sign && gap_hz <= max_link_hz && ratio <= 12.0
        });
        if should_join {
            clusters.last_mut().expect("non-empty cluster").push(pk);
        } else {
            clusters.push(vec![pk]);
        }
    }

    let max_cluster_amp = clusters
        .iter()
        .map(|cl| cl.iter().map(|p| p.intensity.abs()).fold(0.0_f64, f64::max))
        .fold(0.0_f64, f64::max)
        .max(1e-12);

    let mut out = Vec::with_capacity(clusters.len());
    for cl in clusters {
        let hi_ppm = cl.first().expect("non-empty").ppm;
        let lo_ppm = cl.last().expect("non-empty").ppm;
        let amp = cl
            .iter()
            .map(|p| p.intensity)
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))
            .unwrap_or(0.0);
        let sum_w: f64 = cl.iter().map(|p| p.intensity.abs()).sum::<f64>().max(1e-12);
        let centroid_ppm = cl
            .iter()
            .map(|p| p.ppm * p.intensity.abs())
            .sum::<f64>()
            / sum_w;
        let midpoint_ppm = 0.5 * (hi_ppm + lo_ppm);

        let polarity = if amp >= 0.0 {
            "positive".to_owned()
        } else {
            "negative".to_owned()
        };

        let (center_ppm, mult, j_hz, ppm_range) = classify_multiplet_cluster(&cl, midpoint_ppm, centroid_ppm);
        out.push(NmrPeak {
            ppm: round6(center_ppm),
            rel_intensity: round3(amp / max_cluster_amp),
            polarity,
            multiplicity: Some(mult.to_owned()),
            integral: None,
            j_hz,
            ppm_range,
        });
    }

    out.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
    out
}

fn classify_multiplet_cluster(
    cl: &[RawPickedPeak],
    midpoint_ppm: f64,
    centroid_ppm: f64,
) -> (f64, &'static str, Option<Vec<f64>>, Option<[f64; 2]>) {
    let k = cl.len();
    let hi_ppm = round6(cl[0].ppm);
    let lo_ppm = round6(cl[k - 1].ppm);
    let range = Some([hi_ppm, lo_ppm]);

    match k {
        1 => (cl[0].ppm, "s", None, None),
        2 => {
            let j = (cl[0].hz - cl[1].hz).abs();
            let a0 = cl[0].intensity.abs();
            let a1 = cl[1].intensity.abs();
            let ratio = a0.min(a1) / a0.max(a1).max(1e-12);
            if (0.5..=18.5).contains(&j) && ratio >= 0.45 {
                (midpoint_ppm, "d", Some(vec![round1(j)]), None)
            } else {
                (centroid_ppm, "m", None, range)
            }
        }
        3 => {
            let j1 = (cl[0].hz - cl[1].hz).abs();
            let j2 = (cl[1].hz - cl[2].hz).abs();
            let a0 = cl[0].intensity.abs();
            let a1 = cl[1].intensity.abs();
            let a2 = cl[2].intensity.abs();
            let wing_ratio = a0.min(a2) / a0.max(a2).max(1e-12);
            if (j1 - j2).abs() <= 0.8 && a1 > a0 * 1.15 && a1 > a2 * 1.15 && wing_ratio >= 0.45 {
                (midpoint_ppm, "t", Some(vec![round1(0.5 * (j1 + j2))]), None)
            } else {
                (centroid_ppm, "m", None, range)
            }
        }
        4 => {
            let d01 = (cl[0].hz - cl[1].hz).abs();
            let d12 = (cl[1].hz - cl[2].hz).abs();
            let d23 = (cl[2].hz - cl[3].hz).abs();
            let a: [f64; 4] = [
                cl[0].intensity.abs(),
                cl[1].intensity.abs(),
                cl[2].intensity.abs(),
                cl[3].intensity.abs(),
            ];
            let outer_sym = a[0].min(a[3]) / a[0].max(a[3]).max(1e-12);
            let inner_sym = a[1].min(a[2]) / a[1].max(a[2]).max(1e-12);

            // Quartet (1:3:3:1): all three spacings equal and inner lines taller than outer wings.
            if (d01 - d12).abs() <= 0.8
                && (d12 - d23).abs() <= 0.8
                && a[1] > a[0] * 1.3
                && a[2] > a[3] * 1.3
                && outer_sym >= 0.45
                && inner_sym >= 0.55
            {
                let j_avg = (d01 + d12 + d23) / 3.0;
                return (midpoint_ppm, "q", Some(vec![round1(j_avg)]), None);
            }

            // Doublet of doublets (1:1:1:1): outer spacings equal (d01 ≈ d23), all lines comparable.
            let min_a = a.iter().copied().fold(f64::INFINITY, f64::min);
            let max_a = a.iter().copied().fold(0.0_f64, f64::max).max(1e-12);
            if (d01 - d23).abs() <= 0.8 && min_a / max_a >= 0.35 {
                let j_small = 0.5 * (d01 + d23);
                let j_large = 0.5 * ((cl[0].hz - cl[2].hz).abs() + (cl[1].hz - cl[3].hz).abs());
                let mut js = [round1(j_large), round1(j_small)];
                js.sort_by(|x, y| y.total_cmp(x));
                return (midpoint_ppm, "dd", Some(js.to_vec()), None);
            }

            (centroid_ppm, "m", None, range)
        }
        5 => {
            let d01 = (cl[0].hz - cl[1].hz).abs();
            let d12 = (cl[1].hz - cl[2].hz).abs();
            let d23 = (cl[2].hz - cl[3].hz).abs();
            let d34 = (cl[3].hz - cl[4].hz).abs();
            let j_avg = (cl[0].hz - cl[4].hz).abs() / 4.0;
            let spacings_ok = [d01, d12, d23, d34]
                .iter()
                .all(|&d| (d - j_avg).abs() <= 0.9);
            let a: [f64; 5] = [
                cl[0].intensity.abs(),
                cl[1].intensity.abs(),
                cl[2].intensity.abs(),
                cl[3].intensity.abs(),
                cl[4].intensity.abs(),
            ];
            let envelope_ok = a[2] >= a[1] * 1.05
                && a[2] >= a[3] * 1.05
                && a[1] > a[0] * 1.3
                && a[3] > a[4] * 1.3;
            if spacings_ok && envelope_ok {
                (midpoint_ppm, "p", Some(vec![round1(j_avg)]), None)
            } else {
                (centroid_ppm, "m", None, range)
            }
        }
        _ => (centroid_ppm, "m", None, range),
    }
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

/// OSI v2 bounded heuristic NMR-structure consistency verdict.
/// Never claims conclusive molecular identity or purity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConsistencyStatus {
    Consistent,
    Inconsistent,
    RequiresReview,
}

/// Structured output of `check_nmr_structure_consistency`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ConsistencyReport {
    pub analysis_type: String,
    pub consistency_status: ConsistencyStatus,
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

    // Cross-check DSS/TMS (0.00 ppm) and Fulmer (2010) solvent & H2O/HOD residual peaks.
    let mut solvent_matches = Vec::new();
    let mut solvent_peak_indices = BTreeSet::new();
    for (i, pk) in peaks.iter().enumerate() {
        if let Some(m) = match_reference_or_solvent_peak(pk.ppm, is_c13, solvent, temperature_k) {
            solvent_matches.push(m);
            solvent_peak_indices.insert(i);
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

    let mut has_inconsistency = tentative_matches
        .iter()
        .any(|m| !m.motif_present_in_structure);
    let mut needs_review = false;

    if non_solvent_count == 0 {
        needs_review = true;
        findings.push(format!(
            "Warning: no non-solvent {} peaks were observed for {}; structure consistency cannot be verified.",
            if is_c13 { "13C" } else { "1H" },
            props.hill_formula
        ));
    } else {
        if is_c13 && non_solvent_count > counts.total_carbons {
            needs_review = true;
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
                has_inconsistency = true;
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

    let consistency_status = if has_inconsistency {
        ConsistencyStatus::Inconsistent
    } else if needs_review {
        ConsistencyStatus::RequiresReview
    } else {
        ConsistencyStatus::Consistent
    };

    Ok(ConsistencyReport {
        analysis_type: "heuristic_shift_window_check".to_owned(),
        consistency_status,
        disclaimer:
            "Heuristic literature chemical-shift window analysis only — NOT a quantum-chemical (DFT) shift prediction and does NOT establish conclusive identity or purity."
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

    let mut sorted_peaks: Vec<NmrPeak> = req
        .peaks
        .iter()
        .filter(|p| p.ppm.is_finite())
        .cloned()
        .collect();
    sorted_peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));

    let is_c13 = is_carbon_nucleus(&req.nucleus);
    let decimals = if is_c13 { 1 } else { 2 };

    let peak_items: Vec<String> = sorted_peaks
        .iter()
        .map(|p| {
            let mut s = if !is_c13
                && p.multiplicity.as_deref() == Some("m")
                && let Some([hi, lo]) = p.ppm_range
                && hi.is_finite()
                && lo.is_finite()
                && (hi - lo).abs() >= 0.005
            {
                let (a, b) = if hi >= lo { (hi, lo) } else { (lo, hi) };
                format!("{a:.*}–{b:.*}", decimals, decimals)
            } else {
                format!("{:.*}", decimals, p.ppm)
            };
            let mut details = Vec::new();
            if is_c13 {
                if let Some(ref m) = p.multiplicity
                    && let Some(note) = format_c13_multiplicity_note(m)
                {
                    details.push(note);
                }
            } else if let Some(ref m) = p.multiplicity
                && !m.trim().is_empty()
            {
                details.push(m.trim().to_owned());
            }
            if let Some(ref js) = p.j_hz {
                let mut finite_js: Vec<f64> = js
                    .iter()
                    .copied()
                    .filter(|j| j.is_finite() && *j > 0.0)
                    .collect();
                finite_js.sort_by(|a, b| b.total_cmp(a));
                if !finite_js.is_empty() {
                    let j_str: Vec<String> = finite_js.iter().map(|j| format!("{j:.1}")).collect();
                    details.push(format!("J = {} Hz", j_str.join(", ")));
                }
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
    // Unified with `nmr_dsp::format_experimental_1d`:
    // ACS: `1H NMR (400 MHz, CDCl3) δ ...` (no colon)
    // Nature: `1H NMR (400 MHz, CDCl3): δ ...` (with colon)
    // RSC: `δH (400 MHz, CDCl3) ...`
    let nmr_clause = match req.journal {
        ExperimentalJournalStyle::Acs => format!(
            "{nuc_label} ({:.0} MHz, {}) δ {peaks_joined}.",
            req.spectrometer_mhz, req.solvent
        ),
        ExperimentalJournalStyle::Rsc => format!(
            "δ{} ({:.0} MHz, {}) {peaks_joined}.",
            if is_c13 { "C" } else { "H" },
            req.spectrometer_mhz,
            req.solvent
        ),
        ExperimentalJournalStyle::Nature => format!(
            "{nuc_label} ({:.0} MHz, {}): δ {peaks_joined}.",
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

fn format_c13_multiplicity_note(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "s" {
        return None;
    }
    let cleaned = if let Some(inner) = trimmed.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
        inner.trim().to_owned()
    } else if let Some((prefix, rest)) = trimmed.split_once('(')
        && let Some(inner) = rest.strip_suffix(')')
    {
        let prefix = prefix.trim().trim_end_matches(',');
        let inner = inner.trim();
        if prefix.is_empty() {
            inner.to_owned()
        } else if inner.is_empty() {
            prefix.to_owned()
        } else {
            format!("{prefix}, {inner}")
        }
    } else {
        trimmed.to_owned()
    };
    (!cleaned.is_empty() && cleaned != "s").then_some(cleaned)
}

fn format_proton_integral(integ: f64) -> String {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let h_int = integ.round().max(1.0) as usize;
    format!("{h_int}H")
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

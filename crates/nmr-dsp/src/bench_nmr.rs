//! Benchtop and high-field 1D NMR experiments in pure Rust (zero ML, zero `unsafe`):
//!
//! 1. **1D Selective NOESY / ROESY / TOCSY** ([`analyze_selective_1d`])
//! 2. **`D2O`-Shake Exchangeable-Proton Diff** ([`analyze_d2o_shake`])
//! 3. **Variable-Temperature (VT) 2-Site Bloch–McConnell Lineshape & Eyring Fitter**
//!    ([`fit_vt_bloch_mcconnell_eyring`], [`bloch_mcconnell_2site_lineshape`], [`coalescence_rate_approx`])
//! 4. **Pure-Shift (`PSYCHE` / `ZS`) Chunk Stitching** ([`stitch_pureshift_chunks`])
//! 5. **Wide-Sweep Organometallic Hydride / Paramagnetic Helper** ([`analyze_wide_sweep_1d`],
//!    [`process_wide_sweep_fid_1d`]) covering `-80..+200 ppm` unclipped.

use std::f64::consts::{PI, SQRT_2};

use num_complex::Complex64;
use serde::{Deserialize, Serialize};

use crate::apodize::{Apodization, apply_apodization, apply_first_point_scale};
use crate::error::NmrDspError;
use crate::fft::{FftCache, fftshift, zero_fill_to};
use crate::reference::stride4_mad_sigma;

const K_BOLTZMANN_J_K: f64 = 1.380_649e-23;
const H_PLANCK_J_S: f64 = 6.626_070_15e-34;
const R_GAS_J_MOL_K: f64 = 8.314_462_618_153_24;
const KJ_PER_KCAL: f64 = 4.184;

/// Default probe-temperature uncertainty propagated in VT Eyring analysis (K).
pub const DEFAULT_PROBE_TEMP_UNCERTAINTY_K: f64 = 1.0;
/// Maximum population asymmetry `|p_A - p_B|` allowed for single-point coalescence approx.
pub const MAX_COALESCENCE_POP_ASYMMETRY: f64 = 0.05;

fn inv_param(param: &'static str, reason: impl Into<String>) -> NmrDspError {
    NmrDspError::InvalidParameter { param, reason: reason.into() }
}

// ============================================================================
// 1. 1D Selective NOESY / ROESY / TOCSY
// ============================================================================

/// Selective 1D magnetization-transfer experiment type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Selective1DExperiment {
    Noesy,
    Roesy,
    Tocsy,
}

/// Source of the selective irradiation frequency (`ExplicitPpm`, `SPOFFS` + `O1`, or `CNST21`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum IrradiationSpec {
    ExplicitPpm(f64),
    SpoffsHz { spoffs_hz: f64, o1_hz: f64, sf_mhz: f64 },
    Cnst21Ppm(f64),
}

impl IrradiationSpec {
    /// Resolve the irradiated resonance position in ppm.
    pub fn resolve_ppm(self) -> Result<f64, NmrDspError> {
        let ppm = match self {
            Self::ExplicitPpm(p) | Self::Cnst21Ppm(p) => p,
            Self::SpoffsHz { spoffs_hz, o1_hz, sf_mhz } => {
                if !sf_mhz.is_finite() || sf_mhz <= 0.0 {
                    return Err(inv_param("sf_mhz", "spectrometer frequency must be finite and positive"));
                }
                (o1_hz + spoffs_hz) / sf_mhz
            }
        };
        if !ppm.is_finite() {
            return Err(inv_param("irradiation", "resolved irradiation frequency is non-finite"));
        }
        Ok(ppm)
    }
}

/// Calibrated internuclear distance tier from 1D selective `% NOE` enhancement.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoeDistanceTier {
    Strong,
    Medium,
    Weak,
    VeryWeak,
    NoneOrExchange,
}

impl NoeDistanceTier {
    /// Classify a `% NOE` enhancement value into a qualitative distance tier.
    #[must_use]
    pub fn from_noe_pct(pct: f64) -> Self {
        if pct >= 5.0 { Self::Strong } else if pct >= 2.0 { Self::Medium } else if pct >= 0.5 { Self::Weak } else if pct >= 0.1 { Self::VeryWeak } else { Self::NoneOrExchange }
    }

    /// Standard qualitative distance range `(min_angstrom, max_angstrom)` for this tier.
    #[must_use]
    pub const fn distance_range_angstrom(self) -> Option<(f64, f64)> {
        match self {
            Self::Strong => Some((1.8, 2.5)),
            Self::Medium => Some((2.5, 3.5)),
            Self::Weak => Some((3.5, 4.5)),
            Self::VeryWeak => Some((4.5, 5.5)),
            Self::NoneOrExchange => None,
        }
    }
}

/// Configuration for [`analyze_selective_1d`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Selective1DConfig {
    pub experiment: Selective1DExperiment,
    pub irradiation: IrradiationSpec,
    pub irradiated_search_half_width_ppm: f64,
    pub integration_half_width_ppm: f64,
    pub min_snr: f64,
    pub min_abs_enhancement_pct: f64,
    pub reference_peak_ppm: Option<f64>,
    pub reference_distance_angstrom: Option<f64>,
}

impl Selective1DConfig {
    /// Default configuration for a selective 1D experiment at `irradiation`.
    #[must_use]
    pub fn new(experiment: Selective1DExperiment, irradiation: IrradiationSpec) -> Self {
        Self {
            experiment, irradiation, irradiated_search_half_width_ppm: 0.15,
            integration_half_width_ppm: 0.06, min_snr: 5.0, min_abs_enhancement_pct: 0.15,
            reference_peak_ppm: None, reference_distance_angstrom: None,
        }
    }
}

/// A single detected enhanced or relayed peak in a selective 1D experiment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Selective1DSignal {
    pub ppm: f64,
    pub peak_intensity: f64,
    pub raw_integral: f64,
    pub enhancement_pct: f64,
    pub distance_tier: Option<NoeDistanceTier>,
    pub estimated_distance_angstrom: Option<f64>,
}

/// Result of [`analyze_selective_1d`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Selective1DResult {
    pub experiment: Selective1DExperiment,
    pub requested_irradiated_ppm: f64,
    pub detected_irradiated_ppm: f64,
    pub irradiated_raw_integral: f64,
    pub irradiated_normalized_pct: f64,
    pub distance_calibrated_from_reference: bool,
    pub signals: Vec<Selective1DSignal>,
}

/// Analyze a 1D selective NOESY, ROESY, or TOCSY spectrum.
pub fn analyze_selective_1d(
    ppm_axis: &[f64],
    spectrum: &[f64],
    config: &Selective1DConfig,
) -> Result<Selective1DResult, NmrDspError> {
    validate_axis_and_spectrum(ppm_axis, spectrum, "selective_1d")?;
    let req_ppm = config.irradiation.resolve_ppm()?;

    let (mut irr_idx, mut irr_abs_max) = (None, 0.0_f64);
    for (i, (&p, &y)) in ppm_axis.iter().zip(spectrum.iter()).enumerate() {
        if (p - req_ppm).abs() <= config.irradiated_search_half_width_ppm && y.abs() > irr_abs_max {
            (irr_abs_max, irr_idx) = (y.abs(), Some(i));
        }
    }
    let irr_idx = irr_idx.ok_or_else(|| {
        inv_param("irradiation", format!("no irradiated peak within +/-{:.3} ppm of {req_ppm:.3}", config.irradiated_search_half_width_ppm))
    })?;

    let det_irr_ppm = ppm_axis[irr_idx];
    let irr_integral = integrate_window_ppm(ppm_axis, spectrum, det_irr_ppm, config.integration_half_width_ppm);
    if irr_integral.abs() < 1e-24 {
        return Err(NmrDspError::Numerical { stage: "analyze_selective_1d", detail: "irradiated peak integral is zero".to_string() });
    }

    let sigma = stride4_mad_sigma(spectrum).max(irr_abs_max * 1e-5);
    let height_thresh = (config.min_snr * sigma).max(irr_abs_max * 5e-4);
    let excl_half = (config.integration_half_width_ppm * 2.0).max(0.10);

    let mut candidates: Vec<(usize, f64)> = (1..(spectrum.len() - 1))
        .filter_map(|i| {
            let y = spectrum[i];
            if (ppm_axis[i] - det_irr_ppm).abs() <= excl_half || !y.is_finite() || y.abs() < height_thresh {
                return None;
            }
            let pos = y > 0.0 && y >= spectrum[i - 1] && y > spectrum[i + 1];
            let neg = y < 0.0 && y <= spectrum[i - 1] && y < spectrum[i + 1];
            (pos || neg).then_some((i, y))
        })
        .collect();

    candidates.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    let mut selected: Vec<(usize, f64)> = Vec::new();
    for (idx, val) in candidates {
        let p = ppm_axis[idx];
        if !selected.iter().any(|&(s, _)| (ppm_axis[s] - p).abs() <= config.integration_half_width_ppm * 1.5) {
            selected.push((idx, val));
        }
    }

    let is_dipolar = matches!(config.experiment, Selective1DExperiment::Noesy | Selective1DExperiment::Roesy);
    let mut signals = Vec::new();
    for (idx, peak_val) in selected {
        let p = ppm_axis[idx];
        let area = integrate_window_ppm(ppm_axis, spectrum, p, config.integration_half_width_ppm);
        let pct = if is_dipolar { -(area / irr_integral) * 100.0 } else { (area / irr_integral) * 100.0 };
        if pct.abs() < config.min_abs_enhancement_pct {
            continue;
        }
        signals.push(Selective1DSignal {
            ppm: p, peak_intensity: peak_val, raw_integral: area, enhancement_pct: pct,
            distance_tier: is_dipolar.then(|| NoeDistanceTier::from_noe_pct(pct)),
            estimated_distance_angstrom: None,
        });
    }

    let mut calibrated = false;
    if is_dipolar {
        let ref_pair = config.reference_peak_ppm.zip(config.reference_distance_angstrom).and_then(|(ref_ppm, ref_r)| {
            (ref_r.is_finite() && ref_r > 0.0)
                .then(|| {
                    signals.iter()
                        .min_by(|a, b| (a.ppm - ref_ppm).abs().total_cmp(&(b.ppm - ref_ppm).abs()))
                        .filter(|s| (s.ppm - ref_ppm).abs() <= 0.15 && s.enhancement_pct > 0.0)
                        .map(|s| (s.enhancement_pct, ref_r))
                })
                .flatten()
        });
        if let Some((ref_pct, ref_r)) = ref_pair {
            calibrated = true;
            for sig in &mut signals {
                if sig.enhancement_pct > 0.0 {
                    sig.estimated_distance_angstrom = Some(ref_r * (ref_pct / sig.enhancement_pct).powf(1.0 / 6.0));
                }
            }
        } else {
            for sig in &mut signals {
                if sig.enhancement_pct >= 0.1 {
                    sig.estimated_distance_angstrom = Some((2.5 * (5.0 / sig.enhancement_pct).powf(1.0 / 6.0)).clamp(1.6, 6.0));
                }
            }
        }
    }

    signals.sort_by(|a, b| b.enhancement_pct.abs().total_cmp(&a.enhancement_pct.abs()));
    Ok(Selective1DResult {
        experiment: config.experiment, requested_irradiated_ppm: req_ppm, detected_irradiated_ppm: det_irr_ppm,
        irradiated_raw_integral: irr_integral, irradiated_normalized_pct: if is_dipolar { -100.0 } else { 100.0 },
        distance_calibrated_from_reference: calibrated, signals,
    })
}

// ============================================================================
// 2. D2O-Shake Exchangeable-Proton Diff
// ============================================================================

/// Configuration for [`analyze_d2o_shake`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct D2oShakeConfig {
    pub reference_region_ppm: Option<(f64, f64)>,
    pub attenuation_threshold_pct: f64,
    pub max_align_shift_ppm: f64,
    pub hod_window_ppm: (f64, f64),
    pub min_snr: f64,
    pub merge_window_ppm: f64,
}

impl Default for D2oShakeConfig {
    fn default() -> Self {
        Self {
            reference_region_ppm: None, attenuation_threshold_pct: 60.0, max_align_shift_ppm: 0.05,
            hod_window_ppm: (4.50, 5.05), min_snr: 8.0, merge_window_ppm: 0.08,
        }
    }
}

/// Integrated comparison of a single proton signal region before and after `D2O` shake.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct D2oShakeRegion {
    pub ppm_center: f64,
    pub ppm_low: f64,
    pub ppm_high: f64,
    pub neat_integral: f64,
    pub d2o_integral: f64,
    pub integral_drop: f64,
    pub attenuation_pct: f64,
    pub is_exchangeable: bool,
    pub assignment_hint: Option<String>,
}

/// Output of [`analyze_d2o_shake`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct D2oShakeResult {
    pub applied_shift_ppm: f64,
    pub normalization_scale: f64,
    pub aligned_normalized_d2o: Vec<f64>,
    pub diff_spectrum: Vec<f64>,
    pub all_regions: Vec<D2oShakeRegion>,
    pub exchangeable_signals: Vec<D2oShakeRegion>,
    pub hod_growth_integral: f64,
}

fn lag_correlation(neat: &[f64], d2o: &[f64], mask: &[bool], lag: isize) -> f64 {
    let n = neat.len() as isize;
    let (mut dot, mut na, mut nb) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (i, &keep) in mask.iter().enumerate() {
        if !keep {
            continue;
        }
        let j = i as isize + lag;
        if j >= 0 && j < n {
            let (a, b) = (neat[i], d2o[j as usize]);
            dot += a * b;
            na += a * a;
            nb += b * b;
        }
    }
    let denom = (na * nb).sqrt();
    if denom > 1e-30 { dot / denom } else { -1.0 }
}

/// Align neat vs `D2O`-shaken 1D traces, normalize on a non-exchangeable reference region,
/// and detect exchangeable `OH`/`NH`/`SH` signals attenuated by `> 60%`.
pub fn analyze_d2o_shake(
    ppm_axis: &[f64],
    neat_spectrum: &[f64],
    d2o_spectrum: &[f64],
    config: &D2oShakeConfig,
) -> Result<D2oShakeResult, NmrDspError> {
    validate_axis_and_spectrum(ppm_axis, neat_spectrum, "d2o_shake_neat")?;
    validate_axis_and_spectrum(ppm_axis, d2o_spectrum, "d2o_shake_d2o")?;
    let n = ppm_axis.len();
    let dppm = ((ppm_axis[n - 1] - ppm_axis[0]).abs() / ((n - 1) as f64)).max(1e-9);
    let descending = ppm_axis[0] > ppm_axis[n - 1];
    let in_hod = |p: f64| p >= config.hod_window_ppm.0 && p <= config.hod_window_ppm.1;

    let align_mask: Vec<bool> = ppm_axis
        .iter()
        .map(|&p| match config.reference_region_ppm {
            Some((lo, hi)) => p >= lo.min(hi) && p <= lo.max(hi),
            None => !in_hod(p),
        })
        .collect();

    let max_lag = ((config.max_align_shift_ppm / dppm).round() as isize).min((n / 4) as isize);
    let (mut best_lag, mut best_corr) = (0isize, f64::NEG_INFINITY);
    for lag in -max_lag..=max_lag {
        let corr = lag_correlation(neat_spectrum, d2o_spectrum, &align_mask, lag);
        if corr > best_corr {
            (best_corr, best_lag) = (corr, lag);
        }
    }
    let sub_lag = if best_lag > -max_lag && best_lag < max_lag {
        let cm = lag_correlation(neat_spectrum, d2o_spectrum, &align_mask, best_lag - 1);
        let cp = lag_correlation(neat_spectrum, d2o_spectrum, &align_mask, best_lag + 1);
        let denom = cm - 2.0 * best_corr + cp;
        let delta = if denom.abs() > 1e-12 { (0.5 * (cm - cp) / denom).clamp(-0.5, 0.5) } else { 0.0 };
        best_lag as f64 + delta
    } else {
        best_lag as f64
    };

    let mut aligned_d2o = vec![0.0_f64; n];
    for (i, dst) in aligned_d2o.iter_mut().enumerate() {
        let src = (i as f64) + sub_lag;
        if src >= 0.0 && src <= (n - 1) as f64 {
            let lo = src.floor() as usize;
            let hi = (lo + 1).min(n - 1);
            let frac = src - (lo as f64);
            *dst = d2o_spectrum[lo] * (1.0 - frac) + d2o_spectrum[hi] * frac;
        }
    }
    let applied_shift_ppm = if descending { sub_lag * dppm } else { -sub_lag * dppm };

    let normalization_scale = if let Some((lo, hi)) = config.reference_region_ppm {
        let i_neat = integrate_range_ppm(ppm_axis, neat_spectrum, lo.min(hi), lo.max(hi));
        let i_d2o = integrate_range_ppm(ppm_axis, &aligned_d2o, lo.min(hi), lo.max(hi));
        if i_d2o.abs() > 1e-24 && i_neat > 0.0 { (i_neat / i_d2o).clamp(0.05, 20.0) } else { 1.0 }
    } else {
        let sigma_n = stride4_mad_sigma(neat_spectrum).max(1e-12);
        let max_n = neat_spectrum.iter().copied().fold(0.0_f64, f64::max);
        let cut = (config.min_snr * sigma_n).max(0.05 * max_n);
        let mut ratios: Vec<f64> = (0..n)
            .filter(|&i| !in_hod(ppm_axis[i]) && neat_spectrum[i] > cut && aligned_d2o[i] > 0.25 * cut)
            .map(|i| neat_spectrum[i] / aligned_d2o[i])
            .collect();
        if ratios.is_empty() {
            1.0
        } else {
            ratios.sort_by(f64::total_cmp);
            ratios[ratios.len() / 2].clamp(0.05, 20.0)
        }
    };

    let aligned_normalized_d2o: Vec<f64> = aligned_d2o.iter().map(|&v| v * normalization_scale).collect();
    let diff_spectrum: Vec<f64> =
        neat_spectrum.iter().zip(aligned_normalized_d2o.iter()).map(|(&a, &b)| a - b).collect();

    let sigma_neat = stride4_mad_sigma(neat_spectrum).max(1e-12);
    let max_neat = neat_spectrum.iter().copied().fold(0.0_f64, f64::max);
    let thresh = (config.min_snr * sigma_neat).max(0.015 * max_neat);
    let merge_bins = ((config.merge_window_ppm / dppm).ceil() as usize).max(2);

    let mut raw_islands: Vec<(usize, usize)> = Vec::new();
    let (mut in_island, mut start) = (false, 0usize);
    for (i, (&p, &y)) in ppm_axis.iter().zip(neat_spectrum.iter()).enumerate() {
        let active = !in_hod(p) && y >= thresh;
        if active && !in_island {
            (start, in_island) = (i, true);
        } else if !active && in_island {
            raw_islands.push((start, i - 1));
            in_island = false;
        }
    }
    if in_island {
        raw_islands.push((start, n - 1));
    }

    let mut merged: Vec<(usize, usize)> = Vec::new();
    for (s, e) in raw_islands {
        if let Some(last) = merged.last_mut()
            && s <= last.1 + merge_bins
        {
            last.1 = e;
        } else {
            merged.push((s, e));
        }
    }

    // Expand integration flanks cleanly to capture Lorentzian tails without overlapping neighbors.
    let flank_bins = ((0.08 / dppm).ceil() as usize).max(3);
    let mut all_regions = Vec::with_capacity(merged.len());
    for (idx_m, &(s, e)) in merged.iter().enumerate() {
        let prev_lim = if idx_m > 0 { (merged[idx_m - 1].1 + s) / 2 } else { 0 };
        let next_lim = if idx_m + 1 < merged.len() { (e + merged[idx_m + 1].0) / 2 } else { n - 1 };
        let (lo_i, hi_i) = (s.saturating_sub(flank_bins).max(prev_lim), (e + flank_bins).min(next_lim));

        let apex_i = (lo_i..=hi_i).max_by(|&a, &b| neat_spectrum[a].total_cmp(&neat_spectrum[b])).unwrap_or(lo_i);
        let ppm_center = ppm_axis[apex_i];
        let neat_int = integrate_index_span(ppm_axis, neat_spectrum, lo_i, hi_i);
        let d2o_int = integrate_index_span(ppm_axis, &aligned_normalized_d2o, lo_i, hi_i);
        if neat_int <= 1e-24 {
            continue;
        }
        let drop = neat_int - d2o_int;
        let atten_pct = (drop / neat_int) * 100.0;
        let is_exch = atten_pct > config.attenuation_threshold_pct;
        let hint = is_exch.then(|| {
            if ppm_center >= 9.5 { "COOH / enol OH / imide NH" } else if ppm_center >= 5.0 { "amide NH / phenolic OH / aniline NH2" } else { "alcohol OH / aliphatic NH / thiol SH" }.to_string()
        });
        all_regions.push(D2oShakeRegion {
            ppm_center, ppm_low: ppm_axis[lo_i].min(ppm_axis[hi_i]), ppm_high: ppm_axis[lo_i].max(ppm_axis[hi_i]),
            neat_integral: neat_int, d2o_integral: d2o_int, integral_drop: drop,
            attenuation_pct: atten_pct, is_exchangeable: is_exch, assignment_hint: hint,
        });
    }

    let exchangeable_signals = all_regions.iter().filter(|r| r.is_exchangeable).cloned().collect();
    let hod_growth = integrate_range_ppm(ppm_axis, &aligned_normalized_d2o, config.hod_window_ppm.0, config.hod_window_ppm.1)
        - integrate_range_ppm(ppm_axis, neat_spectrum, config.hod_window_ppm.0, config.hod_window_ppm.1);

    Ok(D2oShakeResult {
        applied_shift_ppm, normalization_scale, aligned_normalized_d2o, diff_spectrum,
        all_regions, exchangeable_signals, hod_growth_integral: hod_growth,
    })
}

// ============================================================================
// 3. Variable-Temperature (VT) 2-Site Bloch-McConnell + Eyring Fitter
// ============================================================================

/// Exact analytical 2-site unequal-population ($p_A, p_B$) complex Bloch–McConnell
/// absorption lineshape (unit integrated area over `freq_hz` for all $k_{AB} \ge 0$).
pub fn bloch_mcconnell_2site_lineshape(
    freq_hz: &[f64],
    nu_a_hz: f64,
    nu_b_hz: f64,
    pop_a: f64,
    k_ab_s: f64,
    fwhm_a_hz: f64,
    fwhm_b_hz: f64,
) -> Result<Vec<f64>, NmrDspError> {
    if freq_hz.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "freq_hz" });
    }
    if !pop_a.is_finite() || pop_a <= 0.0 || pop_a >= 1.0 {
        return Err(inv_param("pop_a", format!("population p_A must lie strictly in (0, 1), got {pop_a}")));
    }
    if !k_ab_s.is_finite() || k_ab_s < 0.0 {
        return Err(inv_param("k_ab_s", format!("exchange rate k_AB must be finite and >= 0, got {k_ab_s}")));
    }
    if !fwhm_a_hz.is_finite() || fwhm_a_hz <= 0.0 || !fwhm_b_hz.is_finite() || fwhm_b_hz <= 0.0 {
        return Err(inv_param("fwhm", "intrinsic site linewidths must be finite and positive"));
    }
    let mut out = vec![0.0_f64; freq_hz.len()];
    eval_bloch_mcconnell_into(freq_hz, nu_a_hz, nu_b_hz, pop_a, k_ab_s, fwhm_a_hz, fwhm_b_hz, &mut out);
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn eval_bloch_mcconnell_into(
    freq_hz: &[f64],
    nu_a_hz: f64,
    nu_b_hz: f64,
    pop_a: f64,
    k_ab_s: f64,
    fwhm_a_hz: f64,
    fwhm_b_hz: f64,
    out: &mut [f64],
) {
    let pop_b = 1.0 - pop_a;
    let k_ba = k_ab_s * (pop_a / pop_b);
    let k_sum = Complex64::new(k_ab_s + k_ba, 0.0);
    let (r2_a, r2_b) = (PI * fwhm_a_hz, PI * fwhm_b_hz);
    let (w_a, w_b) = (2.0 * PI * nu_a_hz, 2.0 * PI * nu_b_hz);
    for (dst, &f) in out.iter_mut().zip(freq_hz.iter()) {
        let w = 2.0 * PI * f;
        let alpha_a = Complex64::new(r2_a, w - w_a);
        let alpha_b = Complex64::new(r2_b, w - w_b);
        let num = alpha_b * pop_a + alpha_a * pop_b + k_sum;
        let den = alpha_a * alpha_b + alpha_a * k_ba + alpha_b * k_ab_s;
        *dst = 2.0 * (num / den).re;
    }
}

/// Guarded equal-population single-point coalescence rate estimate $k_c = \pi \Delta\nu / \sqrt{2}$.
/// Refuses unequal populations (`|p_A - p_B| > 0.05`), directing callers to [`fit_vt_bloch_mcconnell_eyring`].
pub fn coalescence_rate_approx(delta_nu_hz: f64, pop_a: f64, pop_b: f64) -> Result<f64, NmrDspError> {
    if !delta_nu_hz.is_finite() || delta_nu_hz <= 0.0 {
        return Err(inv_param("delta_nu_hz", "site separation must be finite and positive"));
    }
    if !pop_a.is_finite() || !pop_b.is_finite() || pop_a <= 0.0 || pop_b <= 0.0 {
        return Err(inv_param("populations", "site populations must be finite and positive"));
    }
    let sum = pop_a + pop_b;
    let (pa, pb) = (pop_a / sum, pop_b / sum);
    let asym = (pa - pb).abs();
    if asym > MAX_COALESCENCE_POP_ASYMMETRY {
        return Err(inv_param(
            "populations",
            format!(
                "refusing naive single-point coalescence k_c = pi*delta_nu/sqrt(2) because \
                 |p_A - p_B| = {asym:.3} > {MAX_COALESCENCE_POP_ASYMMETRY:.2} (p_A={pa:.3}, p_B={pb:.3}); \
                 use full 2-site unequal-population Bloch-McConnell fitting (`fit_vt_bloch_mcconnell_eyring`)"
            ),
        ));
    }
    Ok(PI * delta_nu_hz / SQRT_2)
}

/// Single temperature trace in a stacked variable-temperature (VT) NMR series.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VtSpectrumTrace {
    pub te_k: f64,
    pub freq_hz: Vec<f64>,
    pub spectrum: Vec<f64>,
    pub pop_a_override: Option<f64>,
}

/// Configuration for [`fit_vt_bloch_mcconnell_eyring`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VtFitConfig {
    pub nu_a_hz: f64,
    pub nu_b_hz: f64,
    pub pop_a: f64,
    pub fwhm_a_hz: f64,
    pub fwhm_b_hz: f64,
    pub temp_uncertainty_k: f64,
    pub thermometer_calibrated: bool,
    pub reference_temp_k: f64,
    pub use_single_point_coalescence: bool,
}

impl VtFitConfig {
    /// Standard VT Bloch-McConnell config (`±1.0 K` uncertainty, uncalibrated-thermometer warning on).
    #[must_use]
    pub fn new(nu_a_hz: f64, nu_b_hz: f64, pop_a: f64, fwhm_a_hz: f64, fwhm_b_hz: f64) -> Self {
        Self {
            nu_a_hz, nu_b_hz, pop_a, fwhm_a_hz, fwhm_b_hz,
            temp_uncertainty_k: DEFAULT_PROBE_TEMP_UNCERTAINTY_K,
            thermometer_calibrated: false, reference_temp_k: 298.15, use_single_point_coalescence: false,
        }
    }
}

/// Fitted exchange rate and lineshape diagnostics at one temperature.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VtTempRateFit {
    pub te_k: f64,
    pub pop_a: f64,
    pub pop_b: f64,
    pub k_ab_s: f64,
    pub k_ba_s: f64,
    pub sigma_ln_k_ab: f64,
    pub amplitude_scale: f64,
    pub residual_rms: f64,
    pub fitted_spectrum: Vec<f64>,
}

/// Eyring activation parameters and propagated uncertainties from VT Bloch-McConnell fitting.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VtEyringResult {
    pub per_temp_fits: Vec<VtTempRateFit>,
    pub delta_h_kj_mol: f64,
    pub delta_h_kcal_mol: f64,
    pub sigma_delta_h_kcal_mol: f64,
    pub delta_s_j_mol_k: f64,
    pub delta_s_cal_mol_k: f64,
    pub sigma_delta_s_j_mol_k: f64,
    pub sigma_delta_s_cal_mol_k: f64,
    pub delta_g_298k_kj_mol: f64,
    pub delta_g_298k_kcal_mol: f64,
    pub sigma_delta_g_298k_kj_mol: f64,
    pub sigma_delta_g_298k_kcal_mol: f64,
    pub reference_temp_k: f64,
    pub eyring_r_squared: f64,
    pub propagated_temp_uncertainty_k: f64,
    pub thermometer_calibration_warning: Option<String>,
}

struct EyringRegressionStats {
    dh_j: f64,
    ds_j: f64,
    dg_j: f64,
    var_dh: f64,
    var_ds: f64,
    var_dg: f64,
    r_sq: f64,
}

/// Fit stacked VT NMR traces with the exact analytical 2-site unequal-population Bloch–McConnell
/// lineshape equation and perform weighted Eyring regression with `±1.0 K` temperature error
/// propagation and mandatory thermometer calibration warning.
pub fn fit_vt_bloch_mcconnell_eyring(
    traces: &[VtSpectrumTrace],
    config: &VtFitConfig,
) -> Result<VtEyringResult, NmrDspError> {
    if config.use_single_point_coalescence {
        let _ = coalescence_rate_approx((config.nu_a_hz - config.nu_b_hz).abs(), config.pop_a, 1.0 - config.pop_a)?;
    }
    if traces.len() < 3 {
        return Err(inv_param("traces", format!("Eyring regression requires >= 3 temperatures, got {}", traces.len())));
    }
    if !config.pop_a.is_finite() || config.pop_a <= 0.0 || config.pop_a >= 1.0 {
        return Err(inv_param("pop_a", "population pop_a must lie strictly in (0, 1)"));
    }
    if !config.temp_uncertainty_k.is_finite() || config.temp_uncertainty_k < 0.0 {
        return Err(inv_param("temp_uncertainty_k", "temp_uncertainty_k must be finite and >= 0"));
    }
    let sigma_t = if config.thermometer_calibrated {
        config.temp_uncertainty_k.max(0.05)
    } else {
        config.temp_uncertainty_k.max(DEFAULT_PROBE_TEMP_UNCERTAINTY_K)
    };

    let mut ordered: Vec<&VtSpectrumTrace> = traces.iter().collect();
    ordered.sort_by(|a, b| a.te_k.total_cmp(&b.te_k));

    let mut per_temp_fits = Vec::with_capacity(ordered.len());
    for tr in ordered {
        if !tr.te_k.is_finite() || tr.te_k <= 50.0 {
            return Err(inv_param("te_k", format!("invalid VT temperature {} K", tr.te_k)));
        }
        validate_axis_and_spectrum(&tr.freq_hz, &tr.spectrum, "vt_trace")?;
        let pa = tr.pop_a_override.unwrap_or(config.pop_a);
        if !pa.is_finite() || pa <= 0.0 || pa >= 1.0 {
            return Err(inv_param("pop_a_override", format!("invalid population {pa}")));
        }
        per_temp_fits.push(fit_single_vt_trace(tr, pa, config));
    }

    let temps: Vec<f64> = per_temp_fits.iter().map(|f| f.te_k).collect();
    let ln_ks: Vec<f64> = per_temp_fits.iter().map(|f| f.k_ab_s.ln()).collect();
    let sig_ln_ks: Vec<f64> = per_temp_fits.iter().map(|f| f.sigma_ln_k_ab).collect();

    let base = weighted_eyring_regression(&temps, &ln_ks, &sig_ln_ks, sigma_t, config.reference_temp_k)?;
    let temps_p: Vec<f64> = temps.iter().map(|&t| t + sigma_t).collect();
    let temps_m: Vec<f64> = temps.iter().map(|&t| (t - sigma_t).max(1.0)).collect();
    let plus = weighted_eyring_regression(&temps_p, &ln_ks, &sig_ln_ks, sigma_t, config.reference_temp_k)?;
    let minus = weighted_eyring_regression(&temps_m, &ln_ks, &sig_ln_ks, sigma_t, config.reference_temp_k)?;

    let sig_dh_j = (base.var_dh + (0.5 * (plus.dh_j - minus.dh_j)).powi(2)).sqrt();
    let sig_ds_j = (base.var_ds + (0.5 * (plus.ds_j - minus.ds_j)).powi(2)).sqrt();
    let sig_dg_j = (base.var_dg + (0.5 * (plus.dg_j - minus.dg_j)).powi(2)).sqrt();

    let thermometer_calibration_warning = (!config.thermometer_calibrated).then(|| {
        format!(
            "Probe temperature calibration not confirmed with a methanol (low-T) or \
             ethylene glycol (high-T) chemical-shift thermometer; +/-{sigma_t:.1} K probe-temperature \
             uncertainty has been propagated onto ΔH‡, ΔS‡, and ΔG‡."
        )
    });

    Ok(VtEyringResult {
        per_temp_fits,
        delta_h_kj_mol: base.dh_j * 1e-3, delta_h_kcal_mol: (base.dh_j * 1e-3) / KJ_PER_KCAL,
        sigma_delta_h_kcal_mol: (sig_dh_j * 1e-3) / KJ_PER_KCAL,
        delta_s_j_mol_k: base.ds_j, delta_s_cal_mol_k: base.ds_j / KJ_PER_KCAL,
        sigma_delta_s_j_mol_k: sig_ds_j, sigma_delta_s_cal_mol_k: sig_ds_j / KJ_PER_KCAL,
        delta_g_298k_kj_mol: base.dg_j * 1e-3, delta_g_298k_kcal_mol: (base.dg_j * 1e-3) / KJ_PER_KCAL,
        sigma_delta_g_298k_kj_mol: sig_dg_j * 1e-3, sigma_delta_g_298k_kcal_mol: (sig_dg_j * 1e-3) / KJ_PER_KCAL,
        reference_temp_k: config.reference_temp_k, eyring_r_squared: base.r_sq,
        propagated_temp_uncertainty_k: sigma_t, thermometer_calibration_warning,
    })
}

fn fit_single_vt_trace(tr: &VtSpectrumTrace, pop_a: f64, config: &VtFitConfig) -> VtTempRateFit {
    let m = tr.freq_hz.len();
    let mut model = vec![0.0_f64; m];
    let eval_sse = |ln_k: f64, buf: &mut [f64]| -> (f64, f64) {
        eval_bloch_mcconnell_into(
            &tr.freq_hz, config.nu_a_hz, config.nu_b_hz, pop_a, ln_k.exp(), config.fwhm_a_hz, config.fwhm_b_hz, buf,
        );
        let (mut dot_ys, mut dot_ss) = (0.0_f64, 0.0_f64);
        for (&y, &s) in tr.spectrum.iter().zip(buf.iter()) {
            dot_ys += y * s;
            dot_ss += s * s;
        }
        let scale = if dot_ss > 1e-30 && dot_ys > 0.0 { dot_ys / dot_ss } else { 1.0 };
        let sse = tr.spectrum.iter().zip(buf.iter()).map(|(&y, &s)| (scale * s - y).powi(2)).sum();
        (sse, scale)
    };

    let (grid_n, lo_all, hi_all) = (120usize, -3.0_f64, 14.0_f64);
    let step = (hi_all - lo_all) / ((grid_n - 1) as f64);
    let (mut best_ln_k, mut best_sse) = (0.0_f64, f64::INFINITY);
    for i in 0..grid_n {
        let cand = lo_all + (i as f64) * step;
        let (sse, _) = eval_sse(cand, &mut model);
        if sse < best_sse {
            (best_sse, best_ln_k) = (sse, cand);
        }
    }

    let (mut a, mut b) = ((best_ln_k - 1.5 * step).max(lo_all), (best_ln_k + 1.5 * step).min(hi_all));
    let inv_phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut c, mut d) = (b - inv_phi * (b - a), a + inv_phi * (b - a));
    let (mut fc, mut fd) = (eval_sse(c, &mut model).0, eval_sse(d, &mut model).0);
    for _ in 0..45 {
        if (b - a).abs() < 1e-6 {
            break;
        }
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - inv_phi * (b - a);
            fc = eval_sse(c, &mut model).0;
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + inv_phi * (b - a);
            fd = eval_sse(d, &mut model).0;
        }
    }
    let ln_k_opt = 0.5 * (a + b);
    let (sse_opt, scale_opt) = eval_sse(ln_k_opt, &mut model);
    let fitted_spectrum: Vec<f64> = model.iter().map(|&v| v * scale_opt).collect();

    let eps = 1e-3_f64;
    let (mut mp, mut mm) = (vec![0.0_f64; m], vec![0.0_f64; m]);
    let (_, sc_p) = eval_sse(ln_k_opt + eps, &mut mp);
    let (_, sc_m) = eval_sse(ln_k_opt - eps, &mut mm);
    let fisher: f64 = (0..m).map(|i| ((sc_p * mp[i] - sc_m * mm[i]) / (2.0 * eps)).powi(2)).sum();
    let sigma2_noise = (sse_opt / ((m.saturating_sub(2)).max(1) as f64)).max(1e-24);
    let sigma_ln_k = if fisher > 1e-24 { (sigma2_noise / fisher).sqrt().clamp(1e-3, 1.0) } else { 0.15 };

    let (k_ab_s, pop_b) = (ln_k_opt.exp(), 1.0 - pop_a);
    VtTempRateFit {
        te_k: tr.te_k, pop_a, pop_b, k_ab_s, k_ba_s: k_ab_s * (pop_a / pop_b),
        sigma_ln_k_ab: sigma_ln_k, amplitude_scale: scale_opt,
        residual_rms: (sse_opt / (m as f64)).sqrt(), fitted_spectrum,
    }
}

fn weighted_eyring_regression(
    temps: &[f64],
    ln_ks: &[f64],
    sig_ln_ks: &[f64],
    sigma_t: f64,
    ref_temp_k: f64,
) -> Result<EyringRegressionStats, NmrDspError> {
    let n = temps.len();
    let xs: Vec<f64> = temps.iter().map(|&t| 1.0 / t).collect();
    let ys: Vec<f64> = temps.iter().zip(ln_ks.iter()).map(|(&t, &lnk)| lnk - t.ln()).collect();

    let (mut dh_est_j, mut slope, mut intercept) = (60_000.0_f64, 0.0_f64, 0.0_f64);
    let (mut c_bb, mut c_mm, mut c_bm) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut weights = vec![1.0_f64; n];

    for _ in 0..3 {
        let (mut s_w, mut s_wx, mut s_wxx, mut s_wy, mut s_wxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            let t = temps[i];
            let sig_y_t = (sigma_t / t) * (1.0 + dh_est_j / (R_GAS_J_MOL_K * t));
            let w = 1.0 / (sig_ln_ks[i].powi(2) + sig_y_t.powi(2)).max(1e-12);
            weights[i] = w;
            s_w += w;
            s_wx += w * xs[i];
            s_wxx += w * xs[i] * xs[i];
            s_wy += w * ys[i];
            s_wxy += w * xs[i] * ys[i];
        }
        let det = s_w * s_wxx - s_wx * s_wx;
        if !det.is_finite() || det.abs() < 1e-30 {
            return Err(NmrDspError::Numerical {
                stage: "weighted_eyring_regression",
                detail: "degenerate temperature grid".to_string(),
            });
        }
        intercept = (s_wxx * s_wy - s_wx * s_wxy) / det;
        slope = (s_w * s_wxy - s_wx * s_wy) / det;
        (c_bb, c_mm, c_bm) = (s_wxx / det, s_w / det, -s_wx / det);
        dh_est_j = (-slope * R_GAS_J_MOL_K).abs();
    }

    let w_sum: f64 = weights.iter().sum();
    let y_bar = weights.iter().zip(ys.iter()).map(|(&w, &y)| w * y).sum::<f64>() / w_sum;
    let ss_res: f64 = (0..n).map(|i| weights[i] * (ys[i] - (intercept + slope * xs[i])).powi(2)).sum();
    let ss_tot: f64 = (0..n).map(|i| weights[i] * (ys[i] - y_bar).powi(2)).sum();
    let r_sq = if ss_tot > 1e-30 { (1.0 - ss_res / ss_tot).clamp(0.0, 1.0) } else { 1.0 };
    let scale_cov = (ss_res / ((n.saturating_sub(2)).max(1) as f64)).max(1.0);

    let dh_j = -slope * R_GAS_J_MOL_K;
    let ds_j = (intercept - (K_BOLTZMANN_J_K / H_PLANCK_J_S).ln()) * R_GAS_J_MOL_K;
    let dg_j = dh_j - ref_temp_k * ds_j;
    let r2 = R_GAS_J_MOL_K * R_GAS_J_MOL_K * scale_cov;
    let (var_dh, var_ds, cov_dh_ds) = (r2 * c_mm, r2 * c_bb, -r2 * c_bm);
    let var_dg = (var_dh + ref_temp_k * ref_temp_k * var_ds - 2.0 * ref_temp_k * cov_dh_ds).max(0.0);
    Ok(EyringRegressionStats { dh_j, ds_j, dg_j, var_dh, var_ds, var_dg, r_sq })
}

// ============================================================================
// 4. PSYCHE / ZS Pure-Shift Interferogram Chunk Stitching
// ============================================================================

/// Configuration for [`stitch_pureshift_chunks`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PureShiftStitchConfig {
    pub overlap_points: usize,
    pub heal_phase: bool,
    pub heal_amplitude: bool,
    pub amplitude_clamp: (f64, f64),
    pub apply_first_point_half: bool,
    pub zero_fill_size: Option<usize>,
    pub em_lb_hz: Option<f64>,
    pub sw_hz: Option<f64>,
}

impl Default for PureShiftStitchConfig {
    fn default() -> Self {
        Self {
            overlap_points: 0, heal_phase: true, heal_amplitude: true, amplitude_clamp: (0.5, 2.0),
            apply_first_point_half: true, zero_fill_size: None, em_lb_hz: None, sw_hz: None,
        }
    }
}

/// Output of [`stitch_pureshift_chunks`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PureShiftStitchResult {
    pub stitched_fid: Vec<Complex64>,
    pub phase_corrections_rad: Vec<f64>,
    pub amplitude_scales: Vec<f64>,
    pub max_boundary_jump_before: f64,
    pub max_boundary_jump_after: f64,
    pub spectrum_real: Option<Vec<f64>>,
}

/// Stitch `PSYCHE` / Zangger–Sterk (`ZS`) pure-shift $t_1$ interferogram chunks with boundary
/// phase/amplitude healing and linear cross-fading to collapse coupled multiplets into singlets.
pub fn stitch_pureshift_chunks(
    chunks: &[Vec<Complex64>],
    config: &PureShiftStitchConfig,
) -> Result<PureShiftStitchResult, NmrDspError> {
    if chunks.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "chunks" });
    }
    for (idx, c) in chunks.iter().enumerate() {
        if c.is_empty() {
            return Err(NmrDspError::EmptyInput { what: "pureshift chunk" });
        }
        if config.overlap_points >= c.len() {
            return Err(inv_param("overlap_points", format!("chunk {idx} len {} <= overlap {}", c.len(), config.overlap_points)));
        }
    }

    let ov = config.overlap_points;
    let mut stitched = chunks[0].clone();
    let (mut phase_corrs, mut amp_scales) = (vec![0.0], vec![1.0]);
    let (mut max_jump_before, mut max_jump_after) = (0.0_f64, 0.0_f64);
    let (amp_lo, amp_hi) = config.amplitude_clamp;

    for chunk in &chunks[1..] {
        let prev_len = stitched.len();
        let g = if ov > 0 {
            let (tail, head) = (&stitched[(prev_len - ov)..prev_len], &chunk[..ov]);
            let (mut num, mut den, mut raw_err) = (Complex64::new(0.0, 0.0), 0.0_f64, 0.0_f64);
            for (&a, &b) in tail.iter().zip(head.iter()) {
                num += a * b.conj();
                den += b.norm_sqr();
                raw_err = raw_err.max((a - b).norm());
            }
            max_jump_before = max_jump_before.max(raw_err);
            if den > 1e-24 { num / den } else { Complex64::new(1.0, 0.0) }
        } else {
            let a_last = stitched[prev_len - 1];
            let a_pred = if prev_len >= 2 && stitched[prev_len - 2].norm() > 1e-18 {
                let ratio = a_last / stitched[prev_len - 2];
                a_last * Complex64::from_polar(ratio.norm().min(1.05), ratio.arg())
            } else {
                a_last
            };
            max_jump_before = max_jump_before.max((a_pred - chunk[0]).norm());
            if chunk[0].norm_sqr() > 1e-24 { a_pred / chunk[0] } else { Complex64::new(1.0, 0.0) }
        };

        let dphi = if config.heal_phase { g.arg() } else { 0.0 };
        let scale = if config.heal_amplitude { g.norm().clamp(amp_lo, amp_hi) } else { 1.0 };
        let factor = Complex64::from_polar(scale, dphi);
        phase_corrs.push(dphi);
        amp_scales.push(scale);

        if ov > 0 {
            let start = prev_len - ov;
            for (k, &b_raw) in chunk[..ov].iter().enumerate() {
                let w = ((k + 1) as f64) / ((ov + 1) as f64);
                let (a, b_healed) = (stitched[start + k], b_raw * factor);
                max_jump_after = max_jump_after.max((a - b_healed).norm());
                stitched[start + k] = a * (1.0 - w) + b_healed * w;
            }
            stitched.extend(chunk[ov..].iter().map(|&z| z * factor));
        } else {
            max_jump_after = max_jump_after.max((stitched[prev_len - 1] - chunk[0] * factor).norm());
            stitched.extend(chunk.iter().map(|&z| z * factor));
        }
    }

    let spectrum_real = if let Some(si) = config.zero_fill_size {
        if si == 0 {
            return Err(inv_param("zero_fill_size", "FFT size must be positive"));
        }
        let mut fid_proc = stitched.clone();
        if config.apply_first_point_half {
            apply_first_point_scale(&mut fid_proc, 0.5);
        }
        if let (Some(lb_hz), Some(sw_hz)) = (config.em_lb_hz, config.sw_hz)
            && lb_hz > 0.0
            && sw_hz > 0.0
        {
            apply_apodization(&mut fid_proc, sw_hz, Apodization::Em { lb_hz });
        }
        Some(fft_descending_real(&fid_proc, si))
    } else {
        None
    };

    Ok(PureShiftStitchResult {
        stitched_fid: stitched, phase_corrections_rad: phase_corrs, amplitude_scales: amp_scales,
        max_boundary_jump_before: max_jump_before, max_boundary_jump_after: max_jump_after, spectrum_real,
    })
}

// ============================================================================
// 5. Wide-Sweep Organometallic Hydride / Paramagnetic Helper (-80..+200 ppm)
// ============================================================================

/// Chemical-shift regime classification for wide-sweep organometallic / paramagnetic NMR.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WideSweepRegion {
    TransitionMetalHydride,
    DiamagneticStandard,
    DownfieldParamagnetic,
}

impl WideSweepRegion {
    /// Classify a chemical shift (ppm) without clipping to `0..14 ppm`.
    #[must_use]
    pub fn classify(ppm: f64) -> Self {
        if ppm < -1.0 { Self::TransitionMetalHydride } else if ppm <= 15.0 { Self::DiamagneticStandard } else { Self::DownfieldParamagnetic }
    }
}

/// Configuration for [`analyze_wide_sweep_1d`] (defaults cover `-80..+200 ppm` unclipped).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WideSweepConfig {
    pub ppm_min: f64,
    pub ppm_max: f64,
    pub snr_threshold: f64,
    pub min_rel_height: f64,
    pub min_peak_separation_ppm: f64,
}

impl Default for WideSweepConfig {
    fn default() -> Self {
        Self { ppm_min: -80.0, ppm_max: 200.0, snr_threshold: 6.0, min_rel_height: 0.02, min_peak_separation_ppm: 0.25 }
    }
}

/// A detected resonance across an unclipped wide-sweep spectrum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WideSweepPeak {
    pub index: usize,
    pub ppm: f64,
    pub hz: f64,
    pub intensity: f64,
    pub snr: f64,
    pub estimated_fwhm_hz: f64,
    pub region: WideSweepRegion,
}

/// Output of [`analyze_wide_sweep_1d`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WideSweepResult {
    pub ppm_bounds_observed: (f64, f64),
    pub noise_sigma: f64,
    pub peaks: Vec<WideSweepPeak>,
    pub hydride_peaks: Vec<WideSweepPeak>,
    pub paramagnetic_peaks: Vec<WideSweepPeak>,
}

/// Detect and classify peaks across an unclipped wide-sweep (`-80..+200 ppm`) 1D spectrum.
pub fn analyze_wide_sweep_1d(
    ppm_axis: &[f64],
    spectrum: &[f64],
    sf_mhz: f64,
    config: &WideSweepConfig,
) -> Result<WideSweepResult, NmrDspError> {
    validate_axis_and_spectrum(ppm_axis, spectrum, "wide_sweep_1d")?;
    if !sf_mhz.is_finite() || sf_mhz <= 0.0 {
        return Err(inv_param("sf_mhz", "spectrometer frequency must be finite and positive"));
    }
    let n = spectrum.len();
    let p_min_obs = ppm_axis.iter().copied().fold(f64::INFINITY, f64::min);
    let p_max_obs = ppm_axis.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let dppm = ((p_max_obs - p_min_obs) / ((n - 1) as f64)).max(1e-9);

    let sigma = stride4_mad_sigma(spectrum);
    let max_val = spectrum.iter().copied().fold(0.0_f64, f64::max);
    let eff_sigma = sigma.max(max_val * 1e-6).max(1e-18);
    let height_cut = (config.snr_threshold * eff_sigma).max(config.min_rel_height * max_val);
    let prom_rad = ((2.0 / dppm).ceil() as usize).clamp(4, n / 8);

    let mut raw_peaks: Vec<(usize, f64)> = (1..(n - 1))
        .filter_map(|i| {
            let (p, y) = (ppm_axis[i], spectrum[i]);
            if p < config.ppm_min || p > config.ppm_max || y < height_cut || !(y >= spectrum[i - 1] && y > spectrum[i + 1]) {
                return None;
            }
            let l_min = spectrum[i.saturating_sub(prom_rad)..i].iter().copied().fold(y, f64::min);
            let r_min = spectrum[(i + 1)..=(i + prom_rad).min(n - 1)].iter().copied().fold(y, f64::min);
            let prom = y - l_min.max(r_min).max(0.0);
            (prom >= 0.5 * height_cut).then_some((i, y))
        })
        .collect();

    raw_peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut kept: Vec<usize> = Vec::new();
    for (idx, _) in raw_peaks {
        let p = ppm_axis[idx];
        if !kept.iter().any(|&k| (ppm_axis[k] - p).abs() < config.min_peak_separation_ppm) {
            kept.push(idx);
        }
    }

    let mut peaks: Vec<WideSweepPeak> = kept
        .into_iter()
        .map(|idx| {
            let (y0, y1, y2) = (spectrum[idx - 1], spectrum[idx], spectrum[idx + 1]);
            let denom = y0 - 2.0 * y1 + y2;
            let delta = if denom.abs() > 1e-24 { (0.5 * (y0 - y2) / denom).clamp(-0.5, 0.5) } else { 0.0 };
            let ppm = ppm_axis[idx] + delta * 0.5 * (ppm_axis[idx + 1] - ppm_axis[idx - 1]);
            let intensity = (y1 - 0.25 * (y0 - y2) * delta).max(y1);
            let half_max = 0.5 * y1;
            let (mut left, mut right) = (idx, idx);
            while left > 0 && spectrum[left] > half_max {
                left -= 1;
            }
            while right + 1 < n && spectrum[right] > half_max {
                right += 1;
            }
            WideSweepPeak {
                index: idx, ppm, hz: ppm * sf_mhz, intensity, snr: intensity / eff_sigma,
                estimated_fwhm_hz: ((right - left).max(1) as f64) * dppm * sf_mhz,
                region: WideSweepRegion::classify(ppm),
            }
        })
        .collect();

    peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
    let hydride_peaks = peaks.iter().filter(|p| p.region == WideSweepRegion::TransitionMetalHydride).cloned().collect();
    let paramagnetic_peaks = peaks.iter().filter(|p| p.region == WideSweepRegion::DownfieldParamagnetic).cloned().collect();
    Ok(WideSweepResult { ppm_bounds_observed: (p_min_obs, p_max_obs), noise_sigma: sigma, peaks, hydride_peaks, paramagnetic_peaks })
}

/// End-to-end wide-sweep FID processing (`first-point half -> EM -> FFT -> unclipped ppm axis -> peaks`).
pub fn process_wide_sweep_fid_1d(
    fid: &[Complex64],
    sw_hz: f64,
    sf_mhz: f64,
    carrier_ppm: f64,
    zero_fill_size: usize,
    lb_hz: f64,
    config: &WideSweepConfig,
) -> Result<(Vec<f64>, Vec<f64>, WideSweepResult), NmrDspError> {
    if fid.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "fid" });
    }
    if !sw_hz.is_finite() || sw_hz <= 0.0 || !sf_mhz.is_finite() || sf_mhz <= 0.0 {
        return Err(inv_param("sw_hz / sf_mhz", "sweep width and spectrometer frequency must be positive"));
    }
    let si = zero_fill_size.max(fid.len()).next_power_of_two();
    let mut proc_fid = fid.to_vec();
    apply_first_point_scale(&mut proc_fid, 0.5);
    if lb_hz > 0.0 {
        apply_apodization(&mut proc_fid, sw_hz, Apodization::Em { lb_hz });
    }
    let spectrum = fft_descending_real(&proc_fid, si);
    let dppm = (sw_hz / sf_mhz) / (si as f64);
    let half_n = (si / 2) as f64;
    let ppm_axis: Vec<f64> = (0..si).map(|k| carrier_ppm + (half_n - (k as f64)) * dppm).collect();
    let analysis = analyze_wide_sweep_1d(&ppm_axis, &spectrum, sf_mhz, config)?;
    Ok((ppm_axis, spectrum, analysis))
}

// ============================================================================
// Shared internal helpers
// ============================================================================

fn fft_descending_real(fid: &[Complex64], si: usize) -> Vec<f64> {
    let mut buf = zero_fill_to(fid, si);
    let mut fft = FftCache::new();
    fft.inverse_unnormalized(&mut buf);
    fftshift(&mut buf);
    buf.into_iter().map(|z| z.re).collect()
}

fn validate_axis_and_spectrum(axis: &[f64], spectrum: &[f64], stage: &'static str) -> Result<(), NmrDspError> {
    if axis.is_empty() || spectrum.is_empty() {
        return Err(NmrDspError::EmptyInput { what: stage });
    }
    if axis.len() != spectrum.len() {
        return Err(inv_param(stage, format!("axis len {} != spectrum len {}", axis.len(), spectrum.len())));
    }
    if axis.len() < 4 {
        return Err(inv_param(stage, "at least 4 spectral points are required"));
    }
    Ok(())
}

fn integrate_window_ppm(ppm_axis: &[f64], spectrum: &[f64], center_ppm: f64, half_width_ppm: f64) -> f64 {
    integrate_range_ppm(ppm_axis, spectrum, center_ppm - half_width_ppm, center_ppm + half_width_ppm)
}

fn integrate_range_ppm(ppm_axis: &[f64], spectrum: &[f64], lo_ppm: f64, hi_ppm: f64) -> f64 {
    let mut sum = 0.0_f64;
    for i in 0..(ppm_axis.len() - 1) {
        let mid = 0.5 * (ppm_axis[i] + ppm_axis[i + 1]);
        if mid >= lo_ppm && mid <= hi_ppm {
            sum += 0.5 * (spectrum[i] + spectrum[i + 1]) * (ppm_axis[i + 1] - ppm_axis[i]).abs();
        }
    }
    sum
}

fn integrate_index_span(ppm_axis: &[f64], spectrum: &[f64], lo_i: usize, hi_i: usize) -> f64 {
    (lo_i..hi_i)
        .map(|i| 0.5 * (spectrum[i] + spectrum[i + 1]) * (ppm_axis[i + 1] - ppm_axis[i]).abs())
        .sum()
}

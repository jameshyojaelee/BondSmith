//! One-dimensional peak line-shape deconvolution by bounded nonlinear least squares.
//!
//! Resolves overlapping absorption-mode resonances inside a chemical-shift region into a sum
//! of Lorentzian, Gaussian, or pseudo-Voigt components:
//!
//! 1. **Seeding**: prominent maxima of the spectrum and of its smoothed negative second
//!    derivative `-d^2y/dx^2` (Savitzky & Golay, *Anal. Chem.* 1964, 36, 1627) over a dyadic
//!    range of filter widths, so shoulders that never form a maximum of their own are found.
//! 2. **Fitting**: damped least squares (Levenberg 1944; Marquardt 1963) with an exact
//!    analytical Jacobian, an `LDL^T` normal-equation solve, and box constraints enforced by
//!    freezing parameters whose descent direction points out of bounds.
//!
//! The model has no baseline term. Input must be phased, baseline-corrected, and positive;
//! negate the spectrum first to fit inverted (phase-edited) resonances.

use std::f64::consts::{LN_2, PI};

use serde::{Deserialize, Serialize};

/// Hard upper limit on the number of components fitted in one region.
pub const MAX_DECONV_PEAKS: usize = 32;

/// Smallest half-width at half-maximum, in samples (`FWHM >= 1` sample).
const MIN_GAMMA_SAMPLES: f64 = 0.5;
/// Noise floor relative to the tallest sample. Keeps rounding and integer quantization in
/// noise-free data from seeding components.
const REL_NOISE_FLOOR: f64 = 1e-6;
/// Minimum prominence of a seed, in units of the noise of the trace it was found in.
const MIN_SEED_PROMINENCE: f64 = 6.0;
/// Half-widths beyond which a component is left out of the curvature matrix `J^T J`. The
/// gradient and residual always use every sample, so the fitted minimum is unaffected.
const HESSIAN_SUPPORT: f64 = 64.0;
/// Relative cost reduction below which the optimizer stops.
const COST_TOLERANCE: f64 = 1e-10;
/// Relative parameter change below which the optimizer stops.
const STEP_TOLERANCE: f64 = 1e-10;
/// Residual-to-signal energy ratio treated as an exact fit.
const EXACT_FIT: f64 = 1e-24;
/// Largest residual/Jacobian-column cosine accepted as stationary when no downhill step exists.
const STATIONARY_COSINE: f64 = 1e-6;
/// Upper bound on normalized peak amplitude relative to the tallest sample in the region.
/// Prevents runaway amplitudes inside multi-sample NaN gaps or sparse non-uniform axes.
const MAX_NORMALIZED_AMP: f64 = 32.0;
/// Damping increases tried per iteration before giving up on a downhill step.
const MAX_DAMPING_TRIES: usize = 24;

/// Analytical line shape used for every component of a fit.
///
/// `gamma` is the half-width at half-maximum, so `FWHM = 2 * gamma` for all three shapes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LineShapeModel {
    /// `A / (1 + ((x - x0) / gamma)^2)`, area `pi * A * gamma`.
    Lorentzian,
    /// `A * exp(-ln(2) * ((x - x0) / gamma)^2)`, area `A * gamma * sqrt(pi / ln(2))`.
    Gaussian,
    /// `eta * Lorentzian + (1 - eta) * Gaussian` with one fitted `eta` in `[0, 1]` per peak.
    #[default]
    PseudoVoigt,
}

impl LineShapeModel {
    /// Free parameters per component.
    const fn params_per_peak(self) -> usize {
        match self {
            Self::Lorentzian | Self::Gaussian => 3,
            Self::PseudoVoigt => 4,
        }
    }

    /// Starting mixing fraction (exact and fixed for the two pure shapes).
    const fn initial_eta(self) -> f64 {
        match self {
            Self::Lorentzian => 1.0,
            Self::Gaussian => 0.0,
            Self::PseudoVoigt => 0.5,
        }
    }
}

/// Configuration for [`deconvolve_region`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeconvConfig {
    /// Line shape fitted to every component.
    pub model: LineShapeModel,
    /// Maximum number of components, capped at [`MAX_DECONV_PEAKS`]. The strongest seeds win.
    pub max_peaks: usize,
    /// Minimum component height in units of the robust noise estimate.
    pub min_snr: f64,
    /// Maximum optimizer iterations, summed over the initial fit and any refit after pruning.
    pub max_iterations: usize,
    /// Observe frequency (MHz) used only for `fwhm_hz`. The default `0.0` means unknown and
    /// yields `fwhm_hz = 0.0`.
    pub sfo1_mhz: f64,
}

impl Default for DeconvConfig {
    fn default() -> Self {
        Self {
            model: LineShapeModel::default(),
            max_peaks: MAX_DECONV_PEAKS,
            min_snr: 5.0,
            max_iterations: 60,
            sfo1_mhz: 0.0,
        }
    }
}

impl DeconvConfig {
    /// Default configuration for a line shape and observe frequency (MHz).
    #[must_use]
    pub fn new(model: LineShapeModel, sfo1_mhz: f64) -> Self {
        Self { model, sfo1_mhz, ..Self::default() }
    }
}

/// One fitted component.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DeconvPeak {
    /// Center chemical shift (ppm).
    pub center_ppm: f64,
    /// Peak height, in input intensity units.
    pub amplitude: f64,
    /// Full width at half maximum (ppm).
    pub fwhm_ppm: f64,
    /// Full width at half maximum (Hz), or `0.0` without a valid observe frequency.
    pub fwhm_hz: f64,
    /// Lorentzian fraction: `1.0` for a Lorentzian and `0.0` for a Gaussian component.
    pub eta: f64,
    /// Exact area of the component over the whole axis (`intensity * ppm`), including tails
    /// outside the fitted region.
    pub analytical_area: f64,
    /// Share of the summed component area (percent).
    pub relative_area_pct: f64,
}

/// Result of [`deconvolve_region`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeconvResult {
    /// Fitted components in descending `center_ppm` order (left to right as displayed).
    pub components: Vec<DeconvPeak>,
    /// Sum of all components at every in-region sample, in input order.
    ///
    /// Entry `i` belongs to the `i`-th sample whose `ppm_axis` value lies inside the inclusive
    /// region, not to `ppm_axis[i]`.
    pub fitted_curve: Vec<f64>,
    /// `spectrum - fitted_curve` on the same samples. Non-finite input samples are excluded
    /// from the fit and all statistics, and report `0.0` here.
    pub residual: Vec<f64>,
    /// Root-mean-square residual over the finite in-region samples.
    pub residual_rms: f64,
    /// Coefficient of determination over the finite in-region samples (`0.0` for constant data).
    pub r_squared: f64,
    /// Optimizer iterations performed.
    pub iterations: usize,
    /// Whether the optimizer met a convergence criterion within the iteration budget. Always
    /// `false` when no component was found.
    pub converged: bool,
}

/// Result of subtracting deconvolved solvent or impurity components within exclusion windows.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeconvSubtractionResult {
    /// Input spectrum after subtracting [`Self::subtracted_curve`], preserving non-finite samples.
    pub cleaned_spectrum: Vec<f64>,
    /// Analytical sum of [`Self::subtracted_components`] evaluated on `ppm_axis`.
    pub subtracted_curve: Vec<f64>,
    /// Components whose `center_ppm` did not fall inside any exclusion window, in descending
    /// `center_ppm` order, with `relative_area_pct` renormalized to the retained set.
    pub retained_components: Vec<DeconvPeak>,
    /// Components whose `center_ppm` fell inside at least one exclusion window, in descending
    /// `center_ppm` order, with `relative_area_pct` renormalized to the subtracted set.
    pub subtracted_components: Vec<DeconvPeak>,
}

/// Evaluate the sum of `components` at every value of `ppm_axis`.
///
/// Components with non-finite parameters or a non-positive width contribute nothing. Non-finite
/// entries of `ppm_axis` evaluate to `0.0`.
#[must_use]
pub fn evaluate_deconv_curve(ppm_axis: &[f64], components: &[DeconvPeak]) -> Vec<f64> {
    let peaks: Vec<Peak> = components
        .iter()
        .map(|c| Peak {
            amp: c.amplitude,
            center: c.center_ppm,
            gamma: 0.5 * c.fwhm_ppm,
            eta: c.eta,
        })
        .filter(|p| p.as_array().iter().all(|v| v.is_finite()) && p.gamma > 0.0)
        .collect();
    ppm_axis
        .iter()
        .map(|&x| if x.is_finite() { peaks.iter().map(|p| p.value(x)).sum() } else { 0.0 })
        .collect()
}

/// Subtract the analytical sum of `components` from `spectrum` on `ppm_axis`.
///
/// Output length is `ppm_axis.len().min(spectrum.len())`. Non-finite intensity samples are
/// preserved unchanged, and non-finite axis values subtract `0.0`.
#[must_use]
pub fn subtract_deconv_components(
    ppm_axis: &[f64],
    spectrum: &[f64],
    components: &[DeconvPeak],
) -> Vec<f64> {
    let n = ppm_axis.len().min(spectrum.len());
    let subtracted = evaluate_deconv_curve(&ppm_axis[..n], components);
    spectrum[..n]
        .iter()
        .zip(subtracted)
        .map(|(&y, s)| if y.is_finite() { y - s } else { y })
        .collect()
}

/// Partition `components` by inclusive chemical-shift `exclusion_windows` (such as solvent or
/// trace-impurity windows) and subtract the matched components from `spectrum`.
///
/// Window endpoints may be given in either order; windows containing `NaN` are ignored.
/// Output vectors have length `ppm_axis.len().min(spectrum.len())`.
#[must_use]
pub fn subtract_components_in_windows(
    ppm_axis: &[f64],
    spectrum: &[f64],
    components: &[DeconvPeak],
    exclusion_windows: &[(f64, f64)],
) -> DeconvSubtractionResult {
    let mut retained_components = Vec::new();
    let mut subtracted_components = Vec::new();
    for &c in components {
        if in_any_window(c.center_ppm, exclusion_windows) {
            subtracted_components.push(c);
        } else {
            retained_components.push(c);
        }
    }
    renormalize_relative_areas(&mut retained_components);
    renormalize_relative_areas(&mut subtracted_components);

    let n = ppm_axis.len().min(spectrum.len());
    let subtracted_curve = evaluate_deconv_curve(&ppm_axis[..n], &subtracted_components);
    let cleaned_spectrum = spectrum[..n]
        .iter()
        .zip(&subtracted_curve)
        .map(|(&y, &s)| if y.is_finite() { y - s } else { y })
        .collect();

    DeconvSubtractionResult {
        cleaned_spectrum,
        subtracted_curve,
        retained_components,
        subtracted_components,
    }
}

/// Detect contiguous active chemical-shift regions `(low_ppm, high_ppm)` above `min_snr` times
/// the robust spectrum noise estimate, padded by `pad_ppm` and merged when overlapping.
///
/// Useful for scoping bounded line-shape deconvolution to signal-bearing windows without
/// fitting empty baseline. Never panics and ignores non-finite samples.
#[must_use]
pub fn detect_active_signal_regions(
    ppm_axis: &[f64],
    spectrum: &[f64],
    min_snr: f64,
    pad_ppm: f64,
) -> Vec<(f64, f64)> {
    let n = ppm_axis.len().min(spectrum.len());
    if n < 4 {
        return Vec::new();
    }
    let scale = max_abs(&spectrum[..n]);
    if !(scale.is_normal() && scale > 0.0) {
        return Vec::new();
    }
    let norm_trace: Vec<f64> = spectrum[..n]
        .iter()
        .filter(|y| y.is_finite())
        .map(|y| y / scale)
        .collect();
    let sigma_norm = robust_noise(&norm_trace)
        .filter(|s| s.is_finite() && *s >= 0.0)
        .unwrap_or(REL_NOISE_FLOOR)
        .max(REL_NOISE_FLOOR);
    let snr_mult = if min_snr.is_finite() { min_snr.max(1.0) } else { 5.0 };
    let thresh = (snr_mult * sigma_norm * scale).max(scale * 1e-4);
    let pad = if pad_ppm.is_finite() && pad_ppm >= 0.0 {
        pad_ppm
    } else {
        0.0
    };

    let mut raw_windows: Vec<(f64, f64)> = Vec::new();
    let mut cur_lo = f64::INFINITY;
    let mut cur_hi = f64::NEG_INFINITY;
    let mut in_run = false;

    for i in 0..n {
        let x = ppm_axis[i];
        let y = spectrum[i];
        if x.is_finite() && y.is_finite() && y >= thresh {
            cur_lo = cur_lo.min(x);
            cur_hi = cur_hi.max(x);
            in_run = true;
        } else if in_run {
            raw_windows.push((cur_lo - pad, cur_hi + pad));
            cur_lo = f64::INFINITY;
            cur_hi = f64::NEG_INFINITY;
            in_run = false;
        }
    }
    if in_run {
        raw_windows.push((cur_lo - pad, cur_hi + pad));
    }
    if raw_windows.is_empty() {
        return Vec::new();
    }

    raw_windows.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged: Vec<(f64, f64)> = Vec::with_capacity(raw_windows.len());
    for (lo, hi) in raw_windows {
        if !lo.is_finite() || !hi.is_finite() {
            continue;
        }
        if let Some(last) = merged.last_mut()
            && lo <= last.1
        {
            last.1 = last.1.max(hi);
            continue;
        }
        merged.push((lo, hi));
    }
    merged
}

fn in_any_window(ppm: f64, windows: &[(f64, f64)]) -> bool {
    if !ppm.is_finite() {
        return false;
    }
    windows.iter().any(|&(a, b)| {
        if a.is_nan() || b.is_nan() {
            return false;
        }
        let (lo, hi) = (a.min(b), a.max(b));
        ppm >= lo && ppm <= hi
    })
}

fn renormalize_relative_areas(components: &mut [DeconvPeak]) {
    components.sort_by(|a, b| b.center_ppm.total_cmp(&a.center_ppm));
    // Normalize by max_area before summing so neither `sum` nor `100.0 * area` can overflow f64.
    let max_area: f64 = components
        .iter()
        .map(|c| c.analytical_area)
        .filter(|a| a.is_finite() && *a > 0.0)
        .fold(0.0_f64, f64::max);
    if max_area <= 0.0 {
        for c in components {
            c.relative_area_pct = 0.0;
        }
        return;
    }
    let scaled_total: f64 = components
        .iter()
        .map(|c| {
            if c.analytical_area.is_finite() && c.analytical_area > 0.0 {
                c.analytical_area / max_area
            } else {
                0.0
            }
        })
        .sum();
    for c in components {
        c.relative_area_pct = if scaled_total > 0.0
            && c.analytical_area.is_finite()
            && c.analytical_area > 0.0
        {
            100.0 * ((c.analytical_area / max_area) / scaled_total)
        } else {
            0.0
        };
    }
}

/// Resolve the peaks of `spectrum` inside `region` into analytical line-shape components.
///
/// `region` is inclusive and may be given in either order, as may `ppm_axis`. The noise level is
/// estimated from the whole `spectrum`, so pass the full trace rather than a slice cropped to
/// the signal.
///
/// Never panics. Input without a detectable peak (flat, too short, all non-finite, or an empty
/// region) returns no components.
#[must_use]
pub fn deconvolve_region(
    ppm_axis: &[f64],
    spectrum: &[f64],
    region: (f64, f64),
    config: &DeconvConfig,
) -> DeconvResult {
    if region.0.is_nan() || region.1.is_nan() {
        return summarize(&[], &[], Fit::default(), config.sfo1_mhz);
    }
    let (lo, hi) = (region.0.min(region.1), region.0.max(region.1));
    let (axis, raw): (Vec<f64>, Vec<f64>) = ppm_axis
        .iter()
        .zip(spectrum)
        .filter(|&(&x, _)| x.is_finite() && x >= lo && x <= hi)
        .unzip();

    let mut samples: Vec<(f64, f64)> =
        axis.iter().copied().zip(raw.iter().copied()).filter(|(_, y)| y.is_finite()).collect();
    samples.sort_by(|a, b| a.0.total_cmp(&b.0));

    let fit = Samples::normalize(&samples).and_then(|s| {
        let sigma = NoiseProfile::estimate(spectrum, s.y_scale)?;
        s.fit(&sigma, config)
    });
    summarize(&axis, &raw, fit.unwrap_or_default(), config.sfo1_mhz)
}

/// Assemble the public result from fitted components in input units.
fn summarize(axis: &[f64], raw: &[f64], fit: Fit, sfo1_mhz: f64) -> DeconvResult {
    let Fit { peaks, iterations, mut converged } = fit;
    let mhz = if sfo1_mhz.is_finite() && sfo1_mhz > 0.0 { sfo1_mhz } else { 0.0 };
    let mut components: Vec<DeconvPeak> = peaks
        .iter()
        .filter_map(|p| {
            let fwhm_ppm = 2.0 * p.gamma;
            let area = p.area();
            if !(p.center.is_finite()
                && p.amp.is_finite()
                && p.amp > 0.0
                && fwhm_ppm.is_finite()
                && fwhm_ppm > 0.0
                && p.eta.is_finite()
                && (0.0..=1.0).contains(&p.eta)
                && area.is_finite()
                && area > 0.0)
            {
                return None;
            }
            let fwhm_hz_raw = fwhm_ppm * mhz;
            let fwhm_hz = if fwhm_hz_raw.is_finite() { fwhm_hz_raw } else { 0.0 };
            Some(DeconvPeak {
                center_ppm: p.center,
                amplitude: p.amp,
                fwhm_ppm,
                fwhm_hz,
                eta: p.eta,
                analytical_area: area,
                relative_area_pct: 0.0,
            })
        })
        .collect();
    renormalize_relative_areas(&mut components);
    if components.is_empty() {
        converged = false;
    }

    // Statistics are accumulated relative to the tallest sample using `(y / scale) - (f / scale)`
    // so neither `y - f` nor squares can overflow at extreme (`~1e308`) intensities.
    let scale = max_abs(raw);
    let count = raw.iter().filter(|y| y.is_finite()).count();
    let compute_stats = |fitted: &[f64]| -> (f64, f64) {
        let (mut rms, mut r2) = (0.0, 0.0);
        if scale > 0.0 && count > 0 {
            let finite = || raw.iter().filter(|y| y.is_finite()).map(|&y| y / scale);
            let mean = finite().sum::<f64>() / count as f64;
            let tss: f64 = finite().map(|y| (y - mean).powi(2)).sum();
            let rss: f64 = raw
                .iter()
                .zip(fitted)
                .filter(|&(&y, _)| y.is_finite())
                .map(|(&y, &f)| (y / scale - f / scale).powi(2))
                .sum();
            rms = scale * (rss / count as f64).sqrt();
            if tss > f64::EPSILON * f64::EPSILON * count as f64 {
                r2 = 1.0 - rss / tss;
            }
        }
        (rms, r2)
    };

    let mut fitted_curve = evaluate_deconv_curve(axis, &components);
    let mut residual: Vec<f64> = raw
        .iter()
        .zip(&fitted_curve)
        .map(|(&y, &f)| if y.is_finite() { y - f } else { 0.0 })
        .collect();
    let (mut residual_rms, mut r_squared) = compute_stats(&fitted_curve);

    // Drop any fit whose curve, residual, RMS, or R^2 overflows f64 instead of emitting ±Inf/NaN.
    if !fitted_curve.iter().all(|v| v.is_finite())
        || !residual.iter().all(|v| v.is_finite())
        || !residual_rms.is_finite()
        || !r_squared.is_finite()
    {
        components.clear();
        converged = false;
        fitted_curve = vec![0.0; axis.len()];
        residual = raw.iter().map(|&y| if y.is_finite() { y } else { 0.0 }).collect();
        let (fallback_rms, fallback_r2) = compute_stats(&fitted_curve);
        residual_rms = if fallback_rms.is_finite() { fallback_rms } else { scale };
        r_squared = if fallback_r2.is_finite() { fallback_r2 } else { 0.0 };
    }

    DeconvResult {
        components,
        fitted_curve,
        residual,
        residual_rms,
        r_squared,
        iterations,
        converged,
    }
}

/// Largest finite magnitude in `v` (`0.0` when there is none).
fn max_abs(v: &[f64]) -> f64 {
    v.iter().filter(|x| x.is_finite()).fold(0.0, |m, x| m.max(x.abs()))
}

/// Parameters of one component.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Peak {
    amp: f64,
    center: f64,
    gamma: f64,
    eta: f64,
}

impl Peak {
    fn as_array(&self) -> [f64; 4] {
        [self.amp, self.center, self.gamma, self.eta]
    }

    fn from_array([amp, center, gamma, eta]: [f64; 4]) -> Self {
        Self { amp, center, gamma, eta }
    }

    /// Unit-height Lorentzian and Gaussian at `x`, with the reduced offset `u`.
    fn unit_shapes(&self, x: f64) -> (f64, f64, f64) {
        let u = (x - self.center) / self.gamma;
        (u, 1.0 / (1.0 + u * u), (-LN_2 * u * u).exp())
    }

    fn value(&self, x: f64) -> f64 {
        let (_, l, g) = self.unit_shapes(x);
        self.amp * (self.eta * l + (1.0 - self.eta) * g)
    }

    /// Reduced offset, value, and exact partials `[d/dA, d/dx0, d/dgamma, d/deta]` at `x`.
    fn partials(&self, x: f64) -> (f64, f64, [f64; 4]) {
        let (u, l, g) = self.unit_shapes(x);
        let shape = self.eta * l + (1.0 - self.eta) * g;
        // `l * l * u` rather than `u * l * l` stays finite for arbitrarily large `u`.
        let slope = -2.0 * (self.eta * (l * l * u) + (1.0 - self.eta) * LN_2 * (g * u));
        let d_center = -self.amp * slope / self.gamma;
        (u, self.amp * shape, [shape, d_center, d_center * u, self.amp * (l - g)])
    }

    fn area(&self) -> f64 {
        self.amp * self.gamma * (self.eta * PI + (1.0 - self.eta) * (PI / LN_2).sqrt())
    }
}

/// Outcome of the optimizer.
#[derive(Debug, Default)]
struct Fit {
    peaks: Vec<Peak>,
    iterations: usize,
    converged: bool,
}

/// Robust noise level of block-averaged copies of the spectrum, in normalized intensity units.
///
/// Zero-filled spectra have correlated noise that averaging suppresses more slowly than
/// `1 / sqrt(width)`, so the noise of each averaging width is measured rather than assumed.
#[derive(Debug)]
struct NoiseProfile {
    /// Noise standard deviation after averaging blocks of `2^i` samples.
    by_octave: Vec<f64>,
}

impl NoiseProfile {
    /// `None` when the noise level cannot be represented.
    fn estimate(spectrum: &[f64], y_scale: f64) -> Option<Self> {
        let spec_scale = max_abs(spectrum);
        if !(spec_scale.is_normal() && y_scale.is_normal()) {
            return None;
        }
        let scale_ratio = spec_scale / y_scale;
        if !scale_ratio.is_finite() {
            return None;
        }
        let mut trace: Vec<f64> =
            spectrum.iter().filter(|y| y.is_finite()).map(|y| y / spec_scale).collect();
        let raw_base = match robust_noise(&trace) {
            Some(s) if s.is_finite() => s,
            Some(_) => return None,
            None => 0.0,
        };
        let scaled_base = raw_base * scale_ratio;
        if !scaled_base.is_finite() {
            return None;
        }
        let base = scaled_base.max(REL_NOISE_FLOOR);
        let mut by_octave = vec![base];
        let mut width = 1.0_f64;
        while trace.len() >= 2 {
            trace = halve(&trace);
            width *= 2.0;
            // Signal leaks into the estimate as blocks widen. Bound it by uncorrelated noise
            // from below and by noise correlated over 4 samples (4x zero-filling) from above.
            let white = base / width.sqrt();
            let correlated = base.min(2.0 * white);
            by_octave.push(match robust_noise(&trace) {
                Some(s) if s.is_finite() && (s * scale_ratio).is_finite() => {
                    (s * scale_ratio).clamp(white, correlated)
                }
                _ => white,
            });
        }
        Some(Self { by_octave })
    }

    fn at(&self, octave: usize) -> f64 {
        self.by_octave.get(octave).or(self.by_octave.last()).copied().unwrap_or(REL_NOISE_FLOOR)
    }
}

/// Median-based noise estimate from first and second differences at a lag of 4 samples.
///
/// The lag avoids the neighbor correlation introduced by up to 4x zero-filling. Real signal only
/// ever inflates a difference, so the smaller of the two estimates is the better one.
fn robust_noise(v: &[f64]) -> Option<f64> {
    const LAG: usize = 4;
    let scaled_median = |mut d: Vec<f64>, norm: f64| {
        let mid = d.len() / 2;
        let (_, med, _) = d.select_nth_unstable_by(mid, f64::total_cmp);
        1.4826 * *med / norm
    };
    if v.len() < 4 * LAG {
        return None;
    }
    let first = v.windows(LAG + 1).map(|w| (w[LAG] - w[0]).abs()).collect();
    let second =
        v.windows(2 * LAG + 1).map(|w| (w[2 * LAG] - 2.0 * w[LAG] + w[0]).abs()).collect();
    Some(scaled_median(first, 2.0_f64.sqrt()).min(scaled_median(second, 6.0_f64.sqrt())))
}

/// Average adjacent pairs of samples (an odd last sample is dropped).
fn halve(v: &[f64]) -> Vec<f64> {
    v.as_chunks::<2>().0.iter().map(|c| 0.5 * (c[0] + c[1])).collect()
}

/// Quadratic Savitzky-Golay filters for the negative second derivative, with half-widths of
/// 2 and 3 samples: integer coefficients and their common divisor.
const CURVATURE_FILTERS: [(&[f64], f64); 2] =
    [(&[-2.0, 1.0, 2.0, 1.0, -2.0], 7.0), (&[-5.0, 0.0, 3.0, 4.0, 3.0, 0.0, -5.0], 42.0)];

/// A prominent maximum of a sampled trace.
#[derive(Debug, Clone, Copy)]
struct Maximum {
    index: usize,
    /// Inclusive range around `index` whose values are within the prominence threshold of the
    /// maximum, so noise alone could have put the maximum anywhere inside it.
    span: (usize, usize),
}

/// Interior maxima of `v` separated from any other reported maximum by a dip of at least
/// `prominence` on both sides.
fn prominent_maxima(v: &[f64], prominence: f64) -> Vec<Maximum> {
    let mut found = Vec::new();
    let (mut top, mut bottom) = (0, 0);
    let mut rising = true;
    for i in 1..v.len() {
        if rising {
            if v[i] > v[top] {
                top = i;
            } else if v[top] - v[i] >= prominence {
                if top > 0 {
                    let near = |j: &usize| v[top] - v[*j] < prominence;
                    let first = (0..top).rev().take_while(near).last().unwrap_or(top);
                    let last = (top + 1..v.len()).take_while(near).last().unwrap_or(top);
                    found.push(Maximum { index: top, span: (first, last) });
                }
                rising = false;
                bottom = i;
            }
        } else if v[i] < v[bottom] {
            bottom = i;
        } else if v[i] - v[bottom] >= prominence {
            rising = true;
            top = i;
        }
    }
    found
}

/// A candidate component in sample-index units.
#[derive(Debug, Clone, Copy)]
struct Seed {
    position: f64,
    height: f64,
    /// Half-width and own height from the local curvature, once a filter resolves it.
    curvature: Option<(f64, f64)>,
}

/// Locate candidate components in a normalized, uniformly indexed trace.
///
/// Works from fine to coarse averaging. Each scale contributes the maxima of the trace and of its
/// negative second derivative that stand out of the noise at that scale and do not coincide with
/// a feature already found at a finer one.
fn seed_peaks(y: &[f64], noise: &NoiseProfile, min_snr: f64, model: LineShapeModel) -> Vec<Seed> {
    let min_height = min_snr * noise.at(0);
    let mut seeds: Vec<Seed> = Vec::new();
    let mut trace = y.to_vec();
    let mut width = 1.0_f64;
    let mut octave = 0;
    while trace.len() >= 3 {
        let sigma = noise.at(octave);
        for m in prominent_maxima(&trace, MIN_SEED_PROMINENCE * sigma) {
            add_seed(&mut seeds, &trace, m, 0, 1.0, width, min_height);
        }
        for (coefficients, divisor) in CURVATURE_FILTERS {
            let reach = coefficients.len() / 2;
            let gain = coefficients.iter().map(|c| c * c).sum::<f64>().sqrt() / divisor;
            let threshold = MIN_SEED_PROMINENCE * sigma * gain;
            let curvature: Vec<f64> = trace
                .windows(coefficients.len())
                .map(|w| w.iter().zip(coefficients).map(|(a, c)| a * c).sum::<f64>() / divisor)
                .collect();
            for m in prominent_maxima(&curvature, threshold) {
                if curvature[m.index] >= threshold {
                    // Two peaks merge into one maximum midway between them when closer than
                    // about 1.15 filter half-widths, hence at most 0.6 from either one.
                    let blur = 0.75 * reach as f64 + 0.5;
                    add_seed(&mut seeds, &trace, m, reach, blur, width, min_height);
                }
            }
            for seed in seeds.iter_mut().filter(|s| s.curvature.is_none()) {
                seed.curvature =
                    width_from_curvature(&curvature, seed.position / width, reach, threshold, model)
                        .map(|(gamma, height)| (gamma * width, height.min(seed.height)));
            }
        }
        trace = halve(&trace);
        width *= 2.0;
        octave += 1;
    }
    seeds
}

/// Record maximum `m` unless it is too low or coincides with an existing seed. `offset` converts
/// indices of a filtered trace to indices of `trace`, whose blocks span `width` samples.
fn add_seed(
    seeds: &mut Vec<Seed>,
    trace: &[f64],
    m: Maximum,
    offset: usize,
    blur: f64,
    width: f64,
    min_height: f64,
) {
    let height = trace[m.index + offset];
    if height < min_height || height <= 0.0 {
        return;
    }
    // Block `i` covers samples `i * width ..= (i + 1) * width - 1`.
    let center_of = |i: f64| (i + 0.5) * width - 0.5;
    let center = (m.index + offset) as f64;
    let first = center_of(((m.span.0 + offset) as f64).min(center - blur));
    let last = center_of(((m.span.1 + offset) as f64).max(center + blur));
    if !seeds.iter().any(|s| s.position >= first && s.position <= last) {
        seeds.push(Seed { position: center_of(center), height, curvature: None });
    }
}

/// Half-width at half-maximum and height of the component at `position` from the inflection
/// points around it, in units of the filtered trace. `None` when the curvature there is below
/// `threshold`.
fn width_from_curvature(
    curvature: &[f64],
    position: f64,
    reach: usize,
    threshold: f64,
    model: LineShapeModel,
) -> Option<(f64, f64)> {
    let center = (position.max(0.0) as usize).checked_sub(reach)?;
    let peak = *curvature.get(center)?;
    if peak < threshold {
        return None;
    }
    // Use the average of both inflection offsets when they agree, and fall back to the
    // narrower side if the opposite side merged across a saddle into a neighbor.
    let left = (0..center).rev().position(|i| curvature[i] <= 0.0);
    let right = (center + 1..curvature.len()).position(|i| curvature[i] <= 0.0);
    let half_spacing = match (left, right) {
        (Some(l), Some(r)) => {
            let (lo, hi) = (l.min(r), l.max(r));
            if hi <= lo.saturating_mul(2).saturating_add(1) {
                0.5 * (lo + hi) as f64
            } else {
                lo as f64
            }
        }
        (Some(s), None) | (None, Some(s)) => s as f64,
        (None, None) => return None,
    } + 0.5;
    // Inflection offset and central curvature of the unit line shapes.
    let eta = model.initial_eta();
    let gamma = half_spacing * (eta * 3.0_f64.sqrt() + (1.0 - eta) * (2.0 * LN_2).sqrt());
    let unit_curvature = 2.0 * (eta + (1.0 - eta) * LN_2);
    Some((gamma, peak * gamma * gamma / unit_curvature))
}

/// Half-width at half-maximum of the trace around `position`, measured on its steeper side.
fn width_from_height(y: &[f64], position: f64) -> f64 {
    let center = (position.max(0.0) as usize).min(y.len().saturating_sub(1));
    let half = 0.5 * y.get(center).copied().unwrap_or(0.0);
    let left = (0..center).rev().position(|i| y[i] <= half);
    let right = (center + 1..y.len()).position(|i| y[i] <= half);
    let steps = left.into_iter().chain(right).min().unwrap_or(y.len() / 4);
    steps as f64 + 0.5
}

/// Finite in-region samples in ascending axis order, scaled so the mean sample spacing and the
/// tallest sample are both 1.
#[derive(Debug)]
struct Samples {
    t: Vec<f64>,
    y: Vec<f64>,
    x_origin: f64,
    x_scale: f64,
    y_scale: f64,
}

impl Samples {
    /// `None` when there are too few samples, no axis extent, or no signal.
    fn normalize(sorted: &[(f64, f64)]) -> Option<Self> {
        let (first, last) = (sorted.first()?.0, sorted.last()?.0);
        let x_scale = (last - first) / (sorted.len() - 1).max(1) as f64;
        let y_scale = sorted.iter().fold(0.0_f64, |m, s| m.max(s.1.abs()));
        if !(x_scale.is_normal() && y_scale.is_normal()) {
            return None;
        }
        Some(Self {
            t: sorted.iter().map(|s| (s.0 - first) / x_scale).collect(),
            y: sorted.iter().map(|s| s.1 / y_scale).collect(),
            x_origin: first,
            x_scale,
            y_scale,
        })
    }

    /// Seed, fit, and prune components. Returns them in input units.
    fn fit(&self, noise: &NoiseProfile, config: &DeconvConfig) -> Option<Fit> {
        let min_snr = if config.min_snr.is_nan() { 0.0 } else { config.min_snr.max(0.0) };
        let per_peak = config.model.params_per_peak();
        let limit =
            config.max_peaks.min(MAX_DECONV_PEAKS).min(self.t.len().saturating_sub(1) / per_peak);

        let mut peaks: Vec<Peak> = seed_peaks(&self.y, noise, min_snr, config.model)
            .iter()
            .map(|s| self.initial_peak(s, config.model))
            .collect();
        peaks.sort_by(|a, b| b.amp.total_cmp(&a.amp));
        peaks.truncate(limit);
        if peaks.is_empty() {
            return None;
        }
        self.initialize_amplitudes(&mut peaks);

        let extent = *self.t.last()?;
        let problem = LeastSquares {
            t: &self.t,
            y: &self.y,
            per_peak,
            lower: [0.0, 0.0, MIN_GAMMA_SAMPLES, 0.0],
            upper: [MAX_NORMALIZED_AMP, extent, extent.max(MIN_GAMMA_SAMPLES), 1.0],
        };
        let min_amp = min_snr * noise.at(0);
        let mut iterations = 0;
        let mut converged;

        // For pseudo-Voigt models, briefly fit `(amp, center, gamma)` with fixed `eta = 0.5`
        // before freeing `eta`. This prevents width/eta trade-offs from trapping closely
        // overlapping peaks in a broad-envelope + narrow-correction local minimum.
        if per_peak == 4 && config.max_iterations >= 8 {
            let warm_budget = (config.max_iterations / 3).min(12);
            let warm_problem = LeastSquares {
                t: problem.t,
                y: problem.y,
                per_peak: 3,
                lower: problem.lower,
                upper: problem.upper,
            };
            let (used, _) = warm_problem.minimize(&mut peaks, warm_budget);
            iterations += used;
        }

        loop {
            let used;
            (used, converged) = problem.minimize(&mut peaks, config.max_iterations - iterations);
            iterations += used;
            if iterations >= config.max_iterations || !prune(&mut peaks, min_amp) {
                break;
            }
        }
        peaks.retain_mut(|p| {
            p.amp *= self.y_scale;
            p.center = self.x_origin + p.center * self.x_scale;
            p.gamma *= self.x_scale;
            let fwhm = 2.0 * p.gamma;
            let area = p.area();
            p.amp.is_finite()
                && p.amp > 0.0
                && p.center.is_finite()
                && p.gamma.is_finite()
                && p.gamma > 0.0
                && fwhm.is_finite()
                && fwhm > 0.0
                && p.eta.is_finite()
                && (0.0..=1.0).contains(&p.eta)
                && area.is_finite()
                && area > 0.0
        });
        if peaks.is_empty() {
            return None;
        }
        Some(Fit { peaks, iterations, converged })
    }

    fn initial_peak(&self, seed: &Seed, model: LineShapeModel) -> Peak {
        let (gamma, amp) = seed
            .curvature
            .unwrap_or_else(|| (width_from_height(&self.y, seed.position), seed.height));
        // Interpolate the axis so gaps left by dropped samples do not shift the seed.
        let i = (seed.position as usize).min(self.t.len() - 1);
        let next = self.t.get(i + 1).copied().unwrap_or(self.t[i]);
        let center = self.t[i] + (seed.position - i as f64) * (next - self.t[i]);
        Peak { amp, center, gamma, eta: model.initial_eta() }
    }

    /// Solve a regularized linear least-squares problem for the initial amplitudes of `peaks`,
    /// holding their initial centers, widths, and mixing fractions fixed.
    fn initialize_amplitudes(&self, peaks: &mut [Peak]) {
        let p = peaks.len();
        if p == 0 {
            return;
        }
        let mut gram = vec![0.0; p * p];
        let mut rhs = vec![0.0; p];
        let mut basis = vec![0.0; p];
        for (&t, &y) in self.t.iter().zip(&self.y) {
            for (i, peak) in peaks.iter().enumerate() {
                let unit = Peak { amp: 1.0, ..*peak };
                basis[i] = unit.value(t);
            }
            for i in 0..p {
                let bi = basis[i];
                rhs[i] += bi * y;
                for j in 0..=i {
                    gram[i * p + j] += bi * basis[j];
                }
            }
        }
        for i in 0..p {
            let diag = gram[i * p + i];
            gram[i * p + i] = diag + 1e-4 * diag.max(1e-6);
        }
        if solve_ldlt(&mut gram, &mut rhs) {
            for (peak, &amp) in peaks.iter_mut().zip(&rhs) {
                if amp.is_finite() {
                    let floor = (0.1 * peak.amp).clamp(REL_NOISE_FLOOR, 1.5);
                    peak.amp = amp.clamp(floor, 1.5);
                }
            }
        }
    }
}

/// Remove one component that is below `min_amp` or duplicates a larger one. Returns whether a
/// component was removed; the rest must then be refitted.
fn prune(peaks: &mut Vec<Peak>, min_amp: f64) -> bool {
    let duplicate = |i: usize| {
        let p = peaks[i];
        peaks.iter().enumerate().any(|(j, q)| {
            let similar_width = p.gamma < 2.0 * q.gamma && q.gamma < 2.0 * p.gamma;
            let smaller = p.area() < q.area() || (p.area() == q.area() && i > j);
            i != j
                && smaller
                && similar_width
                && (p.center - q.center).abs() < 0.1 * p.gamma.min(q.gamma)
        })
    };
    let weakest = (0..peaks.len())
        .filter(|&i| peaks[i].amp < min_amp || peaks[i].amp <= 0.0 || duplicate(i))
        .min_by(|&i, &j| peaks[i].amp.total_cmp(&peaks[j].amp));
    weakest
        .inspect(|&i| {
            let _ = peaks.remove(i);
        })
        .is_some()
}

/// Box-constrained nonlinear least-squares problem in normalized units.
#[derive(Debug)]
struct LeastSquares<'a> {
    t: &'a [f64],
    y: &'a [f64],
    /// Leading entries of [`Peak::as_array`] that are fitted.
    per_peak: usize,
    lower: [f64; 4],
    upper: [f64; 4],
}

impl LeastSquares<'_> {
    fn cost(&self, peaks: &[Peak]) -> f64 {
        self.t
            .iter()
            .zip(self.y)
            .map(|(&t, &y)| (y - peaks.iter().map(|p| p.value(t)).sum::<f64>()).powi(2))
            .sum()
    }

    /// Accumulate the lower triangle of `J^T J` and `J^T r` (with `r = y - f`), and return `r^T r`.
    fn linearize(&self, peaks: &[Peak], hessian: &mut [f64], gradient: &mut [f64]) -> f64 {
        let k = self.per_peak;
        let n = peaks.len() * k;
        hessian.fill(0.0);
        gradient.fill(0.0);
        let mut row = vec![0.0; n];
        let mut near: Vec<usize> = Vec::with_capacity(peaks.len());
        let mut cost = 0.0;
        for (&t, &y) in self.t.iter().zip(self.y) {
            let mut residual = y;
            near.clear();
            for (i, p) in peaks.iter().enumerate() {
                let (u, value, partials) = p.partials(t);
                residual -= value;
                row[i * k..(i + 1) * k].copy_from_slice(&partials[..k]);
                if u.abs() <= HESSIAN_SUPPORT {
                    near.push(i);
                }
            }
            cost += residual * residual;
            for (g, d) in gradient.iter_mut().zip(&row) {
                *g += d * residual;
            }
            for (count, &a) in near.iter().enumerate() {
                for i in a * k..(a + 1) * k {
                    for &b in &near[..=count] {
                        for j in b * k..(b + 1) * k {
                            hessian[i * n + j] += row[i] * row[j];
                        }
                    }
                }
            }
        }
        cost
    }

    /// Clamp `peaks + step` to the bounds. Returns the trial point and the step actually taken.
    fn project(&self, peaks: &[Peak], step: &[f64]) -> (Vec<Peak>, Vec<f64>) {
        let mut taken = vec![0.0; step.len()];
        let trial = peaks
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let old = p.as_array();
                let mut new = old;
                for j in 0..self.per_peak {
                    let index = i * self.per_peak + j;
                    new[j] = (old[j] + step[index]).max(self.lower[j]).min(self.upper[j]);
                    taken[index] = new[j] - old[j];
                }
                Peak::from_array(new)
            })
            .collect();
        (trial, taken)
    }

    /// Minimize the residual sum of squares in place. Returns `(iterations, converged)`.
    fn minimize(&self, peaks: &mut Vec<Peak>, max_iterations: usize) -> (usize, bool) {
        let k = self.per_peak;
        let n = peaks.len() * k;
        if n == 0 {
            return (0, false);
        }
        *peaks = self.project(peaks, &vec![0.0; n]).0;
        let energy: f64 = self.y.iter().map(|y| y * y).sum();
        let mut hessian = vec![0.0; n * n];
        let mut gradient = vec![0.0; n];
        let mut damping = 1e-3_f64;

        for iteration in 1..=max_iterations {
            let cost = self.linearize(peaks, &mut hessian, &mut gradient);
            if cost <= EXACT_FIT * energy {
                return (iteration, true);
            }

            // Active set: parameters resting on a bound that descent would push through.
            let free: Vec<usize> = (0..n)
                .filter(|&i| {
                    let value = peaks[i / k].as_array()[i % k];
                    !(value <= self.lower[i % k] && gradient[i] < 0.0
                        || value >= self.upper[i % k] && gradient[i] > 0.0)
                })
                .collect();
            // Scaling by the Jacobian column norms makes damping independent of units.
            let norm: Vec<f64> = (0..n)
                .map(|i| hessian[i * n + i].sqrt())
                .map(|d| if d > f64::MIN_POSITIVE.sqrt() { d } else { 1.0 })
                .collect();

            let mut accepted = None;
            let mut damping_grew = false;
            let mut growth = 2.0;
            for _ in 0..MAX_DAMPING_TRIES {
                if let Some(step) = damped_step(&hessian, &gradient, &norm, &free, damping) {
                    let (trial, taken) = self.project(peaks, &step);
                    let reduction = cost - self.cost(&trial);
                    // `false` for a NaN reduction as well.
                    if reduction > 0.0 {
                        accepted = Some((trial, taken, reduction));
                        break;
                    }
                }
                damping_grew = true;
                damping *= growth;
                growth *= 2.0;
            }
            let Some((trial, taken, reduction)) = accepted else {
                let steepest = free
                    .iter()
                    .map(|&i| gradient[i].abs() / (norm[i] * cost.sqrt()))
                    .fold(0.0, f64::max);
                return (iteration, steepest <= STATIONARY_COSINE);
            };

            let predicted = predicted_reduction(&hessian, &gradient, &taken);
            let quality = if predicted > 0.0 { (reduction / predicted).min(1.0) } else { 0.0 };
            damping = (damping * (1.0 - (2.0 * quality - 1.0).powi(3)).max(1.0 / 3.0)).max(1e-12);

            let small_step = trial.iter().enumerate().all(|(i, p)| {
                let scale = [p.amp, p.gamma, p.gamma, 1.0];
                (0..k).all(|j| taken[i * k + j].abs() <= STEP_TOLERANCE * scale[j])
            });
            *peaks = trial;
            if small_step || reduction.max(predicted) <= COST_TOLERANCE * cost {
                // If damping had to be escalated on this or a prior iteration (e.g. a clipped
                // bound step went uphill), do not declare convergence unless the free gradient
                // is genuinely stationary.
                let stationary = (!damping_grew && damping <= 1.0) || {
                    let steepest = free
                        .iter()
                        .map(|&i| gradient[i].abs() / (norm[i] * cost.sqrt()))
                        .fold(0.0, f64::max);
                    steepest <= STATIONARY_COSINE
                };
                if stationary {
                    return (iteration, true);
                }
            }
        }
        (max_iterations, false)
    }
}

/// Decrease of the residual sum of squares predicted by the linearized model for `step`.
fn predicted_reduction(hessian: &[f64], gradient: &[f64], step: &[f64]) -> f64 {
    let n = step.len();
    let mut reduction = 0.0;
    for i in 0..n {
        let coupled: f64 = (0..i).map(|j| hessian[i * n + j] * step[j]).sum();
        reduction += step[i] * (2.0 * gradient[i] - 2.0 * coupled - hessian[i * n + i] * step[i]);
    }
    reduction
}

/// Solve `(J^T J + damping * diag(J^T J)) step = J^T r` over the `free` parameters. Frozen
/// parameters get a zero step. `None` when the system is not positive definite.
fn damped_step(
    hessian: &[f64],
    gradient: &[f64],
    norm: &[f64],
    free: &[usize],
    damping: f64,
) -> Option<Vec<f64>> {
    let (n, m) = (gradient.len(), free.len());
    let mut matrix = vec![0.0; m * m];
    let mut solution: Vec<f64> = free.iter().map(|&i| gradient[i] / norm[i]).collect();
    for (row, &i) in free.iter().enumerate() {
        for (column, &j) in free[..row].iter().enumerate() {
            matrix[row * m + column] = hessian[i * n + j] / (norm[i] * norm[j]);
        }
        matrix[row * m + row] = 1.0 + damping;
    }
    if !solve_ldlt(&mut matrix, &mut solution) {
        return None;
    }
    let mut step = vec![0.0; n];
    for (&i, z) in free.iter().zip(&solution) {
        step[i] = z / norm[i];
    }
    Some(step)
}

/// Solve `A x = b` in place for a symmetric positive-definite `A` by `LDL^T` factorization,
/// reading only the lower triangle of the row-major `a`. Returns `false`, leaving `a` and `b`
/// partly overwritten, when `A` is not numerically positive definite.
fn solve_ldlt(a: &mut [f64], b: &mut [f64]) -> bool {
    let n = b.len();
    let tiny = f64::EPSILON * (0..n).fold(0.0_f64, |m, i| m.max(a[i * n + i]));
    for j in 0..n {
        // Store `L D` in row `j` while eliminating, then divide by the pivots.
        for k in 0..j {
            let partial: f64 = (0..k).map(|i| a[j * n + i] * a[k * n + i]).sum();
            a[j * n + k] -= partial;
        }
        let mut pivot = a[j * n + j];
        for k in 0..j {
            let scaled = a[j * n + k];
            a[j * n + k] = scaled / a[k * n + k];
            pivot -= scaled * a[j * n + k];
        }
        if !(pivot > tiny && pivot.is_finite()) {
            return false;
        }
        a[j * n + j] = pivot;
    }
    for i in 0..n {
        let known: f64 = (0..i).map(|j| a[i * n + j] * b[j]).sum();
        b[i] -= known;
    }
    for i in 0..n {
        b[i] /= a[i * n + i];
    }
    for i in (0..n).rev() {
        let known: f64 = (i + 1..n).map(|j| a[j * n + i] * b[j]).sum();
        b[i] -= known;
    }
    b.iter().all(|x| x.is_finite())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn analytical_partials_match_finite_differences() {
        for eta in [0.0, 0.35, 1.0] {
            let peak = Peak { amp: 1.7, center: 10.3, gamma: 2.4, eta };
            for x in [-20.0, 5.0, 9.0, 10.3, 11.7, 14.0, 60.0] {
                let (_, value, partials) = peak.partials(x);
                assert!((value - peak.value(x)).abs() < 1e-15);
                for (j, &analytical) in partials.iter().enumerate() {
                    let h = 1e-5;
                    let shifted = |delta: f64| {
                        let mut p = peak.as_array();
                        p[j] += delta;
                        Peak::from_array(p).value(x)
                    };
                    let numerical = (shifted(h) - shifted(-h)) / (2.0 * h);
                    assert!(
                        (analytical - numerical).abs() < 1e-8,
                        "eta {eta} x {x} parameter {j}: {analytical} vs {numerical}"
                    );
                }
            }
        }
    }

    #[test]
    fn ldlt_solves_spd_and_rejects_indefinite() {
        let n = 6;
        // Diagonally dominant symmetric matrix with a known solution.
        let entry = |i: usize, j: usize| {
            if i == j { 8.0 + i as f64 } else { ((i * j + i + j) as f64).sin() }
        };
        let full: Vec<f64> = (0..n * n).map(|c| entry(c / n, c % n)).collect();
        let expected: Vec<f64> = (0..n).map(|i| 1.5 - i as f64).collect();
        let mut b: Vec<f64> =
            (0..n).map(|i| (0..n).map(|j| full[i * n + j] * expected[j]).sum()).collect();
        // Poison the upper triangle: only the lower one may be read.
        let mut a = full;
        for i in 0..n {
            for j in i + 1..n {
                a[i * n + j] = f64::NAN;
            }
        }
        assert!(solve_ldlt(&mut a, &mut b));
        for (x, e) in b.iter().zip(&expected) {
            assert!((x - e).abs() < 1e-12, "{x} vs {e}");
        }
        assert!(!solve_ldlt(&mut [1.0, 0.0, 2.0, 1.0], &mut [1.0, 1.0]));
        assert!(!solve_ldlt(&mut [1.0, 0.0, 1.0, 1.0], &mut [1.0, 1.0]));
    }

    #[test]
    fn prominent_maxima_ignores_small_ripples_and_edges() {
        let v = [9.0, 1.0, 5.0, 4.9, 5.1, 0.0, 3.0, 0.5, 8.0];
        let found = prominent_maxima(&v, 1.0);
        let indices: Vec<usize> = found.iter().map(|m| m.index).collect();
        assert_eq!(indices, [4, 6]);
        assert_eq!(found[0].span, (2, 4));
    }

    #[test]
    fn vfy02_p1_3_super_gaussian_does_not_falsely_converge_when_overdamped() {
        // Regression for VFY-02 P1-3: On a steep-walled super-Gaussian fitted with PseudoVoigt
        // starting just above the `eta = 0.0` box bound, the unconstrained Gauss-Newton step
        // pushes `eta` negative; clamping `eta` to 0.0 makes the trial step uphill and escalates
        // `damping` sharply on iteration `k`. On iteration `k + 1`, `damping_grew` is `false`
        // while `damping >> 1.0`, so `minimize` must NOT declare `converged: true` while the
        // free projected gradient cosine is still large.
        let n = 121usize;
        let t: Vec<f64> = (0..n).map(|i| i as f64).collect();
        let center = 60.0;
        let width = 8.0;
        let y: Vec<f64> = t
            .iter()
            .map(|&x| (-((x - center) / width).powi(8)).exp())
            .collect();
        let extent = *t.last().unwrap();
        let problem = LeastSquares {
            t: &t,
            y: &y,
            per_peak: 4,
            lower: [0.0, 0.0, MIN_GAMMA_SAMPLES, 0.0],
            upper: [MAX_NORMALIZED_AMP, extent, extent, 1.0],
        };

        let free_grad_cosine = |peaks: &[Peak]| -> f64 {
            let k = problem.per_peak;
            let dim = peaks.len() * k;
            let mut h = vec![0.0; dim * dim];
            let mut g = vec![0.0; dim];
            let cost = problem.linearize(peaks, &mut h, &mut g);
            if cost <= 0.0 {
                return 0.0;
            }
            (0..dim)
                .filter(|&i| {
                    let val = peaks[i / k].as_array()[i % k];
                    !(val <= problem.lower[i % k] && g[i] < 0.0
                        || val >= problem.upper[i % k] && g[i] > 0.0)
                })
                .map(|i| {
                    let norm = h[i * dim + i].sqrt();
                    let denom = if norm > f64::MIN_POSITIVE.sqrt() { norm } else { 1.0 };
                    g[i].abs() / (denom * cost.sqrt())
                })
                .fold(0.0_f64, f64::max)
        };

        // First compute the genuine pure-Gaussian optimum (eta = 0 fixed) on the super-Gaussian,
        // then start slightly displaced from it with a tiny positive `eta` just above the lower
        // bound. On iteration 1, clamping the large negative `eta` step causes the coupled
        // `(amp, gamma)` step to go uphill and escalates `damping` past `1e5`; on iteration 2,
        // `eta = 0` is frozen, `damping` is still `>> 1.0`, and `damping_grew` is `false`.
        let pure_gauss = LeastSquares {
            t: &t,
            y: &y,
            per_peak: 3,
            lower: problem.lower,
            upper: problem.upper,
        };
        let mut opt_gauss = vec![Peak { amp: 1.0, center, gamma: width, eta: 0.0 }];
        let (_, opt_conv) = pure_gauss.minimize(&mut opt_gauss, 80);
        assert!(opt_conv);
        let opt = opt_gauss[0];

        // Sweep small displacements around `opt` with tiny positive `eta` just above the lower
        // bound: iter 1 clamps the large negative `eta` step and escalates `damping >> 1.0`,
        // leaving iter 2 over-damped with `damping_grew == false` and free gradient ~1e-4
        // (nearly 100x above `STATIONARY_COSINE`). Without the `damping <= 1.0` guard, iter 2
        // falsely returns `converged: true` (`used == 2`, `grad ~ 8.67e-5`).
        let mut tested_overdamped = false;
        for (a_mul, g_mul, eta0) in [
            (1.00002_f64, 1.0000_f64, 1e-14_f64),
            (0.99998, 1.0000, 1e-14),
            (1.00005, 1.0000, 1e-14),
            (0.99995, 1.0000, 1e-14),
            (1.0002, 1.0000, 1e-14),
            (1.001, 0.999, 1e-12),
        ] {
            let mut peaks = vec![Peak {
                amp: opt.amp * a_mul,
                center: opt.center,
                gamma: opt.gamma * g_mul,
                eta: eta0,
            }];
            let init_grad = free_grad_cosine(&peaks);
            if init_grad > 1e-4 {
                tested_overdamped = true;
            }
            let (used_short, conv_short) = problem.minimize(&mut peaks, 2);
            let grad_short = free_grad_cosine(&peaks);
            assert!(
                !conv_short || grad_short <= 1e-5,
                "a_mul={a_mul} g_mul={g_mul} eta0={eta0} (init_grad={init_grad:.3e}): \
                 super-Gaussian falsely returned converged=true at iter {used_short} while over-damped \
                 with large free gradient cosine {grad_short:.3e} (peaks={peaks:?})"
            );
        }
        assert!(tested_overdamped);

        // With a full budget, `minimize` recovers from the escalated damping and reaches a
        // genuinely stationary solution (`grad_cos <= 1e-5`).
        let mut peaks_full = vec![Peak {
            amp: opt.amp * 1.00002,
            center: opt.center,
            gamma: opt.gamma,
            eta: 1e-14,
        }];
        let (_used_full, conv_full) = problem.minimize(&mut peaks_full, 80);
        let grad_full = free_grad_cosine(&peaks_full);
        assert!(conv_full, "full budget should genuinely converge (grad={grad_full:.3e})");
        assert!(
            grad_full <= 1e-5,
            "converged fit must be genuinely stationary, got grad_cos={grad_full:.3e}"
        );
    }
}

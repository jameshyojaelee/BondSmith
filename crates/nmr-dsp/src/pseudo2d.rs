//! Nonlinear least-squares fitting of arrayed (pseudo-2D) series: inversion-recovery `T1`,
//! CPMG `T2`, Stejskal-Tanner diffusion (`DOSY`), and first-order reaction kinetics.
//!
//! All four models are a single exponential, `y = a * exp(-k * x) + c` (with `c = 0` for
//! diffusion and kinetics), so they share one solver. It works on normalized axes, because
//! diffusion data span `D ~ 1e-9` against `b ~ 1e10`; fits `ln k` so the rate stays positive;
//! seeds from a logarithmic rate scan (`a` and `c` are linear once `k` is fixed); and polishes
//! all parameters with Levenberg-Marquardt (Marquardt, *J. SIAM* 1963, 11, 431).
//!
//! Input order is free: shuffled delay or gradient lists are fine, and fitted curves are
//! returned in input order.

use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;

/// Boltzmann constant (J/K), exact in the 2019 SI.
const BOLTZMANN_J_PER_K: f64 = 1.380_649e-23;
/// `sqrt(8 ln 2)`: Gaussian FWHM in units of sigma.
const FWHM_PER_SIGMA: f64 = 2.354_820_045_030_949_3;
/// Largest grid [`build_dosy_2d_map`] will allocate (512 MiB of `f64`).
const MAX_DOSY_MAP_POINTS: usize = 1 << 26;

/// Result of [`fit_t1_inversion_recovery`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct T1FitResult {
    /// Longitudinal relaxation time (s).
    pub t1_s: f64,
    /// Equilibrium intensity.
    pub i0: f64,
    /// Inversion efficiency: `1` for perfect inversion, `0.5` for saturation.
    pub inversion_efficiency_alpha: f64,
    /// Coefficient of determination.
    pub r_squared: f64,
    /// Model intensity at each input delay, in input order.
    pub fitted_curve: Vec<f64>,
}

/// Result of [`fit_t2_cpmg`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct T2FitResult {
    /// Transverse relaxation time (s).
    pub t2_s: f64,
    /// Decaying amplitude at zero echo time (excludes `offset`).
    pub i0: f64,
    /// Non-decaying baseline.
    pub offset: f64,
    /// Coefficient of determination.
    pub r_squared: f64,
    /// Model intensity at each input echo time, in input order.
    pub fitted_curve: Vec<f64>,
}

/// Nucleus observed (and gradient-encoded) in a diffusion experiment.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum DosyNucleus {
    /// Proton.
    #[serde(rename = "1H")]
    H1,
    /// Fluorine-19.
    #[serde(rename = "19F")]
    F19,
}

impl DosyNucleus {
    /// Gyromagnetic ratio in **rad/s/T** (not MHz/T).
    ///
    /// `1H` is the CODATA proton value; `19F` is from the IUPAC 2001 nuclear-spin table
    /// (Harris et al., *Pure Appl. Chem.* 2001, 73, 1795).
    #[must_use]
    pub const fn gamma_rad_per_s_t(self) -> f64 {
        match self {
            Self::H1 => 2.675_221_87e8,
            Self::F19 => 2.518_148e8,
        }
    }
}

/// Acquisition and solvent parameters for [`fit_dosy_stejskal_tanner`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DosyParams {
    /// Gradient-encoded nucleus.
    pub nucleus: DosyNucleus,
    /// Total gradient pulse duration `delta` (s). For a bipolar pair, pass the summed duration.
    pub delta_s: f64,
    /// Diffusion delay `Delta` (s); must exceed `delta_s`.
    pub big_delta_s: f64,
    /// Solvent dynamic viscosity (Pa·s). Required for a hydrodynamic radius.
    pub eta_pa_s: Option<f64>,
    /// Sample temperature (K). Required for a hydrodynamic radius.
    pub temp_k: Option<f64>,
}

/// Result of [`fit_dosy_stejskal_tanner`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DosyFitResult {
    /// Translational diffusion coefficient (m²/s).
    pub diffusion_m2_per_s: f64,
    /// `log10(D / (m²/s))`.
    pub log10_d: f64,
    /// Extrapolated intensity at zero gradient.
    pub i0: f64,
    /// Stokes-Einstein radius (Å); `None` unless both viscosity and temperature were given.
    pub hydrodynamic_radius_angstrom: Option<f64>,
    /// Coefficient of determination.
    pub r_squared: f64,
    /// Stejskal-Tanner `b` value (s/m²) of each input gradient, in input order.
    pub b_values_s_per_m2: Vec<f64>,
    /// Model intensity at each input gradient, in input order.
    pub fitted_curve: Vec<f64>,
}

/// Result of [`fit_reaction_kinetics`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KineticsFitResult {
    /// Observed conversion `100 * P / (R + P)` (%) at each input time, in input order.
    pub conversion_pct: Vec<f64>,
    /// First-order rate constant (1/s).
    pub k_per_s: f64,
    /// Half-life `ln 2 / k` (s).
    pub t_half_s: f64,
    /// Fitted reactant fraction at `t = 0`; below `1` if product was already present.
    pub initial_reactant_fraction: f64,
    /// Coefficient of determination.
    pub r_squared: f64,
    /// Model conversion (%) at each input time, in input order.
    pub fitted_curve: Vec<f64>,
}

/// Fit inversion recovery, `I(t) = I0 * (1 - 2 * alpha * exp(-t / T1))`.
///
/// Intensities must be signed (phase-sensitive), not magnitude. Needs at least four distinct
/// delays.
///
/// # Errors
/// [`NmrDspError::EmptyInput`] / [`NmrDspError::InvalidParameter`] for empty, mismatched,
/// non-finite, negative-delay, too-short, or constant input; [`NmrDspError::Numerical`] if the
/// data do not determine `T1` or do not recover toward a positive equilibrium.
pub fn fit_t1_inversion_recovery(
    delays_s: &[f64],
    intensities: &[f64],
) -> Result<T1FitResult, NmrDspError> {
    const STAGE: &str = "T1 inversion-recovery fit";
    let fit = fit_exponential(STAGE, "delays_s", delays_s, "intensities", intensities, true)?;
    if fit.offset <= 0.0 || fit.amplitude >= 0.0 {
        return Err(NmrDspError::Numerical {
            stage: STAGE,
            detail: "signal does not recover toward a positive equilibrium intensity; check phasing"
                .to_owned(),
        });
    }
    let t1_s = 1.0 / fit.rate;
    let inversion_efficiency_alpha = -fit.scaled_amplitude / (2.0 * fit.scaled_offset);
    if !(t1_s.is_finite()
        && t1_s > 0.0
        && inversion_efficiency_alpha.is_finite()
        && inversion_efficiency_alpha > 0.0)
    {
        return Err(NmrDspError::Numerical {
            stage: STAGE,
            detail: "derived T1 or inversion efficiency is out of f64 range".to_owned(),
        });
    }
    Ok(T1FitResult {
        t1_s,
        i0: fit.offset,
        inversion_efficiency_alpha,
        r_squared: fit.r_squared,
        fitted_curve: fit.fitted,
    })
}

/// Fit a CPMG echo train, `I(t) = I0 * exp(-t / T2) + offset`.
///
/// `echo_times_s` are total echo times. Needs at least four distinct values.
///
/// # Errors
/// As [`fit_t1_inversion_recovery`], with [`NmrDspError::Numerical`] if the signal does not decay.
pub fn fit_t2_cpmg(echo_times_s: &[f64], intensities: &[f64]) -> Result<T2FitResult, NmrDspError> {
    const STAGE: &str = "T2 CPMG fit";
    let fit = fit_exponential(STAGE, "echo_times_s", echo_times_s, "intensities", intensities, true)?;
    require_decay(STAGE, &fit)?;
    let t2_s = 1.0 / fit.rate;
    if !(t2_s.is_finite() && t2_s > 0.0) {
        return Err(NmrDspError::Numerical {
            stage: STAGE,
            detail: "derived T2 is out of f64 range".to_owned(),
        });
    }
    Ok(T2FitResult {
        t2_s,
        i0: fit.amplitude,
        offset: fit.offset,
        r_squared: fit.r_squared,
        fitted_curve: fit.fitted,
    })
}

/// Fit Stejskal-Tanner attenuation, `I(b) = I0 * exp(-D * b)` with
/// `b = (gamma * delta * g)^2 * (Delta - delta / 3)`.
///
/// Gradient strengths are in T/m (`1 G/cm = 0.01 T/m`); their sign is irrelevant. The `b`
/// expression assumes rectangular pulses, so scale shaped-gradient strengths by the shape's
/// integral factor first. Needs at least three distinct gradient magnitudes.
///
/// # Errors
/// As [`fit_t1_inversion_recovery`], plus [`NmrDspError::InvalidParameter`] for non-positive
/// `params` or `Delta <= delta`, and [`NmrDspError::Numerical`] if the signal does not decay.
pub fn fit_dosy_stejskal_tanner(
    grad_strengths_t_per_m: &[f64],
    intensities: &[f64],
    params: DosyParams,
) -> Result<DosyFitResult, NmrDspError> {
    const STAGE: &str = "DOSY Stejskal-Tanner fit";
    require_positive("delta_s", params.delta_s)?;
    require_positive("big_delta_s", params.big_delta_s)?;
    if params.big_delta_s <= params.delta_s {
        return Err(invalid(
            "big_delta_s",
            format!(
                "must exceed delta_s ({} s) so encoding and decoding gradient pulses do not overlap, got {} s",
                params.delta_s, params.big_delta_s
            ),
        ));
    }
    let effective_delay_s = params.big_delta_s - params.delta_s / 3.0;
    if let Some(eta) = params.eta_pa_s {
        require_positive("eta_pa_s", eta)?;
    }
    if let Some(temp) = params.temp_k {
        require_positive("temp_k", temp)?;
    }

    if grad_strengths_t_per_m.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "grad_strengths_t_per_m" });
    }
    if grad_strengths_t_per_m.len() != intensities.len() {
        return Err(invalid(
            "intensities",
            format!(
                "length {} does not match grad_strengths_t_per_m length {}",
                intensities.len(),
                grad_strengths_t_per_m.len()
            ),
        ));
    }
    if let Some((i, g)) = grad_strengths_t_per_m.iter().enumerate().find(|(_, g)| !g.is_finite()) {
        return Err(invalid(
            "grad_strengths_t_per_m",
            format!("must be finite, got {g} at index {i}"),
        ));
    }

    let gamma_delta = params.nucleus.gamma_rad_per_s_t() * params.delta_s;
    let b_values: Vec<f64> = grad_strengths_t_per_m
        .iter()
        .map(|g| (gamma_delta * g).powi(2) * effective_delay_s)
        .collect();
    if b_values.iter().any(|b| !b.is_finite()) {
        return Err(NmrDspError::Numerical {
            stage: STAGE,
            detail: "Stejskal-Tanner b values overflow f64".to_owned(),
        });
    }
    let fit = fit_exponential(
        STAGE,
        "grad_strengths_t_per_m",
        &b_values,
        "intensities",
        intensities,
        false,
    )?;
    require_decay(STAGE, &fit)?;

    let d = fit.rate;
    let log10_d = d.log10();
    if !log10_d.is_finite() {
        return Err(NmrDspError::Numerical {
            stage: STAGE,
            detail: "derived diffusion coefficient is out of f64 range".to_owned(),
        });
    }
    let hydrodynamic_radius_angstrom = match params.eta_pa_s.zip(params.temp_k) {
        Some((eta, temp)) => {
            let coeff = 1e10 * BOLTZMANN_J_PER_K / (6.0 * std::f64::consts::PI);
            let r_h_lin = coeff * (temp / eta) / d;
            let r_h = if r_h_lin.is_finite() && r_h_lin > 0.0 {
                r_h_lin
            } else {
                (coeff.ln() + temp.ln() - eta.ln() - d.ln()).exp()
            };
            if !(r_h.is_finite() && r_h > 0.0) {
                return Err(NmrDspError::Numerical {
                    stage: STAGE,
                    detail: "Stokes-Einstein hydrodynamic radius is out of f64 range".to_owned(),
                });
            }
            Some(r_h)
        }
        None => None,
    };
    Ok(DosyFitResult {
        diffusion_m2_per_s: d,
        log10_d,
        i0: fit.amplitude,
        hydrodynamic_radius_angstrom,
        r_squared: fit.r_squared,
        b_values_s_per_m2: b_values,
        fitted_curve: fit.fitted,
    })
}

/// Compute conversion and fit irreversible first-order consumption,
/// `R / (R + P) = f0 * exp(-k * t)`.
///
/// Areas must already be normalized per proton and per stoichiometric equivalent. Using the
/// ratio cancels receiver-gain and shimming drift between scans. The model runs to full
/// conversion, so a reaction that plateaus shows up as a poor `r_squared`. Slightly negative
/// areas (integration noise) are accepted while `R + P > 0`. Needs at least three distinct times.
///
/// # Errors
/// As [`fit_t1_inversion_recovery`], plus [`NmrDspError::InvalidParameter`] if `R + P <= 0` at
/// any time, and [`NmrDspError::Numerical`] if the reactant is not consumed.
pub fn fit_reaction_kinetics(
    times_s: &[f64],
    reactant_areas: &[f64],
    product_areas: &[f64],
) -> Result<KineticsFitResult, NmrDspError> {
    const STAGE: &str = "first-order kinetics fit";
    check_series("times_s", times_s, "reactant_areas", reactant_areas)?;
    check_series("times_s", times_s, "product_areas", product_areas)?;
    let mut reactant_fraction = Vec::with_capacity(times_s.len());
    for (i, (r, p)) in reactant_areas.iter().zip(product_areas).enumerate() {
        let total = r + p;
        if !(total.is_finite() && total > 0.0) {
            return Err(invalid(
                "reactant_areas",
                format!("reactant + product area must be positive, got {total} at index {i}"),
            ));
        }
        reactant_fraction.push(r / total);
    }
    let fit =
        fit_exponential(STAGE, "times_s", times_s, "reactant_areas", &reactant_fraction, false)?;
    require_decay(STAGE, &fit)?;
    let t_half_s = std::f64::consts::LN_2 / fit.rate;
    let to_conversion = |f: &f64| 100.0 * (1.0 - f);
    let conversion_pct: Vec<f64> = reactant_fraction.iter().map(to_conversion).collect();
    let fitted_curve: Vec<f64> = fit.fitted.iter().map(to_conversion).collect();
    if !(t_half_s.is_finite()
        && t_half_s > 0.0
        && conversion_pct.iter().all(|v| v.is_finite())
        && fitted_curve.iter().all(|v| v.is_finite()))
    {
        return Err(NmrDspError::Numerical {
            stage: STAGE,
            detail: "derived kinetics half-life or conversion is out of f64 range".to_owned(),
        });
    }
    Ok(KineticsFitResult {
        conversion_pct,
        k_per_s: fit.rate,
        t_half_s,
        initial_reactant_fraction: fit.amplitude,
        r_squared: fit.r_squared,
        fitted_curve,
    })
}

/// One resolved signal to draw in a [`DosyMap2D`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DosyPeak {
    /// Chemical shift (ppm).
    pub ppm: f64,
    /// Height at the peak centre (e.g. [`DosyFitResult::i0`]).
    pub intensity: f64,
    /// Full width at half maximum along the chemical-shift axis (ppm).
    pub fwhm_ppm: f64,
    /// Diffusion coordinate (e.g. [`DosyFitResult::log10_d`]).
    pub log10_d: f64,
    /// Full width at half maximum along the `log10(D)` axis (decades).
    pub fwhm_log10_d: f64,
}

/// Grid geometry for [`build_dosy_2d_map`].
///
/// Each range is `(first, last)` and may run either way, so `(10.0, 0.0)` gives the usual
/// descending ppm axis.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DosyMapConfig {
    /// Chemical shift of the first and last column (ppm).
    pub ppm_range: (f64, f64),
    /// Number of columns.
    pub n_ppm: usize,
    /// `log10(D)` of the first and last row.
    pub log10_d_range: (f64, f64),
    /// Number of rows.
    pub n_log10_d: usize,
}

/// Synthetic `(ppm x log10 D)` intensity grid.
///
/// `data` is row-major with `log10_d_axis.len()` rows (F1) and `ppm_axis.len()` columns (F2):
/// the value at `(log10_d_axis[row], ppm_axis[col])` is `data[row * ppm_axis.len() + col]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DosyMap2D {
    /// Column coordinates (ppm).
    pub ppm_axis: Vec<f64>,
    /// Row coordinates (`log10` of m²/s).
    pub log10_d_axis: Vec<f64>,
    /// Row-major intensities.
    pub data: Vec<f64>,
}

/// Render fitted signals as 2D Gaussians on a `(ppm x log10 D)` grid for contouring.
///
/// Widths are floored at two grid steps so that a narrow peak lying between grid points still
/// keeps at least about 70% of its height. Overlapping peaks add. Peaks outside the requested
/// window contribute only whatever tail reaches into it.
///
/// # Errors
/// [`NmrDspError::EmptyInput`] without peaks; [`NmrDspError::InvalidParameter`] for non-finite
/// peaks, non-positive widths, zero-width ranges, fewer than two points per axis, or a grid
/// above `2^26` points.
pub fn build_dosy_2d_map(
    peaks: &[DosyPeak],
    config: &DosyMapConfig,
) -> Result<DosyMap2D, NmrDspError> {
    if peaks.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "DOSY peak" });
    }
    let (n_cols, n_rows) = (config.n_ppm, config.n_log10_d);
    let n_points = n_cols
        .checked_mul(n_rows)
        .filter(|&n| n <= MAX_DOSY_MAP_POINTS)
        .ok_or_else(|| {
            invalid("n_ppm", format!("{n_rows} x {n_cols} grid exceeds {MAX_DOSY_MAP_POINTS} points"))
        })?;
    let (ppm_axis, ppm_step) = linear_axis("ppm_range", config.ppm_range, "n_ppm", n_cols)?;
    let (log10_d_axis, log10_d_step) =
        linear_axis("log10_d_range", config.log10_d_range, "n_log10_d", n_rows)?;

    let mut data = vec![0.0; n_points];
    for p in peaks {
        for (param, value) in
            [("ppm", p.ppm), ("intensity", p.intensity), ("log10_d", p.log10_d)]
        {
            if !value.is_finite() {
                return Err(invalid(param, format!("must be finite, got {value}")));
            }
        }
        require_positive("fwhm_ppm", p.fwhm_ppm)?;
        require_positive("fwhm_log10_d", p.fwhm_log10_d)?;
        let ppm_sigma = (p.fwhm_ppm / FWHM_PER_SIGMA).max(2.0 * (ppm_step / FWHM_PER_SIGMA));
        let log10_d_sigma =
            (p.fwhm_log10_d / FWHM_PER_SIGMA).max(2.0 * (log10_d_step / FWHM_PER_SIGMA));
        if !(ppm_sigma.is_finite()
            && ppm_sigma > 0.0
            && log10_d_sigma.is_finite()
            && log10_d_sigma > 0.0)
        {
            return Err(NmrDspError::Numerical {
                stage: "DOSY 2D map",
                detail: "peak Gaussian width is out of f64 range".to_owned(),
            });
        }
        let col_profile = gaussian_profile(&ppm_axis, p.ppm, ppm_sigma);
        let row_profile = gaussian_profile(&log10_d_axis, p.log10_d, log10_d_sigma);
        for (row, weight) in data.chunks_exact_mut(n_cols).zip(row_profile) {
            if weight == 0.0 {
                continue;
            }
            let height = p.intensity * weight;
            for (cell, g) in row.iter_mut().zip(&col_profile) {
                *cell += height * g;
            }
        }
    }
    if !data.iter().all(|v| v.is_finite()) {
        return Err(NmrDspError::Numerical {
            stage: "DOSY 2D map",
            detail: "grid intensity overflowed f64".to_owned(),
        });
    }
    Ok(DosyMap2D { ppm_axis, log10_d_axis, data })
}

fn linear_axis(
    range_param: &'static str,
    (first, last): (f64, f64),
    n_param: &'static str,
    n: usize,
) -> Result<(Vec<f64>, f64), NmrDspError> {
    if n < 2 {
        return Err(invalid(n_param, format!("need at least 2 points, got {n}")));
    }
    let step = (last - first) / (n - 1) as f64;
    if !step.is_finite() || step == 0.0 {
        return Err(invalid(
            range_param,
            format!("must span a finite, non-zero range, got {first}..{last}"),
        ));
    }
    let axis: Vec<f64> = (0..n).map(|i| first + step * i as f64).collect();
    if !axis.iter().all(|v| v.is_finite()) {
        return Err(invalid(
            range_param,
            format!("axis endpoints overflow f64 for range {first}..{last}"),
        ));
    }
    Ok((axis, step.abs()))
}

/// Unit-height Gaussian sampled on `axis`, cut to exactly zero beyond six sigma.
fn gaussian_profile(axis: &[f64], center: f64, sigma: f64) -> Vec<f64> {
    axis.iter()
        .map(|x| {
            let z = (x - center) / sigma;
            if z.abs() <= 6.0 { (-0.5 * z * z).exp() } else { 0.0 }
        })
        .collect()
}

/// Fitted `y = amplitude * exp(-rate * x) + offset`, in input units.
struct ExpFit {
    amplitude: f64,
    scaled_amplitude: f64,
    rate: f64,
    offset: f64,
    scaled_offset: f64,
    r_squared: f64,
    fitted: Vec<f64>,
}

/// Slowest rate tried, relative to the longest `x`: about 0.1% decay over the whole window.
const MIN_SCALED_RATE: f64 = 1e-3;
/// Fastest rate tried, relative to the shortest non-zero `x`: signal already down to `e^-10`.
const MAX_FIRST_POINT_DECAY: f64 = 10.0;
/// Spacing of the seeding scan in `ln(rate)`.
const SCAN_STEP: f64 = 0.1;
const LM_MAX_ITERATIONS: usize = 200;
const LM_MAX_DAMPING: f64 = 1e16;

/// Least-squares single exponential; `with_offset = false` pins the offset to zero.
fn fit_exponential(
    stage: &'static str,
    x_param: &'static str,
    x: &[f64],
    y_param: &'static str,
    y: &[f64],
    with_offset: bool,
) -> Result<ExpFit, NmrDspError> {
    check_series(x_param, x, y_param, y)?;
    let mut distinct = x.to_vec();
    distinct.sort_unstable_by(f64::total_cmp);
    distinct.dedup();
    let required = if with_offset { 4 } else { 3 };
    if distinct.len() < required {
        return Err(invalid(
            x_param,
            format!("need at least {required} distinct values, got {}", distinct.len()),
        ));
    }
    // At least three distinct non-negative values, so both of these are positive.
    let x_scale = distinct[distinct.len() - 1];
    let x_first = if distinct[0] > 0.0 { distinct[0] } else { distinct[1] };
    let y_scale = y.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if y_scale == 0.0 {
        return Err(invalid(y_param, "all values are zero".to_owned()));
    }

    let xs: Vec<f64> = x.iter().map(|v| v / x_scale).collect();
    let ys: Vec<f64> = y.iter().map(|v| v / y_scale).collect();
    let n = ys.len() as f64;
    let y_mean = ys.iter().sum::<f64>() / n;
    let ss_tot: f64 = ys.iter().map(|v| (v - y_mean).powi(2)).sum();
    if (ss_tot / n).sqrt() <= 1e-12 {
        return Err(invalid(y_param, "values are constant, so no rate can be fitted".to_owned()));
    }

    // Compute upper ln(rate) bound in log-space and cap below ln(f64::MAX) to avoid
    // linear division overflow (`x_first / x_scale <= 5e-308` -> `hi = inf` -> 2^64 loop).
    let lo = MIN_SCALED_RATE.ln();
    let hi = (MAX_FIRST_POINT_DECAY.ln() + x_scale.ln() - x_first.ln()).min(700.0);
    if !(hi.is_finite() && hi > lo) {
        return Err(NmrDspError::Numerical {
            stage,
            detail: format!("{x_param} range does not determine a decay or recovery rate"),
        });
    }
    let ln_rate_bounds = (lo, hi);
    let seed = scan_rates(&xs, &ys, with_offset, ln_rate_bounds).ok_or_else(|| {
        NmrDspError::Numerical { stage, detail: "no usable starting rate".to_owned() }
    })?;
    let (params, converged) =
        levenberg_marquardt(&xs, &ys, with_offset, ln_rate_bounds, seed, ss_tot);
    let [ln_rate, amplitude, offset] = params;
    if ln_rate - ln_rate_bounds.0 < 1e-6 || ln_rate_bounds.1 - ln_rate < 1e-6 {
        return Err(NmrDspError::Numerical {
            stage,
            detail: format!("{x_param} range does not determine a decay or recovery rate"),
        });
    }
    if !converged {
        return Err(NmrDspError::Numerical {
            stage,
            detail: format!("no convergence within {LM_MAX_ITERATIONS} iterations"),
        });
    }

    let ss_res = sum_sq_residuals(&xs, &ys, &params);
    let unscaled_amplitude = amplitude * y_scale;
    let rate = ln_rate.exp() / x_scale;
    let unscaled_offset = offset * y_scale;
    let r_squared = 1.0 - ss_res / ss_tot;
    let fitted: Vec<f64> = xs.iter().map(|&v| model(&params, v) * y_scale).collect();
    if !(unscaled_amplitude.is_finite()
        && rate.is_finite()
        && rate > 0.0
        && unscaled_offset.is_finite()
        && r_squared.is_finite()
        && fitted.iter().all(|v| v.is_finite()))
    {
        return Err(NmrDspError::Numerical {
            stage,
            detail: "fitted exponential parameters overflow or underflow f64".to_owned(),
        });
    }
    Ok(ExpFit {
        amplitude: unscaled_amplitude,
        scaled_amplitude: amplitude,
        rate,
        offset: unscaled_offset,
        scaled_offset: offset,
        r_squared,
        fitted,
    })
}

/// Parameters are `[ln(rate), amplitude, offset]`.
fn model(&[ln_rate, amplitude, offset]: &[f64; 3], x: f64) -> f64 {
    amplitude * (-ln_rate.exp() * x).exp() + offset
}

fn sum_sq_residuals(xs: &[f64], ys: &[f64], params: &[f64; 3]) -> f64 {
    xs.iter().zip(ys).map(|(&x, &y)| (y - model(params, x)).powi(2)).sum()
}

/// Best `[ln(rate), amplitude, offset]` over a logarithmic rate scan, solving the linear
/// parameters exactly at each rate.
fn scan_rates(
    xs: &[f64],
    ys: &[f64],
    with_offset: bool,
    (lo, hi): (f64, f64),
) -> Option<[f64; 3]> {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let steps = ((hi - lo) / SCAN_STEP).ceil().clamp(1.0, 100_000.0) as usize;
    let n = xs.len() as f64;
    let mut best: Option<(f64, [f64; 3])> = None;
    for i in 0..=steps {
        let ln_rate = lo + (hi - lo) * i as f64 / steps as f64;
        let rate = ln_rate.exp();
        let basis: Vec<f64> = xs.iter().map(|x| (-rate * x).exp()).collect();
        let (basis_mean, y_mean) = if with_offset {
            (basis.iter().sum::<f64>() / n, ys.iter().sum::<f64>() / n)
        } else {
            (0.0, 0.0)
        };
        let see: f64 = basis.iter().map(|e| (e - basis_mean).powi(2)).sum();
        let sey: f64 =
            basis.iter().zip(ys).map(|(e, y)| (e - basis_mean) * (y - y_mean)).sum();
        let amplitude = sey / see;
        let params = [ln_rate, amplitude, y_mean - amplitude * basis_mean];
        let cost = sum_sq_residuals(xs, ys, &params);
        if cost.is_finite() && best.is_none_or(|(c, _)| cost < c) {
            best = Some((cost, params));
        }
    }
    best.map(|(_, params)| params)
}

/// Minimize the residual sum of squares from `params`, keeping `ln(rate)` within bounds.
/// Returns the final parameters and whether a stationary point was reached.
fn levenberg_marquardt(
    xs: &[f64],
    ys: &[f64],
    with_offset: bool,
    (lo, hi): (f64, f64),
    mut params: [f64; 3],
    ss_tot: f64,
) -> ([f64; 3], bool) {
    let mut cost = sum_sq_residuals(xs, ys, &params);
    if !cost.is_finite() {
        return (params, false);
    }
    let mut damping = 1e-3;
    for _ in 0..LM_MAX_ITERATIONS {
        let [ln_rate, amplitude, _] = params;
        let rate = ln_rate.exp();
        // Normal equations J'J and J'r, accumulated as scalars (J'J is symmetric).
        let (mut uu, mut ua, mut uc, mut aa, mut ac, mut cc) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let (mut ur, mut ar, mut cr) = (0.0, 0.0, 0.0);
        for (&x, &y) in xs.iter().zip(ys) {
            let z = rate * x;
            let ja = (-z).exp();
            // Avoid `(-amplitude * rate) * ja` producing `inf * 0.0 = NaN` at large rates.
            let ju = if ja == 0.0 || !z.is_finite() { 0.0 } else { -amplitude * (z * ja) };
            let jc = if with_offset { 1.0 } else { 0.0 };
            let r = y - model(&params, x);
            uu += ju * ju;
            ua += ju * ja;
            uc += ju * jc;
            aa += ja * ja;
            ac += ja * jc;
            cc += jc * jc;
            ur += ju * r;
            ar += ja * r;
            cr += jc * r;
        }
        // Column scaling makes the damping dimensionless (Marquardt) and the system well-scaled.
        let inv_norm = |d: f64| if d > 0.0 && d.is_finite() { d.sqrt().recip() } else { 0.0 };
        let (su, sa, sc) = (inv_norm(uu), inv_norm(aa), inv_norm(cc));
        let gradient = [ur * su, ar * sa, cr * sc];
        if gradient.iter().any(|g| !g.is_finite()) {
            return (params, false);
        }
        // Largest cosine between the residual and a Jacobian column: zero at a minimum.
        let steepest = gradient.iter().fold(0.0_f64, |m, g| m.max(g.abs()));
        let residual_norm = cost.sqrt();
        if steepest <= 1e-10 * residual_norm {
            return (params, true);
        }

        let mut improved = false;
        while damping <= LM_MAX_DAMPING {
            let step = solve_symmetric_3x3(
                1.0 + damping,
                [ua * su * sa, uc * su * sc, ac * sa * sc],
                gradient,
            );
            if let Some([du, da, dc]) = step {
                let trial = [
                    (params[0] + du * su).clamp(lo, hi),
                    params[1] + da * sa,
                    params[2] + dc * sc,
                ];
                let trial_cost = sum_sq_residuals(xs, ys, &trial);
                if trial_cost < cost {
                    params = trial;
                    cost = trial_cost;
                    damping = (damping * 0.1).max(1e-12);
                    improved = true;
                    break;
                }
            }
            damping *= 10.0;
        }
        if !improved {
            // No descent at any damping: a numerical minimum if the gradient has vanished or
            // the residual is already at rounding level relative to signal variance.
            return (params, steepest <= 1e-4 * residual_norm || cost <= 1e-18 * ss_tot);
        }
    }
    (params, false)
}

/// Solve `A x = b` for symmetric `A` with constant diagonal `d` and off-diagonals
/// `[a01, a02, a12]` by Cramer's rule. `None` if singular to working precision.
fn solve_symmetric_3x3(d: f64, [p, q, r]: [f64; 3], [b0, b1, b2]: [f64; 3]) -> Option<[f64; 3]> {
    let (c00, c01, c02) = (d * d - r * r, q * r - p * d, p * r - q * d);
    let det = d * c00 + p * c01 + q * c02;
    if !det.is_finite() || det <= f64::EPSILON * d * d * d {
        return None;
    }
    let (c11, c12, c22) = (d * d - q * q, p * q - r * d, d * d - p * p);
    Some([
        (c00 * b0 + c01 * b1 + c02 * b2) / det,
        (c01 * b0 + c11 * b1 + c12 * b2) / det,
        (c02 * b0 + c12 * b1 + c22 * b2) / det,
    ])
}

/// Reject empty, mismatched, or non-finite series and negative `x`.
fn check_series(
    x_param: &'static str,
    x: &[f64],
    y_param: &'static str,
    y: &[f64],
) -> Result<(), NmrDspError> {
    if x.is_empty() {
        return Err(NmrDspError::EmptyInput { what: x_param });
    }
    if x.len() != y.len() {
        return Err(invalid(
            y_param,
            format!("length {} does not match {x_param} length {}", y.len(), x.len()),
        ));
    }
    if let Some((i, v)) = x.iter().enumerate().find(|(_, v)| !(v.is_finite() && **v >= 0.0)) {
        return Err(invalid(
            x_param,
            format!("must be finite and non-negative, got {v} at index {i}"),
        ));
    }
    if let Some((i, v)) = y.iter().enumerate().find(|(_, v)| !v.is_finite()) {
        return Err(invalid(y_param, format!("must be finite, got {v} at index {i}")));
    }
    Ok(())
}

fn require_decay(stage: &'static str, fit: &ExpFit) -> Result<(), NmrDspError> {
    if fit.amplitude > 0.0 {
        return Ok(());
    }
    Err(NmrDspError::Numerical {
        stage,
        detail: "signal does not decay from a positive initial value".to_owned(),
    })
}

fn require_positive(param: &'static str, value: f64) -> Result<(), NmrDspError> {
    if value.is_finite() && value > 0.0 {
        return Ok(());
    }
    Err(invalid(param, format!("must be finite and positive, got {value}")))
}

fn invalid(param: &'static str, reason: String) -> NmrDspError {
    NmrDspError::InvalidParameter { param, reason }
}

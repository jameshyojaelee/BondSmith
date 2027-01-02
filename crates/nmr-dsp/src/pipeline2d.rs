//! Pure-Rust `f64` 2D NMR processing: F2/F1 Fourier transform, indirect-dimension quadrature
//! recombination, Burg linear prediction, clean-up filters, and 1D projections, memoized in a
//! BLAKE3 content-hashed, byte-capped LRU cache.
//!
//! # Conventions
//! * **Input:** row-major complex FIDs, one row per acquired `t1` scan. A resonance above the
//!   carrier rotates as `exp(+i * 2 * pi * nu * t)` in both dimensions; set
//!   [`AxisParams2D::reversed`] for data with the opposite sense.
//! * **Output:** row-major `real[i * cols_f2 + j]`; index `0` is the **highest** ppm on both axes
//!   and the carrier sits at index `N / 2` (same ordering as [`crate::fft`]).
//! * **Phase:** `Re(Z[k] * exp(-i * (ph0 + ph1 * (k / N - pivot))))`, identical to
//!   [`crate::phase::PhaseParams`].
//! * **Group delay:** removed with [`apply_post_fft_group_delay_phase`], whose ramp starts at
//!   `k = 0`. That matches the 1D Mode B path, so vendor `PHC0`/`PHC1` values carry over
//!   unchanged, but it leaves a constant `exp(-i * pi * g)`. Without vendor phases, use
//!   `f2_ph0_deg = -180 * g` to land in absorption.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::Arc;

use num_complex::Complex64;
use rustfft::{Fft, FftPlanner};
use serde::{Deserialize, Serialize};
use spectra_io::bruker2d::{Bruker2D, Experiment2DType, FnMode2D};

use crate::apodize::apply_first_point_scale;
use crate::baseline::{BaselineMethod, subtract_baseline_in_place};
use crate::digital_filter::apply_post_fft_group_delay_phase;
use crate::error::NmrDspError;
use crate::fft::fftshift;
use crate::linear_prediction::{
    DEFAULT_LP_ORDER, MAX_LP_2D_F1_POINTS, apply_linear_prediction_2d_f1,
};
use crate::nus2d::{IstConfig, reconstruct_ist_s, validate_nus_schedule};
use crate::phase::is_phase_edited_pulprog;

/// Default total byte budget of the [`Pipeline2D`] result cache (`256 MiB`).
pub const DEFAULT_MAX_CACHE_2D_BYTES: usize = 256 * 1024 * 1024;

/// Largest F2 (horizontal) output size in points.
pub const MAX_F2_POINTS: usize = 8192;

/// Largest F1 (vertical) output size in points.
pub const MAX_F1_POINTS: usize = 4096;

/// Smallest output size in either dimension.
const MIN_POINTS: usize = 2;

/// Upper bound on the Burg autoregressive model order.
const MAX_BURG_ORDER: usize = 32;

/// Fewest `t1` points worth fitting an autoregressive model to.
const MIN_BURG_POINTS: usize = 4;

/// Below this many matrix points, thread start-up costs more than it saves.
#[cfg(not(target_arch = "wasm32"))]
const MIN_PARALLEL_POINTS: usize = 32_768;

const ZERO: Complex64 = Complex64::new(0.0, 0.0);

// ---------------------------------------------------------------------------------------------
// Input
// ---------------------------------------------------------------------------------------------

/// Indirect-dimension (F1) quadrature detection scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum QuadMode2D {
    /// One complex row per `t1` point; always displayed in magnitude mode (`COSY`, `HMBC`).
    MagnitudeQF,
    /// Alternating cosine / sine rows.
    States,
    /// Alternating cosine / sine rows with every second pair sign-inverted.
    StatesTppi,
    /// One row per `t1` point at half the dwell time, pulse phase advanced 90 degrees per row.
    Tppi,
    /// Alternating echo / antiecho (`P` / `N`) rows from gradient coherence selection.
    EchoAntiecho,
}

impl QuadMode2D {
    /// Acquired rows that combine into one `t1` point.
    #[must_use]
    pub fn rows_per_increment(self) -> usize {
        match self {
            Self::MagnitudeQF | Self::Tppi => 1,
            Self::States | Self::StatesTppi | Self::EchoAntiecho => 2,
        }
    }

    /// Whether Bruker data acquired this way runs backwards in F1.
    ///
    /// In `QF` and echo-antiecho data the gradients or phase cycle select the coherence that
    /// rotates against the direct dimension. Compared with TopSpin's own `2rr` for COSY and HMBC
    /// (`QF`) and HSQC (echo-antiecho); hypercomplex and TPPI data are not affected.
    #[must_use]
    pub fn bruker_f1_reversed(self) -> bool {
        matches!(self, Self::MagnitudeQF | Self::EchoAntiecho)
    }

    /// What to add to TopSpin's `PHC0` of F2, in degrees, for Bruker data acquired this way.
    ///
    /// TopSpin combines echo and antiecho rows a quarter turn away from the combination here. With
    /// this, signed intensities agree best with TopSpin's own `2rr` of sensitivity-improved HSQC.
    #[must_use]
    pub fn bruker_f2_ph0_offset(self) -> f64 {
        if matches!(self, Self::EchoAntiecho) { -90.0 } else { 0.0 }
    }
}

/// Calibration of one frequency axis.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AxisParams2D {
    /// Spectral width in Hz. For `TPPI` this is the displayed width, not the doubled row rate.
    pub sw_hz: f64,
    /// Reference frequency in MHz (Hz per ppm).
    pub sf_mhz: f64,
    /// Chemical shift at the centre of the spectrum (index `N / 2`).
    pub carrier_ppm: f64,
    /// `true` when resonances above the carrier rotate as `exp(-i * w * t)`. On F1 this is
    /// equivalent to swapping echo and antiecho, or negating the sine rows.
    pub reversed: bool,
}

impl AxisParams2D {
    /// Axis with the default rotation sense (`reversed = false`).
    #[must_use]
    pub fn new(sw_hz: f64, sf_mhz: f64, carrier_ppm: f64) -> Self {
        Self {
            sw_hz,
            sf_mhz,
            carrier_ppm,
            reversed: false,
        }
    }

    /// Spectral width in ppm.
    #[must_use]
    pub fn sw_ppm(&self) -> f64 {
        self.sw_hz / self.sf_mhz
    }

    /// Chemical shift of (fractional) point `k` on an axis of `n` points.
    #[must_use]
    pub fn ppm_at(&self, k: f64, n: usize) -> f64 {
        self.carrier_ppm + self.sw_ppm() * (0.5 - k / n.max(1) as f64)
    }

    /// Fractional point index of `ppm` on an axis of `n` points (inverse of [`Self::ppm_at`]).
    #[must_use]
    pub fn index_of_ppm(&self, ppm: f64, n: usize) -> f64 {
        (0.5 - (ppm - self.carrier_ppm) / self.sw_ppm()) * n as f64
    }

    fn ppm_axis(&self, n: usize) -> Vec<f64> {
        (0..n).map(|k| self.ppm_at(k as f64, n)).collect()
    }

    fn validate(
        &self,
        sw: &'static str,
        sf: &'static str,
        car: &'static str,
    ) -> Result<(), NmrDspError> {
        for (param, v) in [(sw, self.sw_hz), (sf, self.sf_mhz)] {
            if !(v.is_finite() && v > 0.0) {
                return Err(invalid(param, format!("must be finite and > 0 (got {v})")));
            }
        }
        require_finite(car, self.carrier_ppm)?;
        let (left, right, width) = (self.ppm_at(0.0, 1), self.ppm_at(1.0, 1), self.sw_ppm());
        if left.is_finite() && right.is_finite() && width.is_finite() && width > 0.0 {
            Ok(())
        } else {
            Err(invalid(
                sw,
                format!("spectral width of {width} ppm is not representable"),
            ))
        }
    }
}

/// Raw time-domain 2D data set.
#[derive(Debug, Clone, PartialEq)]
pub struct RawMatrix2D {
    /// Acquired rows (FIDs). An unpaired final row of a hypercomplex experiment is ignored.
    pub rows: usize,
    /// Complex points per row.
    pub cols: usize,
    /// Row-major samples, `rows * cols` long.
    pub data: Vec<Complex64>,
    /// F1 quadrature scheme.
    pub quad_f1: QuadMode2D,
    /// Direct (F2, horizontal) axis.
    pub f2: AxisParams2D,
    /// Indirect (F1, vertical) axis.
    pub f1: AxisParams2D,
    /// Pulse program name (may be empty); decides [`Processed2D::is_phase_edited`].
    pub pulprog: String,
}

impl RawMatrix2D {
    /// Build a [`RawMatrix2D`] and matching acquisition-seeded [`DspRecipe2D`] from a parsed
    /// [`Bruker2D`] folder containing raw `ser` data (preserving `FnTYPE`, `nuslist`, `IN0`, and
    /// half-dwell initial `t1(0)` delay metadata).
    ///
    /// # Errors
    /// Returns [`NmrDspError::EmptyInput`] when `exp.ser` is absent.
    pub fn from_bruker2d(exp: &Bruker2D) -> Result<(Self, DspRecipe2D), NmrDspError> {
        let ser = exp
            .ser
            .as_ref()
            .ok_or(NmrDspError::EmptyInput { what: "Bruker 2D ser" })?;
        let scale = exp.ser_scale();
        let data = if (scale - 1.0).abs() > 1e-12 {
            ser.data.iter().map(|z| *z * scale).collect()
        } else {
            ser.data.clone()
        };
        let quad_f1 = match exp.fn_mode {
            FnMode2D::TPPI => QuadMode2D::Tppi,
            FnMode2D::States => QuadMode2D::States,
            FnMode2D::StatesTppi => QuadMode2D::StatesTppi,
            FnMode2D::EchoAntiecho => QuadMode2D::EchoAntiecho,
            FnMode2D::QF | FnMode2D::QSEQ | FnMode2D::Undefined => QuadMode2D::MagnitudeQF,
        };
        let pulprog = if exp.acqus.pulprog.is_empty() {
            exp.acqu2s.pulprog.clone()
        } else {
            exp.acqus.pulprog.clone()
        };
        let mut f1 = AxisParams2D::new(
            exp.acqu2s.sw_hz,
            exp.acqu2s.bf1,
            exp.acqu2s.carrier_ppm(),
        );
        f1.reversed = quad_f1.bruker_f1_reversed();
        let raw = Self {
            rows: ser.rows_f1,
            cols: ser.cols_f2,
            data,
            quad_f1,
            f2: AxisParams2D::new(exp.acqus.sw_hz, exp.acqus.bf1, exp.acqus.o1p),
            f1,
            pulprog,
        };

        let grpdly = crate::digital_filter::analyze_digital_filter(
            &exp.acqus,
            ser.row(0).unwrap_or(&[]),
        )
        .effective_grpdly;
        let magnitude_mode = quad_f1 == QuadMode2D::MagnitudeQF
            || (matches!(
                exp.experiment_type,
                Experiment2DType::COSY | Experiment2DType::HMBC
            ) && exp.procs.is_none());
        let (f2_ph0_deg, f2_ph1_deg) = match exp.procs.as_ref() {
            Some(p) => (p.phc0, p.phc1),
            None if grpdly > 0.0 => (-180.0 * grpdly, 0.0),
            None => (0.0, 0.0),
        };
        let f2_ph0_deg = f2_ph0_deg + quad_f1.bruker_f2_ph0_offset();
        let (f1_ph0_deg, f1_ph1_deg, f1_phase_explicit) = match exp.proc2s.as_ref() {
            Some(p) => (p.phc0, p.phc1, true),
            None => (0.0, 0.0, false),
        };
        let td_inc = exp.acqu2s.td / quad_f1.rows_per_increment();
        let nus_f1_full_points = if exp.is_nus()
            && (MIN_POINTS..=MAX_F1_POINTS).contains(&td_inc)
            && td_inc.is_power_of_two()
            && exp
                .nus_schedule
                .as_ref()
                .is_none_or(|s| td_inc >= s.len() && s.last().is_none_or(|&m| m < td_inc))
        {
            Some(td_inc)
        } else {
            None
        };

        let fcor_f1 = exp
            .proc2s
            .as_ref()
            .map_or(default_fcor_f1(), |p| p.fcor.clamp(0.0, 2.0));

        let recipe = DspRecipe2D {
            f2_ph0_deg,
            f2_ph1_deg,
            f1_ph0_deg,
            f1_ph1_deg,
            magnitude_mode,
            group_delay_f2: grpdly,
            fcor_f1,
            fn_type: exp.fn_type,
            nus_schedule: exp.nus_schedule.clone(),
            nus_f1_full_points,
            in0_s: exp.in0_s,
            initial_delay_half_dwell: exp.initial_delay_half_dwell,
            f1_phase_explicit,
            ..DspRecipe2D::default()
        };
        Ok((raw, recipe))
    }
}

/// Row, phase in degrees and height of every peak, given two spectra a quarter turn apart in F1.
///
/// The phase of a line is symmetric about its top, so weighing the points around it by their
/// height gives the phase there, also when the top is between two points.
#[allow(clippy::cast_precision_loss)]
fn phases_at_peaks(a: &Processed2D, b: &Processed2D, top: f64) -> Vec<(f64, f64, f64)> {
    /// Lowest peak, as a part of the tallest one and of the tallest in its column: t1 noise lies
    /// in the columns of tall peaks.
    const LOWEST: f64 = 0.05;
    const IN_COLUMN: f64 = 0.15;
    const AROUND: usize = 3;
    let (rows, cols) = (a.rows_f1, a.cols_f2);
    let (half, water) = (cols / 2, cols / 40);
    let point = |i: usize, j: usize| Complex64::new(a.real[i * cols + j], b.real[i * cols + j]);
    let mut out = Vec::new();
    for j in (1..cols.saturating_sub(1)).filter(|j| j.abs_diff(half) > water) {
        let column: Vec<f64> = (0..rows).map(|i| point(i, j).norm()).collect();
        let tallest = column.iter().fold(0.0_f64, |m, v| m.max(*v));
        let lowest = (LOWEST * top).max(IN_COLUMN * tallest);
        for i in AROUND..rows.saturating_sub(AROUND) {
            let v = column[i];
            let here = i - AROUND..=i + AROUND;
            if v < lowest
                || column[here.clone()].iter().any(|w| *w > v)
                || point(i, j - 1).norm() > v
                || point(i, j + 1).norm() > v
            {
                continue;
            }
            let (mut sum, mut row, mut weight) = (Complex64::new(0.0, 0.0), 0.0, 0.0);
            for k in here {
                let w = column[k] * column[k];
                sum += point(k, j) * w;
                row += k as f64 * w;
                weight += w;
            }
            out.push((row / weight, sum.arg().to_degrees(), v));
        }
    }
    out
}

/// Line through phases (degrees, known up to half turns) at places along an axis, weighed by
/// height: the phase at zero and the slope. The slope is zero unless it is well above its error.
#[allow(clippy::cast_precision_loss)]
fn fit_phase_line(peaks: &[(f64, f64, f64)]) -> Option<(f64, f64)> {
    /// How many times its error a slope has to be, and the steepest one looked for.
    const SURE: f64 = 4.0;
    const STEEPEST: i32 = 90;
    let weight: f64 = peaks.iter().map(|p| p.2).sum();
    if peaks.is_empty() || weight <= 0.0 {
        return None;
    }
    // Twice the angle is the same for both signs of a peak. The length of the sum tells how well
    // the phases agree, its direction what they agree on.
    let agreed = |slope: f64| {
        let turn = |p: &(f64, f64, f64)| Complex64::from_polar(p.2, (2.0 * (p.1 - slope * p.0)).to_radians());
        peaks.iter().map(turn).sum::<Complex64>() / weight
    };
    let at = |z: Complex64| z.arg().to_degrees() / 2.0;
    let flat = agreed(0.0);
    let slope = (-STEEPEST..=STEEPEST)
        .map(f64::from)
        .max_by(|x, y| agreed(*x).norm().total_cmp(&agreed(*y).norm()))?;
    let steep = agreed(slope);
    let mean = peaks.iter().map(|p| p.0 * p.2).sum::<f64>() / weight;
    let spread = peaks.iter().map(|p| (p.0 - mean).powi(2) * p.2).sum::<f64>() / weight;
    let count = weight * weight / peaks.iter().map(|p| p.2 * p.2).sum::<f64>();
    // For small angles the length of the sum is 1 - 2 s^2.
    let scatter = ((1.0 - steep.norm()).max(0.0) / 2.0).sqrt().to_degrees().max(1.0);
    let error = scatter / (spread.max(1e-12) * (count - 2.0).max(1e-3)).sqrt();
    let sure = slope.abs() > SURE * error;
    Some(if sure { (at(steep), slope) } else { (at(flat), 0.0) })
}

/// Derive default indirect-dimension (`F1`) zero- and first-order phase `(ph0_deg, ph1_deg)`
/// from the initial `t1` dwell increment `in0_s`, `F1` spectral width `sw1_hz`, and half-dwell
/// initial `t1(0)` delay flag `initial_delay_half_dwell`.
///
/// Half-dwell initial `t1(0) = 0.5 / SW1` acquisitions require `(-90.0, 180.0)` degrees
/// (Marion & Bax 1989), whereas zero-delay initial `t1(0)` acquisitions return `(0.0, 0.0)`.
#[must_use]
pub fn derive_default_f1_phase(
    in0_s: Option<f64>,
    sw1_hz: f64,
    initial_delay_half_dwell: bool,
) -> (f64, f64) {
    if !(sw1_hz.is_finite() && sw1_hz > 0.0) || !initial_delay_half_dwell {
        return (0.0, 0.0);
    }
    if let Some(in0) = in0_s {
        if !(in0.is_finite() && in0 > 0.0) {
            return (0.0, 0.0);
        }
        // Single-delay pulse sequences use IN0 = 1 / SW1; split-delay sequences use IN0 = 0.5 / SW1.
        let ratio = in0 * sw1_hz;
        if !(0.20..=1.50).contains(&ratio) {
            return (0.0, 0.0);
        }
    }
    (-90.0, 180.0)
}

// ---------------------------------------------------------------------------------------------
// Recipe
// ---------------------------------------------------------------------------------------------

/// Window function for one dimension.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Apodization2D {
    /// No windowing.
    #[default]
    None,
    /// Exponential line broadening `exp(-pi * lb_hz * t)`.
    Em {
        /// Line broadening in Hz.
        lb_hz: f64,
    },
    /// Shifted sine-bell `sin(phi + (pi - phi) * u)` with `u` running from 0 to 1.
    Sine {
        /// Shift `phi` in degrees, `[0, 180)`: `0` = sine, `90` = cosine (`180 / SSB`).
        shift_deg: f64,
    },
    /// Squared shifted sine-bell.
    Qsine {
        /// Shift `phi` in degrees, `[0, 180)`: `0` = sine, `90` = cosine (`180 / SSB`).
        shift_deg: f64,
    },
}

impl Apodization2D {
    fn validate(self, param: &'static str) -> Result<(), NmrDspError> {
        match self {
            Self::None => Ok(()),
            Self::Em { lb_hz } => require_finite(param, lb_hz),
            Self::Sine { shift_deg } | Self::Qsine { shift_deg } => {
                if (0.0..180.0).contains(&shift_deg) {
                    Ok(())
                } else {
                    Err(invalid(
                        param,
                        format!("sine-bell shift must be in [0, 180) degrees (got {shift_deg})"),
                    ))
                }
            }
        }
    }

    /// Window samples for `n` points spaced `dwell_s` apart.
    fn weights(self, n: usize, dwell_s: f64) -> Vec<f64> {
        if n < 2 {
            return vec![1.0; n];
        }
        let bell = |shift_deg: f64, i: usize| {
            let phi = shift_deg.to_radians();
            (phi + (PI - phi) * i as f64 / (n - 1) as f64).sin()
        };
        (0..n)
            .map(|i| match self {
                Self::None => 1.0,
                // The clamp keeps absurd negative broadenings finite instead of overflowing.
                Self::Em { lb_hz } => (-PI * lb_hz * dwell_s * i as f64)
                    .clamp(-700.0, 100.0)
                    .exp(),
                Self::Sine { shift_deg } => bell(shift_deg, i),
                Self::Qsine { shift_deg } => bell(shift_deg, i).powi(2),
            })
            .collect()
    }
}

fn default_fcor_f1() -> f64 {
    0.5
}

fn default_f1_lp_order() -> usize {
    DEFAULT_LP_ORDER
}

fn is_false(flag: &bool) -> bool {
    !*flag
}

fn is_default_ist_config(cfg: &IstConfig) -> bool {
    *cfg == IstConfig::default()
}

/// Deterministic, non-destructive 2D processing recipe.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DspRecipe2D {
    /// F2 window function.
    pub f2_apod: Apodization2D,
    /// F1 window function, applied over the linearly predicted length.
    pub f1_apod: Apodization2D,
    /// F2 output points, clamped to [`MAX_F2_POINTS`] and rounded up to a power of two
    /// (`None` = double the acquired length). Sizes below the data length truncate the FID.
    pub f2_zf_size: Option<usize>,
    /// F1 output points, clamped to [`MAX_F1_POINTS`] and rounded up to a power of two
    /// (`None` = double the predicted length). Sizes below the data length truncate `t1`.
    pub f1_zf_size: Option<usize>,
    /// `t1` points to append by forward Burg linear prediction (`0` = off), limited to the
    /// number of measured points.
    pub f1_linear_prediction_points: usize,
    /// F2 zero-order phase in degrees.
    pub f2_ph0_deg: f64,
    /// F2 first-order phase in degrees across the full width.
    pub f2_ph1_deg: f64,
    /// F2 first-order pivot as a fraction of the axis (`0` = highest ppm).
    pub f2_pivot_frac: f64,
    /// F1 zero-order phase in degrees.
    pub f1_ph0_deg: f64,
    /// F1 first-order phase in degrees across the full width.
    pub f1_ph1_deg: f64,
    /// F1 first-order pivot as a fraction of the axis (`0` = highest ppm).
    pub f1_pivot_frac: f64,
    /// Display `hypot(re, im)` instead of the phased real part.
    ///
    /// For echo-antiecho data only the echo rows contribute (antiecho rows if F1 is reversed): the
    /// other pathway cancels in the recombination.
    pub magnitude_mode: bool,
    /// Subtract each column's off-peak median. This removes the constant part of a `t1` ridge
    /// (all of it in magnitude mode); zero-mean signed `t1` noise is left as is.
    pub t1_noise_subtract: bool,
    /// Replace each point by the smaller of itself and its diagonal mirror image, keeping its
    /// sign. Requires the same nucleus on both axes.
    pub symmetrize_homonuclear: bool,
    /// `arPLS` baseline correction of every row.
    pub baseline_f2: bool,
    /// `arPLS` baseline correction of every column.
    pub baseline_f1: bool,
    /// F2 digital-filter group delay in complex points (see the module notes on phase).
    pub group_delay_f2: f64,
    /// First-point multiplier applied to the first F1 (`t1 = 0`) increment before F1 FFT
    /// (Bruker `FCOR`, valid range `0.0..=2.0`; default `0.5` suppresses the constant F1 baseline
    /// ridge from one-sided Fourier discretization, `1.0` disables scaling).
    #[serde(default = "default_fcor_f1")]
    pub fcor_f1: f64,
    /// Optional Bruker `FnTYPE` acquisition mode (`2` = Non-Uniform Sampling). When `Some(2)`,
    /// [`Pipeline2D::process`] refuses to run a uniform FFT and requires a valid `nus_schedule`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fn_type: Option<i32>,
    /// Optional 0-indexed `t1` Non-Uniform Sampling schedule (`nuslist`). When present, full `F1`
    /// time-domain columns are reconstructed via `IST-S` before `F1` apodization and FFT.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nus_schedule: Option<Vec<usize>>,
    /// Optional full power-of-two `F1` complex `t1` grid length for `IST-S` reconstruction
    /// (derived automatically from `nus_schedule` when `None`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nus_f1_full_points: Option<usize>,
    /// Optional initial `t1` dwell increment `IN[0]` in seconds (used with
    /// `initial_delay_half_dwell` by [`derive_default_f1_phase`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub in0_s: Option<f64>,
    /// `true` when initial `t1(0)` delay corresponds to half-dwell evolution (`(-90°, +180°)`).
    #[serde(default, skip_serializing_if = "is_false")]
    pub initial_delay_half_dwell: bool,
    /// When `true`, `f1_ph0_deg == 0.0 && f1_ph1_deg == 0.0` is treated as an explicit `(0°, 0°)`
    /// override rather than auto-deriving from `in0_s` / `initial_delay_half_dwell`.
    #[serde(default, skip_serializing_if = "is_false")]
    pub f1_phase_explicit: bool,
    /// `IST-S` compressed sensing hyperparameters used when `nus_schedule` is active.
    #[serde(default, skip_serializing_if = "is_default_ist_config")]
    pub ist_config: IstConfig,
    /// Enable forward Burg AR linear prediction along F1 using [`apply_linear_prediction_2d_f1`].
    #[serde(default, skip_serializing_if = "is_false")]
    pub f1_lp_enabled: bool,
    /// Burg AR model order along F1 when `f1_lp_enabled` is `true` (`0` resolves to `16`,
    /// clamped to `1..=32`).
    #[serde(default = "default_f1_lp_order")]
    pub f1_lp_order: usize,
    /// Extra `t1` increments to append along F1 when `f1_lp_enabled` is `true` (`0..=2048`).
    #[serde(default)]
    pub f1_lp_points: usize,
}

impl Default for DspRecipe2D {
    /// Phase-sensitive processing with cosine-squared windows and no optional clean-up.
    fn default() -> Self {
        Self {
            f2_apod: Apodization2D::Qsine { shift_deg: 90.0 },
            f1_apod: Apodization2D::Qsine { shift_deg: 90.0 },
            f2_zf_size: None,
            f1_zf_size: None,
            f1_linear_prediction_points: 0,
            f2_ph0_deg: 0.0,
            f2_ph1_deg: 0.0,
            f2_pivot_frac: 0.0,
            f1_ph0_deg: 0.0,
            f1_ph1_deg: 0.0,
            f1_pivot_frac: 0.0,
            magnitude_mode: false,
            t1_noise_subtract: false,
            symmetrize_homonuclear: false,
            baseline_f2: false,
            baseline_f1: false,
            group_delay_f2: 0.0,
            fcor_f1: default_fcor_f1(),
            fn_type: None,
            nus_schedule: None,
            nus_f1_full_points: None,
            in0_s: None,
            initial_delay_half_dwell: false,
            f1_phase_explicit: false,
            ist_config: IstConfig::default(),
            f1_lp_enabled: false,
            f1_lp_order: default_f1_lp_order(),
            f1_lp_points: 0,
        }
    }
}

impl DspRecipe2D {
    /// The `(ph0_deg, ph1_deg)` that F1 is processed with: what is set here, or what follows from
    /// the delays of the experiment when nothing is.
    #[must_use]
    pub fn effective_f1_phase(&self, sw1_hz: f64) -> (f64, f64) {
        if !self.f1_phase_explicit && self.f1_ph0_deg == 0.0 && self.f1_ph1_deg == 0.0 {
            derive_default_f1_phase(self.in0_s, sw1_hz, self.initial_delay_half_dwell)
        } else {
            (self.f1_ph0_deg, self.f1_ph1_deg)
        }
    }

    fn validate(&self) -> Result<(), NmrDspError> {
        self.f2_apod.validate("f2_apod")?;
        self.f1_apod.validate("f1_apod")?;
        for (param, v) in [
            ("f2_ph0_deg", self.f2_ph0_deg),
            ("f2_ph1_deg", self.f2_ph1_deg),
            ("f2_pivot_frac", self.f2_pivot_frac),
            ("f1_ph0_deg", self.f1_ph0_deg),
            ("f1_ph1_deg", self.f1_ph1_deg),
            ("f1_pivot_frac", self.f1_pivot_frac),
            ("group_delay_f2", self.group_delay_f2),
        ] {
            require_finite(param, v)?;
        }
        if !(self.fcor_f1.is_finite() && (0.0..=2.0).contains(&self.fcor_f1)) {
            return Err(invalid(
                "fcor_f1",
                format!("must be finite and in 0.0..=2.0 (got {})", self.fcor_f1),
            ));
        }
        if let Some(in0) = self.in0_s
            && !(in0.is_finite() && in0 >= 0.0)
        {
            return Err(invalid(
                "in0_s",
                format!("must be finite and >= 0.0 (got {in0})"),
            ));
        }
        if let Some(ft) = self.fn_type
            && ft < 0
        {
            return Err(invalid(
                "fn_type",
                format!("must be non-negative (got {ft})"),
            ));
        }
        self.ist_config.validate()?;
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// Output
// ---------------------------------------------------------------------------------------------

/// Processed real 2D spectrum with axes, projections, and noise estimate.
#[derive(Debug, Clone, PartialEq)]
pub struct Processed2D {
    /// Points along F1 (vertical).
    pub rows_f1: usize,
    /// Points along F2 (horizontal).
    pub cols_f2: usize,
    /// Row-major intensities, `rows_f1 * cols_f2` long; index 0 is the highest ppm on both axes.
    pub real: Vec<f64>,
    /// F2 chemical shifts, descending, `cols_f2` long.
    pub f2_ppm_axis: Vec<f64>,
    /// F1 chemical shifts, descending, `rows_f1` long.
    pub f1_ppm_axis: Vec<f64>,
    /// Largest `|intensity|` in each column (`cols_f2` long, never negative).
    pub f2_sky_proj: Vec<f64>,
    /// Largest `|intensity|` in each row (`rows_f1` long, never negative).
    pub f1_sky_proj: Vec<f64>,
    /// Signed sum of each column (`cols_f2` long).
    pub f2_sum_proj: Vec<f64>,
    /// Signed sum of each row (`rows_f1` long).
    pub f1_sum_proj: Vec<f64>,
    /// Robust (`1.4826 * MAD`) standard deviation of the matrix background.
    pub noise_sigma: f64,
    /// `true` when opposite peak signs carry multiplicity (e.g. edited HSQC): the pulse program
    /// is phase-edited and the spectrum is not in magnitude mode.
    pub is_phase_edited: bool,
    /// BLAKE3 digest of the raw data, axes, quadrature mode, pulse program **and** recipe, so it
    /// identifies this spectrum rather than the recipe alone. Also the cache key.
    pub recipe_hash: [u8; 32],
    /// Diagnostic warnings flagging cross-peaks within 3% of the F1 sweep boundaries or
    /// opposite-phase folding anomalies on narrow-`SW` non-edited HSQC/HMBC spectra.
    pub f1_folding_warnings: Vec<String>,
}

impl Processed2D {
    /// Approximate heap footprint, as charged against the cache budget.
    #[must_use]
    pub fn estimated_bytes(&self) -> usize {
        let values = self.real.len()
            + self.f2_ppm_axis.len()
            + self.f1_ppm_axis.len()
            + self.f2_sky_proj.len()
            + self.f1_sky_proj.len()
            + self.f2_sum_proj.len()
            + self.f1_sum_proj.len();
        let warning_bytes: usize = self
            .f1_folding_warnings
            .iter()
            .map(|s| s.len() + std::mem::size_of::<String>())
            .sum();
        values * std::mem::size_of::<f64>() + warning_bytes + std::mem::size_of::<Self>()
    }
}

// ---------------------------------------------------------------------------------------------
// Pipeline + cache
// ---------------------------------------------------------------------------------------------

#[derive(Debug)]
struct CacheEntry {
    spectrum: Arc<Processed2D>,
    bytes: usize,
    last_used: u64,
}

/// 2D processing pipeline with a BLAKE3-keyed, byte-capped LRU cache of finished spectra.
#[derive(Debug)]
pub struct Pipeline2D {
    entries: HashMap<[u8; 32], CacheEntry>,
    cached_bytes: usize,
    max_cache_bytes: usize,
    tick: u64,
    cache_hits: u64,
}

impl Default for Pipeline2D {
    fn default() -> Self {
        Self::new()
    }
}

impl Pipeline2D {
    /// Pipeline with an empty cache capped at [`DEFAULT_MAX_CACHE_2D_BYTES`].
    #[must_use]
    pub fn new() -> Self {
        Self::with_max_cache_bytes(DEFAULT_MAX_CACHE_2D_BYTES)
    }

    /// Pipeline with a custom cache byte budget (`0` disables caching).
    #[must_use]
    pub fn with_max_cache_bytes(max_bytes: usize) -> Self {
        Self {
            entries: HashMap::new(),
            cached_bytes: 0,
            max_cache_bytes: max_bytes,
            tick: 0,
            cache_hits: 0,
        }
    }

    /// Cache byte budget.
    #[must_use]
    pub fn max_cache_bytes(&self) -> usize {
        self.max_cache_bytes
    }

    /// Bytes currently held by the cache.
    #[must_use]
    pub fn cached_bytes(&self) -> usize {
        self.cached_bytes
    }

    /// Number of cached spectra.
    #[must_use]
    pub fn cached_entries(&self) -> usize {
        self.entries.len()
    }

    /// Number of [`Self::process`] calls answered from the cache.
    #[must_use]
    pub fn cache_hits(&self) -> u64 {
        self.cache_hits
    }

    /// Change the byte budget, evicting least recently used spectra until it is met.
    pub fn set_max_cache_bytes(&mut self, max_bytes: usize) {
        self.max_cache_bytes = max_bytes;
        self.evict_to(max_bytes);
    }

    /// Drop every cached spectrum.
    pub fn clear_cache(&mut self) {
        self.entries.clear();
        self.cached_bytes = 0;
    }

    /// Process `raw` according to `recipe`, reusing a cached result when neither has changed.
    ///
    /// A spectrum larger than the whole budget (an `8192 x 4096` result is) is returned without
    /// being cached.
    ///
    /// # Errors
    /// * [`NmrDspError::EmptyInput`] when the matrix has no rows, columns, or samples.
    /// * [`NmrDspError::InvalidParameter`] when dimensions, samples, axes, or recipe values are
    ///   inconsistent or non-finite, a hypercomplex experiment has no complete row pair, or
    ///   symmetrization is requested for two different nuclei.
    /// * [`NmrDspError::Numerical`] when intensities overflow `f64`.
    pub fn process(
        &mut self,
        raw: &RawMatrix2D,
        recipe: &DspRecipe2D,
    ) -> Result<Arc<Processed2D>, NmrDspError> {
        let plan = Plan2D::new(raw, recipe)?;
        let key = content_key(raw, recipe)?;

        self.tick += 1;
        if let Some(entry) = self.entries.get_mut(&key) {
            entry.last_used = self.tick;
            self.cache_hits += 1;
            return Ok(Arc::clone(&entry.spectrum));
        }

        let spectrum = Arc::new(run(raw, recipe, &plan, key)?);
        let bytes = spectrum.estimated_bytes();
        if bytes <= self.max_cache_bytes {
            self.evict_to(self.max_cache_bytes - bytes);
            self.cached_bytes += bytes;
            let entry = CacheEntry {
                spectrum: Arc::clone(&spectrum),
                bytes,
                last_used: self.tick,
            };
            self.entries.insert(key, entry);
        }
        Ok(spectrum)
    }

    /// Zero-order F2 phase (degrees) at which the peaks are in pure absorption, whatever their
    /// signs; `None` for magnitude spectra and when there is nothing to go by.
    ///
    /// At any phase the spectrum is `a cos(x) + b sin(x)` of two spectra a quarter turn apart. An
    /// absorption line is narrower and higher than a dispersion line of the same area, so the sum
    /// of fourth powers is largest in absorption, also with peaks of both signs as in an edited
    /// HSQC. Of the two answers half a turn apart, the one with more positive signal is given.
    /// Points near the carrier do not count, because that is where the water is.
    ///
    /// # Errors
    /// As [`Self::process`].
    pub fn estimate_f2_phase(
        &mut self,
        raw: &RawMatrix2D,
        recipe: &DspRecipe2D,
    ) -> Result<Option<f64>, NmrDspError> {
        let turned = |deg: f64| DspRecipe2D { f2_ph0_deg: recipe.f2_ph0_deg + deg, ..recipe.clone() };
        let Some((a, b, top)) = self.quarter_turn(raw, turned)? else {
            return Ok(None);
        };
        let (half, water) = (a.cols_f2 / 2, a.cols_f2 / 40);
        // Sums of a^(4-i) b^i, and the same of cubes for the sign.
        let (mut fourth, mut third) = ([0.0_f64; 5], [0.0_f64; 4]);
        for (k, (x, y)) in a.real.iter().zip(&b.real).enumerate() {
            if (k % a.cols_f2).abs_diff(half) <= water {
                continue;
            }
            let (x, y) = (x / top, y / top);
            for (i, s) in (0_i32..).zip(&mut fourth) {
                *s += x.powi(4 - i) * y.powi(i);
            }
            for (i, s) in (0_i32..).zip(&mut third) {
                *s += x.powi(3 - i) * y.powi(i);
            }
        }
        let mixed = |deg: f64| {
            let (sin, cos) = deg.to_radians().sin_cos();
            let f = fourth[0] * cos.powi(4)
                + 4.0 * fourth[1] * cos.powi(3) * sin
                + 6.0 * fourth[2] * (cos * sin).powi(2)
                + 4.0 * fourth[3] * cos * sin.powi(3)
                + fourth[4] * sin.powi(4);
            let t = third[0] * cos.powi(3)
                + 3.0 * third[1] * cos.powi(2) * sin
                + 3.0 * third[2] * cos * sin.powi(2)
                + third[3] * sin.powi(3);
            (f, t)
        };
        let best = (0..360)
            .map(|half_deg| f64::from(half_deg) * 0.5)
            .max_by(|x, y| mixed(*x).0.total_cmp(&mixed(*y).0))
            .unwrap_or(0.0);
        let turn = if mixed(best).1 < 0.0 { 180.0 } else { 0.0 };
        Ok(Some(crate::phase::wrap_deg_180(recipe.f2_ph0_deg + best + turn)))
    }

    /// Zero- and first-order F1 phase (degrees) at which the peaks are in pure absorption; `None`
    /// as for [`Self::estimate_f2_phase`]. Phase F2 first.
    ///
    /// The phase is read at the top of every peak, and a line is fitted through them. Its slope is
    /// there when the first `t1` point is late, for which the length of the pulses is enough; it
    /// is taken as zero unless it is well above its error. Peaks keep their sign, because half a
    /// turn in F1 is the same as half a turn in F2.
    ///
    /// # Errors
    /// As [`Self::process`].
    #[allow(clippy::cast_precision_loss)]
    pub fn estimate_f1_phase(
        &mut self,
        raw: &RawMatrix2D,
        recipe: &DspRecipe2D,
    ) -> Result<Option<(f64, f64)>, NmrDspError> {
        let (ph0, ph1) = recipe.effective_f1_phase(raw.f1.sw_hz);
        let turned = |deg: f64| DspRecipe2D {
            f1_ph0_deg: ph0 + deg,
            f1_ph1_deg: ph1,
            f1_phase_explicit: true,
            ..recipe.clone()
        };
        let Some((a, b, top)) = self.quarter_turn(raw, turned)? else {
            return Ok(None);
        };
        // (place along F1, phase, height) of every peak.
        let peaks: Vec<(f64, f64, f64)> = phases_at_peaks(&a, &b, top)
            .into_iter()
            .map(|(row, deg, height)| (row / a.rows_f1 as f64 - recipe.f1_pivot_frac, deg, height))
            .collect();
        let Some((zero, first)) = fit_phase_line(&peaks) else {
            return Ok(None);
        };
        // Turned the short way at the middle of the spectrum, the peaks keep their sign.
        let middle = zero + first * (0.5 - recipe.f1_pivot_frac);
        let half_turns = (middle / 180.0).round() * 180.0;
        Ok(Some((crate::phase::wrap_deg_180(ph0 + zero - half_turns), ph1 + first)))
    }

    /// The spectra with the phases `turned(0)` and `turned(90)`, and the height of the tallest
    /// peak in them: together they are every point as a complex number. `None` for magnitude
    /// spectra and when there are no peaks outside the water at the carrier of F2.
    fn quarter_turn(
        &mut self,
        raw: &RawMatrix2D,
        turned: impl Fn(f64) -> DspRecipe2D,
    ) -> Result<Option<(Arc<Processed2D>, Arc<Processed2D>, f64)>, NmrDspError> {
        let at = |deg: f64| DspRecipe2D {
            baseline_f2: false,
            baseline_f1: false,
            t1_noise_subtract: false,
            symmetrize_homonuclear: false,
            ..turned(deg)
        };
        if at(0.0).magnitude_mode || raw.quad_f1 == QuadMode2D::MagnitudeQF {
            return Ok(None);
        }
        let (a, b) = (self.process(raw, &at(0.0))?, self.process(raw, &at(90.0))?);
        let (half, water) = (a.cols_f2 / 2, a.cols_f2 / 40);
        let (mut top, mut top_at) = (0.0_f64, 0);
        for (k, (x, y)) in a.real.iter().zip(&b.real).enumerate() {
            let (v, from) = (x.hypot(*y), (k % a.cols_f2).abs_diff(half));
            if from > water && v > top {
                (top, top_at) = (v, from);
            }
        }
        // Highest right beside the water: that is its tail, and there are no peaks.
        Ok((top > 0.0 && top_at > water + 2).then_some((a, b, top)))
    }

    /// Process a parsed [`Bruker2D`] folder from its raw `ser` matrix, automatically propagating
    /// `FnTYPE` / `nuslist` (`IST-S` NUS reconstruction) and `IN0` half-dwell F1 phase defaults.
    ///
    /// When `recipe_override` is `Some(r)`, user processing settings are combined with the
    /// experiment's NUS / `IN0` metadata whenever those fields were left unset on `r`.
    ///
    /// # Errors
    /// Returns [`NmrDspError`] if `ser` is missing, `FnTYPE = 2` lacks a valid `nuslist`, or
    /// 2D DSP validation/reconstruction fails.
    pub fn process_bruker2d(
        &mut self,
        exp: &Bruker2D,
        recipe_override: Option<&DspRecipe2D>,
    ) -> Result<Arc<Processed2D>, NmrDspError> {
        let (raw, auto_recipe) = RawMatrix2D::from_bruker2d(exp)?;
        let effective = match recipe_override {
            None => auto_recipe,
            Some(user) => {
                let mut merged = user.clone();
                if merged.fn_type.is_none() {
                    merged.fn_type = auto_recipe.fn_type;
                }
                if merged.nus_schedule.is_none() {
                    merged.nus_schedule = auto_recipe.nus_schedule;
                }
                if merged.nus_f1_full_points.is_none() {
                    merged.nus_f1_full_points = auto_recipe.nus_f1_full_points;
                }
                if merged.in0_s.is_none() {
                    merged.in0_s = auto_recipe.in0_s;
                }
                if !merged.initial_delay_half_dwell {
                    merged.initial_delay_half_dwell = auto_recipe.initial_delay_half_dwell;
                }
                merged
            }
        };
        self.process(&raw, &effective)
    }

    fn evict_to(&mut self, budget: usize) {
        while self.cached_bytes > budget {
            let Some(oldest) = self
                .entries
                .iter()
                .min_by_key(|(_, e)| e.last_used)
                .map(|(k, _)| *k)
            else {
                break;
            };
            if let Some(entry) = self.entries.remove(&oldest) {
                self.cached_bytes -= entry.bytes;
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Validation, sizing, hashing
// ---------------------------------------------------------------------------------------------

fn invalid(param: &'static str, reason: String) -> NmrDspError {
    NmrDspError::InvalidParameter { param, reason }
}

fn require_finite(param: &'static str, v: f64) -> Result<(), NmrDspError> {
    if v.is_finite() {
        Ok(())
    } else {
        Err(invalid(param, format!("must be finite (got {v})")))
    }
}

/// Clamp before rounding: `next_power_of_two` overflows on huge requests.
fn pow2_size(points: usize, max: usize) -> usize {
    points.clamp(MIN_POINTS, max).next_power_of_two()
}

/// Validated sizes derived from the input and recipe.
#[derive(Debug)]
struct Plan2D {
    /// Output points along F2.
    cols_f2: usize,
    /// Output points along F1.
    rows_f1: usize,
    /// F1 transform length: `rows_f1`, or twice that for `TPPI`.
    fft_f1: usize,
    /// Complex points used from each FID.
    used_cols: usize,
    /// Acquired `t1` increments transformed along F2.
    increments: usize,
    /// Full reconstructed `t1` grid length when `IST-S` NUS reconstruction is active.
    nus_full_f1: Option<usize>,
    /// Dense `t1` time-domain points entering F1 LP, apodization, and FFT.
    f1_time_points: usize,
    /// Linearly predicted `t1` points appended.
    predicted: usize,
    /// `t1` spacing in seconds.
    dwell_f1: f64,
    /// Effective F1 zero-order phase in degrees (after [`derive_default_f1_phase`] fallback).
    eff_f1_ph0_deg: f64,
    /// Effective F1 first-order phase in degrees (after [`derive_default_f1_phase`] fallback).
    eff_f1_ph1_deg: f64,
    /// Whether the output is `hypot(re, im)`.
    magnitude: bool,
}

impl Plan2D {
    fn new(raw: &RawMatrix2D, recipe: &DspRecipe2D) -> Result<Self, NmrDspError> {
        if raw.rows == 0 || raw.cols == 0 || raw.data.is_empty() {
            return Err(NmrDspError::EmptyInput { what: "2D matrix" });
        }
        if raw.rows.checked_mul(raw.cols) != Some(raw.data.len()) {
            return Err(invalid(
                "data",
                format!(
                    "{} samples do not fill {} rows x {} columns",
                    raw.data.len(),
                    raw.rows,
                    raw.cols
                ),
            ));
        }
        raw.f2.validate("f2.sw_hz", "f2.sf_mhz", "f2.carrier_ppm")?;
        raw.f1.validate("f1.sw_hz", "f1.sf_mhz", "f1.carrier_ppm")?;
        recipe.validate()?;
        if recipe.symmetrize_homonuclear && (raw.f1.sf_mhz / raw.f2.sf_mhz - 1.0).abs() > 0.01 {
            return Err(invalid(
                "symmetrize_homonuclear",
                format!(
                    "axes observe different nuclei ({} and {} MHz)",
                    raw.f1.sf_mhz, raw.f2.sf_mhz
                ),
            ));
        }
        let acquired = raw.rows / raw.quad_f1.rows_per_increment();
        if acquired == 0 {
            return Err(invalid(
                "rows",
                format!("{:?} needs at least one complete row pair", raw.quad_f1),
            ));
        }

        // Strict zero-uniform-FFT enforcement for Non-Uniform Sampling (FnTYPE = 2 / nuslist).
        if recipe.fn_type == Some(2) && recipe.nus_schedule.is_none() {
            return Err(invalid(
                "nus_schedule",
                "FnTYPE = 2 (Non-Uniform Sampling) requires a valid nuslist schedule; refusing uniform FFT over sparse packed t1 rows".to_owned(),
            ));
        }

        let cols_f2 = pow2_size(
            recipe.f2_zf_size.unwrap_or(raw.cols.saturating_mul(2)),
            MAX_F2_POINTS,
        );

        // TPPI samples t1 twice as fast as the displayed width needs, so it is transformed at
        // twice the output size and only the positive-frequency half is kept.
        let oversample = if raw.quad_f1 == QuadMode2D::Tppi {
            2
        } else {
            1
        };
        let max_fft = match recipe.f1_zf_size {
            Some(size) => pow2_size(size, MAX_F1_POINTS) * oversample,
            None => MAX_F1_POINTS * oversample,
        };

        let (increments, nus_full_f1, f1_time_points) = if let Some(ref sched) = recipe.nus_schedule
        {
            if raw.quad_f1 == QuadMode2D::Tppi {
                return Err(invalid(
                    "quad_f1",
                    "NUS IST-S reconstruction requires complex/quadrature F1 data (States, States-TPPI, Echo-Antiecho, or QF)".to_owned(),
                ));
            }
            if sched.is_empty() {
                return Err(invalid(
                    "nus_schedule",
                    "NUS schedule is empty; refusing uniform FFT over sparse t1 rows".to_owned(),
                ));
            }
            let n_f1_full = match recipe.nus_f1_full_points {
                Some(n) => {
                    if !(MIN_POINTS..=MAX_F1_POINTS).contains(&n) || !n.is_power_of_two() {
                        return Err(invalid(
                            "nus_f1_full_points",
                            format!(
                                "must be a power of two in {MIN_POINTS}..={MAX_F1_POINTS} (got {n})"
                            ),
                        ));
                    }
                    n
                }
                None => {
                    let max_idx = sched.iter().copied().max().unwrap_or(0);
                    let needed = max_idx
                        .saturating_add(1)
                        .max(sched.len())
                        .max(MIN_POINTS);
                    if needed > MAX_F1_POINTS {
                        return Err(invalid(
                            "nus_schedule",
                            format!(
                                "t1 index {max_idx} exceeds MAX_F1_POINTS ({MAX_F1_POINTS})"
                            ),
                        ));
                    }
                    needed.next_power_of_two()
                }
            };
            validate_nus_schedule(sched, n_f1_full)?;
            if acquired != sched.len() {
                return Err(invalid(
                    "nus_schedule",
                    format!(
                        "nuslist specifies {} t1 increments, but raw matrix holds {acquired} increments ({} rows for {:?})",
                        sched.len(),
                        raw.rows,
                        raw.quad_f1
                    ),
                ));
            }
            (acquired, Some(n_f1_full), n_f1_full.min(max_fft))
        } else {
            let inc = acquired.min(max_fft);
            (inc, None, inc)
        };

        let predicted = if f1_time_points < MIN_BURG_POINTS {
            0
        } else if recipe.f1_lp_enabled && recipe.f1_lp_points > 0 {
            recipe
                .f1_lp_points
                .min(MAX_LP_2D_F1_POINTS)
                .min(max_fft - f1_time_points)
        } else {
            recipe
                .f1_linear_prediction_points
                .min(f1_time_points)
                .min(max_fft - f1_time_points)
        };
        let rows_f1 = match recipe.f1_zf_size {
            Some(size) => pow2_size(size, MAX_F1_POINTS),
            None => pow2_size(
                2 * (f1_time_points + predicted).div_ceil(oversample),
                MAX_F1_POINTS,
            ),
        };

        let (eff_f1_ph0_deg, eff_f1_ph1_deg) = recipe.effective_f1_phase(raw.f1.sw_hz);

        Ok(Self {
            cols_f2,
            rows_f1,
            fft_f1: rows_f1 * oversample,
            used_cols: raw.cols.min(cols_f2),
            increments,
            nus_full_f1,
            f1_time_points,
            predicted,
            dwell_f1: 1.0 / (raw.f1.sw_hz * oversample as f64),
            eff_f1_ph0_deg,
            eff_f1_ph1_deg,
            magnitude: recipe.magnitude_mode || raw.quad_f1 == QuadMode2D::MagnitudeQF,
        })
    }
}

/// BLAKE3 digest of everything that influences the result. Fails on non-finite samples.
fn content_key(raw: &RawMatrix2D, recipe: &DspRecipe2D) -> Result<[u8; 32], NmrDspError> {
    // Hash fixed-size blocks in parallel, then hash the digests: the block size never depends on
    // the thread count, so keys are reproducible across machines.
    const BLOCK: usize = 16_384;
    let mut blocks = vec![([0u8; 32], true); raw.data.len().div_ceil(BLOCK)];
    par_items(
        &mut blocks,
        1,
        raw.data.len(),
        || (),
        |(), b, slot| {
            let samples = &raw.data[b * BLOCK..((b + 1) * BLOCK).min(raw.data.len())];
            let mut h = blake3::Hasher::new();
            let mut bytes = [0u8; 4096];
            let mut finite = true;
            for part in samples.chunks(256) {
                for (dst, z) in bytes.as_chunks_mut::<16>().0.iter_mut().zip(part) {
                    finite &= z.re.is_finite() && z.im.is_finite();
                    let re = if z.re == 0.0 { 0.0_f64 } else { z.re };
                    let im = if z.im == 0.0 { 0.0_f64 } else { z.im };
                    dst[..8].copy_from_slice(&re.to_le_bytes());
                    dst[8..].copy_from_slice(&im.to_le_bytes());
                }
                h.update(&bytes[..part.len() * 16]);
            }
            slot[0] = (*h.finalize().as_bytes(), finite);
        },
    );
    if blocks.iter().any(|(_, finite)| !finite) {
        return Err(invalid("data", "contains non-finite samples".to_owned()));
    }

    let mut h = blake3::Hasher::new();
    h.update(b"nmr-dsp/pipeline2d/v1");
    for (digest, _) in &blocks {
        h.update(digest);
    }
    // Destructure exhaustively so a new field cannot be left out of the key unnoticed.
    let RawMatrix2D {
        rows,
        cols,
        data: _,
        quad_f1,
        f2,
        f1,
        pulprog,
    } = raw;
    for n in [*rows, *cols, pulprog.len()] {
        h.update(&(n as u64).to_le_bytes());
    }
    h.update(pulprog.as_bytes());
    h.update(&[match quad_f1 {
        QuadMode2D::MagnitudeQF => 0,
        QuadMode2D::States => 1,
        QuadMode2D::StatesTppi => 2,
        QuadMode2D::Tppi => 3,
        QuadMode2D::EchoAntiecho => 4,
    }]);
    let canonical_f64 = |v: f64| if v == 0.0 { 0.0_f64 } else { v };
    for axis in [f2, f1] {
        let AxisParams2D {
            sw_hz,
            sf_mhz,
            carrier_ppm,
            reversed,
        } = axis;
        for v in [sw_hz, sf_mhz, carrier_ppm] {
            h.update(&canonical_f64(*v).to_le_bytes());
        }
        h.update(&[u8::from(*reversed)]);
    }

    let DspRecipe2D {
        f2_apod,
        f1_apod,
        f2_zf_size,
        f1_zf_size,
        f1_linear_prediction_points,
        f2_ph0_deg,
        f2_ph1_deg,
        f2_pivot_frac,
        f1_ph0_deg,
        f1_ph1_deg,
        f1_pivot_frac,
        magnitude_mode,
        t1_noise_subtract,
        symmetrize_homonuclear,
        baseline_f2,
        baseline_f1,
        group_delay_f2,
        fcor_f1,
        fn_type,
        nus_schedule,
        nus_f1_full_points,
        in0_s,
        initial_delay_half_dwell,
        f1_phase_explicit,
        ist_config,
        f1_lp_enabled,
        f1_lp_order,
        f1_lp_points,
    } = recipe;
    for apod in [f2_apod, f1_apod] {
        let (tag, v) = match *apod {
            Apodization2D::None => (0u8, 0.0),
            Apodization2D::Em { lb_hz } => (1, lb_hz),
            Apodization2D::Sine { shift_deg } => (2, shift_deg),
            Apodization2D::Qsine { shift_deg } => (3, shift_deg),
        };
        h.update(&[tag]);
        h.update(&canonical_f64(v).to_le_bytes());
    }
    for size in [f2_zf_size, f1_zf_size, nus_f1_full_points] {
        h.update(&[u8::from(size.is_some())]);
        h.update(&(size.unwrap_or(0) as u64).to_le_bytes());
    }
    h.update(&(*f1_linear_prediction_points as u64).to_le_bytes());
    for v in [
        f2_ph0_deg,
        f2_ph1_deg,
        f2_pivot_frac,
        f1_ph0_deg,
        f1_ph1_deg,
        f1_pivot_frac,
        group_delay_f2,
        fcor_f1,
    ] {
        h.update(&canonical_f64(*v).to_le_bytes());
    }
    h.update(
        &[
            magnitude_mode,
            t1_noise_subtract,
            symmetrize_homonuclear,
            baseline_f2,
            baseline_f1,
            initial_delay_half_dwell,
            f1_phase_explicit,
        ]
        .map(|flag| u8::from(*flag)),
    );
    h.update(&[u8::from(fn_type.is_some())]);
    h.update(&fn_type.unwrap_or(0).to_le_bytes());
    match nus_schedule {
        None => {
            h.update(&[0u8]);
        }
        Some(sched) => {
            h.update(&[1u8]);
            h.update(&(sched.len() as u64).to_le_bytes());
            for &idx in sched {
                h.update(&(idx as u64).to_le_bytes());
            }
        }
    }
    h.update(&[u8::from(in0_s.is_some())]);
    h.update(&canonical_f64(in0_s.unwrap_or(0.0)).to_le_bytes());
    let IstConfig {
        max_iterations,
        alpha_start,
        alpha_end,
        convergence_tol,
        bregman_step,
    } = ist_config;
    h.update(&(*max_iterations as u64).to_le_bytes());
    for v in [alpha_start, alpha_end, convergence_tol, bregman_step] {
        h.update(&canonical_f64(*v).to_le_bytes());
    }
    h.update(&[u8::from(*f1_lp_enabled)]);
    h.update(&(*f1_lp_order as u64).to_le_bytes());
    h.update(&(*f1_lp_points as u64).to_le_bytes());
    Ok(*h.finalize().as_bytes())
}

// ---------------------------------------------------------------------------------------------
// Processing stages
// ---------------------------------------------------------------------------------------------

fn run(
    raw: &RawMatrix2D,
    recipe: &DspRecipe2D,
    plan: &Plan2D,
    key: [u8; 32],
) -> Result<Processed2D, NmrDspError> {
    let (rows, cols) = (plan.rows_f1, plan.cols_f2);
    let mut planner = FftPlanner::new();

    // Reversed F2 data take the opposite transform. Conjugating the FIDs instead would also
    // reverse F1 for modes whose t1 modulation is complex (QF, echo-antiecho).
    let fft_f2 = if raw.f2.reversed {
        planner.plan_fft_forward(cols)
    } else {
        planner.plan_fft_inverse(cols)
    };
    let interferogram = transform_f2(raw, recipe, plan, fft_f2);
    let (dense_interferogram, f1_col_stride) = if let Some(n_f1_full) = plan.nus_full_f1 {
        let sched = recipe.nus_schedule.as_deref().ok_or_else(|| {
            invalid(
                "nus_schedule",
                "missing NUS schedule during F1 reconstruction".to_owned(),
            )
        })?;
        let reconstructed = reconstruct_ist_s(
            &interferogram,
            plan.cols_f2,
            sched,
            n_f1_full,
            &recipe.ist_config,
        )?;
        (reconstructed, n_f1_full)
    } else {
        (interferogram, plan.increments)
    };
    let mut columns = transform_f1(
        &dense_interferogram,
        f1_col_stride,
        recipe,
        plan,
        planner.plan_fft_inverse(plan.fft_f1),
    );
    drop(dense_interferogram);
    let mut real = transpose(&columns, cols, rows);

    if recipe.baseline_f2 {
        let method = baseline_method(cols, cols as f64 / plan.used_cols as f64, plan.magnitude);
        par_items(
            &mut real,
            cols,
            rows * cols,
            || (),
            |(), _, row| {
                subtract_baseline_in_place(row, method);
            },
        );
        if recipe.baseline_f1 || recipe.t1_noise_subtract {
            columns = transpose(&real, rows, cols);
        }
    }
    if recipe.baseline_f1 || recipe.t1_noise_subtract {
        let sampled = plan.f1_time_points + plan.predicted;
        let method = baseline_method(rows, plan.fft_f1 as f64 / sampled as f64, plan.magnitude);
        let guard = (2 * plan.fft_f1 / sampled).clamp(1, (rows / 8).max(1));
        par_items(
            &mut columns,
            rows,
            rows * cols,
            Vec::new,
            |scratch, _, column| {
                if recipe.baseline_f1 {
                    subtract_baseline_in_place(column, method);
                }
                if recipe.t1_noise_subtract {
                    subtract_off_peak_median(column, guard, scratch);
                }
            },
        );
        real = transpose(&columns, cols, rows);
    }
    drop(columns);
    if recipe.symmetrize_homonuclear {
        symmetrize(&mut real, rows, cols, &raw.f1, &raw.f2);
    }

    let mut f2_sky_proj = vec![0.0_f64; cols];
    let mut f2_sum_proj = vec![0.0_f64; cols];
    let mut f1_sky_proj = Vec::with_capacity(rows);
    let mut f1_sum_proj = Vec::with_capacity(rows);
    for row in real.chunks_exact(cols) {
        let (mut sky, mut sum) = (0.0_f64, 0.0_f64);
        for ((&v, col_sky), col_sum) in row.iter().zip(&mut f2_sky_proj).zip(&mut f2_sum_proj) {
            let a = v.abs();
            sky = sky.max(a);
            sum += v;
            *col_sky = col_sky.max(a);
            *col_sum += v;
        }
        f1_sky_proj.push(sky);
        f1_sum_proj.push(sum);
    }
    // A sum propagates NaN and infinity, so checking both row and column sums covers every element
    // and catches tall-matrix column-sum overflow as well.
    if !f1_sum_proj.iter().chain(&f2_sum_proj).all(|v| v.is_finite()) {
        return Err(NmrDspError::Numerical {
            stage: "2D transform",
            detail: "intensities overflow f64".to_owned(),
        });
    }

    let noise_sigma = background_sigma(&real);
    let f2_ppm_axis = raw.f2.ppm_axis(cols);
    let f1_ppm_axis = raw.f1.ppm_axis(rows);
    let is_phase_edited = !plan.magnitude && is_phase_edited_pulprog(&raw.pulprog);
    let f1_folding_warnings = detect_f1_folding_warnings(
        &real,
        rows,
        cols,
        &f2_ppm_axis,
        &f1_ppm_axis,
        raw,
        noise_sigma,
        plan.magnitude,
        is_phase_edited,
    );

    Ok(Processed2D {
        rows_f1: rows,
        cols_f2: cols,
        noise_sigma,
        real,
        f2_ppm_axis,
        f1_ppm_axis,
        f2_sky_proj,
        f1_sky_proj,
        f2_sum_proj,
        f1_sum_proj,
        is_phase_edited,
        recipe_hash: key,
        f1_folding_warnings,
    })
}

/// Per-point correction factors `exp(-i * (ph0 + ph1 * (k / n - pivot)))`.
fn phase_factors(n: usize, ph0_deg: f64, ph1_deg: f64, pivot_frac: f64) -> Vec<Complex64> {
    let (ph0, ph1) = (ph0_deg.to_radians(), ph1_deg.to_radians());
    (0..n)
        .map(|k| Complex64::from_polar(1.0, -(ph0 + ph1 * (k as f64 / n as f64 - pivot_frac))))
        .collect()
}

/// Steps 1 and 2: transform every FID along `t2` and merge quadrature rows into one complex row
/// per `t1` point. Returns the interferogram **column-major** (`cols_f2` runs of `increments`).
///
/// Phase-sensitive modes keep `Re(cosine) + i * Re(sine)` of the F2-phased rows. Magnitude mode
/// keeps the full `cosine + i * sine`, so that the result does not depend on the F2 phase.
fn transform_f2(
    raw: &RawMatrix2D,
    recipe: &DspRecipe2D,
    plan: &Plan2D,
    fft: Arc<dyn Fft<f64>>,
) -> Vec<Complex64> {
    let cols = plan.cols_f2;
    let window = recipe.f2_apod.weights(plan.used_cols, 1.0 / raw.f2.sw_hz);
    let mut phase = phase_factors(
        cols,
        recipe.f2_ph0_deg,
        recipe.f2_ph1_deg,
        recipe.f2_pivot_frac,
    );
    apply_post_fft_group_delay_phase(&mut phase, recipe.group_delay_f2);
    if raw.f2.reversed {
        // The forward transform yields the complex conjugate of the regular spectrum.
        phase.iter_mut().for_each(|z| *z = z.conj());
    }

    let transform_row = |row: usize, buf: &mut [Complex64], scratch: &mut [Complex64]| {
        let fid = &raw.data[row * raw.cols..][..plan.used_cols];
        for ((dst, z), w) in buf.iter_mut().zip(fid).zip(&window) {
            *dst = z * w;
        }
        buf[plan.used_cols..].fill(ZERO);
        fft.process_with_scratch(buf, scratch);
        fftshift(buf);
    };

    let mut rows = vec![ZERO; plan.increments * cols];
    let buffers = || {
        (
            vec![ZERO; cols],
            vec![ZERO; cols],
            vec![ZERO; fft.get_inplace_scratch_len()],
        )
    };
    par_items(
        &mut rows,
        cols,
        plan.increments * cols,
        buffers,
        |(a, b, scratch), k, out| {
            let alternate = if k % 2 == 1 { -1.0 } else { 1.0 };
            if raw.quad_f1.rows_per_increment() == 1 {
                transform_row(k, a, scratch);
                // Alternating a real TPPI signal mirrors it about the carrier, like conjugation does
                // for a complex one.
                let is_tppi = raw.quad_f1 == QuadMode2D::Tppi;
                let sign = if is_tppi && raw.f1.reversed {
                    alternate
                } else {
                    1.0
                };
                for ((dst, z), ph) in out.iter_mut().zip(a.iter()).zip(&phase) {
                    *dst = if !plan.magnitude {
                        Complex64::new((z * ph).re * sign, 0.0)
                    } else if raw.f1.reversed && !is_tppi {
                        z.conj()
                    } else {
                        z * sign
                    };
                }
                return;
            }

            transform_row(2 * k, a, scratch);
            transform_row(2 * k + 1, b, scratch);
            let sign = if raw.quad_f1 == QuadMode2D::StatesTppi {
                alternate
            } else {
                1.0
            };
            let sine_sign = if raw.f1.reversed { -sign } else { sign };
            for (((dst, &first), &second), ph) in
                out.iter_mut().zip(a.iter()).zip(b.iter()).zip(&phase)
            {
                let (cosine, sine) = if raw.quad_f1 == QuadMode2D::EchoAntiecho {
                    // P = (cos + i sin) * S2 and N = (cos - i sin) * S2, combined while still complex
                    // in F2: (P + N) / 2 and (P - N) / 2i.
                    (
                        (first + second) * 0.5,
                        (first - second) * Complex64::new(0.0, -0.5),
                    )
                } else {
                    (first, second)
                };
                *dst = if plan.magnitude {
                    cosine * sign + Complex64::i() * sine * sine_sign
                } else {
                    Complex64::new((cosine * ph).re * sign, (sine * ph).re * sine_sign)
                };
            }
        },
    );
    transpose(&rows, plan.increments, cols)
}

/// Step 3: linear prediction, window, zero-fill, transform, and phase of every column. Returns
/// the real spectrum column-major (`cols_f2` runs of `rows_f1`).
fn transform_f1(
    interferogram: &[Complex64],
    col_stride: usize,
    recipe: &DspRecipe2D,
    plan: &Plan2D,
    fft: Arc<dyn Fft<f64>>,
) -> Vec<f64> {
    let rows = plan.rows_f1;
    let measured = plan.f1_time_points;
    let use_shared_f1_lp = recipe.f1_lp_enabled && recipe.f1_lp_points > 0 && plan.predicted > 0;
    let lp_extended_rows = if use_shared_f1_lp {
        let mut t1_rows: Vec<Vec<Complex64>> = vec![vec![ZERO; plan.cols_f2]; measured];
        for c in 0..plan.cols_f2 {
            let col_slice = &interferogram[c * col_stride..][..measured];
            for (r, &v) in col_slice.iter().enumerate() {
                t1_rows[r][c] = v;
            }
        }
        Some(apply_linear_prediction_2d_f1(
            &t1_rows,
            recipe.f1_lp_order,
            plan.predicted,
        ))
    } else {
        None
    };

    let window = recipe
        .f1_apod
        .weights(measured + plan.predicted, plan.dwell_f1);
    let phase = phase_factors(
        rows,
        plan.eff_f1_ph0_deg,
        plan.eff_f1_ph1_deg,
        recipe.f1_pivot_frac,
    );

    let mut out = vec![0.0_f64; plan.cols_f2 * rows];
    let buffers = || {
        (
            vec![ZERO; plan.fft_f1],
            vec![ZERO; fft.get_inplace_scratch_len()],
            BurgWorkspace::default(),
        )
    };
    par_items(
        &mut out,
        rows,
        plan.cols_f2 * plan.fft_f1,
        buffers,
        |(buf, scratch, burg), c, column| {
            buf.fill(ZERO);
            if let Some(ref ext_rows) = lp_extended_rows {
                let total = (measured + plan.predicted).min(ext_rows.len());
                for r in 0..total {
                    buf[r] = ext_rows[r][c];
                }
            } else {
                buf[..measured].copy_from_slice(&interferogram[c * col_stride..][..measured]);
                burg.extend(&mut buf[..measured + plan.predicted], measured);
            }
            for (z, w) in buf.iter_mut().zip(&window) {
                *z *= w;
            }
            if recipe.fcor_f1 != 1.0 {
                apply_first_point_scale(buf, recipe.fcor_f1);
            }
            fft.process_with_scratch(buf, scratch);
            fftshift(buf);
            // For TPPI only the first (positive-frequency) half is kept.
            for ((dst, z), ph) in column.iter_mut().zip(buf.iter()).zip(&phase) {
                *dst = if plan.magnitude {
                    z.norm()
                } else {
                    (z * ph).re
                };
            }
        },
    );
    out
}

/// Scratch space for complex Burg autoregressive fits.
#[derive(Debug, Default)]
struct BurgWorkspace {
    forward: Vec<Complex64>,
    backward: Vec<Complex64>,
    coeffs: Vec<Complex64>,
    previous: Vec<Complex64>,
}

impl BurgWorkspace {
    /// Fill `x[measured..]` by forward prediction from `x[..measured]`.
    ///
    /// Burg reflection coefficients never exceed 1 in magnitude, so the model is stable and the
    /// predicted tail cannot grow without bound.
    fn extend(&mut self, x: &mut [Complex64], measured: usize) {
        if x.len() == measured {
            return;
        }
        self.fit(&x[..measured], (measured / 3).clamp(1, MAX_BURG_ORDER));
        for n in measured..x.len() {
            let predicted: Complex64 = self
                .coeffs
                .iter()
                .zip(x[..n].iter().rev())
                .map(|(a, past)| a * past)
                .sum();
            x[n] = -predicted;
        }
    }

    /// Fit `x[n] = -sum(coeffs[j] * x[n - 1 - j])` with at most `order` coefficients.
    fn fit(&mut self, x: &[Complex64], order: usize) {
        self.coeffs.clear();
        // AR coefficients are scale-invariant; normalizing by max component magnitude prevents
        // subnormal underflow (`energy -> 0` / `-2.0 / energy -> -inf`) and overflow on large inputs.
        let scale = x
            .iter()
            .fold(0.0_f64, |m, z| m.max(z.re.abs().max(z.im.abs())));
        if scale == 0.0 || !scale.is_finite() {
            return;
        }
        self.forward.clear();
        self.forward
            .extend(x.iter().map(|z| Complex64::new(z.re / scale, z.im / scale)));
        self.backward.clear();
        self.backward.extend_from_slice(&self.forward);
        let power: f64 = self.forward.iter().map(Complex64::norm_sqr).sum();
        if !power.is_finite() || power <= 0.0 {
            return;
        }

        for m in 1..=order {
            // At order m, forward[n] pairs with backward[n - 1] for n in m..len.
            let f = &mut self.forward[m..];
            let b = &mut self.backward[m - 1..x.len() - 1];
            let mut cross = ZERO;
            let mut energy = 0.0;
            for (fi, bi) in f.iter().zip(b.iter()) {
                cross += fi * bi.conj();
                energy += fi.norm_sqr() + bi.norm_sqr();
            }
            // Empty or already perfectly predicted columns would otherwise divide 0 by 0.
            if !energy.is_finite() || energy <= 1e-14 * power {
                break;
            }
            let mut k = (cross * -2.0) / energy;
            if !k.is_finite() {
                break;
            }
            let kn = k.norm();
            if kn > 1.0 {
                k /= kn;
            }
            for (fi, bi) in f.iter_mut().zip(b.iter_mut()) {
                let (f0, b0) = (*fi, *bi);
                *fi = f0 + k * b0;
                *bi = b0 + k.conj() * f0;
            }
            // `backward[n - 1]` now holds the order-m error for sample n; shift it into place.
            self.backward.copy_within(m - 1..x.len() - 1, m);

            self.previous.clear();
            self.previous.extend_from_slice(&self.coeffs);
            for (a, mirrored) in self.coeffs.iter_mut().zip(self.previous.iter().rev()) {
                *a += k * mirrored.conj();
            }
            self.coeffs.push(k);
        }
    }
}

/// Baseline settings for a trace of `n` points, `zero_fill` times finer than the FID resolves.
///
/// [`crate::baseline::auto_arpls_lambda`] is tuned for 1D spectra: at 2D sizes its cutoff is
/// about 35 points, no wider than a zero-filled F1 peak. Here the cutoff is at least an eighth of
/// the trace and at least 35 resolved points. Signed spectra use the symmetric variant so that
/// negative peaks are not mistaken for baseline.
fn baseline_method(n: usize, zero_fill: f64, magnitude: bool) -> BaselineMethod {
    let by_length = (n as f64 / (16.0 * PI)).powi(4);
    let by_zero_fill = 1.0e3 * zero_fill.powi(4);
    let lambda = Some(by_length.max(by_zero_fill).clamp(1.0e3, 1.0e10));
    let (ratio, max_iter) = (1e-3, 12);
    if magnitude {
        BaselineMethod::ArPls {
            lambda,
            ratio,
            max_iter,
        }
    } else {
        BaselineMethod::SymmetricArPls {
            lambda,
            ratio,
            max_iter,
        }
    }
}

/// Median by partial selection (upper median for even lengths); `0` for an empty slice.
fn median(values: &mut [f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let mid = values.len() / 2;
    *values.select_nth_unstable_by(mid, f64::total_cmp).1
}

/// Subtract the median of the points lying outside peak bands (widened by `guard` points on each
/// side) from the whole column. Shifting the whole column avoids steps at the band edges.
fn subtract_off_peak_median(column: &mut [f64], guard: usize, scratch: &mut Vec<f64>) {
    let n = column.len();
    scratch.clear();
    scratch.extend_from_slice(column);
    let rough = median(scratch);
    for v in scratch.iter_mut() {
        *v = (*v - rough).abs();
    }
    let threshold = 5.0 * 1.4826 * median(scratch);

    scratch.clear();
    let mut next_free = 0; // first index not covered by a peak band so far
    for (i, &v) in column.iter().enumerate() {
        if (v - rough).abs() > threshold {
            // Un-collect the points inside this band's leading guard.
            let band_start = i.saturating_sub(guard);
            if next_free < i {
                let kept_from = next_free.max(band_start);
                scratch.truncate(scratch.len() - (i - kept_from));
            }
            next_free = i + guard + 1;
        } else if i >= next_free {
            scratch.push(v);
        }
    }
    let level = if scratch.len() >= (n / 8).max(8) {
        median(scratch)
    } else {
        rough
    };
    for v in column {
        *v -= level;
    }
}

/// Replace each point by the smaller magnitude of itself and its mirror image across the
/// diagonal, keeping its own sign. Mirroring is by chemical shift, interpolating linearly when
/// the two axes have different grids; points whose mirror lies off the spectrum are unchanged.
fn symmetrize(real: &mut [f64], rows: usize, cols: usize, f1: &AxisParams2D, f2: &AxisParams2D) {
    // (lower index, fraction towards the next index) of a position on an axis of `n` points.
    let locate = |pos: f64, n: usize| -> Option<(usize, f64)> {
        let nearest = pos.round();
        let (lo, frac) = if (pos - nearest).abs() < 1e-6 {
            (nearest, 0.0)
        } else {
            (pos.floor(), pos - pos.floor())
        };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        (lo >= 0.0 && lo + frac <= (n - 1) as f64).then_some((lo as usize, frac))
    };
    let mirror_rows: Vec<_> = (0..cols)
        .map(|j| locate(f1.index_of_ppm(f2.ppm_at(j as f64, cols), rows), rows))
        .collect();
    // Untouched, transposed copy: the mirror image of one row is then read nearly in sequence.
    let flipped = transpose(real, rows, cols);

    par_items(
        real,
        cols,
        rows * cols,
        || (),
        |(), i, row| {
            let Some((c, c_frac)) = locate(f2.index_of_ppm(f1.ppm_at(i as f64, rows), cols), cols)
            else {
                return;
            };
            for (v, mirror) in row.iter_mut().zip(&mirror_rows) {
                let Some((r, r_frac)) = *mirror else { continue };
                let along_f1 = |c: usize| {
                    let lo = flipped[c * rows + r];
                    if r_frac > 0.0 {
                        lo + r_frac * (flipped[c * rows + r + 1] - lo)
                    } else {
                        lo
                    }
                };
                let mut partner = along_f1(c);
                if c_frac > 0.0 {
                    partner += c_frac * (along_f1(c + 1) - partner);
                }
                *v = v.abs().min(partner.abs()).copysign(*v);
            }
        },
    );
}

/// Detect F1 aliasing / folding hazards on a processed 2D spectrum:
/// 1. Cross-peaks whose F1 apex lies within `3%` of either F1 sweep boundary.
/// 2. Well-separated opposite-phase cross-peak anomalies on narrow-`SW` non-edited HSQC/HMBC runs.
#[allow(clippy::too_many_arguments)]
fn detect_f1_folding_warnings(
    real: &[f64],
    rows: usize,
    cols: usize,
    f2_ppm_axis: &[f64],
    f1_ppm_axis: &[f64],
    raw: &RawMatrix2D,
    noise_sigma: f64,
    magnitude: bool,
    is_phase_edited: bool,
) -> Vec<String> {
    const EDGE_FRAC_LIMIT: f64 = 0.03;
    const MAX_WARNINGS: usize = 16;

    if rows < 4 || cols < 2 || real.len() != rows * cols {
        return Vec::new();
    }

    let mut global_max_abs = 0.0_f64;
    let mut pos_max = 0.0_f64;
    let mut neg_abs_max = 0.0_f64;
    for &v in real {
        let a = v.abs();
        if a > global_max_abs {
            global_max_abs = a;
        }
        if v > pos_max {
            pos_max = v;
        } else if -v > neg_abs_max {
            neg_abs_max = -v;
        }
    }
    if !(global_max_abs.is_finite() && global_max_abs > 0.0) {
        return Vec::new();
    }

    let sigma = if noise_sigma.is_finite() && noise_sigma > 0.0 {
        noise_sigma
    } else {
        0.0
    };
    let peak_thresh = (8.0 * sigma).max(0.15 * global_max_abs);
    if global_max_abs < peak_thresh {
        return Vec::new();
    }

    // Collect 2D 3x3 local extrema of |intensity| above peak_thresh.
    let mut extrema: Vec<(usize, usize, f64)> = Vec::new();
    for r in 0..rows {
        let r_lo = r.saturating_sub(1);
        let r_hi = (r + 1).min(rows - 1);
        for c in 0..cols {
            let v = real[r * cols + c];
            let a = v.abs();
            if a < peak_thresh {
                continue;
            }
            let c_lo = c.saturating_sub(1);
            let c_hi = (c + 1).min(cols - 1);
            let mut is_local_max = true;
            'nbr: for nr in r_lo..=r_hi {
                for nc in c_lo..=c_hi {
                    if nr == r && nc == c {
                        continue;
                    }
                    let na = real[nr * cols + nc].abs();
                    // Strict tie-break towards lower (nr, nc) so flat plateaus emit once.
                    if na > a || (na == a && (nr, nc) < (r, c)) {
                        is_local_max = false;
                        break 'nbr;
                    }
                }
            }
            if is_local_max {
                extrema.push((r, c, v));
            }
        }
    }
    if extrema.is_empty() {
        return Vec::new();
    }

    extrema.sort_by(|a, b| b.2.abs().total_cmp(&a.2.abs()));

    let mut warnings = Vec::new();
    let denom = (rows - 1) as f64;
    for &(r, c, _) in &extrema {
        if warnings.len() >= MAX_WARNINGS {
            break;
        }
        let dist_top = r as f64 / denom;
        let dist_bot = (rows - 1 - r) as f64 / denom;
        let edge_frac = dist_top.min(dist_bot);
        if edge_frac <= EDGE_FRAC_LIMIT {
            let side = if dist_top <= dist_bot {
                "high-ppm"
            } else {
                "low-ppm"
            };
            warnings.push(format!(
                "F1 edge folding warning: cross-peak at (F2 = {:.2} ppm, F1 = {:.2} ppm) lies within {:.1}% of the {side} F1 sweep boundary",
                f2_ppm_axis[c],
                f1_ppm_axis[r],
                edge_frac * 100.0
            ));
        }
    }

    // Opposite-phase cross-peak anomaly check on narrow-SW non-edited HSQC / HMBC spectra.
    if !magnitude && !is_phase_edited && warnings.len() < MAX_WARNINGS {
        let pulprog_lc = raw.pulprog.to_ascii_lowercase();
        let is_hsqc_hmbc_name = ["hsqc", "hmqc", "hmbc", "cigar"]
            .iter()
            .any(|pat| pulprog_lc.contains(pat));
        let sf_ratio = raw.f1.sf_mhz / raw.f2.sf_mhz;
        let is_heteronuclear = (sf_ratio - 1.0).abs() > 0.05;
        let sw1_ppm = raw.f1.sw_ppm();
        // 15N/1H sf_ratio ~ 0.101 (full SW ~ 30-40 ppm); 13C/1H sf_ratio ~ 0.251 (full SW ~ 160-220 ppm).
        let is_narrow_sw = if sf_ratio < 0.15 {
            sw1_ppm < 26.0
        } else {
            sw1_ppm < 125.0
        };
        if (is_hsqc_hmbc_name || is_heteronuclear) && is_narrow_sw {
            let dominant_positive = pos_max >= neg_abs_max;
            let dominant_amp = if dominant_positive {
                pos_max
            } else {
                neg_abs_max
            };
            let min_anomaly_amp = peak_thresh.max(0.20 * dominant_amp);
            for &(r, c, v) in &extrema {
                if warnings.len() >= MAX_WARNINGS {
                    break;
                }
                let is_opposite = if dominant_positive { v < 0.0 } else { v > 0.0 };
                if !is_opposite || v.abs() < min_anomaly_amp {
                    continue;
                }
                // Ignore dispersive phase-twist sidelobes immediately adjacent to a stronger dominant peak.
                let near_stronger_dominant = extrema.iter().any(|&(dr, dc, dv)| {
                    let dom_sign = if dominant_positive { dv > 0.0 } else { dv < 0.0 };
                    dom_sign && dv.abs() > v.abs() && dr.abs_diff(r) <= 4 && dc.abs_diff(c) <= 4
                });
                if !near_stronger_dominant {
                    warnings.push(format!(
                        "F1 folding opposite-phase warning: inverted cross-peak at (F2 = {:.2} ppm, F1 = {:.2} ppm) on narrow F1 sweep width ({sw1_ppm:.1} ppm) indicates possible F1 folding",
                        f2_ppm_axis[c],
                        f1_ppm_axis[r]
                    ));
                }
            }
        }
    }

    warnings
}

/// Robust standard deviation of the matrix from the median absolute deviation of an evenly
/// strided subsample. In magnitude mode this is the spread of the background, not its level.
fn background_sigma(real: &[f64]) -> f64 {
    const MAX_SAMPLES: usize = 1 << 18;
    // An odd stride is coprime to the power-of-two row length, so it visits every column.
    let stride = real.len().div_ceil(MAX_SAMPLES) | 1;
    let mut sample: Vec<f64> = real.iter().copied().step_by(stride).collect();
    let centre = median(&mut sample);
    for v in &mut sample {
        *v = (*v - centre).abs();
    }
    1.4826 * median(&mut sample)
}

// ---------------------------------------------------------------------------------------------
// Parallel helpers
// ---------------------------------------------------------------------------------------------

/// Transpose a row-major `rows x cols` matrix into a new row-major `cols x rows` one.
fn transpose<T: Copy + Default + Send + Sync>(src: &[T], rows: usize, cols: usize) -> Vec<T> {
    const TILE: usize = 32;
    let mut dst = vec![T::default(); rows * cols];
    par_items(
        &mut dst,
        TILE * rows,
        rows * cols,
        || (),
        |(), band, out| {
            let first_col = band * TILE;
            for row_start in (0..rows).step_by(TILE) {
                let row_end = (row_start + TILE).min(rows);
                for (c, line) in out.chunks_exact_mut(rows).enumerate() {
                    for r in row_start..row_end {
                        line[r] = src[r * cols + first_col + c];
                    }
                }
            }
        },
    );
    dst
}

/// Call `body(state, index, item)` for every `item_len`-sized item of `out` (the last may be
/// shorter), spreading contiguous runs over scoped threads when `points` of work justify it.
/// `init` builds one reusable `state` per worker.
fn par_items<T, S>(
    out: &mut [T],
    item_len: usize,
    points: usize,
    init: impl Fn() -> S + Sync,
    body: impl Fn(&mut S, usize, &mut [T]) + Sync,
) where
    T: Send,
{
    let run_items = |first: usize, part: &mut [T]| {
        let mut state = init();
        for (i, item) in part.chunks_mut(item_len).enumerate() {
            body(&mut state, first + i, item);
        }
    };

    #[cfg(not(target_arch = "wasm32"))]
    if points >= MIN_PARALLEL_POINTS {
        let items = out.len().div_ceil(item_len);
        let workers = std::thread::available_parallelism()
            .map_or(1, |n| n.get())
            .min(items);
        if workers > 1 {
            let per_worker = items.div_ceil(workers);
            std::thread::scope(|scope| {
                for (w, part) in out.chunks_mut(per_worker * item_len).enumerate() {
                    let run_items = &run_items;
                    scope.spawn(move || run_items(w * per_worker, part));
                }
            });
            return;
        }
    }
    #[cfg(target_arch = "wasm32")]
    let _ = points;

    run_items(0, out);
}

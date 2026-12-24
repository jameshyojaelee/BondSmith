//! Time-domain preprocessing: guarded DC offset, `FCOR` first-point scaling, and apodization
//! (`EM`, `GM`, `SINE`, `QSINE`, `TRAF`).

use std::f64::consts::PI;

use num_complex::Complex64;
use serde::{Deserialize, Serialize};

/// Window / apodization function applied to the time-domain FID before zero-filling & FFT.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Apodization {
    /// No windowing.
    #[default]
    None,
    /// Exponential multiplication: `w[n] = exp(-pi * lb_hz * t_n)`.
    Em {
        /// Line broadening in Hz (`0.3` typical for 1H, `1.0` for 13C).
        lb_hz: f64,
    },
    /// Bruker Lorentz-to-Gauss (`lb_hz < 0`, `gb in (0, 1]`):
    /// `a = -pi * lb_hz`, `b = a / (2 * gb * aq)`, `w[n] = exp(a * t_n - b * t_n^2)`.
    Gm {
        /// Negative line broadening in Hz (resolution enhancement).
        lb_hz: f64,
        /// Gaussian maximum fraction of acquisition time `(0, 1]`.
        gb: f64,
    },
    /// Shifted sine-bell (`ssb >= 1`): `phi = pi / ssb`, `w[n] = sin((pi - phi) * u_n + phi)`.
    Sine {
        /// Shift parameter (`1.0` = pure sine, `2.0` = cosine).
        ssb: f64,
    },
    /// Shifted squared sine-bell (`ssb >= 1`): `w[n] = sin^2((pi - phi) * u_n + phi)`.
    Qsine {
        /// Shift parameter (`2.0` typical for phase-sensitive spectra).
        ssb: f64,
    },
    /// Traficante resolution-enhancing window (`lb_hz > 0`):
    /// `E(t) = exp(-pi * lb_hz * t)`, `w[n] = E(t)^2 / (E(t)^3 + E(AQ - t)^3)`.
    Traf {
        /// Line broadening parameter in Hz.
        lb_hz: f64,
    },
}

/// Tail-mean DC offset removal result.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DcOffsetReport {
    /// Number of tail points averaged (`max(32, N/8)`).
    pub tail_points: usize,
    /// Computed mean of the tail region.
    pub mean: Complex64,
    /// Whether DC subtraction was applied (skipped when `guard` triggers on truncated FIDs).
    pub applied: bool,
}

/// Subtract mean of the final `max(32, N/8)` points from `fid` in-place.
///
/// When `guarded` is `true`, automatically skips subtraction if the tail RMS exceeds
/// `0.25 * head RMS` (truncated FID whose signal has not decayed yet).
pub fn remove_dc_offset(fid: &mut [Complex64], guarded: bool) -> DcOffsetReport {
    let n = fid.len();
    if n == 0 {
        return DcOffsetReport { tail_points: 0, mean: Complex64::new(0.0, 0.0), applied: false };
    }
    let tail_points = (n / 8).max(32).min(n);
    let tail = &fid[n - tail_points..];

    let sum: Complex64 = tail.iter().copied().sum();
    let mean = sum / tail_points as f64;

    if guarded && n >= 64 {
        let head = &fid[..tail_points];
        let rms_head = (head.iter().map(Complex64::norm_sqr).sum::<f64>() / tail_points as f64).sqrt();
        let rms_tail = (tail.iter().map(Complex64::norm_sqr).sum::<f64>() / tail_points as f64).sqrt();
        if rms_head > 0.0 && rms_tail > 0.25 * rms_head {
            return DcOffsetReport { tail_points, mean, applied: false };
        }
    }

    for z in fid.iter_mut() {
        *z -= mean;
    }
    DcOffsetReport { tail_points, mean, applied: true }
}

/// Multiply the first point `fid[0]` by `fcor` (Bruker default `0.5` removes the discrete
/// cosine transform constant DC pedestal).
pub fn apply_first_point_scale(fid: &mut [Complex64], fcor: f64) {
    if let Some(first) = fid.first_mut() {
        *first *= fcor;
    }
}

/// Apply the chosen apodization window in-place on `fid` (dwell time `dt = 1 / sw_hz`).
pub fn apply_apodization(fid: &mut [Complex64], sw_hz: f64, window: Apodization) {
    let n = fid.len();
    if n == 0 || sw_hz <= 0.0 {
        return;
    }
    let dt = 1.0 / sw_hz;
    let aq = n as f64 * dt;
    let denom = (n.saturating_sub(1)).max(1) as f64;

    match window {
        Apodization::None => {}
        Apodization::Em { lb_hz } => {
            if lb_hz == 0.0 {
                return;
            }
            let rate = -PI * lb_hz * dt;
            for (i, z) in fid.iter_mut().enumerate() {
                *z *= (rate * i as f64).exp();
            }
        }
        Apodization::Gm { lb_hz, gb } => {
            if !lb_hz.is_finite() || lb_hz == 0.0 || !gb.is_finite() {
                return;
            }
            let gb_clamped = gb.clamp(1e-6, 1.0);
            // Bruker GM requires lb_hz < 0 (resolution enhancement); coerce any positive
            // lb_hz to -lb_hz.abs() so b > 0 and the Gaussian term decays instead of exploding.
            let a = PI * lb_hz.abs();
            let b = a / (2.0 * gb_clamped * aq);
            for (i, z) in fid.iter_mut().enumerate() {
                let t = i as f64 * dt;
                *z *= (a * t - b * t * t).min(700.0).exp();
            }
        }
        Apodization::Sine { ssb } => {
            let phi = if ssb >= 1.0 { PI / ssb } else { 0.0 };
            let span = PI - phi;
            for (i, z) in fid.iter_mut().enumerate() {
                let u = i as f64 / denom;
                *z *= (span * u + phi).sin();
            }
        }
        Apodization::Qsine { ssb } => {
            let phi = if ssb >= 1.0 { PI / ssb } else { 0.0 };
            let span = PI - phi;
            for (i, z) in fid.iter_mut().enumerate() {
                let u = i as f64 / denom;
                let s = (span * u + phi).sin();
                *z *= s * s;
            }
        }
        Apodization::Traf { lb_hz } => {
            let rate = -PI * lb_hz.abs();
            for (i, z) in fid.iter_mut().enumerate() {
                let t = i as f64 * dt;
                let e = (rate * t).exp();
                let e_rev = (rate * (aq - t)).exp();
                let w = (e * e) / (e * e * e + e_rev * e_rev * e_rev).max(1e-300);
                *z *= w;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn em_apodization_matches_formula() {
        let mut fid = vec![Complex64::new(1.0, 0.0); 100];
        apply_apodization(&mut fid, 1000.0, Apodization::Em { lb_hz: 2.0 });
        assert!((fid[0].re - 1.0).abs() < 1e-15);
        let want_50 = (-PI * 2.0 * 0.05).exp();
        assert!((fid[50].re - want_50).abs() < 1e-15);
    }

    #[test]
    fn sine_and_qsine_endpoints() {
        let mut fid = vec![Complex64::new(1.0, 0.0); 11];
        apply_apodization(&mut fid, 1000.0, Apodization::Qsine { ssb: 2.0 });
        assert!((fid[0].re - 1.0).abs() < 1e-14);
        assert!(fid[10].re.abs() < 1e-14);
    }
}

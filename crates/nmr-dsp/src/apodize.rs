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
    /// Shifted sine-bell (Bruker `SSB` convention): `ssb < 2.0` (including `0.0` and `1.0`)
    /// produces a pure sine bell `sin(pi * u_n)`, while `ssb >= 2.0` produces a shifted sine bell
    /// `sin(phi + (pi - phi) * u_n)` with `phi = pi / ssb` (`2.0` = pure cosine).
    Sine {
        /// Shift parameter (`0.0`/`1.0` = pure sine, `2.0` = pure cosine).
        ssb: f64,
    },
    /// Shifted squared sine-bell (Bruker `SSB` convention): `ssb < 2.0` (including `0.0` and
    /// `1.0`) produces `sin^2(pi * u_n)`, while `ssb >= 2.0` produces
    /// `sin^2(phi + (pi - phi) * u_n)` with `phi = pi / ssb`.
    Qsine {
        /// Shift parameter (`0.0`/`1.0` = pure sine squared, `2.0` = cosine squared).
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
/// cosine transform constant DC pedestal). Non-finite `fcor` values are ignored so `fid[0]`
/// cannot be poisoned to `NaN`/`Inf`.
pub fn apply_first_point_scale(fid: &mut [Complex64], fcor: f64) {
    if !fcor.is_finite() {
        return;
    }
    if let Some(first) = fid.first_mut() {
        *first *= fcor;
    }
}

/// Compute the sine-bell phase shift `phi` from Bruker's `SSB` parameter.
///
/// Per Bruker convention, any `ssb < 2.0` (including `0.0` and `1.0`) or non-finite value
/// selects a pure sine bell (`phi = 0`, `sin(pi * u)`), while `ssb >= 2.0` shifts the bell by
/// `phi = pi / ssb` (`ssb = 2.0` gives pure cosine `cos(pi / 2 * u)`).
#[inline]
fn sine_bell_phase(ssb: f64) -> f64 {
    if ssb.is_finite() && ssb >= 2.0 {
        PI / ssb
    } else {
        0.0
    }
}

/// Apply the chosen apodization window in-place on `fid` (dwell time `dt = 1 / sw_hz`).
pub fn apply_apodization(fid: &mut [Complex64], sw_hz: f64, window: Apodization) {
    let n = fid.len();
    if n == 0 || !sw_hz.is_finite() || sw_hz <= 0.0 {
        return;
    }
    let dt = 1.0 / sw_hz;
    let aq = n as f64 * dt;
    let denom = (n.saturating_sub(1)).max(1) as f64;

    match window {
        Apodization::None => {}
        Apodization::Em { lb_hz } => {
            if !lb_hz.is_finite() || lb_hz == 0.0 {
                return;
            }
            let rate = -PI * lb_hz * dt;
            for (i, z) in fid.iter_mut().enumerate() {
                *z *= (rate * i as f64).clamp(-700.0, 700.0).exp();
            }
        }
        Apodization::Gm { lb_hz, gb } => {
            if !lb_hz.is_finite() || lb_hz == 0.0 || !gb.is_finite() || !aq.is_finite() || aq <= 0.0 {
                return;
            }
            let gb_clamped = gb.clamp(1e-6, 1.0);
            // Bruker GM requires lb_hz < 0 (resolution enhancement); coerce any positive
            // lb_hz to -lb_hz.abs() so b > 0 and the Gaussian term decays instead of exploding.
            let a = PI * lb_hz.abs();
            let b = a / (2.0 * gb_clamped * aq);
            if !a.is_finite() || !b.is_finite() {
                return;
            }
            for (i, z) in fid.iter_mut().enumerate() {
                let t = i as f64 * dt;
                let exponent = a * t - b * t * t;
                // Guard `!exponent.is_finite()` BEFORE `.clamp()` because in Rust
                // `f64::NAN.min(700.0)` returns `700.0` (`exp(700) ≈ 1.01e304` overflow!).
                let w = if !exponent.is_finite() {
                    0.0
                } else {
                    exponent.clamp(-700.0, 700.0).exp()
                };
                *z *= w;
            }
        }
        Apodization::Sine { ssb } => {
            let phi = sine_bell_phase(ssb);
            let span = PI - phi;
            for (i, z) in fid.iter_mut().enumerate() {
                let u = i as f64 / denom;
                *z *= (span * u + phi).sin();
            }
        }
        Apodization::Qsine { ssb } => {
            let phi = sine_bell_phase(ssb);
            let span = PI - phi;
            for (i, z) in fid.iter_mut().enumerate() {
                let u = i as f64 / denom;
                let s = (span * u + phi).sin();
                *z *= s * s;
            }
        }
        Apodization::Traf { lb_hz } => {
            if !lb_hz.is_finite() {
                return;
            }
            let rate = -PI * lb_hz.abs();
            if !rate.is_finite() {
                return;
            }
            for (i, z) in fid.iter_mut().enumerate() {
                let t = i as f64 * dt;
                let e = (rate * t).clamp(-700.0, 0.0).exp();
                let e_rev = (rate * (aq - t)).clamp(-700.0, 0.0).exp();
                let denom_traf = e * e * e + e_rev * e_rev * e_rev;
                let w = if denom_traf > 1e-300 {
                    ((e * e) / denom_traf).clamp(0.0, 1.0e6)
                } else {
                    0.0
                };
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

    #[test]
    fn sine_and_qsine_bruker_ssb_convention_across_all_shifts() {
        // 13 points => u = i / 12, hitting u = 0, 1/4, 1/3, 1/2, 1 exactly so peaks for
        // ssb = 0, 1 (u=1/2), ssb = 2 (u=0), ssb = 3 (u=1/4), ssb = 4 (u=1/3) land on grid points.
        let n = 13usize;
        let denom = (n - 1) as f64;
        let cases: [(f64, usize, f64); 5] = [
            (0.0, 6, 0.0),
            (1.0, 6, 0.0),
            (2.0, 0, 1.0),
            (3.0, 3, (PI / 3.0).sin()),
            (4.0, 4, (PI / 4.0).sin()),
        ];

        for &(ssb, peak_idx, start_sine) in &cases {
            let phi = if ssb >= 2.0 { PI / ssb } else { 0.0 };

            // Sine bell
            let mut sine_fid = vec![Complex64::new(1.0, -2.0); n];
            apply_apodization(&mut sine_fid, 1000.0, Apodization::Sine { ssb });
            assert!(
                (sine_fid[0].re - start_sine).abs() < 1e-14,
                "Sine(ssb={ssb}) start: got {}, want {start_sine}",
                sine_fid[0].re
            );
            assert!(
                sine_fid[n - 1].re.abs() < 1e-14,
                "Sine(ssb={ssb}) end: got {}",
                sine_fid[n - 1].re
            );
            assert!(
                (sine_fid[peak_idx].re - 1.0).abs() < 1e-14,
                "Sine(ssb={ssb}) peak[{peak_idx}]: got {}, want 1.0",
                sine_fid[peak_idx].re
            );
            assert!(
                (sine_fid[peak_idx].im - (-2.0)).abs() < 1e-14,
                "Sine(ssb={ssb}) imag scaling at peak"
            );
            for (i, z) in sine_fid.iter().enumerate() {
                let u = i as f64 / denom;
                let w = (phi + (PI - phi) * u).sin();
                assert!((z.re - w).abs() < 1e-14, "Sine(ssb={ssb})[{i}]");
            }

            // Squared sine bell (Qsine)
            let mut qsine_fid = vec![Complex64::new(1.0, -2.0); n];
            apply_apodization(&mut qsine_fid, 1000.0, Apodization::Qsine { ssb });
            let start_qsine = start_sine * start_sine;
            assert!(
                (qsine_fid[0].re - start_qsine).abs() < 1e-14,
                "Qsine(ssb={ssb}) start: got {}, want {start_qsine}",
                qsine_fid[0].re
            );
            assert!(
                qsine_fid[n - 1].re.abs() < 1e-14,
                "Qsine(ssb={ssb}) end: got {}",
                qsine_fid[n - 1].re
            );
            assert!(
                (qsine_fid[peak_idx].re - 1.0).abs() < 1e-14,
                "Qsine(ssb={ssb}) peak[{peak_idx}]: got {}, want 1.0",
                qsine_fid[peak_idx].re
            );
            for (i, z) in qsine_fid.iter().enumerate() {
                let u = i as f64 / denom;
                let s = (phi + (PI - phi) * u).sin();
                let w = s * s;
                assert!((z.re - w).abs() < 1e-14, "Qsine(ssb={ssb})[{i}]");
            }
        }

        // Verify SSB < 2.0 (0.0, 1.0, 1.5, -1.0, NaN) all match pure sine bell identically.
        let mut ref_sine = vec![Complex64::new(1.0, 0.0); n];
        apply_apodization(&mut ref_sine, 1000.0, Apodization::Sine { ssb: 0.0 });
        for ssb in [1.0, 1.5, -1.0, f64::NAN, f64::INFINITY] {
            let mut got = vec![Complex64::new(1.0, 0.0); n];
            apply_apodization(&mut got, 1000.0, Apodization::Sine { ssb });
            for i in 0..n {
                assert!((got[i].re - ref_sine[i].re).abs() < 1e-15, "ssb={ssb} at {i}");
            }
        }
    }

    #[test]
    fn apodization_guards_non_finite_parameters_and_clamps_em_exponent() {
        let orig = vec![Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0), Complex64::new(2.0, -1.0)];
        for bad_sw in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, -10.0] {
            for win in [
                Apodization::Em { lb_hz: 1.0 },
                Apodization::Gm { lb_hz: -1.0, gb: 0.2 },
                Apodization::Traf { lb_hz: 1.0 },
            ] {
                let mut fid = orig.clone();
                apply_apodization(&mut fid, bad_sw, win);
                assert_eq!(fid, orig, "non-finite/non-positive sw_hz={bad_sw} must be no-op");
            }
        }
        for bad_lb in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut fid_em = orig.clone();
            apply_apodization(&mut fid_em, 1000.0, Apodization::Em { lb_hz: bad_lb });
            assert_eq!(fid_em, orig);
            let mut fid_traf = orig.clone();
            apply_apodization(&mut fid_traf, 1000.0, Apodization::Traf { lb_hz: bad_lb });
            assert_eq!(fid_traf, orig);
        }
        // Extreme negative lb_hz in Em must clamp exponent rather than overflowing to Inf * 0.0 = NaN.
        let mut fid = orig;
        apply_apodization(&mut fid, 1.0, Apodization::Em { lb_hz: -1000.0 });
        assert!(fid.iter().all(|z| z.re.is_finite() && z.im.is_finite()));
    }
}

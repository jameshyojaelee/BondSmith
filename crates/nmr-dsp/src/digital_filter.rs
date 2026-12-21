//! Bruker digital-filter group-delay guard & removal (`Mode A` convdta & `Mode B` TopSpin efp).
//!
//! Implements the hardened `baseopt` (`DIGMOD == 3`) time-domain impulse double-shift guard
//!: cross-checks `DIGMOD`, `GRPDLY`, AND the time-domain impulse
//! peak position (`argmax_{n < 256} |x[n]| <= 2` and `|x[0]| > 0.5 * |x[peak]|`) before
//! applying any group-delay shift, so already-shifted TopSpin 3.5-4.x `baseopt` FIDs are
//! never double-shifted while unshifted `DIGMOD == 3` FIDs (such as BMRB `bmse012583`) are
//! properly corrected.

use std::f64::consts::PI;

use num_complex::Complex64;
use serde::{Deserialize, Serialize};
use spectra_io::{AcquisitionParams, GroupDelaySource, resolve_group_delay};

use crate::fft::{FftCache, fftshift, ifftshift};

/// Digital filter removal strategy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum DigitalFilterMode {
    /// Mode A (`convdta` / `nmrglue.bruker.remove_digital_filter` with `truncate=true`):
    /// integer-truncated circular shift + tail folding & truncation before apodization/FFT.
    #[default]
    ModeAConvdtaTruncate,
    /// Mode A without truncating fractional group delay (`truncate=false`).
    ModeAConvdtaExact,
    /// Mode B (TopSpin `efp`/`PKNL` exact equivalence): leave FID unshifted in time domain
    /// and absorb `-2*pi*g*k/SI` phase after the Bruker-ordered FFT.
    ModeBTopSpinPostFft,
    /// Disable digital-filter removal completely.
    None,
}

/// Result of inspecting parameters + raw FID time-domain impulse for digital filter correction.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DigitalFilterDecision {
    /// Nominal group delay resolved from parameters alone (`DIGMOD`, `GRPDLY`, `DSPFVS`/`DECIM`).
    pub resolved_grpdly: f64,
    /// Parameter source for `resolved_grpdly`.
    pub source_is_analog: bool,
    /// Index of `argmax_{n < 256} |fid[n]|`.
    pub impulse_peak_idx: usize,
    /// Magnitude `|fid[impulse_peak_idx]|`.
    pub impulse_peak_mag: f64,
    /// Magnitude `|fid[0]|`.
    pub head_mag_0: f64,
    /// `true` when the FID already starts at `t = 0` (`argmax <= 2` and `|x[0]| > 0.5 * |x[peak]|`).
    pub baseopt_already_shifted: bool,
    /// Effective group delay (complex points) to remove (`0.0` if analog or already shifted).
    pub effective_grpdly: f64,
}

/// Inspect `acqus` parameters and the first 256 samples of the raw FID to decide the exact
/// effective group delay, guarding against the Bruker `baseopt` (`DIGMOD == 3`) double-shift trap.
#[must_use]
pub fn analyze_digital_filter(acq: &AcquisitionParams, fid: &[Complex64]) -> DigitalFilterDecision {
    let (resolved_grpdly, src) = resolve_group_delay(acq);
    analyze_digital_filter_raw(acq.digmod, resolved_grpdly, src == GroupDelaySource::AnalogDigmod0, fid)
}

/// Raw-parameter variant of [`analyze_digital_filter`] (useful for synthetic FID specs).
#[must_use]
pub fn analyze_digital_filter_raw(
    digmod: i64,
    resolved_grpdly: f64,
    source_is_analog: bool,
    fid: &[Complex64],
) -> DigitalFilterDecision {
    if fid.is_empty() {
        return DigitalFilterDecision {
            resolved_grpdly,
            source_is_analog,
            impulse_peak_idx: 0,
            impulse_peak_mag: 0.0,
            head_mag_0: 0.0,
            baseopt_already_shifted: false,
            effective_grpdly: 0.0,
        };
    }

    let probe_len = fid.len().min(256);
    let mut impulse_peak_idx = 0usize;
    let mut impulse_peak_mag = fid[0].norm();
    for (i, z) in fid[..probe_len].iter().enumerate().skip(1) {
        let m = z.norm();
        if m > impulse_peak_mag {
            impulse_peak_mag = m;
            impulse_peak_idx = i;
        }
    }
    let head_mag_0 = fid[0].norm();

    // Deterministic impulse guard:
    // Restrict strictly to Bruker `baseopt` (`DIGMOD == 3`): when `baseopt` claims a digital
    // group delay (`resolved_grpdly` finite and > 0), yet the time-domain impulse is already at
    // n <= 2 (and |x[0]| carries >50% of peak amplitude), hardware `baseopt` has already shifted
    // the FID to t=0; do NOT double-shift! Non-`baseopt` (`DIGMOD == 1`) FIDs with a point-0 ADC
    // glitch must never skip digital-filter removal.
    let valid_grpdly = resolved_grpdly.is_finite() && resolved_grpdly > 0.0;
    let baseopt_already_shifted = digmod == 3
        && !source_is_analog
        && valid_grpdly
        && impulse_peak_idx <= 2
        && impulse_peak_mag > 0.0
        && head_mag_0 > 0.5 * impulse_peak_mag;

    let effective_grpdly =
        if digmod == 0 || source_is_analog || !valid_grpdly || baseopt_already_shifted {
            0.0
        } else {
            resolved_grpdly
        };

    DigitalFilterDecision {
        resolved_grpdly,
        source_is_analog,
        impulse_peak_idx,
        impulse_peak_mag,
        head_mag_0,
        baseopt_already_shifted,
        effective_grpdly,
    }
}

/// Remove the Bruker digital filter in time domain (`Mode A` / `convdta`), matching
/// `nmrglue.bruker.remove_digital_filter(dic, data, truncate=truncate)` to `< 1e-12` relative L2.
///
/// If `effective_grpdly <= 0.0` (e.g. `DIGMOD == 0` analog or already-shifted `baseopt`),
/// returns an unmodified clone of `fid`.
#[must_use]
pub fn remove_digital_filter_convdta(
    fid: &[Complex64],
    effective_grpdly: f64,
    truncate: bool,
    fft: &mut FftCache,
) -> Vec<Complex64> {
    if fid.is_empty() || !effective_grpdly.is_finite() || effective_grpdly <= 0.0 {
        return fid.to_vec();
    }

    let phase = if truncate { effective_grpdly.floor() } else { effective_grpdly };
    if phase <= 0.0 {
        return fid.to_vec();
    }

    let n = fid.len();
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let skip = (phase + 2.0).floor().max(0.0) as usize;
    if skip >= n {
        return fid.to_vec();
    }
    let add = skip.saturating_sub(6);

    // Split `phase = int_part + frac`. The integer circular shift is exact via `rotate_left`
    // in O(N) time (avoiding O(N log N) or Bluestein prime-length FFTs), while any non-zero
    // fractional remainder applies the exact frequency-domain phase ramp
    // `fft_positive(exp(+2j * pi * frac * arange(n) / n) * ifft_positive(data))`.
    let mut buf = fid.to_vec();
    let int_part = phase.round();
    let frac = phase - int_part;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let shift = (int_part.max(0.0) as usize) % n;
    if shift != 0 {
        buf.rotate_left(shift);
    }

    if frac.abs() > 1e-12 {
        ifftshift(&mut buf);
        fft.forward(&mut buf);
        let inv_n = 1.0 / n as f64;
        let factor = 2.0 * PI * frac * inv_n;
        for (k, z) in buf.iter_mut().enumerate() {
            let rot = Complex64::from_polar(inv_n, factor * k as f64);
            *z *= rot;
        }
        fft.inverse_unnormalized(&mut buf);
        fftshift(&mut buf);
    }

    // Fold reversed tail onto head and truncate `skip` points.
    for i in 0..add {
        let tail = buf[n - 1 - i];
        buf[i] += tail;
    }
    buf.truncate(n - skip);
    buf
}

/// Apply Mode B (TopSpin `efp`/`PKNL`) post-FFT group-delay phase `-2 * pi * g * k / SI`
/// in-place on a Bruker-ordered spectrum (`k = 0` is highest ppm).
pub fn apply_post_fft_group_delay_phase(spec: &mut [Complex64], effective_grpdly: f64) {
    if spec.is_empty() || !effective_grpdly.is_finite() || effective_grpdly == 0.0 {
        return;
    }
    let n = spec.len() as f64;
    let step = -2.0 * PI * effective_grpdly / n;
    for (k, z) in spec.iter_mut().enumerate() {
        *z *= Complex64::from_polar(1.0, step * k as f64);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn baseopt_guard_blocks_double_shift_when_impulse_at_zero() {
        let n = 512;
        let fid: Vec<Complex64> = (0..n)
            .map(|k| Complex64::new((-0.02 * k as f64).exp(), 0.0))
            .collect();
        let dec = analyze_digital_filter_raw(3, 76.0, false, &fid);
        assert!(dec.baseopt_already_shifted);
        assert_eq!(dec.impulse_peak_idx, 0);
        assert_eq!(dec.effective_grpdly, 0.0);
    }

    #[test]
    fn baseopt_guard_allows_shift_when_impulse_delayed() {
        let n = 512;
        let fid: Vec<Complex64> = (0..n)
            .map(|k| {
                let d = k as f64 - 76.0;
                let amp = if d >= 0.0 { (-0.02 * d).exp() } else { (0.2 * d).exp() };
                Complex64::new(amp, 0.0)
            })
            .collect();
        let dec = analyze_digital_filter_raw(3, 76.0, false, &fid);
        assert!(!dec.baseopt_already_shifted);
        assert_eq!(dec.impulse_peak_idx, 76);
        assert!((dec.effective_grpdly - 76.0).abs() < 1e-12);
    }

    #[test]
    fn prime_length_integer_convdta_matches_fft_fsh2_and_is_dramatically_faster() {
        use std::time::Instant;

        // Prime FID length matching real BMRB bmse000001_1H (9739 complex points).
        let n = 9739usize;
        let grpdly = 67.986_206_054_687_5_f64;
        let fid: Vec<Complex64> = (0..n)
            .map(|i| {
                let t = i as f64 / 6000.0;
                Complex64::from_polar((-2.0 * t).exp(), 2.0 * PI * 750.0 * t)
            })
            .collect();

        let mut fft = FftCache::new();
        let fast = remove_digital_filter_convdta(&fid, grpdly, true, &mut fft);

        // Reference full-FFT `fsh2` for exact parity and timing comparison.
        let reference_fft_convdta = |data: &[Complex64], phase: f64, cache: &mut FftCache| {
            let len = data.len();
            let skip = (phase + 2.0).floor() as usize;
            let add = skip.saturating_sub(6);
            let mut buf = data.to_vec();
            ifftshift(&mut buf);
            cache.forward(&mut buf);
            let inv_n = 1.0 / len as f64;
            let factor = 2.0 * PI * phase * inv_n;
            for (k, z) in buf.iter_mut().enumerate() {
                *z *= Complex64::from_polar(inv_n, factor * k as f64);
            }
            cache.inverse_unnormalized(&mut buf);
            fftshift(&mut buf);
            for i in 0..add {
                let tail = buf[len - 1 - i];
                buf[i] += tail;
            }
            buf.truncate(len - skip);
            buf
        };

        let ref_out = reference_fft_convdta(&fid, grpdly.floor(), &mut fft);
        assert_eq!(fast.len(), ref_out.len());
        let diff_l2 = fast
            .iter()
            .zip(&ref_out)
            .map(|(a, b)| (a - b).norm_sqr())
            .sum::<f64>()
            .sqrt();
        let ref_l2 = ref_out.iter().map(Complex64::norm_sqr).sum::<f64>().sqrt();
        assert!(diff_l2 / ref_l2 < 1e-12, "prime convdta rel L2 drift: {}", diff_l2 / ref_l2);

        // Measure speedup across iterations (plan already warmed).
        let iters = 20u32;
        let t_ref = Instant::now();
        for _ in 0..iters {
            std::hint::black_box(reference_fft_convdta(&fid, grpdly.floor(), &mut fft));
        }
        let ref_us = t_ref.elapsed().as_secs_f64() * 1e6 / f64::from(iters);

        let t_fast = Instant::now();
        for _ in 0..iters {
            std::hint::black_box(remove_digital_filter_convdta(&fid, grpdly, true, &mut fft));
        }
        let fast_us = t_fast.elapsed().as_secs_f64() * 1e6 / f64::from(iters);
        let speedup = ref_us / fast_us.max(1e-6);
        eprintln!(
            "convdta prime n={n}: ref_fft={ref_us:.1} us, fast_rotate={fast_us:.1} us, speedup={speedup:.1}x"
        );
        assert!(speedup > 10.0, "expected >10x speedup on prime-length convdta, got {speedup:.1}x");
    }
}

//! `f64` complex FFT helpers on top of `rustfft` (NEON on aarch64, AVX/SSE on x86_64).
//!
//! Ordering conventions:
//! * **Bruker order** ([`FftCache::bruker_spectrum`]): `fftshift(unnormalized_inverse_dft(x))`.
//!   Index `0` is the **highest** frequency/ppm (left edge), index `N/2` is the carrier.
//!   This is the TopSpin `1r` ordering and the oracle `zf_ifft_bruker_ordered` convention.
//! * **nmrglue order** ([`FftCache::nmrglue_spectrum`]): `fftshift(forward_dft(x))`
//!   (`nmrglue.proc_base.fft`), i.e. index `0` is the lowest frequency.

use std::collections::HashMap;
use std::fmt;
use std::sync::Arc;

use num_complex::Complex64;
use rustfft::{Fft, FftPlanner};

/// numpy `fftshift`: `out[k] = x[(k - n/2) mod n]` (rotate right by `n/2`).
pub fn fftshift<T>(buf: &mut [T]) {
    let n = buf.len();
    buf.rotate_right(n / 2);
}

/// numpy `ifftshift`: inverse of [`fftshift`] (rotate left by `n/2`).
pub fn ifftshift<T>(buf: &mut [T]) {
    let n = buf.len();
    buf.rotate_left(n / 2);
}

/// Plan cache + scratch buffer. Not `Sync`; create one per thread / pipeline.
pub struct FftCache {
    planner: FftPlanner<f64>,
    forward: HashMap<usize, Arc<dyn Fft<f64>>>,
    inverse: HashMap<usize, Arc<dyn Fft<f64>>>,
    scratch: Vec<Complex64>,
}

impl fmt::Debug for FftCache {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FftCache")
            .field("forward_sizes", &self.forward.keys().collect::<Vec<_>>())
            .field("inverse_sizes", &self.inverse.keys().collect::<Vec<_>>())
            .finish_non_exhaustive()
    }
}

impl Default for FftCache {
    fn default() -> Self {
        Self::new()
    }
}

impl FftCache {
    /// Empty cache.
    #[must_use]
    pub fn new() -> Self {
        Self {
            planner: FftPlanner::new(),
            forward: HashMap::new(),
            inverse: HashMap::new(),
            scratch: Vec::new(),
        }
    }

    fn plan(&mut self, n: usize, inverse: bool) -> Arc<dyn Fft<f64>> {
        let (map, planner) = if inverse {
            (&mut self.inverse, &mut self.planner)
        } else {
            (&mut self.forward, &mut self.planner)
        };
        map.entry(n)
            .or_insert_with(|| if inverse { planner.plan_fft_inverse(n) } else { planner.plan_fft_forward(n) })
            .clone()
    }

    /// Pre-plan both directions for size `n` (so the first timed call does no planning).
    pub fn prepare(&mut self, n: usize) {
        let f = self.plan(n, false);
        let i = self.plan(n, true);
        let need = f.get_inplace_scratch_len().max(i.get_inplace_scratch_len());
        if self.scratch.len() < need {
            self.scratch.resize(need, Complex64::new(0.0, 0.0));
        }
    }

    fn run(&mut self, buf: &mut [Complex64], inverse: bool) {
        if buf.len() <= 1 {
            return;
        }
        let plan = self.plan(buf.len(), inverse);
        let need = plan.get_inplace_scratch_len();
        if self.scratch.len() < need {
            self.scratch.resize(need, Complex64::new(0.0, 0.0));
        }
        plan.process_with_scratch(buf, &mut self.scratch[..need]);
    }

    /// In-place forward DFT `X[k] = sum x[n] e^{-2 pi i k n / N}` (unnormalized).
    pub fn forward(&mut self, buf: &mut [Complex64]) {
        self.run(buf, false);
    }

    /// In-place inverse DFT `x[n] = sum X[k] e^{+2 pi i k n / N}` (**unnormalized**).
    pub fn inverse_unnormalized(&mut self, buf: &mut [Complex64]) {
        self.run(buf, true);
    }

    /// Bruker-ordered spectrum of an FID zero-filled (or truncated) to `si` points:
    /// `fftshift(unnormalized_inverse_dft(zf(fid, si)))`. Highest ppm at index 0.
    #[must_use]
    pub fn bruker_spectrum(&mut self, fid: &[Complex64], si: usize) -> Vec<Complex64> {
        let mut buf = zero_fill_to(fid, si);
        self.bruker_spectrum_in_place(&mut buf);
        buf
    }

    /// In-place variant of [`Self::bruker_spectrum`] (buffer already at final size).
    pub fn bruker_spectrum_in_place(&mut self, buf: &mut [Complex64]) {
        self.inverse_unnormalized(buf);
        fftshift(buf);
    }

    /// nmrglue `proc_base.fft` ordering: `fftshift(forward_dft(zf(fid, si)))`.
    #[must_use]
    pub fn nmrglue_spectrum(&mut self, fid: &[Complex64], si: usize) -> Vec<Complex64> {
        let mut buf = zero_fill_to(fid, si);
        self.forward(&mut buf);
        fftshift(&mut buf);
        buf
    }
}

/// Copy `fid` into a buffer of exactly `si` points (zero-fill or truncate).
#[must_use]
pub fn zero_fill_to(fid: &[Complex64], si: usize) -> Vec<Complex64> {
    let mut buf = vec![Complex64::new(0.0, 0.0); si];
    let m = fid.len().min(si);
    buf[..m].copy_from_slice(&fid[..m]);
    buf
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bruker_order_puts_positive_offset_on_the_left() {
        // x[n] = exp(+i 2 pi f n / N) with f = +N/8 (positive offset from carrier).
        let n = 64usize;
        let fid: Vec<Complex64> = (0..n)
            .map(|k| Complex64::from_polar(1.0, 2.0 * std::f64::consts::PI * (n as f64 / 8.0) * k as f64 / n as f64))
            .collect();
        let mut c = FftCache::new();
        let s = c.bruker_spectrum(&fid, n);
        let peak = s.iter().enumerate().max_by(|a, b| a.1.norm().total_cmp(&b.1.norm())).unwrap().0;
        // positive offset -> left of carrier (k < N/2): k = N/2 - N/8
        assert_eq!(peak, n / 2 - n / 8);
    }

    #[test]
    fn shifts_match_numpy_for_odd_and_even() {
        let mut a = vec![0, 1, 2, 3, 4];
        fftshift(&mut a);
        assert_eq!(a, vec![3, 4, 0, 1, 2]);
        ifftshift(&mut a);
        assert_eq!(a, vec![0, 1, 2, 3, 4]);
        let mut b = vec![0, 1, 2, 3];
        fftshift(&mut b);
        assert_eq!(b, vec![2, 3, 0, 1]);
    }
}

//! Deterministic pure-Rust **Iterative Soft Thresholding (`IST-S`)** $\ell_1$-regularized
//! compressed sensing reconstruction for 2D Non-Uniform Sampling (`NUS`) along the indirect
//! (`F1` / `t1`) dimension.
//!
//! # Algorithm
//! Given $M$ non-uniformly sampled complex `t1` increments at 0-indexed grid positions
//! $\Omega \subset \{0, \dots, N - 1\}$ ($N = \text{n\_f1\_full}$, a power of two):
//! 1. Normalize column amplitude by $\max_j \max(|\text{Re}(y_j)|, |\text{Im}(y_j)|)$ so
//!    subnormal (`~1e-310`) and large (`~1e150`) F2 columns remain scale-invariant without
//!    overflow or underflow.
//! 2. Place Bregman-accumulated measured values at $\Omega$ over the current time-domain estimate
//!    ($0$ at unmeasured indices on iteration 0).
//! 3. Transform to frequency domain in $O(N \log N)$ via `rustfft`, soft-threshold complex
//!    amplitudes above the geometrically decaying threshold $\tau_t = \alpha_t \max_k |S[k]|$
//!    ($\alpha_t: 0.98 \to 0.05$) while preserving exact complex phase:
//!    $$\mathcal{T}_\tau(z) = \begin{cases} z \,(1 - \tau / |z|) & |z| > \tau \\ 0 & |z| \le \tau \end{cases}$$
//! 4. Transform back to time domain via `rustfft`, accumulate the measured-index residual
//!    $b \leftarrow b + \gamma (y - \tilde{x}|_\Omega)$ to eliminate $\ell_1$ shrinkage bias, and
//!    stop early once $\|y - \tilde{x}|_\Omega\|_2 / \|y\|_2 \le \text{tol}$.
//! 5. Re-enforce the exact measured samples $y$ at $\Omega$ on the final reconstructed `t1` grid.

#![forbid(unsafe_code)]
#![warn(clippy::all)]

use std::fmt;
use std::sync::Arc;

use num_complex::Complex64;
use rustfft::{Fft, FftPlanner};
use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;

/// Largest full `F1` (`t1`) time-domain reconstruction grid accepted (`16,384` complex points).
pub const MAX_NUS_F1_POINTS: usize = 16_384;

/// Default maximum `IST-S` iterations per `F2` column.
pub const DEFAULT_IST_ITERATIONS: usize = 108;

/// Default initial soft-threshold fraction $\alpha_0$ of $\max_k |S[k]|$.
pub const DEFAULT_IST_ALPHA_START: f64 = 0.98;

/// Default final soft-threshold fraction $\alpha_{T-1}$ of $\max_k |S[k]|$.
pub const DEFAULT_IST_ALPHA_END: f64 = 0.05;

/// Default relative $\ell_2$ residual early-stopping tolerance on measured `t1` samples.
pub const DEFAULT_IST_CONVERGENCE_TOL: f64 = 1.0e-5;

/// Default per-step residual sidelobe guard fraction $\beta \in [0, 1)$ (`0.75`).
pub const DEFAULT_IST_BREGMAN_STEP: f64 = 0.75;

/// Largest `IST-S` iteration count permitted.
const MAX_IST_ITERATIONS: usize = 2048;

/// Minimum `F2` columns × `F1` grid points before spawning scoped worker threads.
#[cfg(not(target_arch = "wasm32"))]
const MIN_PARALLEL_NUS_WORK: usize = 4096;

const ZERO: Complex64 = Complex64::new(0.0, 0.0);

/// Hyperparameters for deterministic `IST-S` compressed sensing reconstruction.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct IstConfig {
    /// Maximum number of `IST-S` iterations (`1..=2048`, default `96`).
    pub max_iterations: usize,
    /// Starting threshold fraction $\alpha_0 \in (0, 1]$ (default `0.98`).
    pub alpha_start: f64,
    /// Ending threshold fraction $\alpha_{\text{end}} \in (0, \alpha_0]$ (default `0.05`).
    pub alpha_end: f64,
    /// Early-stopping relative residual tolerance $\|y - \tilde{x}|_\Omega\|_2 / \|y\|_2$ (default `1e-5`).
    pub convergence_tol: f64,
    /// Bregman residual accumulation factor $\gamma \in [0, 1]$ (default `0.85`).
    pub bregman_step: f64,
}

impl Default for IstConfig {
    fn default() -> Self {
        Self {
            max_iterations: DEFAULT_IST_ITERATIONS,
            alpha_start: DEFAULT_IST_ALPHA_START,
            alpha_end: DEFAULT_IST_ALPHA_END,
            convergence_tol: DEFAULT_IST_CONVERGENCE_TOL,
            bregman_step: DEFAULT_IST_BREGMAN_STEP,
        }
    }
}

impl IstConfig {
    /// Validate all `IST-S` hyperparameters.
    ///
    /// # Errors
    /// Returns [`NmrDspError::InvalidParameter`] if any parameter is non-finite or out of bounds.
    pub fn validate(&self) -> Result<(), NmrDspError> {
        if !(1..=MAX_IST_ITERATIONS).contains(&self.max_iterations) {
            return Err(invalid(
                "ist_config.max_iterations",
                format!(
                    "must be in 1..={MAX_IST_ITERATIONS} (got {})",
                    self.max_iterations
                ),
            ));
        }
        if !(self.alpha_start.is_finite() && self.alpha_start > 0.0 && self.alpha_start <= 1.0) {
            return Err(invalid(
                "ist_config.alpha_start",
                format!("must be finite and in (0, 1] (got {})", self.alpha_start),
            ));
        }
        if !(self.alpha_end.is_finite()
            && self.alpha_end > 0.0
            && self.alpha_end <= self.alpha_start)
        {
            return Err(invalid(
                "ist_config.alpha_end",
                format!(
                    "must be finite and in (0, alpha_start={}] (got {})",
                    self.alpha_start, self.alpha_end
                ),
            ));
        }
        if !(self.convergence_tol.is_finite()
            && self.convergence_tol >= 0.0
            && self.convergence_tol < 1.0)
        {
            return Err(invalid(
                "ist_config.convergence_tol",
                format!(
                    "must be finite and in [0, 1) (got {})",
                    self.convergence_tol
                ),
            ));
        }
        if !(self.bregman_step.is_finite() && (0.0..1.0).contains(&self.bregman_step)) {
            return Err(invalid(
                "ist_config.bregman_step",
                format!("must be finite and in [0, 1) (got {})", self.bregman_step),
            ));
        }
        Ok(())
    }
}

/// Output of reconstructing a single complex `F1` (`t1`) column via `IST-S`.
#[derive(Debug, Clone, PartialEq)]
pub struct IstColumnResult {
    /// Full reconstructed complex `t1` FID of length `n_f1_full`.
    pub time_domain: Vec<Complex64>,
    /// Iterations executed before convergence or reaching `max_iterations`.
    pub iterations: usize,
    /// Final relative $\ell_2$ residual on measured `nus_schedule` positions.
    pub relative_residual: f64,
}

/// Validate a 0-indexed `nus_schedule` against a target power-of-two `n_f1_full` grid.
///
/// Enforces:
/// * `n_f1_full` is a power of two in `2..=`[`MAX_NUS_F1_POINTS`],
/// * `nus_schedule` is non-empty and `nus_schedule.len() <= n_f1_full`,
/// * indices are strictly monotonically increasing (unique and sorted) and `< n_f1_full`.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] if the grid size or schedule violates any invariant.
pub fn validate_nus_schedule(
    nus_schedule: &[usize],
    n_f1_full: usize,
) -> Result<(), NmrDspError> {
    if !(2..=MAX_NUS_F1_POINTS).contains(&n_f1_full) || !n_f1_full.is_power_of_two() {
        return Err(invalid(
            "n_f1_full",
            format!(
                "must be a power of two in 2..={MAX_NUS_F1_POINTS} (got {n_f1_full})"
            ),
        ));
    }
    if nus_schedule.is_empty() {
        return Err(invalid(
            "nus_schedule",
            "NUS schedule is empty; at least one sampled t1 increment is required".to_owned(),
        ));
    }
    if nus_schedule.len() > n_f1_full {
        return Err(invalid(
            "nus_schedule",
            format!(
                "schedule length ({}) exceeds full F1 grid ({n_f1_full})",
                nus_schedule.len()
            ),
        ));
    }
    for pair in nus_schedule.windows(2) {
        if pair[1] <= pair[0] {
            return Err(invalid(
                "nus_schedule",
                format!(
                    "NUS schedule must contain strictly increasing unique indices (saw {} followed by {})",
                    pair[0], pair[1]
                ),
            ));
        }
    }
    if let Some(&last) = nus_schedule.last()
        && last >= n_f1_full
    {
        return Err(invalid(
            "nus_schedule",
            format!("t1 index {last} is out of bounds for n_f1_full = {n_f1_full}"),
        ));
    }
    Ok(())
}

/// Reusable allocation-free per-thread workspace for `IST-S` column reconstructions.
pub struct IstWorkspace {
    n_f1_full: usize,
    fft_t2f: Arc<dyn Fft<f64>>,
    fft_f2t: Arc<dyn Fft<f64>>,
    r_buf: Vec<Complex64>,
    s_acc: Vec<Complex64>,
    x_est: Vec<Complex64>,
    y_norm: Vec<Complex64>,
    fft_scratch: Vec<Complex64>,
}

impl fmt::Debug for IstWorkspace {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("IstWorkspace")
            .field("n_f1_full", &self.n_f1_full)
            .finish_non_exhaustive()
    }
}

impl IstWorkspace {
    /// Build a workspace for full `F1` size `n_f1_full` using fresh `rustfft` plans.
    #[must_use]
    pub fn new(n_f1_full: usize) -> Self {
        let mut planner = FftPlanner::new();
        let fft_t2f = planner.plan_fft_inverse(n_f1_full);
        let fft_f2t = planner.plan_fft_forward(n_f1_full);
        Self::with_plans(n_f1_full, fft_t2f, fft_f2t)
    }

    fn with_plans(
        n_f1_full: usize,
        fft_t2f: Arc<dyn Fft<f64>>,
        fft_f2t: Arc<dyn Fft<f64>>,
    ) -> Self {
        let scratch_len = fft_t2f
            .get_inplace_scratch_len()
            .max(fft_f2t.get_inplace_scratch_len());
        Self {
            n_f1_full,
            fft_t2f,
            fft_f2t,
            r_buf: vec![ZERO; n_f1_full],
            s_acc: vec![ZERO; n_f1_full],
            x_est: vec![ZERO; n_f1_full],
            y_norm: Vec::new(),
            fft_scratch: vec![ZERO; scratch_len],
        }
    }

    /// Reconstruct one sparse complex `F1` column into `out` (`out.len() == n_f1_full`),
    /// returning `(iterations, relative_residual)`.
    ///
    /// Expects `nus_schedule` and `config` to have been validated by the caller.
    fn reconstruct_validated_into(
        &mut self,
        measured: &[Complex64],
        nus_schedule: &[usize],
        config: &IstConfig,
        out: &mut [Complex64],
    ) -> Result<(usize, f64), NmrDspError> {
        debug_assert_eq!(measured.len(), nus_schedule.len());
        debug_assert_eq!(out.len(), self.n_f1_full);

        let mut scale = 0.0_f64;
        for z in measured {
            if !(z.re.is_finite() && z.im.is_finite()) {
                return Err(invalid(
                    "measured",
                    "NUS column contains non-finite samples".to_owned(),
                ));
            }
            scale = scale.max(z.re.abs().max(z.im.abs()));
        }

        if scale == 0.0 {
            out.fill(ZERO);
            return Ok((0, 0.0));
        }
        if nus_schedule.len() == self.n_f1_full {
            out.copy_from_slice(measured);
            return Ok((0, 0.0));
        }

        let m = measured.len();
        self.y_norm.clear();
        self.y_norm.reserve(m);
        for z in measured {
            self.y_norm
                .push(Complex64::new(z.re / scale, z.im / scale));
        }
        let y_l2 = self
            .y_norm
            .iter()
            .map(Complex64::norm_sqr)
            .sum::<f64>()
            .sqrt();
        if !(y_l2.is_finite() && y_l2 > 0.0) {
            out.fill(ZERO);
            return Ok((0, 0.0));
        }

        // Zero-fill unmeasured t1 rows with initial measured time-domain samples at nus_schedule.
        self.s_acc.fill(ZERO);
        self.r_buf.fill(ZERO);
        for (&idx, &y_val) in nus_schedule.iter().zip(&self.y_norm) {
            self.r_buf[idx] = y_val;
        }

        let max_iter = config.max_iterations;
        let decay = if max_iter > 1 {
            (config.alpha_end / config.alpha_start).powf(1.0 / (max_iter - 1) as f64)
        } else {
            1.0
        };
        let inv_n = 1.0 / self.n_f1_full as f64;
        let mut alpha = config.alpha_start;
        let mut s_max_initial: Option<f64> = None;
        let mut iters_done = 0usize;
        let mut rel_residual = 1.0_f64;

        for iter in 0..max_iter {
            // O(N log N) forward transform of zero-filled residual to frequency domain.
            self.fft_t2f
                .process_with_scratch(&mut self.r_buf, &mut self.fft_scratch);

            let r_max = self
                .r_buf
                .iter()
                .map(|z| z.norm())
                .fold(0.0_f64, f64::max);
            if !(r_max.is_finite() && r_max > 0.0) {
                break;
            }
            let s_max0 = *s_max_initial.get_or_insert(r_max);

            // Phase-preserving complex l1 soft-thresholding above decaying tau = alpha * max(|S|),
            // guarded by bregman_step * r_max against point-spread aliasing sidelobes, accumulating
            // peeled spectral components into s_acc.
            let tau = (alpha * s_max0).max(config.bregman_step * r_max);
            for (acc, &rz) in self.s_acc.iter_mut().zip(&self.r_buf) {
                let mag = rz.norm();
                if mag > tau {
                    *acc += rz * (1.0 - tau / mag);
                }
            }

            // O(N log N) inverse transform of accumulated clean spectrum back to time domain.
            self.x_est.copy_from_slice(&self.s_acc);
            self.fft_f2t
                .process_with_scratch(&mut self.x_est, &mut self.fft_scratch);
            for z in &mut self.x_est {
                *z *= inv_n;
            }

            // Re-enforce measured time-domain samples at nus_schedule by forming the new
            // zero-filled measured residual r[idx] = y - x_est[idx].
            self.r_buf.fill(ZERO);
            let mut res_sq = 0.0_f64;
            for (&idx, &y_val) in nus_schedule.iter().zip(&self.y_norm) {
                let diff = y_val - self.x_est[idx];
                self.r_buf[idx] = diff;
                res_sq += diff.norm_sqr();
            }

            iters_done = iter + 1;
            rel_residual = res_sq.sqrt() / y_l2;
            if !rel_residual.is_finite() {
                return Err(NmrDspError::Numerical {
                    stage: "IST-S NUS reconstruction",
                    detail: "non-finite residual during iteration".to_owned(),
                });
            }
            if rel_residual <= config.convergence_tol {
                break;
            }
            alpha = (alpha * decay).max(config.alpha_end);
        }

        for (dst, &src) in out.iter_mut().zip(&self.x_est) {
            *dst = src * scale;
        }
        // Re-enforce exact measured time-domain samples at nus_schedule indices.
        for (&idx, &orig) in nus_schedule.iter().zip(measured) {
            out[idx] = orig;
        }
        if !out.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
            return Err(NmrDspError::Numerical {
                stage: "IST-S NUS reconstruction",
                detail: "reconstructed F1 column overflowed f64".to_owned(),
            });
        }
        Ok((iters_done, rel_residual))
    }
}

/// Reconstruct a single complex `F1` (`t1`) column of length `nus_schedule.len()` onto a dense
/// uniform grid of length `n_f1_full` (power of two) using `IST-S`.
///
/// # Errors
/// * [`NmrDspError::InvalidParameter`] when `n_f1_full`, `nus_schedule`, `config`, or `measured`
///   length/finiteness is invalid.
/// * [`NmrDspError::Numerical`] on floating-point overflow.
pub fn reconstruct_ist_s_column(
    measured: &[Complex64],
    nus_schedule: &[usize],
    n_f1_full: usize,
    config: &IstConfig,
) -> Result<IstColumnResult, NmrDspError> {
    config.validate()?;
    validate_nus_schedule(nus_schedule, n_f1_full)?;
    if measured.len() != nus_schedule.len() {
        return Err(invalid(
            "measured",
            format!(
                "measured length ({}) does not match nus_schedule length ({})",
                measured.len(),
                nus_schedule.len()
            ),
        ));
    }

    let mut ws = IstWorkspace::new(n_f1_full);
    let mut time_domain = vec![ZERO; n_f1_full];
    let (iterations, relative_residual) =
        ws.reconstruct_validated_into(measured, nus_schedule, config, &mut time_domain)?;
    Ok(IstColumnResult {
        time_domain,
        iterations,
        relative_residual,
    })
}

/// Reconstruct a batch of `cols_f2` column-major complex `F1` interferogram columns
/// (`cols_f2 * nus_schedule.len()` samples) onto the full `cols_f2 * n_f1_full` uniform grid.
///
/// Deterministic across thread counts: each `F2` column is reconstructed independently with
/// identical per-column `IST-S` arithmetic.
///
/// # Errors
/// * [`NmrDspError::EmptyInput`] when `cols_f2 == 0` or `measured_columns` is empty.
/// * [`NmrDspError::InvalidParameter`] on invalid schedule, non-power-of-two `n_f1_full`,
///   mismatched buffer length, non-finite samples, or invalid `config`.
/// * [`NmrDspError::Numerical`] on floating-point overflow.
pub fn reconstruct_ist_s(
    measured_columns: &[Complex64],
    cols_f2: usize,
    nus_schedule: &[usize],
    n_f1_full: usize,
    config: &IstConfig,
) -> Result<Vec<Complex64>, NmrDspError> {
    if cols_f2 == 0 || measured_columns.is_empty() {
        return Err(NmrDspError::EmptyInput {
            what: "NUS F1 interferogram",
        });
    }
    config.validate()?;
    validate_nus_schedule(nus_schedule, n_f1_full)?;

    let m = nus_schedule.len();
    if cols_f2.checked_mul(m) != Some(measured_columns.len()) {
        return Err(invalid(
            "measured_columns",
            format!(
                "{} samples do not match {cols_f2} columns x {m} NUS increments",
                measured_columns.len()
            ),
        ));
    }
    let total_out = cols_f2.checked_mul(n_f1_full).ok_or_else(|| {
        invalid(
            "n_f1_full",
            format!("output matrix {cols_f2} x {n_f1_full} overflows usize"),
        )
    })?;

    let mut planner = FftPlanner::new();
    let fft_t2f = planner.plan_fft_inverse(n_f1_full);
    let fft_f2t = planner.plan_fft_forward(n_f1_full);

    let mut out = vec![ZERO; total_out];
    let reconstruct_chunk = |col_offset: usize, dst_chunk: &mut [Complex64]| -> Result<(), NmrDspError> {
        let mut ws =
            IstWorkspace::with_plans(n_f1_full, Arc::clone(&fft_t2f), Arc::clone(&fft_f2t));
        for (local_c, out_col) in dst_chunk.chunks_exact_mut(n_f1_full).enumerate() {
            let c = col_offset + local_c;
            let src_col = &measured_columns[c * m..(c + 1) * m];
            ws.reconstruct_validated_into(src_col, nus_schedule, config, out_col)?;
        }
        Ok(())
    };

    #[cfg(not(target_arch = "wasm32"))]
    if total_out >= MIN_PARALLEL_NUS_WORK {
        let workers = std::thread::available_parallelism()
            .map_or(1, |n| n.get())
            .min(cols_f2);
        if workers > 1 {
            let cols_per_worker = cols_f2.div_ceil(workers);
            let results: Vec<Result<(), NmrDspError>> = std::thread::scope(|scope| {
                let handles: Vec<_> = out
                    .chunks_mut(cols_per_worker * n_f1_full)
                    .enumerate()
                    .map(|(w, part)| {
                        let start_col = w * cols_per_worker;
                        scope.spawn(move || reconstruct_chunk(start_col, part))
                    })
                    .collect();
                handles
                    .into_iter()
                    .map(|h| {
                        h.join().unwrap_or_else(|_| {
                            Err(NmrDspError::Numerical {
                                stage: "IST-S NUS reconstruction",
                                detail: "worker thread panicked".to_owned(),
                            })
                        })
                    })
                    .collect()
            });
            for res in results {
                res?;
            }
            return Ok(out);
        }
    }

    reconstruct_chunk(0, &mut out)?;
    Ok(out)
}

fn invalid(param: &'static str, reason: String) -> NmrDspError {
    NmrDspError::InvalidParameter { param, reason }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;

    #[test]
    fn ist_s_recovers_single_column_sinusoids_and_preserves_measured_samples() {
        let n = 64usize;
        let sched: Vec<usize> = vec![
            0, 1, 3, 5, 7, 10, 13, 16, 20, 24, 29, 34, 39, 45, 52, 60,
        ];
        let full: Vec<Complex64> = (0..n)
            .map(|k| {
                let t = k as f64;
                Complex64::from_polar(1.0, 2.0 * PI * 0.1875 * t)
                    - Complex64::from_polar(0.7, -2.0 * PI * 0.3125 * t)
            })
            .collect();
        let measured: Vec<Complex64> = sched.iter().map(|&i| full[i]).collect();

        let res =
            reconstruct_ist_s_column(&measured, &sched, n, &IstConfig::default()).expect("ist-s");
        assert_eq!(res.time_domain.len(), n);
        assert!(res.iterations >= 1);
        for (&idx, &want) in sched.iter().zip(&measured) {
            assert_eq!(res.time_domain[idx], want, "exact measured sample at {idx}");
        }
        let err_l2: f64 = res
            .time_domain
            .iter()
            .zip(&full)
            .map(|(a, b)| (a - b).norm_sqr())
            .sum::<f64>()
            .sqrt();
        let ref_l2: f64 = full.iter().map(Complex64::norm_sqr).sum::<f64>().sqrt();
        assert!(
            err_l2 / ref_l2 < 0.08,
            "expected <8% time-domain L2 error at 25% NUS, got {}",
            err_l2 / ref_l2
        );
    }

    #[test]
    fn ist_s_survives_zero_subnormal_and_huge_scales() {
        let sched = [0usize, 2, 5, 11];
        for scale in [0.0_f64, 1e-310, 1e-156, 1e153] {
            let measured: Vec<Complex64> = sched
                .iter()
                .map(|&k| Complex64::new(scale * (k as f64 + 1.0).cos(), scale * 0.5))
                .collect();
            let res = reconstruct_ist_s_column(&measured, &sched, 16, &IstConfig::default())
                .unwrap_or_else(|e| panic!("scale={scale:e} failed: {e}"));
            assert!(
                res.time_domain
                    .iter()
                    .all(|z| z.re.is_finite() && z.im.is_finite())
            );
        }
    }
}

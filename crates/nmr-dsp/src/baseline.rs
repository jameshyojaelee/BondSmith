//! Fast `O(N)` pentadiagonal `LDL^T` Whittaker baseline correction (`arPLS` default + `AsLS`).
//!
//! Solves `(W + lambda * D_2^T D_2) z = W y` in strictly `O(N)` time and `O(N)` memory
//! using a dedicated symmetric positive-definite (SPD) pentadiagonal `LDL^T` solver
//! (zero sparse-matrix allocations, `< 20 ms` for 64K points on Apple Silicon).
//!
//! References:
//! * Baek et al., *Analyst* 2015, 140, 250-257 (`arPLS`)
//! * Eilers & Boelens, 2005 (`AsLS`)

use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;

/// Baseline correction method (default: `ArPls`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "method", rename_all = "snake_case")]
pub enum BaselineMethod {
    /// No baseline correction.
    None,
    /// Iteratively reweighted penalized least squares (`arPLS`, Baek et al. 2015).
    /// When `lambda` is `None`, scales automatically as `5e7 * (N / 32768)^4` (clamped).
    ArPls {
        /// Smoothness penalty `lambda` (`None` = auto-scaled by spectrum length).
        lambda: Option<f64>,
        /// Convergence threshold on weight change ratio (default `1e-3`).
        ratio: f64,
        /// Maximum iterations (default `16`).
        max_iter: usize,
    },
    /// Asymmetric least squares (`AsLS`, Eilers 2003).
    AsLs {
        /// Smoothness penalty `lambda`.
        lambda: f64,
        /// Asymmetry weight `p` for positive residuals (typical `0.001..0.01`).
        p: f64,
        /// Iterations (typical `10`).
        max_iter: usize,
    },
    /// Symmetric iteratively reweighted penalized least squares using `|di - median|` MAD
    /// outlier rejection. Preserves both positive (`CH`/`CH3`) and negative (`CH2`) peaks in
    /// phase-edited experiments (`DEPT-135`, `DEPTQ`, `APT`, `CRAPT`, `PEND`).
    SymmetricArPls {
        /// Smoothness penalty `lambda` (`None` = auto-scaled by spectrum length).
        lambda: Option<f64>,
        /// Convergence threshold on weight change ratio (default `1e-3`).
        ratio: f64,
        /// Maximum iterations (default `12`).
        max_iter: usize,
    },
}

impl Default for BaselineMethod {
    fn default() -> Self {
        Self::ArPls { lambda: None, ratio: 1e-3, max_iter: 16 }
    }
}

/// Result of baseline estimation.
#[derive(Debug, Clone, PartialEq)]
pub struct BaselineResult {
    /// Estimated smooth baseline `z` (length `N`).
    pub baseline: Vec<f64>,
    /// Number of solver iterations performed.
    pub iterations: usize,
    /// Effective smoothness parameter `lambda` used.
    pub lambda: f64,
}

/// Reusable `O(N)` workspace for the pentadiagonal `LDL^T` Whittaker solver so repeated
/// iterations allocate zero heap memory inside the inner loop.
#[derive(Debug, Default)]
pub struct PentadiagonalWorkspace {
    d: Vec<f64>,
    l1: Vec<f64>,
    l2: Vec<f64>,
    z: Vec<f64>,
}

impl PentadiagonalWorkspace {
    fn ensure_len(&mut self, n: usize) {
        if self.d.len() < n {
            self.d.resize(n, 0.0);
            self.l1.resize(n, 0.0);
            self.l2.resize(n, 0.0);
            self.z.resize(n, 0.0);
        }
    }

    /// Solve `(diag(w) + lambda * D_2^T D_2) z = w * y` in `O(N)` time via exact SPD
    /// pentadiagonal `LDL^T` factorization.
    ///
    /// For the second-difference operator `D_2` (`(N-2) x N`), `P = D_2^T D_2` is pentadiagonal:
    /// * main diagonal: `[1, 5, 6, 6, ..., 6, 5, 1]`
    /// * super/sub-diagonal 1: `[-2, -4, -4, ..., -4, -2]`
    /// * super/sub-diagonal 2: `[1, 1, ..., 1]`
    pub fn solve_whittaker(&mut self, y: &[f64], w: &[f64], lambda: f64, out: &mut [f64]) {
        let n = y.len();
        debug_assert_eq!(w.len(), n);
        debug_assert_eq!(out.len(), n);
        if n == 0 {
            return;
        }
        if n < 3 {
            out.copy_from_slice(y);
            return;
        }

        self.ensure_len(n);
        let d = &mut self.d[..n];
        let l1 = &mut self.l1[..n];
        let l2 = &mut self.l2[..n];
        let z = &mut self.z[..n];

        let lam1 = lambda;
        let lam2 = -2.0 * lambda;
        let lam4 = -4.0 * lambda;
        let lam5 = 5.0 * lambda;
        let lam6 = 6.0 * lambda;

        // Forward LDL^T factorization + forward substitution L * z = rhs fused in one O(N) pass!
        // Row 0: a0 = w[0] + lam, b0 = -2*lam, c0 = lam
        let d0 = (w[0] + lam1).max(1e-18);
        d[0] = d0;
        let inv_d0 = 1.0 / d0;
        l1[0] = lam2 * inv_d0;
        l2[0] = lam1 * inv_d0;
        z[0] = w[0] * y[0];

        // Row 1: a1 = w[1] + 5*lam (or 4*lam if n==3), b1 = (n==3 ? -2*lam : -4*lam), c1 = lam
        let p_diag_1 = if n == 3 { 4.0 * lam1 } else { lam5 };
        let b1 = if n == 3 { lam2 } else { lam4 };
        let d1 = ((p_diag_1 - l1[0] * l1[0] * d0) + w[1]).max(1e-18);
        d[1] = d1;
        let inv_d1 = 1.0 / d1;
        l1[1] = (b1 - l1[0] * l2[0] * d0) * inv_d1;
        l2[1] = lam1 * inv_d1;
        z[1] = w[1] * y[1] - l1[0] * z[0];

        // Interior rows 2..n-2: a_i = w[i] + 6*lam, b_i = -4*lam, c_i = lam
        let last = n - 1;
        let penult = n - 2;
        for i in 2..penult {
            let l1_im1 = l1[i - 1];
            let l2_im2 = l2[i - 2];
            let d_im1 = d[i - 1];
            let d_im2 = d[i - 2];
            let di = ((lam6 - l1_im1 * l1_im1 * d_im1 - l2_im2 * l2_im2 * d_im2) + w[i]).max(1e-18);
            d[i] = di;
            let inv_di = 1.0 / di;
            l1[i] = (lam4 - l1_im1 * l2[i - 1] * d_im1) * inv_di;
            l2[i] = lam1 * inv_di;
            z[i] = w[i] * y[i] - l1_im1 * z[i - 1] - l2_im2 * z[i - 2];
        }

        // Row n-2 (when n >= 4): a = w[n-2] + 5*lam, b = -2*lam
        if n >= 4 {
            let i = penult;
            let l1_im1 = l1[i - 1];
            let l2_im2 = l2[i - 2];
            let d_im1 = d[i - 1];
            let d_im2 = d[i - 2];
            let di = ((lam5 - l1_im1 * l1_im1 * d_im1 - l2_im2 * l2_im2 * d_im2) + w[i]).max(1e-18);
            d[i] = di;
            l1[i] = (lam2 - l1_im1 * l2[i - 1] * d_im1) / di;
            l2[i] = 0.0;
            z[i] = w[i] * y[i] - l1_im1 * z[i - 1] - l2_im2 * z[i - 2];
        }

        // Row n-1: a = w[n-1] + lam
        {
            let i = last;
            let l1_im1 = l1[i - 1];
            let l2_im2 = l2[i - 2];
            let di = ((lam1 - l1_im1 * l1_im1 * d[i - 1] - l2_im2 * l2_im2 * d[i - 2]) + w[i]).max(1e-18);
            d[i] = di;
            l1[i] = 0.0;
            l2[i] = 0.0;
            z[i] = w[i] * y[i] - l1_im1 * z[i - 1] - l2_im2 * z[i - 2];
        }

        // Back substitution: D * L^T * out = z
        out[last] = z[last] / d[last];
        out[penult] = z[penult] / d[penult] - l1[penult] * out[last];
        for i in (0..penult).rev() {
            out[i] = z[i] / d[i] - l1[i] * out[i + 1] - l2[i] * out[i + 2];
        }
    }
}

/// Spectra strictly longer than this threshold use median-decimated 8K `arPLS` /
/// `SymmetricArPls` / `AsLs` for ~20× faster and well-conditioned baseline estimation
/// on large (64K–256K+) spectra.
pub const ARPLS_DECIMATE_THRESHOLD: usize = 16_384;

/// Target coarse grid size for median-decimated `arPLS` / `SymmetricArPls` / `AsLs`.
pub const ARPLS_DECIMATE_GRID: usize = 8_192;

/// Default scale-invariant smoothness parameter `lambda` for `arPLS`:
/// `5e7 * (N / 32768)^4`, clamped to `[1e3, 1e9]` so wide aromatic multiplet clusters
/// do not bow the baseline upward while keeping un-decimated `solve_whittaker`
/// well-conditioned in IEEE-754 `f64` even at small weights (`w ~ 1e-4`).
#[must_use]
pub fn auto_arpls_lambda(n: usize) -> f64 {
    let scale = (n as f64 / 32_768.0).powi(4);
    (5.0e7 * scale).clamp(1.0e3, 1.0e9)
}

fn build_exclusion_mask(n: usize, exclude_ranges: &[(usize, usize)]) -> Vec<bool> {
    let mut masked = vec![false; n];
    for &(lo, hi) in exclude_ranges {
        let a = lo.min(n);
        let b = hi.min(n);
        if a < b {
            masked[a..b].fill(true);
        }
    }
    masked
}

fn decimate_median(
    y: &[f64],
    masked: &[bool],
    m: usize,
) -> (Vec<f64>, Vec<bool>, Vec<f64>) {
    let n = y.len();
    let mut y_coarse = Vec::with_capacity(m);
    let mut masked_coarse = Vec::with_capacity(m);
    let mut centers = Vec::with_capacity(m);
    let mut scratch = Vec::with_capacity(n.div_ceil(m) + 1);

    for j in 0..m {
        #[allow(clippy::cast_possible_truncation)]
        let lo = ((j as u64 * n as u64) / m as u64) as usize;
        #[allow(clippy::cast_possible_truncation)]
        let hi = (((j + 1) as u64 * n as u64) / m as u64) as usize;
        centers.push(0.5 * (lo as f64 + (hi - 1) as f64));

        let bin_masked = masked[lo..hi].iter().any(|&b| b);
        if bin_masked {
            masked_coarse.push(true);
            y_coarse.push(0.0);
            continue;
        }

        scratch.clear();
        for &v in &y[lo..hi] {
            if v.is_finite() {
                scratch.push(v);
            }
        }
        if scratch.is_empty() {
            masked_coarse.push(true);
            y_coarse.push(0.0);
            continue;
        }

        masked_coarse.push(false);
        let len = scratch.len();
        let mid = len / 2;
        let (_, hi_med, _) = scratch.select_nth_unstable_by(mid, f64::total_cmp);
        let med_hi = *hi_med;
        let med = if len % 2 == 1 {
            med_hi
        } else {
            let med_lo = scratch[..mid].iter().copied().fold(f64::NEG_INFINITY, f64::max);
            0.5 * (med_lo + med_hi)
        };
        y_coarse.push(med);
    }

    (y_coarse, masked_coarse, centers)
}

fn interpolate_linear(centers: &[f64], vals: &[f64], n: usize) -> Vec<f64> {
    let m = centers.len();
    debug_assert_eq!(m, vals.len());
    if n == 0 || m == 0 {
        return vec![0.0; n];
    }
    if m == 1 {
        return vec![vals[0]; n];
    }
    let mut out = Vec::with_capacity(n);
    let mut seg = 0usize;
    for i in 0..n {
        let x = i as f64;
        while seg + 2 < m && x > centers[seg + 1] {
            seg += 1;
        }
        let x0 = centers[seg];
        let x1 = centers[seg + 1];
        let y0 = vals[seg];
        let y1 = vals[seg + 1];
        let dx = x1 - x0;
        let t = if dx.abs() > 1e-30 { (x - x0) / dx } else { 0.0 };
        out.push(y0 + t * (y1 - y0));
    }
    out
}

fn sanitize_lambda(lambda: Option<f64>, n: usize) -> f64 {
    match lambda {
        Some(lam) if lam.is_finite() && lam > 0.0 => lam,
        _ => auto_arpls_lambda(n),
    }
}

fn decimated_lambda(lambda: Option<f64>, n: usize, m: usize) -> f64 {
    match lambda {
        Some(lam) if lam.is_finite() && lam > 0.0 => {
            (lam * (m as f64 / n as f64).powi(4)).max(1.0e-3)
        }
        // Compute the default coarse-grid smoothness directly from `m` so the `1.0e9`
        // full-grid conditioning cap on `auto_arpls_lambda(n)` never weakens the decimated
        // baseline smoothness on 128K–256K+ spectra (`1.953125e5` at `m = 8192`).
        _ => (5.0e7 * (m as f64 / 32_768.0).powi(4)).clamp(1.0e3, 1.0e9),
    }
}

fn sanitize_ratio(ratio: f64) -> f64 {
    if ratio.is_finite() && ratio > 0.0 { ratio } else { 1e-3 }
}

fn sanitize_series_and_mask(y: &[f64], masked: &[bool]) -> (Vec<f64>, Vec<bool>) {
    let n = y.len();
    let mut y_clean = Vec::with_capacity(n);
    let mut m_clean = Vec::with_capacity(n);
    for i in 0..n {
        let v = y[i];
        if v.is_finite() {
            y_clean.push(v);
            m_clean.push(masked[i]);
        } else {
            y_clean.push(0.0);
            m_clean.push(true);
        }
    }
    (y_clean, m_clean)
}

fn solve_arpls_core(
    y: &[f64],
    masked: &[bool],
    lam: f64,
    ratio: f64,
    max_iter: usize,
) -> (Vec<f64>, usize) {
    let n = y.len();
    let lam = sanitize_lambda(Some(lam), n);
    let ratio = sanitize_ratio(ratio);
    let (y_clean, m_clean) = sanitize_series_and_mask(y, masked);
    let mut ws = PentadiagonalWorkspace::default();
    let mut w: Vec<f64> = m_clean.iter().map(|&m| if m { 0.0 } else { 1.0 }).collect();
    let mut z = vec![0.0_f64; n];
    let mut iters = 0usize;

    for _ in 0..max_iter.max(1) {
        iters += 1;
        ws.solve_whittaker(&y_clean, &w, lam, &mut z);

        // Two-pass mean & variance of unmasked negative residuals d^- = { y[i] - z[i] < 0 }
        let mut neg_count = 0usize;
        let mut neg_sum = 0.0_f64;
        for i in 0..n {
            if m_clean[i] {
                continue;
            }
            let di = y_clean[i] - z[i];
            if di.is_finite() && di < 0.0 {
                neg_count += 1;
                neg_sum += di;
            }
        }
        if neg_count < 2 || !neg_sum.is_finite() {
            break;
        }
        let m = neg_sum / neg_count as f64;
        let mut var_sum = 0.0_f64;
        for i in 0..n {
            if m_clean[i] {
                continue;
            }
            let di = y_clean[i] - z[i];
            if di.is_finite() && di < 0.0 {
                let dm = di - m;
                var_sum += dm * dm;
            }
        }
        let var = (var_sum / neg_count as f64).max(0.0);
        if !var.is_finite() {
            break;
        }
        let s = var.sqrt().max(1e-18);
        let center = 2.0 * s - m;
        let inv_s = 2.0 / s;

        let mut diff_sq = 0.0_f64;
        let mut w_sq = 0.0_f64;
        for i in 0..n {
            if m_clean[i] {
                w[i] = 0.0;
                continue;
            }
            let di = y_clean[i] - z[i];
            let w_new = if di > 0.0 {
                let arg = (inv_s * (di - center)).clamp(-60.0, 60.0);
                1.0 / (1.0 + arg.exp())
            } else {
                1.0
            };
            let dw = w_new - w[i];
            diff_sq += dw * dw;
            w_sq += w[i] * w[i];
            w[i] = w_new;
        }
        if w_sq > 0.0 && (diff_sq / w_sq).sqrt() < ratio {
            break;
        }
    }

    for v in &mut z {
        if !v.is_finite() {
            *v = 0.0;
        }
    }
    (z, iters)
}

fn solve_symmetric_arpls_core(
    y: &[f64],
    masked: &[bool],
    lam: f64,
    ratio: f64,
    max_iter: usize,
) -> (Vec<f64>, usize) {
    let n = y.len();
    let lam = sanitize_lambda(Some(lam), n);
    let ratio = sanitize_ratio(ratio);
    let (y_clean, m_clean) = sanitize_series_and_mask(y, masked);
    let mut ws = PentadiagonalWorkspace::default();
    let mut w: Vec<f64> = m_clean.iter().map(|&m| if m { 0.0 } else { 1.0 }).collect();
    let mut z = vec![0.0_f64; n];
    let mut resid = Vec::with_capacity(n);
    let mut abs_dev = Vec::with_capacity(n);
    let mut iters = 0usize;

    for _ in 0..max_iter.max(1) {
        iters += 1;
        ws.solve_whittaker(&y_clean, &w, lam, &mut z);

        resid.clear();
        for i in 0..n {
            if m_clean[i] {
                continue;
            }
            let di = y_clean[i] - z[i];
            if di.is_finite() {
                resid.push(di);
            }
        }
        if resid.len() < 2 {
            break;
        }
        let mid = resid.len() / 2;
        let (_, med_ref, _) = resid.select_nth_unstable_by(mid, f64::total_cmp);
        let med = *med_ref;

        abs_dev.clear();
        for &di in &resid {
            abs_dev.push((di - med).abs());
        }
        let (_, mad_ref, _) = abs_dev.select_nth_unstable_by(mid, f64::total_cmp);
        let s = (1.4826 * *mad_ref).max(1e-18);
        let center = 2.5 * s;
        let inv_s = 2.0 / s;

        let mut diff_sq = 0.0_f64;
        let mut w_sq = 0.0_f64;
        for i in 0..n {
            if m_clean[i] {
                w[i] = 0.0;
                continue;
            }
            let ad = (y_clean[i] - z[i] - med).abs();
            let arg = (inv_s * (ad - center)).clamp(-60.0, 60.0);
            let w_new = 1.0 / (1.0 + arg.exp());
            let dw = w_new - w[i];
            diff_sq += dw * dw;
            w_sq += w[i] * w[i];
            w[i] = w_new;
        }
        if w_sq > 0.0 && (diff_sq / w_sq).sqrt() < ratio {
            break;
        }
    }

    for v in &mut z {
        if !v.is_finite() {
            *v = 0.0;
        }
    }
    (z, iters)
}

fn solve_asls_core(
    y: &[f64],
    masked: &[bool],
    lam: f64,
    p: f64,
    max_iter: usize,
) -> (Vec<f64>, usize) {
    let n = y.len();
    let lam = sanitize_lambda(Some(lam), n);
    let p_clamped = if p.is_finite() { p.clamp(1e-6, 0.5) } else { 0.01 };
    let (y_clean, m_clean) = sanitize_series_and_mask(y, masked);
    let mut ws = PentadiagonalWorkspace::default();
    let mut w: Vec<f64> = m_clean.iter().map(|&m| if m { 0.0 } else { 1.0 }).collect();
    let mut z = vec![0.0_f64; n];
    let iters = max_iter.max(1);
    for _ in 0..iters {
        ws.solve_whittaker(&y_clean, &w, lam, &mut z);
        for i in 0..n {
            if m_clean[i] {
                w[i] = 0.0;
            } else {
                w[i] = if y_clean[i] > z[i] { p_clamped } else { 1.0 - p_clamped };
            }
        }
    }
    for v in &mut z {
        if !v.is_finite() {
            *v = 0.0;
        }
    }
    (z, iters)
}

/// Estimate the baseline of a real 1D spectrum using `method`.
#[must_use]
pub fn estimate_baseline(y: &[f64], method: BaselineMethod) -> BaselineResult {
    estimate_baseline_with_mask(y, method, &[])
}

/// Estimate the baseline of a real 1D spectrum using `method`, zero-weighting (`w[i] = 0.0`)
/// every sample inside half-open index intervals `[lo..hi)` in `exclude_ranges` (e.g.
/// presaturated water windows so negative water lobes do not pull the baseline downward).
///
/// For `ArPls`, `SymmetricArPls`, and `AsLs` on large spectra (`n > 16_384`), automatically
/// downsamples onto an `8,192`-point median-decimated grid (respecting `exclude_ranges`),
/// scales `lambda` by `(m / n)^4` to preserve the exact physical cutoff frequency, solves the
/// banded Cholesky system on the 8K grid, and linearly interpolates the smooth baseline back
/// onto `n` points.
#[must_use]
pub fn estimate_baseline_with_mask(
    y: &[f64],
    method: BaselineMethod,
    exclude_ranges: &[(usize, usize)],
) -> BaselineResult {
    let n = y.len();
    if n == 0 {
        return BaselineResult { baseline: Vec::new(), iterations: 0, lambda: 0.0 };
    }
    match method {
        BaselineMethod::None => BaselineResult { baseline: vec![0.0; n], iterations: 0, lambda: 0.0 },
        BaselineMethod::ArPls { lambda, ratio, max_iter } => {
            let lam = sanitize_lambda(lambda, n);
            let masked = build_exclusion_mask(n, exclude_ranges);
            if n > ARPLS_DECIMATE_THRESHOLD {
                let m = ARPLS_DECIMATE_GRID;
                let (y_c, masked_c, centers) = decimate_median(y, &masked, m);
                let lam_c = decimated_lambda(lambda, n, m);
                let (z_c, iters) = solve_arpls_core(&y_c, &masked_c, lam_c, ratio, max_iter);
                let z = interpolate_linear(&centers, &z_c, n);
                BaselineResult { baseline: z, iterations: iters, lambda: lam }
            } else {
                let (z, iters) = solve_arpls_core(y, &masked, lam, ratio, max_iter);
                BaselineResult { baseline: z, iterations: iters, lambda: lam }
            }
        }
        BaselineMethod::SymmetricArPls { lambda, ratio, max_iter } => {
            let lam = sanitize_lambda(lambda, n);
            let masked = build_exclusion_mask(n, exclude_ranges);
            if n > ARPLS_DECIMATE_THRESHOLD {
                let m = ARPLS_DECIMATE_GRID;
                let (y_c, masked_c, centers) = decimate_median(y, &masked, m);
                let lam_c = decimated_lambda(lambda, n, m);
                let (z_c, iters) = solve_symmetric_arpls_core(&y_c, &masked_c, lam_c, ratio, max_iter);
                let z = interpolate_linear(&centers, &z_c, n);
                BaselineResult { baseline: z, iterations: iters, lambda: lam }
            } else {
                let (z, iters) = solve_symmetric_arpls_core(y, &masked, lam, ratio, max_iter);
                BaselineResult { baseline: z, iterations: iters, lambda: lam }
            }
        }
        BaselineMethod::AsLs { lambda, p, max_iter } => {
            let lam = sanitize_lambda(Some(lambda), n);
            let masked = build_exclusion_mask(n, exclude_ranges);
            if n > ARPLS_DECIMATE_THRESHOLD {
                let m = ARPLS_DECIMATE_GRID;
                let (y_c, masked_c, centers) = decimate_median(y, &masked, m);
                let lam_c = decimated_lambda(Some(lambda), n, m);
                let (z_c, iters) = solve_asls_core(&y_c, &masked_c, lam_c, p, max_iter);
                let z = interpolate_linear(&centers, &z_c, n);
                BaselineResult { baseline: z, iterations: iters, lambda: lam }
            } else {
                let (z, iters) = solve_asls_core(y, &masked, lam, p, max_iter);
                BaselineResult { baseline: z, iterations: iters, lambda: lam }
            }
        }
    }
}

/// Estimate and subtract baseline in-place, returning the estimated baseline report.
pub fn subtract_baseline_in_place(y: &mut [f64], method: BaselineMethod) -> BaselineResult {
    subtract_baseline_with_mask_in_place(y, method, &[])
}

/// Estimate and subtract baseline in-place with zero-weighted exclusion ranges `[lo..hi)`.
pub fn subtract_baseline_with_mask_in_place(
    y: &mut [f64],
    method: BaselineMethod,
    exclude_ranges: &[(usize, usize)],
) -> BaselineResult {
    let res = estimate_baseline_with_mask(y, method, exclude_ranges);
    if !matches!(method, BaselineMethod::None) {
        for (yi, zi) in y.iter_mut().zip(&res.baseline) {
            *yi -= *zi;
        }
    }
    res
}

/// Shape-preserving one-sided three-point endpoint slope for Fritsch-Carlson PCHIP.
#[inline]
fn pchip_endpoint_slope(h0: f64, h1: f64, del0: f64, del1: f64) -> f64 {
    if del0 == 0.0 {
        return 0.0;
    }
    let mut d = ((2.0 * h0 + h1) * del0 - h0 * del1) / (h0 + h1);
    if d.signum() != del0.signum() {
        d = 0.0;
    } else if del0.signum() != del1.signum() && d.abs() > 3.0 * del0.abs() {
        d = 3.0 * del0;
    }
    d
}

/// Evaluate Fritsch-Carlson monotone piecewise cubic Hermite spline at `x`, clamping flat
/// outside `[xs[0], xs[m - 1]]` so edge noise can never extrapolate unboundedly.
fn eval_pchip(xs: &[f64], ys: &[f64], ds: &[f64], x: f64) -> f64 {
    let m = xs.len();
    debug_assert!(m >= 2 && ys.len() == m && ds.len() == m);
    if x <= xs[0] {
        return ys[0];
    }
    if x >= xs[m - 1] {
        return ys[m - 1];
    }
    // `partition_point` returns the first index where `xs[idx] > x`, so `k = idx - 1`
    // satisfies `xs[k] <= x < xs[k + 1]`.
    let k = xs.partition_point(|&xk| xk <= x).saturating_sub(1).min(m - 2);
    let h = xs[k + 1] - xs[k];
    if h <= 0.0 {
        return ys[k];
    }
    let t = (x - xs[k]) / h;
    let t2 = t * t;
    let t3 = t2 * t;
    let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
    let h10 = t3 - 2.0 * t2 + t;
    let h01 = -2.0 * t3 + 3.0 * t2;
    let h11 = t3 - t2;
    h00 * ys[k] + h10 * h * ds[k] + h01 * ys[k + 1] + h11 * h * ds[k + 1]
}

/// Manual spline baseline correction through user-selected baseline knot coordinates.
///
/// Fits a Fritsch-Carlson monotone piecewise cubic Hermite (PCHIP) spline through knot
/// amplitudes averaged over a tiny symmetric local window (to suppress point noise without
/// introducing linear slope bias), subtracts the smooth baseline curve from `real` in place,
/// and returns the subtracted baseline vector.
///
/// * Handles unsorted and duplicate knots (sorts and deduplicates by grid position).
/// * Clamps out-of-range knots to the `[min_ppm, max_ppm]` span of `ppm_axis` before
///   deduplication (if all knots collapse to a single edge, returns an error).
/// * Works with both standard descending NMR `ppm_axis` and ascending `ppm_axis`.
/// * Validates all inputs before mutating `real`.
///
/// # Errors
/// * [`NmrDspError::EmptyInput`] if `real` is empty.
/// * [`NmrDspError::InvalidParameter`] if `ppm_axis.len() != real.len()`, any element of
///   `real`, `ppm_axis`, or `knots_ppm` is non-finite, or fewer than 2 distinct knots remain
///   after clamping and deduplication.
pub fn baseline_spline_manual(
    real: &mut [f64],
    ppm_axis: &[f64],
    knots_ppm: &[f64],
) -> Result<Vec<f64>, NmrDspError> {
    let n = real.len();
    if n == 0 {
        return Err(NmrDspError::EmptyInput { what: "real spectrum" });
    }
    if ppm_axis.len() != n {
        return Err(NmrDspError::InvalidParameter {
            param: "ppm_axis",
            reason: format!("length {} does not match real spectrum length {n}", ppm_axis.len()),
        });
    }
    if !real.iter().all(|v| v.is_finite()) {
        return Err(NmrDspError::InvalidParameter {
            param: "real",
            reason: "contains non-finite intensity values".to_owned(),
        });
    }
    let mut ppm_min = f64::INFINITY;
    let mut ppm_max = f64::NEG_INFINITY;
    for &p in ppm_axis {
        if !p.is_finite() {
            return Err(NmrDspError::InvalidParameter {
                param: "ppm_axis",
                reason: "contains non-finite chemical shift values".to_owned(),
            });
        }
        ppm_min = ppm_min.min(p);
        ppm_max = ppm_max.max(p);
    }
    if !knots_ppm.iter().all(|v| v.is_finite()) {
        return Err(NmrDspError::InvalidParameter {
            param: "knots_ppm",
            reason: "contains non-finite knot chemical shifts".to_owned(),
        });
    }
    if knots_ppm.len() < 2 {
        return Err(NmrDspError::InvalidParameter {
            param: "knots_ppm",
            reason: format!("at least 2 baseline knots are required (got {})", knots_ppm.len()),
        });
    }

    // Map each knot (clamped into `[ppm_min, ppm_max]`) to its nearest sample index on `ppm_axis`.
    let mut located: Vec<(f64, usize)> = Vec::with_capacity(knots_ppm.len());
    for &k_ppm in knots_ppm {
        let target = k_ppm.clamp(ppm_min, ppm_max);
        let mut best_idx = 0usize;
        let mut best_dist = (ppm_axis[0] - target).abs();
        for (i, &p) in ppm_axis.iter().enumerate().skip(1) {
            let d = (p - target).abs();
            if d < best_dist {
                best_dist = d;
                best_idx = i;
            }
        }
        located.push((ppm_axis[best_idx], best_idx));
    }

    // Sort ascending by chemical shift and deduplicate coinciding indices or near-identical ppm.
    located.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let ppm_eps = ((ppm_max - ppm_min) * 1e-12).max(1e-15);
    let mut knots: Vec<(f64, usize)> = Vec::with_capacity(located.len());
    for (x, idx) in located {
        if let Some(&(prev_x, prev_idx)) = knots.last()
            && (idx == prev_idx || (x - prev_x).abs() <= ppm_eps)
        {
            continue;
        }
        knots.push((x, idx));
    }

    let m = knots.len();
    if m < 2 {
        return Err(NmrDspError::InvalidParameter {
            param: "knots_ppm",
            reason: "at least 2 distinct in-range baseline knots are required".to_owned(),
        });
    }

    // Average each knot amplitude over a tiny symmetric local window so white noise is suppressed
    // without introducing linear slope bias or overlapping adjacent knot windows.
    let base_half_w = if n >= 8 { (n / 1024).clamp(1, 4) } else { 0 };
    let mut xs = Vec::with_capacity(m);
    let mut ys = Vec::with_capacity(m);
    for (k, &(x, idx)) in knots.iter().enumerate() {
        let mut r = base_half_w.min(idx).min(n - 1 - idx);
        if k > 0 {
            r = r.min(idx.abs_diff(knots[k - 1].1).saturating_sub(1) / 2);
        }
        if k + 1 < m {
            r = r.min(idx.abs_diff(knots[k + 1].1).saturating_sub(1) / 2);
        }
        let lo = idx - r;
        let hi = idx + r;
        let count = (hi - lo + 1) as f64;
        let avg: f64 = real[lo..=hi].iter().map(|&v| v / count).sum();
        if !avg.is_finite() {
            return Err(NmrDspError::Numerical {
                stage: "manual spline baseline",
                detail: "knot window intensity average overflowed f64".to_owned(),
            });
        }
        xs.push(x);
        ys.push(avg);
    }

    // Fritsch-Carlson / Fritsch-Butland monotone piecewise cubic Hermite slopes.
    let segs = m - 1;
    let mut hs = Vec::with_capacity(segs);
    let mut dels = Vec::with_capacity(segs);
    for k in 0..segs {
        let h = xs[k + 1] - xs[k];
        let del = (ys[k + 1] - ys[k]) / h;
        if !(h.is_finite() && h > 0.0 && del.is_finite()) {
            return Err(NmrDspError::Numerical {
                stage: "manual spline baseline",
                detail: "knot secant slope overflowed f64".to_owned(),
            });
        }
        hs.push(h);
        dels.push(del);
    }

    let mut ds = vec![0.0_f64; m];
    if m == 2 {
        ds[0] = dels[0];
        ds[1] = dels[0];
    } else {
        ds[0] = pchip_endpoint_slope(hs[0], hs[1], dels[0], dels[1]);
        ds[m - 1] = pchip_endpoint_slope(hs[segs - 1], hs[segs - 2], dels[segs - 1], dels[segs - 2]);
        for k in 1..(m - 1) {
            let d_prev = dels[k - 1];
            let d_next = dels[k];
            if d_prev == 0.0 || d_next == 0.0 || d_prev.signum() != d_next.signum() {
                ds[k] = 0.0;
            } else {
                let w1 = 2.0 * hs[k] + hs[k - 1];
                let w2 = hs[k] + 2.0 * hs[k - 1];
                ds[k] = (w1 + w2) / (w1 / d_prev + w2 / d_next);
            }
        }
        // Enforce the Fritsch-Carlson radius-3 monotonicity bound on every segment.
        for k in 0..segs {
            let del = dels[k];
            if del == 0.0 {
                ds[k] = 0.0;
                ds[k + 1] = 0.0;
            } else {
                let alpha = ds[k] / del;
                let beta = ds[k + 1] / del;
                let r = alpha.hypot(beta);
                if r > 3.0 {
                    let tau = 3.0 / r;
                    ds[k] = tau * alpha * del;
                    ds[k + 1] = tau * beta * del;
                }
            }
        }
    }
    if !ds.iter().all(|v| v.is_finite()) {
        return Err(NmrDspError::Numerical {
            stage: "manual spline baseline",
            detail: "spline derivative overflowed f64".to_owned(),
        });
    }

    // Evaluate and verify full baseline before mutating `real` so numerical errors never poison it.
    let mut baseline = Vec::with_capacity(n);
    for (&yi, &p) in real.iter().zip(ppm_axis) {
        let b = eval_pchip(&xs, &ys, &ds, p);
        if !(b.is_finite() && (yi - b).is_finite()) {
            return Err(NmrDspError::Numerical {
                stage: "manual spline baseline",
                detail: "spline evaluation overflowed f64".to_owned(),
            });
        }
        baseline.push(b);
    }
    for (yi, &b) in real.iter_mut().zip(&baseline) {
        *yi -= b;
    }
    Ok(baseline)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pentadiagonal_solver_matches_direct_matrix_product() {
        let n = 64usize;
        let lambda = 120.0;
        let y: Vec<f64> = (0..n).map(|i| (i as f64 * 0.17).sin() + 0.05 * i as f64).collect();
        let w: Vec<f64> = (0..n).map(|i| 0.2 + 0.8 * ((i % 5) as f64 / 4.0)).collect();
        let mut z = vec![0.0; n];
        let mut ws = PentadiagonalWorkspace::default();
        ws.solve_whittaker(&y, &w, lambda, &mut z);

        // Verify (W + lambda * D2^T D2) * z == W * y for every row!
        for i in 0..n {
            // Compute (D2^T D2 z)[i] = sum_{j: i in [j, j+2]} c_{i-j} * (z[j] - 2 z[j+1] + z[j+2])
            let mut p_z = 0.0;
            for j in 0..(n - 2) {
                let d2 = z[j] - 2.0 * z[j + 1] + z[j + 2];
                if i == j {
                    p_z += d2;
                } else if i == j + 1 {
                    p_z -= 2.0 * d2;
                } else if i == j + 2 {
                    p_z += d2;
                }
            }
            let lhs = w[i] * z[i] + lambda * p_z;
            let rhs = w[i] * y[i];
            assert!((lhs - rhs).abs() < 1e-11, "row {i}: lhs={lhs} rhs={rhs}");
        }
    }

    #[test]
    fn arpls_removes_broad_hump_preserving_sharp_peaks() {
        let n = 4096usize;
        let mut baseline_true = vec![0.0; n];
        let mut peaks_true = vec![0.0; n];
        for i in 0..n {
            let x = i as f64;
            baseline_true[i] = 5.0 * (-(x - 2000.0).powi(2) / (2.0 * 450.0_f64.powi(2))).exp()
                + 0.0005 * (x - 2000.0);
            for &(c, h, g) in &[(900.0, 20.0, 4.0), (1950.0, 18.0, 5.0), (3100.0, 25.0, 4.0)] {
                let d = (x - c) / g;
                peaks_true[i] += h / (1.0 + d * d);
            }
        }
        let mut y: Vec<f64> = baseline_true.iter().zip(&peaks_true).map(|(b, p)| b + p).collect();
        let res = subtract_baseline_in_place(&mut y, BaselineMethod::ArPls {
            lambda: Some(1.0e5),
            ratio: 1e-3,
            max_iter: 15,
        });
        assert!(res.iterations >= 2);
        // Check peak heights recovered within 3%
        for &(c, h) in &[(900usize, 20.0), (1950usize, 18.0), (3100usize, 25.0)] {
            assert!((y[c] - h).abs() / h < 0.03, "peak {c}: got {}, want {h}", y[c]);
        }
    }

    #[test]
    fn decimated_8k_arpls_256k_matches_full_grid_and_runs_under_50ms() {
        use std::time::Instant;

        let n = 262_144usize;
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut uniform = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut true_bl = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        for i in 0..n {
            let x = i as f64 / n as f64;
            let hump = 5.0 * (-((x - 0.45) / 0.16).powi(2)).exp() + 1.2 * (x - 0.5);
            let d1 = (x - 0.25) / 0.0002;
            let d2 = (x - 0.72) / 0.00025;
            let peaks = 40.0 / (1.0 + d1 * d1) + 30.0 / (1.0 + d2 * d2);
            let noise = 0.04 * ((0..4).map(|_| uniform()).sum::<f64>() - 2.0) * 1.732;
            true_bl.push(hump);
            y.push(hump + peaks + noise);
        }

        let method = BaselineMethod::default();
        let lam_full = auto_arpls_lambda(n);
        let masked = vec![false; n];

        let t_full = Instant::now();
        let (full_z, full_iters) = solve_arpls_core(&y, &masked, lam_full, 1e-3, 12);
        let full_ms = t_full.elapsed().as_secs_f64() * 1e3;

        let t_dec = Instant::now();
        let dec = estimate_baseline(&y, method);
        let dec_ms = t_dec.elapsed().as_secs_f64() * 1e3;

        assert_eq!(dec.baseline.len(), n);
        assert_eq!(dec.lambda, lam_full);
        assert!(dec.iterations >= 1);

        // Compare decimated baseline against full-grid baseline AND true hump (RMS error).
        let rms_vs_full = (dec
            .baseline
            .iter()
            .zip(&full_z)
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            / n as f64)
            .sqrt();
        let rms_vs_true = (dec
            .baseline
            .iter()
            .zip(&true_bl)
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            / n as f64)
            .sqrt();
        let speedup = full_ms / dec_ms.max(1e-6);
        eprintln!(
            "arPLS 256K: full={full_ms:.2} ms ({full_iters} iters), decimated_8k={dec_ms:.2} ms ({} iters), \
             speedup={speedup:.1}x, rms_vs_full={rms_vs_full:.4}, rms_vs_true={rms_vs_true:.4}",
            dec.iterations
        );

        assert!(rms_vs_full < 0.15, "256K decimated baseline drifted from full grid: rms={rms_vs_full}");
        assert!(rms_vs_true < 0.15, "256K decimated baseline drifted from true hump: rms={rms_vs_true}");
        // Release build easily finishes in ~2-5 ms; gate conservatively at < 50 ms even on loaded CI.
        #[cfg(not(debug_assertions))]
        assert!(dec_ms < 50.0, "256K decimated arPLS took {dec_ms:.2} ms (budget < 50 ms)");

        // Also verify exclusion mask on 256K decimated arPLS protects against deep negative trench.
        let mut y_water = y.clone();
        for v in &mut y_water[120_000..128_000] {
            *v -= 500.0;
        }
        let res_masked = estimate_baseline_with_mask(&y_water, method, &[(119_500, 128_500)]);
        assert!(
            (res_masked.baseline[124_000] - true_bl[124_000]).abs() < 0.5,
            "masked 256K water trench pulled decimated baseline: got {}, want {}",
            res_masked.baseline[124_000],
            true_bl[124_000]
        );
    }

    #[test]
    fn manual_spline_removes_smooth_baseline_preserving_lorentzian_peaks() {
        let n = 4096usize;
        // Standard descending NMR ppm axis: 12.0 ppm down to -1.0 ppm.
        let ppm_axis: Vec<f64> = (0..n)
            .map(|i| 12.0 - 13.0 * i as f64 / (n - 1) as f64)
            .collect();

        // Deterministic mild white noise to exercise local window averaging.
        let mut state = 0xD1B5_4A32_D192_ED03_u64;
        let mut uniform = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };

        let peaks_spec = [(7.26, 30.0, 0.015), (3.70, 25.0, 0.020), (1.25, 40.0, 0.015)];
        let mut true_baseline = Vec::with_capacity(n);
        let mut true_peaks = Vec::with_capacity(n);
        let mut real = Vec::with_capacity(n);
        for &ppm in &ppm_axis {
            let bl = 5.0 * (-((ppm - 5.5) / 2.6).powi(2)).exp()
                + 0.25 * (ppm - 5.0)
                - 0.025 * (ppm - 5.0).powi(2)
                + 1.5;
            let mut pk = 0.0;
            for &(center, height, gamma) in &peaks_spec {
                let d = (ppm - center) / gamma;
                pk += height / (1.0 + d * d);
            }
            let noise = 0.03 * ((0..4).map(|_| uniform()).sum::<f64>() - 2.0) * 1.732;
            true_baseline.push(bl);
            true_peaks.push(pk);
            real.push(bl + pk + noise);
        }

        // Deliberately unsorted knots with duplicates and two slightly out-of-range edges.
        let knots_unsorted = [
            9.5, -1.5, 5.5, 5.5, 2.3, 12.4, 8.3, 6.2, 4.5, 2.9, 0.4, 10.8, 1.9, 3.1,
        ];
        let mut real_sorted_check = real.clone();
        let baseline = baseline_spline_manual(&mut real, &ppm_axis, &knots_unsorted)
            .expect("manual spline baseline succeeds");
        assert_eq!(baseline.len(), n);
        assert!(baseline.iter().all(|v| v.is_finite()));

        // Verify RMS accuracy against the true smooth baseline across the entire spectrum.
        let rms_err = (baseline
            .iter()
            .zip(&true_baseline)
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            / n as f64)
            .sqrt();
        assert!(rms_err < 0.12, "manual spline RMS error too large: {rms_err:.4}");

        // Verify every synthetic Lorentzian peak height is preserved within 1.5%.
        for &(center, height, _) in &peaks_spec {
            let idx = (0..n)
                .min_by(|&a, &b| {
                    (ppm_axis[a] - center)
                        .abs()
                        .total_cmp(&(ppm_axis[b] - center).abs())
                })
                .unwrap();
            let rel_err = (real[idx] - height).abs() / height;
            assert!(
                rel_err < 0.015,
                "peak at {center} ppm distorted: got {}, want {height} (rel_err={rel_err:.4})",
                real[idx]
            );
        }

        // Verify sorted unique clamped knots produce the exact same baseline curve.
        let knots_clean = [
            -1.0, 0.4, 1.9, 2.3, 2.9, 3.1, 4.5, 5.5, 6.2, 8.3, 9.5, 10.8, 12.0,
        ];
        let baseline_clean = baseline_spline_manual(&mut real_sorted_check, &ppm_axis, &knots_clean)
            .expect("clean knots succeed");
        for (a, b) in baseline.iter().zip(&baseline_clean) {
            assert!((a - b).abs() < 1e-12);
        }
    }

    #[test]
    fn manual_spline_is_exact_on_linear_monotone_on_step_and_handles_edge_cases() {
        // 1. Exact linear baseline removal on both descending and ascending axes.
        let n = 256usize;
        let desc_ppm: Vec<f64> = (0..n).map(|i| 10.0 - 10.0 * i as f64 / (n - 1) as f64).collect();
        let mut y_desc: Vec<f64> = desc_ppm.iter().map(|&p| 1.5 + 0.75 * p).collect();
        let bl_desc = baseline_spline_manual(&mut y_desc, &desc_ppm, &[0.0, 4.0, 10.0])
            .expect("descending linear baseline");
        assert!(y_desc.iter().all(|&v| v.abs() < 1e-12));
        assert!(bl_desc.iter().zip(&desc_ppm).all(|(&b, &p)| (b - (1.5 + 0.75 * p)).abs() < 1e-12));

        let asc_ppm: Vec<f64> = (0..n).map(|i| 10.0 * i as f64 / (n - 1) as f64).collect();
        let mut y_asc: Vec<f64> = asc_ppm.iter().map(|&p| -2.0 + 0.5 * p).collect();
        baseline_spline_manual(&mut y_asc, &asc_ppm, &[10.0, 0.0]).expect("ascending 2-knot linear");
        assert!(y_asc.iter().all(|&v| v.abs() < 1e-12));

        // 2. Monotone PCHIP property: a flat-then-raised shelf must never overshoot [0.0, 10.0].
        let mut shelf: Vec<f64> = desc_ppm
            .iter()
            .map(|&p| if p < 5.0 { 0.0 } else { 10.0 })
            .collect();
        let bl_shelf = baseline_spline_manual(&mut shelf, &desc_ppm, &[0.0, 3.0, 4.5, 5.5, 7.0, 10.0])
            .expect("monotone shelf spline");
        assert!(
            bl_shelf.iter().all(|&v| (-1e-12..=10.0 + 1e-12).contains(&v)),
            "PCHIP must not overshoot a monotone shelf"
        );

        // 3. Edge-case errors leave `real` untouched.
        let mut empty: Vec<f64> = Vec::new();
        assert!(matches!(
            baseline_spline_manual(&mut empty, &[], &[0.0, 1.0]),
            Err(NmrDspError::EmptyInput { .. })
        ));

        let orig = vec![1.0, 2.0, 3.0, 4.0];
        let axis = vec![4.0, 3.0, 2.0, 1.0];

        // Length mismatch
        let mut buf = orig.clone();
        assert!(matches!(
            baseline_spline_manual(&mut buf, &axis[..3], &[1.0, 4.0]),
            Err(NmrDspError::InvalidParameter { param: "ppm_axis", .. })
        ));
        assert_eq!(buf, orig);

        // Fewer than 2 knots (0, 1, duplicate-only, and all-clamped-to-one-edge)
        for bad_knots in [&[][..], &[2.0][..], &[2.0, 2.0][..], &[10.0, 15.0][..], &[-5.0, 0.0][..]] {
            let mut buf = orig.clone();
            assert!(
                matches!(
                    baseline_spline_manual(&mut buf, &axis, bad_knots),
                    Err(NmrDspError::InvalidParameter { param: "knots_ppm", .. })
                ),
                "expected error for knots {bad_knots:?}"
            );
            assert_eq!(buf, orig);
        }

        // Non-finite inputs in real, ppm_axis, and knots_ppm
        let mut bad_real = vec![1.0, f64::NAN, 3.0, 4.0];
        assert!(matches!(
            baseline_spline_manual(&mut bad_real, &axis, &[1.0, 4.0]),
            Err(NmrDspError::InvalidParameter { param: "real", .. })
        ));
        let mut buf = orig.clone();
        assert!(matches!(
            baseline_spline_manual(&mut buf, &[4.0, f64::INFINITY, 2.0, 1.0], &[1.0, 4.0]),
            Err(NmrDspError::InvalidParameter { param: "ppm_axis", .. })
        ));
        assert_eq!(buf, orig);
        let mut buf = orig.clone();
        assert!(matches!(
            baseline_spline_manual(&mut buf, &axis, &[1.0, f64::NAN, 4.0]),
            Err(NmrDspError::InvalidParameter { param: "knots_ppm", .. })
        ));
        assert_eq!(buf, orig);
    }

    #[test]
    fn whittaker_n_equals_3_is_spd_and_matches_exact_normal_equations() {
        // RED-04 P1-2: For n == 3, D2 = [1, -2, 1] => (D2^T D2)_{1,1} = 4, NOT 2.
        let y = [0.0, 1.0, 0.0];
        let w = [1.0, 1.0, 1.0];
        let lam = auto_arpls_lambda(3);
        let mut z = [0.0; 3];
        let mut ws = PentadiagonalWorkspace::default();
        ws.solve_whittaker(&y, &w, lam, &mut z);

        assert!(z.iter().all(|v| v.is_finite() && v.abs() < 10.0), "n=3 exploded: {z:?}");
        let d2 = z[0] - 2.0 * z[1] + z[2];
        let lhs = [
            w[0] * z[0] + lam * d2,
            w[1] * z[1] - 2.0 * lam * d2,
            w[2] * z[2] + lam * d2,
        ];
        for i in 0..3 {
            assert!(
                (lhs[i] - w[i] * y[i]).abs() < 1e-10,
                "n=3 row {i}: lhs={} rhs={}",
                lhs[i],
                w[i] * y[i]
            );
        }

        let res = estimate_baseline(&y, BaselineMethod::default());
        assert!(res.baseline.iter().all(|v| v.is_finite() && v.abs() <= 1.0 + 1e-9));
    }

    #[test]
    fn decimate_median_u64_indexing_and_manual_spline_overflow_guard() {
        // RED-04 P1-3: Verify u64 index partitioning covers [0, n) monotonically at 512K length.
        let n = 524_288usize;
        let y = vec![1.0_f64; n];
        let masked = vec![false; n];
        let (yc, mc, centers) = decimate_median(&y, &masked, ARPLS_DECIMATE_GRID);
        assert_eq!(yc.len(), ARPLS_DECIMATE_GRID);
        assert!(mc.iter().all(|&b| !b));
        assert!(yc.iter().all(|&v| (v - 1.0).abs() < 1e-12));
        assert!(centers.windows(2).all(|w| w[0] < w[1]));

        // RED-04 P2-1: Extreme intensities overflowing secant slopes return Numerical without mutating `real`.
        let orig = vec![-1e308, 1e308, -1e308, 1e308];
        let axis = vec![1.0, 1.0 + 1e-12, 1.0 + 2e-12, 1.0 + 3e-12];
        let mut buf = orig.clone();
        let err = baseline_spline_manual(&mut buf, &axis, &[1.0, 1.0 + 1e-12, 1.0 + 3e-12]);
        assert!(matches!(err, Err(NmrDspError::Numerical { .. })), "expected Numerical, got {err:?}");
        assert_eq!(buf, orig, "real spectrum must not be mutated on overflow error");
    }

    #[test]
    fn arpls_default_resists_bowing_under_wide_aromatic_multiplet_cluster() {
        // Dense 7.28-7.42 ppm phenyl multiplet cluster on a 32K 1H spectrum (12 ppm SW, 500 MHz)
        // plus a broad 350 Hz baseline hump at 3.0 ppm.
        let n = 32_768usize;
        let sw_ppm = 12.0;
        let offset = 10.0;
        let ppm: Vec<f64> = (0..n).map(|i| offset - sw_ppm * i as f64 / n as f64).collect();

        let mut state = 0x517C_C1B7_2722_0A95_u64;
        let mut uniform = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };

        let mut hump = vec![0.0_f64; n];
        let mut y = vec![0.0_f64; n];
        for i in 0..n {
            let p = ppm[i];
            let h = 5.0 / (1.0 + ((p - 3.0) / 0.35).powi(2));
            hump[i] = h;
            let mut pk = 0.0;
            for k in 0..13 {
                let c = 7.30 + 0.010 * k as f64;
                let amp = 80.0 + 20.0 * (k as f64).sin();
                let d = (p - c) / 0.0015;
                pk += amp / (1.0 + d * d);
            }
            let noise = 0.02 * ((0..4).map(|_| uniform()).sum::<f64>() - 2.0) * 1.732;
            y[i] = h + pk + noise;
        }

        let res = estimate_baseline(&y, BaselineMethod::default());
        let max_ar_bow = (0..n)
            .filter(|&i| (7.26..=7.46).contains(&ppm[i]))
            .map(|i| (res.baseline[i] - hump[i]).abs())
            .fold(0.0_f64, f64::max);
        let hump_pts: Vec<f64> = (0..n)
            .filter(|&i| (2.0..=4.0).contains(&ppm[i]))
            .map(|i| (res.baseline[i] - hump[i]).powi(2))
            .collect();
        let hump_rms = (hump_pts.iter().sum::<f64>() / hump_pts.len() as f64).sqrt();

        assert!(
            max_ar_bow < 0.35,
            "default arPLS bowed too strongly under 7.3-7.4 ppm aromatic cluster: max_bow={max_ar_bow:.3}"
        );
        assert!(
            hump_rms < 0.05,
            "default arPLS failed to track 350 Hz broad hump: hump_rms={hump_rms:.4}"
        );
    }

    #[test]
    fn vfy02_p1_1_asls_256k_decimation_and_direct_whittaker_auto_lambda_well_conditioned() {
        // Regression for VFY-02 P1-1:
        // (1) auto_arpls_lambda stays uncapped at 32K (5e7) and 64K (8e8), and caps at 1e9 for 256K
        //     so direct un-decimated solve_whittaker never suffers IEEE-754 ULP weight obliteration.
        // (2) Decimated default coarse lambda computes 5e7 * (m/32768)^4 directly (1.953125e5 at 8K).
        // (3) AsLs on n = 262_144 linear ramp (p = 1e-4 & p = 0.001) AND direct
        //     ws.solve_whittaker(&y, &vec![1e-4; 262_144], auto_arpls_lambda(262_144), &mut out)
        //     produce finite, accurate baselines with zero pivot blow-up.
        assert!((auto_arpls_lambda(32_768) - 5.0e7).abs() < 1e-6);
        assert!((auto_arpls_lambda(65_536) - 8.0e8).abs() < 1e-3);
        assert!((auto_arpls_lambda(262_144) - 1.0e9).abs() < 1e-3);
        assert!(
            (decimated_lambda(None, 262_144, ARPLS_DECIMATE_GRID) - 195_312.5).abs() < 1e-6
        );

        let n = 262_144usize;
        let ramp: Vec<f64> = (0..n).map(|i| 1.5 + 10.0 * i as f64 / (n - 1) as f64).collect();

        // Direct un-decimated solve_whittaker with small uniform weight w = 1e-4 and auto_arpls_lambda(262_144).
        let w_small = vec![1.0e-4_f64; n];
        let mut out = vec![0.0_f64; n];
        let mut ws = PentadiagonalWorkspace::default();
        ws.solve_whittaker(&ramp, &w_small, auto_arpls_lambda(n), &mut out);
        let direct_max_err = out
            .iter()
            .zip(&ramp)
            .map(|(&got, &want)| {
                assert!(got.is_finite(), "direct solve_whittaker emitted non-finite {got}");
                (got - want).abs()
            })
            .fold(0.0_f64, f64::max);
        assert!(
            direct_max_err < 1.0e-2,
            "direct solve_whittaker at 256K with w=1e-4 blew up: max_err={direct_max_err:.3e}"
        );

        // Decimated AsLs on n = 262_144 linear ramp with p = 1e-4 and p = 0.001, across both
        // auto_arpls_lambda(262_144) and legacy huge explicit lambda = 2.5e11.
        for p in [1.0e-4_f64, 0.001_f64] {
            for lam in [auto_arpls_lambda(n), 2.5e11_f64] {
                let res = estimate_baseline(
                    &ramp,
                    BaselineMethod::AsLs { lambda: lam, p, max_iter: 10 },
                );
                assert_eq!(res.baseline.len(), n);
                let max_err = res
                    .baseline
                    .iter()
                    .zip(&ramp)
                    .map(|(&got, &want)| {
                        assert!(
                            got.is_finite(),
                            "AsLs(p={p}, lam={lam:.2e}) emitted non-finite {got}"
                        );
                        (got - want).abs()
                    })
                    .fold(0.0_f64, f64::max);
                assert!(
                    max_err < 1.0e-3,
                    "AsLs(p={p}, lam={lam:.2e}) on 256K linear ramp failed: max_err={max_err:.3e}"
                );
            }
        }

        // Also verify AsLs on 256K ramp + sharp peak recovers the linear baseline cleanly.
        let mut ramp_with_peak = ramp.clone();
        for (i, v) in ramp_with_peak.iter_mut().enumerate() {
            let d = (i as f64 - 130_000.0) / 40.0;
            *v += 50.0 / (1.0 + d * d);
        }
        let res_peak = estimate_baseline(
            &ramp_with_peak,
            BaselineMethod::AsLs { lambda: auto_arpls_lambda(n), p: 0.001, max_iter: 10 },
        );
        let peak_rms = (res_peak
            .baseline
            .iter()
            .zip(&ramp)
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            / n as f64)
            .sqrt();
        assert!(
            res_peak.baseline.iter().all(|v| v.is_finite()) && peak_rms < 0.15,
            "AsLs 256K ramp+peak baseline inaccurate: rms={peak_rms:.4}"
        );
    }
}

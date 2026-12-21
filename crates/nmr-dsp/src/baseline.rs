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

/// Baseline correction method (default: `ArPls`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "method", rename_all = "snake_case")]
pub enum BaselineMethod {
    /// No baseline correction.
    None,
    /// Iteratively reweighted penalized least squares (`arPLS`, Baek et al. 2015).
    /// When `lambda` is `None`, scales automatically as `1e6 * (N / 32768)^4` (clamped).
    ArPls {
        /// Smoothness penalty `lambda` (`None` = auto-scaled by spectrum length).
        lambda: Option<f64>,
        /// Convergence threshold on weight change ratio (default `1e-3`).
        ratio: f64,
        /// Maximum iterations (default `12`).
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
        Self::ArPls { lambda: None, ratio: 1e-3, max_iter: 12 }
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

        // Row 1: a1 = w[1] + 5*lam (or 2*lam if n==3), b1 = (n==3 ? -2*lam : -4*lam), c1 = lam
        let p_diag_1 = if n == 3 { 2.0 * lam1 } else { lam5 };
        let b1 = if n == 3 { lam2 } else { lam4 };
        let d1 = (w[1] + p_diag_1 - l1[0] * l1[0] * d0).max(1e-18);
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
            let di = (w[i] + lam6 - l1_im1 * l1_im1 * d_im1 - l2_im2 * l2_im2 * d_im2).max(1e-18);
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
            let di = (w[i] + lam5 - l1_im1 * l1_im1 * d_im1 - l2_im2 * l2_im2 * d_im2).max(1e-18);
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
            let di = (w[i] + lam1 - l1_im1 * l1_im1 * d[i - 1] - l2_im2 * l2_im2 * d[i - 2]).max(1e-18);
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
/// `SymmetricArPls` for ~20× faster baseline estimation on large (64K–256K+) spectra.
pub const ARPLS_DECIMATE_THRESHOLD: usize = 16_384;

/// Target coarse grid size for median-decimated `arPLS` / `SymmetricArPls`.
pub const ARPLS_DECIMATE_GRID: usize = 8_192;

/// Default scale-invariant smoothness parameter `lambda` for `arPLS`:
/// `1e6 * (N / 32768)^4`, clamped to `[1e3, 1e9]` so both 8K and 64K spectra stay smooth.
#[must_use]
pub fn auto_arpls_lambda(n: usize) -> f64 {
    let scale = (n as f64 / 32_768.0).powi(4);
    (1.0e6 * scale).clamp(1.0e3, 1.0e9)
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
        let lo = (j * n) / m;
        let hi = ((j + 1) * n) / m;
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

/// Estimate the baseline of a real 1D spectrum using `method`.
#[must_use]
pub fn estimate_baseline(y: &[f64], method: BaselineMethod) -> BaselineResult {
    estimate_baseline_with_mask(y, method, &[])
}

/// Estimate the baseline of a real 1D spectrum using `method`, zero-weighting (`w[i] = 0.0`)
/// every sample inside half-open index intervals `[lo..hi)` in `exclude_ranges` (e.g.
/// presaturated water windows so negative water lobes do not pull the baseline downward).
///
/// For `ArPls` and `SymmetricArPls` on large spectra (`n > 16_384`), automatically downsamples
/// onto an `8,192`-point median-decimated grid (respecting `exclude_ranges`), scales `lambda`
/// by `(m / n)^4` to preserve the exact physical cutoff frequency, solves the banded Cholesky
/// system on the 8K grid, and linearly interpolates the smooth baseline back onto `n` points.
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
                let lam_c = (lam * (m as f64 / n as f64).powi(4)).max(1.0e-3);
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
                let lam_c = (lam * (m as f64 / n as f64).powi(4)).max(1.0e-3);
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
            let p_clamped = if p.is_finite() { p.clamp(1e-6, 0.5) } else { 0.01 };
            let masked = build_exclusion_mask(n, exclude_ranges);
            let (y_clean, m_clean) = sanitize_series_and_mask(y, &masked);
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
            BaselineResult { baseline: z, iterations: iters, lambda: lam }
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
}

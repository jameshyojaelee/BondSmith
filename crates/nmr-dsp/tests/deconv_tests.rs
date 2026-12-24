//! Quantitative and adversarial tests for multi-peak Voigt / pseudo-Voigt line-shape
//! deconvolution and solvent/impurity component subtraction in `nmr_dsp::deconv`.

use std::f64::consts::{LN_2, PI};

use nmr_dsp::deconv::{
    DeconvConfig, DeconvPeak, DeconvResult, DeconvSubtractionResult, LineShapeModel,
    MAX_DECONV_PEAKS, deconvolve_region, evaluate_deconv_curve, subtract_components_in_windows,
    subtract_deconv_components,
};
use nmr_dsp::multiplet::solvent_exclusion_windows;

#[derive(Clone, Copy, Debug)]
struct SyntheticPeak {
    center_ppm: f64,
    amplitude: f64,
    fwhm_ppm: f64,
    eta: f64,
}

impl SyntheticPeak {
    fn gamma(self) -> f64 {
        0.5 * self.fwhm_ppm
    }

    fn value(self, x: f64) -> f64 {
        let u = (x - self.center_ppm) / self.gamma();
        let lorentz = 1.0 / (1.0 + u * u);
        let gauss = (-LN_2 * u * u).exp();
        self.amplitude * (self.eta * lorentz + (1.0 - self.eta) * gauss)
    }

    fn analytical_area(self) -> f64 {
        self.amplitude * self.gamma() * (self.eta * PI + (1.0 - self.eta) * (PI / LN_2).sqrt())
    }
}

/// Deterministic linear-congruential pseudo-random generator with Box-Muller Gaussian draws.
struct DeterministicRng {
    state: u64,
}

impl DeterministicRng {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u01(&mut self) -> f64 {
        self.state = self
            .state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let bits = (self.state >> 11) as f64;
        (bits + 0.5) / ((1u64 << 53) as f64)
    }

    fn next_gaussian(&mut self) -> f64 {
        let u1 = self.next_u01().max(1e-15);
        let u2 = self.next_u01();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

/// Build a descending NMR chemical-shift axis (high ppm to low ppm).
fn nmr_ppm_axis(start_ppm: f64, end_ppm: f64, n: usize) -> Vec<f64> {
    if n <= 1 {
        return vec![start_ppm; n];
    }
    let step = (end_ppm - start_ppm) / (n - 1) as f64;
    (0..n).map(|i| start_ppm + i as f64 * step).collect()
}

fn synth_spectrum(ppm_axis: &[f64], peaks: &[SyntheticPeak], noise_sigma: f64, seed: u64) -> Vec<f64> {
    let mut rng = DeterministicRng::new(seed);
    ppm_axis
        .iter()
        .map(|&x| {
            let signal: f64 = peaks.iter().map(|p| p.value(x)).sum();
            if noise_sigma > 0.0 {
                signal + noise_sigma * rng.next_gaussian()
            } else {
                signal
            }
        })
        .collect()
}

/// Numerically evaluate a true Voigt profile (exact convolution of normalized Lorentzian of
/// HWHM `gamma_l` and normalized Gaussian of HWHM `gamma_g`), scaled to peak amplitude `amp`.
fn true_voigt_curve(
    ppm_axis: &[f64],
    center_ppm: f64,
    amp: f64,
    gamma_l: f64,
    gamma_g: f64,
) -> (Vec<f64>, f64) {
    let sigma_g = gamma_g / (2.0 * LN_2).sqrt();
    let norm_l = 1.0 / (PI * gamma_l);
    let norm_g = 1.0 / (sigma_g * (2.0 * PI).sqrt());
    // Trapezoidal quadrature over [-8 * sigma_g, +8 * sigma_g] is accurate to < 1e-12.
    let n_quad = 200usize;
    let half_span = 8.0 * sigma_g;
    let dt = (2.0 * half_span) / n_quad as f64;
    let eval_unit_area = |dx: f64| -> f64 {
        let mut sum = 0.0;
        for k in 0..=n_quad {
            let t = -half_span + k as f64 * dt;
            let weight = if k == 0 || k == n_quad { 0.5 } else { 1.0 };
            let g = norm_g * (-0.5 * (t / sigma_g).powi(2)).exp();
            let l = norm_l / (1.0 + ((dx - t) / gamma_l).powi(2));
            sum += weight * g * l * dt;
        }
        sum
    };
    let peak_unit = eval_unit_area(0.0);
    let total_area = amp / peak_unit;
    let curve = ppm_axis.iter().map(|&x| total_area * eval_unit_area(x - center_ppm)).collect();
    (curve, total_area)
}

fn assert_all_finite_and_bounded(res: &DeconvResult) {
    assert!(res.residual_rms.is_finite() && res.residual_rms >= 0.0);
    assert!(res.r_squared.is_finite());
    assert_eq!(res.fitted_curve.len(), res.residual.len());
    assert!(res.fitted_curve.iter().all(|v| v.is_finite()));
    assert!(res.residual.iter().all(|v| v.is_finite()));
    for w in res.components.windows(2) {
        assert!(
            w[0].center_ppm >= w[1].center_ppm,
            "components must be ordered descending by center_ppm: {} < {}",
            w[0].center_ppm,
            w[1].center_ppm
        );
    }
    for c in &res.components {
        assert!(c.center_ppm.is_finite());
        assert!(c.amplitude.is_finite() && c.amplitude > 0.0);
        assert!(c.fwhm_ppm.is_finite() && c.fwhm_ppm > 0.0);
        assert!(c.fwhm_hz.is_finite() && c.fwhm_hz >= 0.0);
        assert!(c.eta.is_finite() && (0.0..=1.0).contains(&c.eta), "eta out of [0,1]: {}", c.eta);
        assert!(c.analytical_area.is_finite() && c.analytical_area > 0.0);
        assert!(c.relative_area_pct.is_finite() && c.relative_area_pct >= 0.0);
    }
    if !res.components.is_empty() {
        let pct_sum: f64 = res.components.iter().map(|c| c.relative_area_pct).sum();
        assert!((pct_sum - 100.0).abs() < 1e-9, "relative_area_pct sum = {pct_sum}");
    }
}

fn match_components<'a>(
    expected: &[SyntheticPeak],
    got: &'a [DeconvPeak],
) -> Vec<(SyntheticPeak, &'a DeconvPeak)> {
    assert_eq!(
        got.len(),
        expected.len(),
        "expected {} components, got {}: {got:#?}",
        expected.len(),
        got.len()
    );
    let mut exp_sorted = expected.to_vec();
    exp_sorted.sort_by(|a, b| b.center_ppm.total_cmp(&a.center_ppm));
    exp_sorted.into_iter().zip(got.iter()).collect()
}

#[test]
fn overlapping_doublet_and_singlet_tight_separation_recovery() {
    // 500 MHz 1H NMR spectrum: 10.0 -> 0.0 ppm, 16384 points (~0.00061 ppm/pt).
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let fwhm = 0.010; // 5.0 Hz at 500 MHz

    // Doublet centered at 3.514 ppm (J = 7.0 Hz -> lines at 3.521 & 3.507 ppm) plus an
    // overlapping singlet at 3.500 ppm separated by 0.007 ppm = 0.7x FWHM? Wait: let's test
    // 0.85x FWHM (0.0085 ppm) and 1.1x FWHM (0.011 ppm) cleanly inside the 0.8-1.2x FWHM band!
    let truth = [
        SyntheticPeak { center_ppm: 3.5220, amplitude: 1.00, fwhm_ppm: fwhm, eta: 0.85 },
        SyntheticPeak { center_ppm: 3.5110, amplitude: 1.00, fwhm_ppm: fwhm, eta: 0.85 }, // 1.10x FWHM from 3.5220
        SyntheticPeak { center_ppm: 3.5025, amplitude: 1.35, fwhm_ppm: fwhm, eta: 0.85 }, // 0.85x FWHM from 3.5110
    ];

    // Moderate realistic NMR noise (SNR ~ 250 on the doublet lines).
    let spec = synth_spectrum(&ppm, &truth, 0.004, 0xC05_0001);
    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    let res = deconvolve_region(&ppm, &spec, (3.42, 3.60), &cfg);

    assert_all_finite_and_bounded(&res);
    assert!(res.converged, "optimizer should converge; iterations={}", res.iterations);
    assert!(res.r_squared > 0.995, "R^2 = {} <= 0.995", res.r_squared);
    assert!(
        res.residual_rms < 0.01,
        "residual_rms = {}, r_squared = {}, iterations = {}, components = {:#?}",
        res.residual_rms,
        res.r_squared,
        res.iterations,
        res.components
    );

    let total_true_area: f64 = truth.iter().map(|p| p.analytical_area()).sum();
    for (exp, got) in match_components(&truth, &res.components) {
        let center_err = (got.center_ppm - exp.center_ppm).abs();
        assert!(
            center_err < 0.002,
            "center error {center_err:.6} ppm >= 0.002 ppm (expected {}, got {})",
            exp.center_ppm,
            got.center_ppm
        );
        let true_rel_pct = 100.0 * exp.analytical_area() / total_true_area;
        let rel_err_pct = ((got.relative_area_pct - true_rel_pct) / true_rel_pct).abs() * 100.0;
        assert!(
            rel_err_pct < 2.0,
            "relative integral error {rel_err_pct:.3}% >= 2% at {} ppm (expected {true_rel_pct:.3}%, got {:.3}%)",
            exp.center_ppm,
            got.relative_area_pct
        );
        let abs_area_err_pct =
            ((got.analytical_area - exp.analytical_area()) / exp.analytical_area()).abs() * 100.0;
        assert!(
            abs_area_err_pct < 2.5,
            "analytical area error {abs_area_err_pct:.3}% at {} ppm",
            exp.center_ppm
        );
        assert!(
            (got.fwhm_hz - got.fwhm_ppm * 500.0).abs() < 1e-10,
            "fwhm_hz mismatch: {} vs {}",
            got.fwhm_hz,
            got.fwhm_ppm * 500.0
        );
    }
}

#[test]
fn overlapping_two_peak_shoulder_at_0_85x_fwhm_unequal_heights() {
    // Classic overlapping shoulder: two peaks separated by 0.85x FWHM with 2:1 height ratio.
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let fwhm = 0.012;
    let truth = [
        SyntheticPeak { center_ppm: 4.2102, amplitude: 2.0, fwhm_ppm: fwhm, eta: 1.0 },
        SyntheticPeak { center_ppm: 4.2000, amplitude: 1.0, fwhm_ppm: fwhm, eta: 1.0 }, // sep = 0.0102 = 0.85x FWHM
    ];
    let spec = synth_spectrum(&ppm, &truth, 0.002, 0xC05_0002);
    let cfg = DeconvConfig::new(LineShapeModel::Lorentzian, 400.0);
    let res = deconvolve_region(&ppm, &spec, (4.10, 4.32), &cfg);

    assert_all_finite_and_bounded(&res);
    assert!(res.converged);
    assert!(res.r_squared > 0.999, "R^2 = {}", res.r_squared);

    let total_true_area: f64 = truth.iter().map(|p| p.analytical_area()).sum();
    for (exp, got) in match_components(&truth, &res.components) {
        let center_err = (got.center_ppm - exp.center_ppm).abs();
        assert!(center_err < 0.001, "center error {center_err:.6} ppm");
        let true_rel = 100.0 * exp.analytical_area() / total_true_area;
        let rel_err_pct = ((got.relative_area_pct - true_rel) / true_rel).abs() * 100.0;
        assert!(rel_err_pct < 2.0, "relative integral error {rel_err_pct:.3}%");
        assert_eq!(got.eta, 1.0);
    }
}

#[test]
fn pure_lorentzian_vs_pure_gaussian_vs_mixed_pseudo_voigt_recovery() {
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);

    // 1. Pure Lorentzian (eta = 1.0) fitted with Lorentzian and free PseudoVoigt.
    let lor_truth = [
        SyntheticPeak { center_ppm: 6.820, amplitude: 1.8, fwhm_ppm: 0.012, eta: 1.0 },
        SyntheticPeak { center_ppm: 6.805, amplitude: 0.9, fwhm_ppm: 0.010, eta: 1.0 },
    ];
    let lor_spec = synth_spectrum(&ppm, &lor_truth, 0.001, 0xC05_0010);

    let lor_fixed = deconvolve_region(
        &ppm,
        &lor_spec,
        (6.68, 6.94),
        &DeconvConfig::new(LineShapeModel::Lorentzian, 500.0),
    );
    assert_all_finite_and_bounded(&lor_fixed);
    assert!(lor_fixed.converged && lor_fixed.r_squared > 0.9995);
    for (exp, got) in match_components(&lor_truth, &lor_fixed.components) {
        assert_eq!(got.eta, 1.0);
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.0005);
        assert!(((got.analytical_area - exp.analytical_area()) / exp.analytical_area()).abs() < 0.01);
    }

    let lor_pv = deconvolve_region(
        &ppm,
        &lor_spec,
        (6.68, 6.94),
        &DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0),
    );
    assert_all_finite_and_bounded(&lor_pv);
    assert!(lor_pv.converged && lor_pv.r_squared > 0.9995);
    for (exp, got) in match_components(&lor_truth, &lor_pv.components) {
        assert!(got.eta > 0.95, "pure Lorentzian should recover eta near 1.0, got {}", got.eta);
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.0005);
    }

    // 2. Pure Gaussian (eta = 0.0) fitted with Gaussian and free PseudoVoigt.
    let gau_truth = [
        SyntheticPeak { center_ppm: 2.340, amplitude: 1.5, fwhm_ppm: 0.014, eta: 0.0 },
        SyntheticPeak { center_ppm: 2.323, amplitude: 1.2, fwhm_ppm: 0.014, eta: 0.0 },
    ];
    let gau_spec = synth_spectrum(&ppm, &gau_truth, 0.001, 0xC05_0011);

    let gau_fixed = deconvolve_region(
        &ppm,
        &gau_spec,
        (2.24, 2.42),
        &DeconvConfig::new(LineShapeModel::Gaussian, 500.0),
    );
    assert_all_finite_and_bounded(&gau_fixed);
    assert!(gau_fixed.converged && gau_fixed.r_squared > 0.9995);
    for (exp, got) in match_components(&gau_truth, &gau_fixed.components) {
        assert_eq!(got.eta, 0.0);
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.0005);
        assert!(((got.analytical_area - exp.analytical_area()) / exp.analytical_area()).abs() < 0.01);
    }

    let gau_pv = deconvolve_region(
        &ppm,
        &gau_spec,
        (2.24, 2.42),
        &DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0),
    );
    assert_all_finite_and_bounded(&gau_pv);
    assert!(gau_pv.converged && gau_pv.r_squared > 0.9995);
    for (exp, got) in match_components(&gau_truth, &gau_pv.components) {
        assert!(got.eta < 0.05, "pure Gaussian should recover eta near 0.0, got {}", got.eta);
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.0005);
    }

    // 3. Mixed line shapes in the SAME region: pure Lorentzian + mixed pseudo-Voigt + pure Gaussian.
    let mixed_truth = [
        SyntheticPeak { center_ppm: 5.200, amplitude: 1.6, fwhm_ppm: 0.012, eta: 1.0 },
        SyntheticPeak { center_ppm: 5.140, amplitude: 1.4, fwhm_ppm: 0.014, eta: 0.45 },
        SyntheticPeak { center_ppm: 5.080, amplitude: 1.2, fwhm_ppm: 0.016, eta: 0.0 },
    ];
    let mixed_spec = synth_spectrum(&ppm, &mixed_truth, 0.0005, 0xC05_0012);
    let mixed_res = deconvolve_region(
        &ppm,
        &mixed_spec,
        (4.95, 5.32),
        &DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0),
    );
    assert_all_finite_and_bounded(&mixed_res);
    assert!(mixed_res.converged && mixed_res.r_squared > 0.9998);
    for (exp, got) in match_components(&mixed_truth, &mixed_res.components) {
        assert!(
            (got.eta - exp.eta).abs() < 0.04,
            "eta mismatch at {}: expected {}, got {}",
            exp.center_ppm,
            exp.eta,
            got.eta
        );
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.0005);
        assert!(((got.analytical_area - exp.analytical_area()) / exp.analytical_area()).abs() < 0.015);
    }
}

#[test]
fn true_voigt_convolution_recovery_with_pseudo_voigt_model() {
    // True Voigt profile formed by exact numerical convolution of a Lorentzian and a Gaussian.
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let (v1, area1) = true_voigt_curve(&ppm, 5.515, 1.5, 0.004, 0.005);
    let (v2, area2) = true_voigt_curve(&ppm, 5.498, 1.0, 0.006, 0.003);
    let mut rng = DeterministicRng::new(0xC05_0020);
    let spec: Vec<f64> = v1
        .iter()
        .zip(&v2)
        .map(|(&a, &b)| a + b + 0.001 * rng.next_gaussian())
        .collect();

    let res = deconvolve_region(
        &ppm,
        &spec,
        (5.35, 5.65),
        &DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0),
    );
    assert_all_finite_and_bounded(&res);
    assert!(res.converged);
    assert!(res.r_squared > 0.999, "R^2 = {}", res.r_squared);
    assert_eq!(res.components.len(), 2);

    // Component 0 is downfield (5.515 ppm), component 1 is upfield (5.498 ppm).
    assert!((res.components[0].center_ppm - 5.515).abs() < 0.001);
    assert!((res.components[1].center_ppm - 5.498).abs() < 0.001);
    // Both true Voigt profiles must yield strictly interior eta values.
    assert!(res.components[0].eta > 0.15 && res.components[0].eta < 0.85, "eta0={}", res.components[0].eta);
    assert!(res.components[1].eta > 0.40 && res.components[1].eta < 0.95, "eta1={}", res.components[1].eta);
    // Relative integrals match exact convolved areas within 2%.
    let true_pct_0 = 100.0 * area1 / (area1 + area2);
    let true_pct_1 = 100.0 * area2 / (area1 + area2);
    assert!(((res.components[0].relative_area_pct - true_pct_0) / true_pct_0).abs() < 0.02);
    assert!(((res.components[1].relative_area_pct - true_pct_1) / true_pct_1).abs() < 0.02);
}

#[test]
fn overlapping_multiplet_and_solvent_peak_subtraction() {
    // Realistic 500 MHz 1H NMR aromatic region:
    // An analyte doublet (J = 9.0 Hz -> 7.269 & 7.251 ppm) overlaps with a strong residual
    // CHCl3 solvent singlet at 7.260 ppm (separation = 0.009 ppm = 1.125x analyte FWHM).
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let analyte_peaks = [
        SyntheticPeak { center_ppm: 7.2690, amplitude: 1.00, fwhm_ppm: 0.008, eta: 0.90 },
        SyntheticPeak { center_ppm: 7.2510, amplitude: 1.00, fwhm_ppm: 0.008, eta: 0.90 },
    ];
    let solvent_peak =
        SyntheticPeak { center_ppm: 7.2600, amplitude: 2.80, fwhm_ppm: 0.006, eta: 0.95 };

    let mut all_peaks = analyte_peaks.to_vec();
    all_peaks.push(solvent_peak);

    let pure_analyte = synth_spectrum(&ppm, &analyte_peaks, 0.0, 0);
    let observed = synth_spectrum(&ppm, &all_peaks, 0.003, 0xC05_0030);

    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    let res = deconvolve_region(&ppm, &observed, (7.15, 7.38), &cfg);
    assert_all_finite_and_bounded(&res);
    assert!(res.converged);
    assert!(res.r_squared > 0.998, "R^2 = {}", res.r_squared);
    assert_eq!(res.components.len(), 3, "should resolve doublet + overlapping CHCl3 singlet");

    // Subtract the CHCl3 component using a narrow targeted window around 7.260 ppm.
    let sub: DeconvSubtractionResult =
        subtract_components_in_windows(&ppm, &observed, &res.components, &[(7.256, 7.264)]);

    assert_eq!(sub.subtracted_components.len(), 1);
    assert_eq!(sub.retained_components.len(), 2);
    assert!((sub.subtracted_components[0].center_ppm - 7.2600).abs() < 0.001);
    assert!((sub.subtracted_components[0].relative_area_pct - 100.0).abs() < 1e-9);

    // Retained analyte doublet should match true centers (< 0.002 ppm) and ~50/50 relative areas (< 2%).
    for (exp, got) in match_components(&analyte_peaks, &sub.retained_components) {
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.002);
        assert!(
            (got.relative_area_pct - 50.0).abs() < 1.0,
            "doublet line should be ~50%, got {:.3}%",
            got.relative_area_pct
        );
        let area_err_pct =
            ((got.analytical_area - exp.analytical_area()) / exp.analytical_area()).abs() * 100.0;
        assert!(area_err_pct < 2.0, "analyte line area error {area_err_pct:.3}%");
    }

    // Verify cleaned_spectrum matches the ground-truth pure analyte spectrum across the region.
    let mut sum_sq_err = 0.0;
    let mut sum_sq_sig = 0.0;
    let mut count = 0usize;
    for ((&x, &cleaned), &truth_y) in
        ppm.iter().zip(&sub.cleaned_spectrum).zip(&pure_analyte)
    {
        if (7.18..=7.34).contains(&x) {
            sum_sq_err += (cleaned - truth_y).powi(2);
            sum_sq_sig += truth_y.powi(2);
            count += 1;
        }
    }
    let rms_err = (sum_sq_err / count as f64).sqrt();
    let cleaned_r2 = 1.0 - sum_sq_err / sum_sq_sig;
    assert!(
        cleaned_r2 > 0.995,
        "cleaned analyte spectrum R^2 = {cleaned_r2:.6} (rms_err = {rms_err:.6})"
    );

    // Direct `subtract_deconv_components` must agree bit-for-bit with `subtract_components_in_windows`.
    let direct = subtract_deconv_components(&ppm, &observed, &sub.subtracted_components);
    assert_eq!(direct, sub.cleaned_spectrum);

    // Also verify interoperability with `multiplet::solvent_exclusion_windows("CDCl3")` when
    // an analyte triplet sits near (but outside) the CDCl3 solvent window 7.21..=7.31 ppm.
    let nearby_analyte = [
        SyntheticPeak { center_ppm: 7.365, amplitude: 0.6, fwhm_ppm: 0.008, eta: 0.85 },
        SyntheticPeak { center_ppm: 7.350, amplitude: 1.2, fwhm_ppm: 0.008, eta: 0.85 },
        SyntheticPeak { center_ppm: 7.335, amplitude: 0.6, fwhm_ppm: 0.008, eta: 0.85 },
        SyntheticPeak { center_ppm: 7.260, amplitude: 3.0, fwhm_ppm: 0.006, eta: 0.95 }, // CHCl3
    ];
    let spec2 = synth_spectrum(&ppm, &nearby_analyte, 0.002, 0xC05_0031);
    let res2 = deconvolve_region(&ppm, &spec2, (7.18, 7.44), &cfg);
    assert_eq!(res2.components.len(), 4);
    let cdcl3_windows = solvent_exclusion_windows("CDCl3");
    let sub2 = subtract_components_in_windows(&ppm, &spec2, &res2.components, &cdcl3_windows);
    assert_eq!(sub2.subtracted_components.len(), 1);
    assert_eq!(sub2.retained_components.len(), 3);
    assert!((sub2.subtracted_components[0].center_ppm - 7.260).abs() < 0.001);
    // Remaining 1:2:1 triplet relative areas should be ~25% : 50% : 25%.
    assert!((sub2.retained_components[0].relative_area_pct - 25.0).abs() < 1.5);
    assert!((sub2.retained_components[1].relative_area_pct - 50.0).abs() < 1.5);
    assert!((sub2.retained_components[2].relative_area_pct - 25.0).abs() < 1.5);
}

#[test]
fn axis_direction_and_region_order_invariance() {
    let ppm_desc = nmr_ppm_axis(10.0, 0.0, 8192);
    let truth = [
        SyntheticPeak { center_ppm: 4.520, amplitude: 1.5, fwhm_ppm: 0.012, eta: 0.7 },
        SyntheticPeak { center_ppm: 4.506, amplitude: 1.1, fwhm_ppm: 0.010, eta: 0.3 },
    ];
    let spec_desc = synth_spectrum(&ppm_desc, &truth, 0.0, 0);

    let mut ppm_asc = ppm_desc.clone();
    let mut spec_asc = spec_desc.clone();
    ppm_asc.reverse();
    spec_asc.reverse();

    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    let r_desc = deconvolve_region(&ppm_desc, &spec_desc, (4.40, 4.65), &cfg);
    let r_desc_rev = deconvolve_region(&ppm_desc, &spec_desc, (4.65, 4.40), &cfg);
    let r_asc = deconvolve_region(&ppm_asc, &spec_asc, (4.40, 4.65), &cfg);

    assert_eq!(r_desc, r_desc_rev, "region endpoint order must be completely invariant");
    assert_eq!(r_desc.components.len(), 2);
    assert_eq!(r_asc.components.len(), 2);
    for (a, b) in r_desc.components.iter().zip(&r_asc.components) {
        assert!((a.center_ppm - b.center_ppm).abs() < 1e-6);
        assert!((a.amplitude - b.amplitude).abs() < 1e-6);
        assert!((a.fwhm_ppm - b.fwhm_ppm).abs() < 1e-6);
        assert!((a.eta - b.eta).abs() < 1e-6);
    }
    // Check determinism across repeated calls.
    let r_repeat = deconvolve_region(&ppm_desc, &spec_desc, (4.40, 4.65), &cfg);
    assert_eq!(r_desc, r_repeat);
}

#[test]
fn adversarial_empty_flat_negative_and_tiny_windows() {
    let cfg = DeconvConfig::default();

    // Empty input.
    let empty = deconvolve_region(&[], &[], (0.0, 10.0), &cfg);
    assert!(empty.components.is_empty());
    assert!(empty.fitted_curve.is_empty());
    assert!(empty.residual.is_empty());
    assert!(!empty.converged);
    assert_all_finite_and_bounded(&empty);

    // Mismatched lengths (spectrum shorter than ppm_axis and vice versa).
    let short_res = deconvolve_region(&[1.0, 2.0, 3.0, 4.0, 5.0], &[1.0, 2.0], (0.0, 10.0), &cfg);
    assert!(short_res.components.is_empty());
    assert_all_finite_and_bounded(&short_res);

    // Constant flat arrays: zeros, positive constant, negative constant.
    let ppm = nmr_ppm_axis(10.0, 0.0, 512);
    for constant in [0.0, 42.0, -7.5, 1e-12, 1e12] {
        let flat = vec![constant; ppm.len()];
        let res = deconvolve_region(&ppm, &flat, (2.0, 8.0), &cfg);
        assert!(res.components.is_empty(), "constant {constant} must yield 0 components");
        assert!(!res.converged);
        assert_eq!(res.r_squared, 0.0);
        assert_all_finite_and_bounded(&res);
    }

    // Purely inverted (negative) peak: must return 0 components and never panic.
    let inverted: Vec<f64> = ppm
        .iter()
        .map(|&x| -10.0 / (1.0 + ((x - 5.0) / 0.02).powi(2)))
        .collect();
    let inv_res = deconvolve_region(&ppm, &inverted, (4.0, 6.0), &cfg);
    assert!(inv_res.components.is_empty());
    assert!(!inv_res.converged);
    assert_all_finite_and_bounded(&inv_res);

    // Tiny windows: disjoint (0 pts), 1 pt, 2 pts, 3 pts, 4 pts, and duplicate x values.
    let full_ppm = nmr_ppm_axis(10.0, 0.0, 4096);
    let one_peak = [SyntheticPeak { center_ppm: 5.0, amplitude: 10.0, fwhm_ppm: 0.02, eta: 0.5 }];
    let full_spec = synth_spectrum(&full_ppm, &one_peak, 0.0, 0);
    let step = 10.0 / 4095.0;

    for (label, region) in [
        ("disjoint", (12.0, 13.0)),
        ("single_point", (5.0, 5.0)),
        ("two_points", (5.0 - 0.5 * step, 5.0 + 1.5 * step)),
        ("three_points", (5.0 - step, 5.0 + 1.5 * step)),
        ("four_points", (5.0 - 1.5 * step, 5.0 + 2.0 * step)),
    ] {
        let res = deconvolve_region(&full_ppm, &full_spec, region, &cfg);
        assert!(
            res.components.is_empty(),
            "tiny window '{label}' has too few points for 4-param PseudoVoigt"
        );
        assert_all_finite_and_bounded(&res);
    }

    let dup_x = vec![5.0; 64];
    let dup_y: Vec<f64> = (0..64).map(|i| (i as f64).sin().abs()).collect();
    let dup_res = deconvolve_region(&dup_x, &dup_y, (4.0, 6.0), &cfg);
    assert!(dup_res.components.is_empty());
    assert_all_finite_and_bounded(&dup_res);
}

#[test]
fn adversarial_nan_and_inf_inputs_never_panic_or_poison() {
    let ppm = nmr_ppm_axis(10.0, 0.0, 4096);
    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);

    // All NaN, all +Inf, all -Inf spectra.
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let spec = vec![bad; ppm.len()];
        let res = deconvolve_region(&ppm, &spec, (2.0, 8.0), &cfg);
        assert!(res.components.is_empty());
        assert!(!res.converged);
        assert_all_finite_and_bounded(&res);
    }

    // Valid peak corrupted with scattered NaN, +Inf, and -Inf spikes inside the region.
    let truth = [SyntheticPeak { center_ppm: 5.000, amplitude: 10.0, fwhm_ppm: 0.030, eta: 0.6 }];
    let mut corrupted = synth_spectrum(&ppm, &truth, 0.0, 0);
    let mid = ppm.len() / 2;
    corrupted[mid - 30] = f64::NAN;
    corrupted[mid - 15] = f64::INFINITY;
    corrupted[mid + 20] = f64::NEG_INFINITY;
    corrupted[mid + 40] = f64::NAN;

    let res = deconvolve_region(&ppm, &corrupted, (4.5, 5.5), &cfg);
    assert_all_finite_and_bounded(&res);
    assert!(res.converged);
    assert_eq!(res.components.len(), 1);
    assert!((res.components[0].center_ppm - 5.000).abs() < 0.001);
    assert!(res.r_squared > 0.999);

    // Non-finite region bounds.
    let clean = synth_spectrum(&ppm, &truth, 0.0, 0);
    for bad_region in [(f64::NAN, 6.0), (4.0, f64::NAN), (f64::NAN, f64::NAN)] {
        let r = deconvolve_region(&ppm, &clean, bad_region, &cfg);
        assert!(r.components.is_empty());
        assert!(r.fitted_curve.is_empty());
        assert_all_finite_and_bounded(&r);
    }

    // Infinite region bounds with non-finite entries in ppm_axis.
    let mut bad_ppm = ppm.clone();
    bad_ppm[0] = f64::INFINITY;
    bad_ppm[1] = f64::NEG_INFINITY;
    bad_ppm[2] = f64::NAN;
    let inf_region_res =
        deconvolve_region(&bad_ppm, &clean, (f64::NEG_INFINITY, f64::INFINITY), &cfg);
    assert_all_finite_and_bounded(&inf_region_res);
    assert_eq!(inf_region_res.components.len(), 1);
    assert!((inf_region_res.components[0].center_ppm - 5.000).abs() < 0.001);

    // Non-finite config fields.
    let mut nan_cfg = cfg.clone();
    nan_cfg.min_snr = f64::NAN;
    nan_cfg.sfo1_mhz = f64::NAN;
    let nan_cfg_res = deconvolve_region(&ppm, &clean, (4.5, 5.5), &nan_cfg);
    assert_all_finite_and_bounded(&nan_cfg_res);
    assert_eq!(nan_cfg_res.components.len(), 1);
    assert_eq!(nan_cfg_res.components[0].fwhm_hz, 0.0);

    let mut inf_snr_cfg = cfg.clone();
    inf_snr_cfg.min_snr = f64::INFINITY;
    let inf_snr_res = deconvolve_region(&ppm, &clean, (4.5, 5.5), &inf_snr_cfg);
    assert!(inf_snr_res.components.is_empty());
    assert_all_finite_and_bounded(&inf_snr_res);

    // `evaluate_deconv_curve` and subtraction helpers with non-finite inputs.
    let bad_peak = DeconvPeak {
        center_ppm: f64::NAN,
        amplitude: 1.0,
        fwhm_ppm: 0.01,
        fwhm_hz: 5.0,
        eta: 0.5,
        analytical_area: 1.0,
        relative_area_pct: 100.0,
    };
    let eval = evaluate_deconv_curve(&[1.0, f64::NAN, f64::INFINITY], &[bad_peak]);
    assert_eq!(eval, vec![0.0, 0.0, 0.0]);

    let sub_nan = subtract_components_in_windows(
        &[1.0, f64::NAN, 2.0],
        &[5.0, f64::NAN, f64::INFINITY],
        &res.components,
        &[(f64::NAN, 6.0), (4.0, 6.0)],
    );
    assert_eq!(sub_nan.cleaned_spectrum.len(), 3);
    assert!(sub_nan.cleaned_spectrum[0].is_finite());
    assert!(sub_nan.cleaned_spectrum[1].is_nan());
    assert!(sub_nan.cleaned_spectrum[2].is_infinite());
    assert_eq!(sub_nan.subtracted_components.len(), 1);
    assert!(sub_nan.retained_components.is_empty());
}

#[test]
fn max_peak_cap_and_iteration_budget_enforcement() {
    // 40 well-separated peaks across 1.0..=9.0 ppm with strictly increasing amplitudes.
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let peaks40: Vec<SyntheticPeak> = (0..40)
        .map(|i| SyntheticPeak {
            center_ppm: 1.1 + i as f64 * 0.20,
            amplitude: 1.0 + i as f64 * 0.25,
            fwhm_ppm: 0.015,
            eta: 0.7,
        })
        .collect();
    let spec = synth_spectrum(&ppm, &peaks40, 0.0, 0);

    // Requesting 100 peaks must still respect the hard `MAX_DECONV_PEAKS` (32) cap.
    let mut cfg = DeconvConfig::new(LineShapeModel::Lorentzian, 500.0);
    cfg.max_peaks = 100;
    let res_hard = deconvolve_region(&ppm, &spec, (0.5, 9.5), &cfg);
    assert_all_finite_and_bounded(&res_hard);
    assert_eq!(res_hard.components.len(), MAX_DECONV_PEAKS);
    // The 32 strongest peaks (centers 1.1 + 8*0.2 = 2.7 ppm up to 8.9 ppm) should win.
    let min_center = res_hard
        .components
        .iter()
        .map(|c| c.center_ppm)
        .fold(f64::INFINITY, f64::min);
    assert!(
        min_center > 2.5,
        "expected tallest 32 peaks (>= 2.7 ppm) to win, got min center {min_center}"
    );

    // Custom `max_peaks = 5` caps at 5.
    cfg.max_peaks = 5;
    let res5 = deconvolve_region(&ppm, &spec, (0.5, 9.5), &cfg);
    assert_all_finite_and_bounded(&res5);
    assert_eq!(res5.components.len(), 5);

    // `max_peaks = 0` yields empty result.
    cfg.max_peaks = 0;
    let res0 = deconvolve_region(&ppm, &spec, (0.5, 9.5), &cfg);
    assert!(res0.components.is_empty());
    assert!(!res0.converged);

    // Strict iteration budget caps: `max_iterations = 0` and `max_iterations = 1`.
    let mut budget_cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    budget_cfg.max_peaks = 3;
    budget_cfg.max_iterations = 0;
    let res_iter0 = deconvolve_region(&ppm, &spec, (8.0, 9.2), &budget_cfg);
    assert_all_finite_and_bounded(&res_iter0);
    assert_eq!(res_iter0.iterations, 0);
    assert!(!res_iter0.converged);

    budget_cfg.max_iterations = 1;
    let res_iter1 = deconvolve_region(&ppm, &spec, (8.0, 9.2), &budget_cfg);
    assert_all_finite_and_bounded(&res_iter1);
    assert!(res_iter1.iterations <= 1);
}

#[test]
fn extreme_amplitude_scaling_and_serde_roundtrip() {
    let ppm = nmr_ppm_axis(10.0, 0.0, 4096);
    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 600.0);

    for scale in [1e-12, 1e12] {
        let truth = [SyntheticPeak {
            center_ppm: 3.750,
            amplitude: 2.5 * scale,
            fwhm_ppm: 0.020,
            eta: 0.65,
        }];
        let spec = synth_spectrum(&ppm, &truth, 0.0, 0);
        let res = deconvolve_region(&ppm, &spec, (3.4, 4.1), &cfg);
        assert_all_finite_and_bounded(&res);
        assert!(res.converged);
        assert_eq!(res.components.len(), 1);
        assert!((res.components[0].center_ppm - 3.750).abs() < 1e-4);
        assert!(((res.components[0].amplitude - 2.5 * scale) / (2.5 * scale)).abs() < 1e-3);
        assert!(res.r_squared > 0.9999);
    }

    // Serde JSON round-trip of public types.
    let cfg_json = serde_json::to_string(&cfg).expect("serialize DeconvConfig");
    let cfg_back: DeconvConfig = serde_json::from_str(&cfg_json).expect("deserialize DeconvConfig");
    assert_eq!(cfg, cfg_back);

    let truth = [SyntheticPeak { center_ppm: 3.750, amplitude: 2.5, fwhm_ppm: 0.020, eta: 0.65 }];
    let spec = synth_spectrum(&ppm, &truth, 0.0, 0);
    let res = deconvolve_region(&ppm, &spec, (3.4, 4.1), &cfg);
    let res_json = serde_json::to_string(&res).expect("serialize DeconvResult");
    let res_back: DeconvResult = serde_json::from_str(&res_json).expect("deserialize DeconvResult");
    assert_eq!(res, res_back);

    let sub = subtract_components_in_windows(&ppm, &spec, &res.components, &[(3.7, 3.8)]);
    let sub_json = serde_json::to_string(&sub).expect("serialize DeconvSubtractionResult");
    let sub_back: DeconvSubtractionResult =
        serde_json::from_str(&sub_json).expect("deserialize DeconvSubtractionResult");
    assert_eq!(sub, sub_back);
}

#[test]
fn overlapping_quartet_and_singlet_five_peak_recovery() {
    // 1:3:3:1 ethyl CH2 quartet (J = 7.0 Hz = 0.014 ppm at 500 MHz) overlapped by a singlet
    // placed 0.95x FWHM away from an inner quartet line.
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let fwhm = 0.008;
    let truth = [
        SyntheticPeak { center_ppm: 4.1410, amplitude: 0.40, fwhm_ppm: fwhm, eta: 0.80 },
        SyntheticPeak { center_ppm: 4.1270, amplitude: 1.20, fwhm_ppm: fwhm, eta: 0.80 },
        SyntheticPeak { center_ppm: 4.1130, amplitude: 1.20, fwhm_ppm: fwhm, eta: 0.80 },
        SyntheticPeak { center_ppm: 4.1054, amplitude: 0.90, fwhm_ppm: fwhm, eta: 0.60 }, // 0.95x FWHM from 4.1130
        SyntheticPeak { center_ppm: 4.0990, amplitude: 0.40, fwhm_ppm: fwhm, eta: 0.80 }, // 0.80x FWHM from 4.1054
    ];
    let spec = synth_spectrum(&ppm, &truth, 0.001, 0xC05_0040);
    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    let res = deconvolve_region(&ppm, &spec, (4.00, 4.24), &cfg);

    assert_all_finite_and_bounded(&res);
    assert!(res.converged);
    assert!(res.r_squared > 0.999, "R^2 = {}", res.r_squared);

    let total_area: f64 = truth.iter().map(|p| p.analytical_area()).sum();
    for (exp, got) in match_components(&truth, &res.components) {
        let center_err = (got.center_ppm - exp.center_ppm).abs();
        assert!(
            center_err < 0.002,
            "5-peak center error {center_err:.6} ppm at {}",
            exp.center_ppm
        );
        let true_rel = 100.0 * exp.analytical_area() / total_area;
        let rel_err_pct = ((got.relative_area_pct - true_rel) / true_rel).abs() * 100.0;
        assert!(
            rel_err_pct < 2.0,
            "5-peak relative area error {rel_err_pct:.3}% at {}",
            exp.center_ppm
        );
    }
    // Check total quartet-to-singlet integral ratio (components 0,1,2,4 vs component 3).
    let fitted_quartet = res.components[0].analytical_area
        + res.components[1].analytical_area
        + res.components[2].analytical_area
        + res.components[4].analytical_area;
    let fitted_singlet = res.components[3].analytical_area;
    let true_quartet = truth[0].analytical_area()
        + truth[1].analytical_area()
        + truth[2].analytical_area()
        + truth[4].analytical_area();
    let true_singlet = truth[3].analytical_area();
    let ratio_err_pct =
        ((fitted_quartet / fitted_singlet) / (true_quartet / true_singlet) - 1.0).abs() * 100.0;
    assert!(ratio_err_pct < 1.0, "quartet/singlet integral ratio error {ratio_err_pct:.3}%");
}

#[test]
fn broad_water_impurity_subtraction_over_aliphatic_doublet() {
    // Broad residual H2O impurity singlet at 1.560 ppm (FWHM 0.024 ppm) overlapping an
    // aliphatic doublet at 1.578 & 1.542 ppm (FWHM 0.008 ppm).
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let analyte = [
        SyntheticPeak { center_ppm: 1.578, amplitude: 1.0, fwhm_ppm: 0.008, eta: 0.85 },
        SyntheticPeak { center_ppm: 1.542, amplitude: 1.0, fwhm_ppm: 0.008, eta: 0.85 },
    ];
    let water = SyntheticPeak { center_ppm: 1.560, amplitude: 1.6, fwhm_ppm: 0.024, eta: 0.90 };
    let mut all = analyte.to_vec();
    all.push(water);

    let pure_analyte = synth_spectrum(&ppm, &analyte, 0.0, 0);
    let observed = synth_spectrum(&ppm, &all, 0.002, 0xC05_0050);

    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    let res = deconvolve_region(&ppm, &observed, (1.42, 1.70), &cfg);
    assert_all_finite_and_bounded(&res);
    assert!(res.converged);
    assert!(res.r_squared > 0.998);
    assert_eq!(res.components.len(), 3);

    let sub = subtract_components_in_windows(&ppm, &observed, &res.components, &[(1.552, 1.568)]);
    assert_eq!(sub.subtracted_components.len(), 1);
    assert_eq!(sub.retained_components.len(), 2);
    assert!((sub.subtracted_components[0].center_ppm - 1.560).abs() < 0.002);
    assert!((sub.subtracted_components[0].fwhm_ppm - 0.024).abs() < 0.003);

    for (exp, got) in match_components(&analyte, &sub.retained_components) {
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.002);
        assert!((got.relative_area_pct - 50.0).abs() < 1.5);
    }

    let mut sse = 0.0;
    let mut sst = 0.0;
    for ((&x, &clean_y), &true_y) in ppm.iter().zip(&sub.cleaned_spectrum).zip(&pure_analyte) {
        if (1.46..=1.66).contains(&x) {
            sse += (clean_y - true_y).powi(2);
            sst += true_y.powi(2);
        }
    }
    let cleaned_r2 = 1.0 - sse / sst;
    assert!(cleaned_r2 > 0.995, "cleaned spectrum R^2 = {cleaned_r2}");
}

#[test]
fn correlated_zero_filled_noise_deconvolution() {
    // Simulate 4x zero-filled NMR noise by box-smoothing white Gaussian noise over 4 samples.
    let ppm = nmr_ppm_axis(10.0, 0.0, 16_384);
    let fwhm = 0.010;
    let truth = [
        SyntheticPeak { center_ppm: 2.815, amplitude: 1.0, fwhm_ppm: fwhm, eta: 0.75 },
        SyntheticPeak { center_ppm: 2.804, amplitude: 1.2, fwhm_ppm: fwhm, eta: 0.75 }, // 1.1x FWHM
    ];
    let mut rng = DeterministicRng::new(0xC05_0060);
    let white: Vec<f64> = (0..ppm.len() + 3).map(|_| rng.next_gaussian()).collect();
    let spec: Vec<f64> = ppm
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            let signal: f64 = truth.iter().map(|p| p.value(x)).sum();
            let corr_noise = 0.006 * 0.5 * (white[i] + white[i + 1] + white[i + 2] + white[i + 3]) * 0.5;
            signal + corr_noise
        })
        .collect();

    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    let res = deconvolve_region(&ppm, &spec, (2.70, 2.92), &cfg);
    assert_all_finite_and_bounded(&res);
    assert!(res.converged);
    assert!(res.r_squared > 0.995, "R^2 = {}", res.r_squared);

    let total_area: f64 = truth.iter().map(|p| p.analytical_area()).sum();
    for (exp, got) in match_components(&truth, &res.components) {
        assert!((got.center_ppm - exp.center_ppm).abs() < 0.002);
        let true_rel = 100.0 * exp.analytical_area() / total_area;
        let rel_err_pct = ((got.relative_area_pct - true_rel) / true_rel).abs() * 100.0;
        assert!(rel_err_pct < 2.0, "correlated noise rel area error {rel_err_pct:.3}%");
    }
}

#[test]
fn red06_deconv_extreme_scale_nan_gap_noise_mismatch_and_boundary_convergence() {
    // RED-06 P0-3: Extreme y_scale near 1e307/1e308 must never emit Inf/NaN fields or break
    // relative_area_pct normalization (including in subtract_components_in_windows).
    let ppm = nmr_ppm_axis(10.0, 0.0, 4_096);
    for scale in [1e307_f64, 5e307_f64] {
        let truth = [
            SyntheticPeak { center_ppm: 5.10, amplitude: scale, fwhm_ppm: 0.04, eta: 0.5 },
            SyntheticPeak { center_ppm: 4.90, amplitude: 0.5 * scale, fwhm_ppm: 0.04, eta: 0.5 },
        ];
        let spec = synth_spectrum(&ppm, &truth, 0.0, 0);
        let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
        let res = deconvolve_region(&ppm, &spec, (4.5, 5.5), &cfg);
        assert_all_finite_and_bounded(&res);
        let sub = subtract_components_in_windows(&ppm, &spec, &res.components, &[(4.8, 5.0)]);
        assert!(sub.cleaned_spectrum.iter().all(|v| v.is_finite()));
        for c in sub.retained_components.iter().chain(&sub.subtracted_components) {
            assert!(c.relative_area_pct.is_finite() && c.relative_area_pct >= 0.0);
        }
    }

    // RED-06 P0-3: Multi-sample NaN gap over a peak top must stay bounded (<= 32x local scale).
    let gap_truth = [SyntheticPeak { center_ppm: 5.0, amplitude: 10.0, fwhm_ppm: 0.03, eta: 0.8 }];
    let mut gap_spec = synth_spectrum(&ppm, &gap_truth, 0.0, 0);
    for (i, &x) in ppm.iter().enumerate() {
        if (x - 5.0).abs() < 0.012 {
            gap_spec[i] = f64::NAN;
        }
    }
    let gap_res = deconvolve_region(
        &ppm,
        &gap_spec,
        (4.7, 5.3),
        &DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0),
    );
    assert_all_finite_and_bounded(&gap_res);
    let local_max = ppm
        .iter()
        .zip(&gap_spec)
        .filter(|&(&x, &y)| (4.7..=5.3).contains(&x) && y.is_finite())
        .map(|(_, &y)| y.abs())
        .fold(0.0_f64, f64::max);
    for c in &gap_res.components {
        assert!(c.amplitude <= 32.001 * local_max, "runaway amplitude {} vs local_max {}", c.amplitude, local_max);
    }

    // RED-06 P1-1: Scale mismatch where out-of-region spectrum values vastly exceed in-region
    // y_scale must NOT silently turn NaN noise into REL_NOISE_FLOOR and seed bogus components.
    let mut mismatch_spec = vec![0.0_f64; ppm.len()];
    let mut rng = DeterministicRng::new(0xBEEF_0001);
    for (i, &x) in ppm.iter().enumerate() {
        if (4.7..=5.3).contains(&x) {
            mismatch_spec[i] = 1e-10 * (1.0 / (1.0 + ((x - 5.0) / 0.02).powi(2)));
        } else {
            mismatch_spec[i] = 1e307 * rng.next_gaussian().clamp(-1.0, 1.0);
        }
    }
    let mismatch_res = deconvolve_region(
        &ppm,
        &mismatch_spec,
        (4.7, 5.3),
        &DeconvConfig::new(LineShapeModel::Lorentzian, 500.0),
    );
    assert_all_finite_and_bounded(&mismatch_res);
    assert!(
        mismatch_res.components.is_empty(),
        "scale-mismatched huge noise must not seed false components: {:?}",
        mismatch_res.components
    );

    // RED-06 P1-2: Box-boundary pure Gaussian (eta = 0.0) fitted with free PseudoVoigt reaches
    // the true boundary cleanly without premature over-damped stopping.
    let bound_truth = [
        SyntheticPeak { center_ppm: 3.120, amplitude: 2.0, fwhm_ppm: 0.018, eta: 0.0 },
        SyntheticPeak { center_ppm: 3.102, amplitude: 1.5, fwhm_ppm: 0.018, eta: 0.0 },
    ];
    let bound_spec = synth_spectrum(&ppm, &bound_truth, 0.0, 0);
    let bound_res = deconvolve_region(
        &ppm,
        &bound_spec,
        (2.95, 3.30),
        &DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0),
    );
    assert_all_finite_and_bounded(&bound_res);
    assert!(bound_res.converged);
    assert!(bound_res.r_squared > 0.9999);
    assert_eq!(bound_res.components.len(), 2);
    for c in &bound_res.components {
        assert!(c.eta < 0.02, "expected eta near 0.0 boundary, got {}", c.eta);
    }
}

#[test]
fn vfy02_p1_3_super_gaussian_deconvolve_region_converges_cleanly_without_overdamped_false_stop() {
    // Regression for VFY-02 P1-3: steep-walled super-Gaussian peak fitted with PseudoVoigt
    // pushes against the `eta = 0` bound and must not prematurely report `converged: true`
    // before actually reaching the pure-Gaussian stationary fit.
    let ppm = nmr_ppm_axis(10.0, 0.0, 4_096);
    let super_gauss: Vec<f64> = ppm
        .iter()
        .map(|&x| (-((x - 5.0) / 0.025).powi(8)).exp())
        .collect();

    let mut full_cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);
    full_cfg.max_peaks = 1;
    full_cfg.max_iterations = 80;
    let full_res = deconvolve_region(&ppm, &super_gauss, (4.85, 5.15), &full_cfg);
    assert_all_finite_and_bounded(&full_res);
    assert_eq!(full_res.components.len(), 1);
    assert!(full_res.converged, "full budget should genuinely converge");
    assert!(full_res.components[0].eta < 1e-4, "super-Gaussian should hit eta=0 bound");

    // Any shorter budget that claims `converged: true` must have reached essentially the same
    // residual RMS as the full stationary fit (never stopping early with a large residual).
    for budget in [1usize, 2, 3, 5, 8, 12] {
        let mut short_cfg = full_cfg.clone();
        short_cfg.max_iterations = budget;
        let short_res = deconvolve_region(&ppm, &super_gauss, (4.85, 5.15), &short_cfg);
        assert_all_finite_and_bounded(&short_res);
        if short_res.converged {
            assert!(
                (short_res.residual_rms - full_res.residual_rms).abs() < 1e-4,
                "budget={budget} falsely reported converged=true at rms={} vs optimal rms={}",
                short_res.residual_rms,
                full_res.residual_rms
            );
        }
    }
}

#[test]
fn vfy02_p1_4_extreme_1e308_peak_with_negative_glitch_never_emits_inf_or_nan() {
    // Regression for VFY-02 P1-4: a 1.2e308 peak paired with a -1.0e308 glitch causes
    // `y - f ≈ -2.2e308` to overflow f64 to -Inf. `summarize` must accumulate `rss` from
    // `(y / scale) - (f / scale)` and drop overflowing fits rather than returning ±Inf/NaN.
    let ppm = nmr_ppm_axis(10.0, 0.0, 2_048);
    let cfg = DeconvConfig::new(LineShapeModel::PseudoVoigt, 500.0);

    // 1. Glitch directly on the peak apex (y = -1.0e308 where f ≈ +1.2e308 -> y - f overflows!).
    let peak = [SyntheticPeak { center_ppm: 5.0, amplitude: 1.2e308, fwhm_ppm: 0.04, eta: 0.5 }];
    let mut spec_apex_glitch = synth_spectrum(&ppm, &peak, 0.0, 0);
    let apex_idx = ppm
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| (*a - 5.0).abs().total_cmp(&(*b - 5.0).abs()))
        .unwrap()
        .0;
    spec_apex_glitch[apex_idx + 1] = -1.0e308;

    let res_apex = deconvolve_region(&ppm, &spec_apex_glitch, (4.7, 5.3), &cfg);
    assert_all_finite_and_bounded(&res_apex);
    if res_apex.components.is_empty() {
        assert!(!res_apex.converged);
    }

    // 2. Glitch in the flat wing (y = -1.0e308 far from the peak where f ≈ 0).
    let mut spec_wing_glitch = synth_spectrum(&ppm, &peak, 0.0, 0);
    let wing_idx = ppm
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| (*a - 4.75).abs().total_cmp(&(*b - 4.75).abs()))
        .unwrap()
        .0;
    spec_wing_glitch[wing_idx] = -1.0e308;
    let res_wing = deconvolve_region(&ppm, &spec_wing_glitch, (4.7, 5.3), &cfg);
    assert_all_finite_and_bounded(&res_wing);

    // 3. Two overlapping 1.1e308 peaks whose evaluate_deconv_curve sum overflows f64::MAX.
    let mut spec_double = vec![0.0_f64; ppm.len()];
    for (i, &x) in ppm.iter().enumerate() {
        let p1 = SyntheticPeak { center_ppm: 5.008, amplitude: 1.1e308, fwhm_ppm: 0.04, eta: 0.8 }
            .value(x);
        let p2 = SyntheticPeak { center_ppm: 4.992, amplitude: 1.1e308, fwhm_ppm: 0.04, eta: 0.8 }
            .value(x);
        // Clamp input spectrum to finite 1.2e308 peak + -1.0e308 glitch while exercising extreme scale.
        spec_double[i] = (p1 + p2).min(1.2e308);
    }
    spec_double[apex_idx] = -1.0e308;
    let res_double = deconvolve_region(&ppm, &spec_double, (4.7, 5.3), &cfg);
    assert_all_finite_and_bounded(&res_double);
}

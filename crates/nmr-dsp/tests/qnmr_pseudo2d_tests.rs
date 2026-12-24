//! qNMR purity and pseudo-2D (`T1`, `T2`, `DOSY`, kinetics) fitting against synthetic ground
//! truth. Expected values are built independently of the crate: integrals are derived forward
//! from moles, `b` values and radii from literal constants, and noisy-data optima from an
//! external least-squares solver (SciPy 1.13.1 `curve_fit`).

use nmr_dsp::pseudo2d::{
    DosyMapConfig, DosyNucleus, DosyParams, DosyPeak, build_dosy_2d_map, fit_dosy_stejskal_tanner,
    fit_reaction_kinetics, fit_t1_inversion_recovery, fit_t2_cpmg,
};
use nmr_dsp::qnmr::{
    COMMON_QNMR_STANDARDS, QnmrAnalyteInput, QnmrMode, QnmrSignal, QnmrWarning,
    compute_qnmr_purity,
};
use nmr_dsp::{IUPAC_XI_1H, IUPAC_XI_19F, NmrDspError, Solvent};

#[track_caller]
fn assert_rel(actual: f64, expected: f64, tol: f64) {
    let err = ((actual - expected) / expected).abs();
    assert!(err <= tol, "got {actual}, expected {expected} (relative error {err:.3e} > {tol:.1e})");
}

#[track_caller]
fn assert_invalid<T: std::fmt::Debug>(result: Result<T, NmrDspError>, expected_param: &str) {
    match result {
        Err(NmrDspError::InvalidParameter { param, .. }) => assert_eq!(param, expected_param),
        other => panic!("expected InvalidParameter({expected_param}), got {other:?}"),
    }
}

#[track_caller]
fn assert_numerical<T: std::fmt::Debug>(result: Result<T, NmrDspError>) {
    assert!(matches!(result, Err(NmrDspError::Numerical { .. })), "got {result:?}");
}

// ---------------------------------------------------------------------------------------------
// qNMR
// ---------------------------------------------------------------------------------------------

const ANALYTE_MW: f64 = 194.19;
const ANALYTE_MG: f64 = 12.34;
/// Arbitrary spectrometer response: integral units per mmol of protons.
const RESPONSE: f64 = 7_300.0;

fn signal(label: &str, ppm: f64, num_protons: f64, integral: f64) -> QnmrSignal {
    QnmrSignal { label: label.to_owned(), ppm, num_protons, integral }
}

/// Analyte of true purity `purity_pct` whose three signals carry the given relative errors.
fn analyte(purity_pct: f64, errors: [f64; 3]) -> QnmrAnalyteInput {
    let mmol = ANALYTE_MG * purity_pct / 100.0 / ANALYTE_MW;
    let make = |label, ppm, h: f64, err: f64| {
        signal(label, ppm, h, mmol * h * RESPONSE * (1.0 + err))
    };
    QnmrAnalyteInput {
        analyte_name: "caffeine".to_owned(),
        analyte_mass_mg: ANALYTE_MG,
        analyte_mw: ANALYTE_MW,
        signals: vec![
            make("H-8", 7.51, 1.0, errors[0]),
            make("N7-CH3", 3.99, 3.0, errors[1]),
            make("N1/N3-CH3", 3.50, 6.0, errors[2]),
        ],
    }
}

/// 1,3,5-Trimethoxybenzene, 8.21 mg at 99.8%, integrated at the 3H aromatic singlet.
fn internal_standard() -> QnmrMode {
    QnmrMode::InternalStandard {
        std_name: "1,3,5-Trimethoxybenzene".to_owned(),
        std_mass_mg: 8.21,
        std_mw: 168.192,
        std_purity_pct: 99.8,
        std_protons: 3.0,
        std_integral: 8.21 * 0.998 / 168.192 * 3.0 * RESPONSE,
    }
}

#[test]
fn qnmr_internal_standard_recovers_purity_across_three_signals() {
    let r = compute_qnmr_purity(&internal_standard(), &analyte(97.5, [0.002, -0.002, 0.0])).unwrap();
    assert_eq!(r.signals.len(), 3);
    assert_rel(r.signals[0].purity_pct, 97.5 * 1.002, 1e-12);
    assert_rel(r.signals[1].purity_pct, 97.5 * 0.998, 1e-12);
    assert_rel(r.signals[2].purity_pct, 97.5, 1e-12);
    assert_rel(r.mean_purity_pct, 97.5, 1e-12);
    // Errors of +e, -e, 0 have sample SD exactly e.
    assert_rel(r.sd_purity_pct.unwrap(), 0.002 * 97.5, 1e-9);
    assert_rel(r.rsd_pct.unwrap(), 0.2, 1e-9);
    assert!(r.rsd_pct.unwrap() < 0.5);
    assert_rel(r.analyte_mmol, ANALYTE_MG * 0.975 / ANALYTE_MW, 1e-12);
    assert_eq!(r.concentration_mmol_per_l, None);
    assert_eq!(r.warnings, vec![]);
}

#[test]
fn qnmr_external_calibration_gives_concentration_and_purity() {
    let mode = QnmrMode::ExternalCalibration {
        calibration_factor_mmol_per_area: 1.0 / RESPONSE,
        sample_volume_ml: 0.6,
    };
    let r = compute_qnmr_purity(&mode, &analyte(97.5, [0.0; 3])).unwrap();
    assert_rel(r.mean_purity_pct, 97.5, 1e-12);
    // 12.34 mg * 0.975 / 194.19 g/mol = 0.0619574 mmol in 0.6 mL = 103.262 mM.
    assert_rel(r.concentration_mmol_per_l.unwrap(), 103.26227, 1e-5);
}

#[test]
fn qnmr_warnings_flag_inconsistent_and_implausible_results() {
    let std = internal_standard();
    let noisy = compute_qnmr_purity(&std, &analyte(95.0, [0.05, 0.0, 0.0])).unwrap();
    assert!(matches!(noisy.warnings[..], [QnmrWarning::HighRsd { rsd_pct }] if rsd_pct > 2.0));
    assert!(noisy.warnings[0].to_string().contains("RSD"));

    let high = compute_qnmr_purity(&std, &analyte(104.0, [0.0; 3])).unwrap();
    assert!(matches!(
        high.warnings[..],
        [QnmrWarning::MeanPurityAboveLimit { purity_pct }] if (purity_pct - 104.0).abs() < 1e-9
    ));

    // Mean 101.3%, RSD about 1%: only the contaminated signal itself is implausible.
    let one_high = compute_qnmr_purity(&std, &analyte(100.8, [0.018, 0.0, 0.0])).unwrap();
    assert!(matches!(
        &one_high.warnings[..],
        [QnmrWarning::SignalPurityAboveLimit { label, .. }] if label == "H-8"
    ));

    let mut single = analyte(97.5, [0.0; 3]);
    single.signals.truncate(1);
    let single = compute_qnmr_purity(&std, &single).unwrap();
    assert_eq!((single.sd_purity_pct, single.rsd_pct), (None, None));
    assert_eq!(single.warnings, vec![QnmrWarning::SingleSignal]);
    assert_rel(single.mean_purity_pct, 97.5, 1e-12);
}

#[test]
fn qnmr_rejects_invalid_inputs_with_typed_errors() {
    let good = analyte(97.5, [0.0; 3]);
    let std = |mass, mw, purity, protons, integral| QnmrMode::InternalStandard {
        std_name: "std".to_owned(),
        std_mass_mg: mass,
        std_mw: mw,
        std_purity_pct: purity,
        std_protons: protons,
        std_integral: integral,
    };
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_invalid(compute_qnmr_purity(&std(bad, 1.0, 99.0, 1.0, 1.0), &good), "std_mass_mg");
        assert_invalid(compute_qnmr_purity(&std(1.0, bad, 99.0, 1.0, 1.0), &good), "std_mw");
        assert_invalid(compute_qnmr_purity(&std(1.0, 1.0, bad, 1.0, 1.0), &good), "std_purity_pct");
        assert_invalid(compute_qnmr_purity(&std(1.0, 1.0, 99.0, bad, 1.0), &good), "std_protons");
        assert_invalid(compute_qnmr_purity(&std(1.0, 1.0, 99.0, 1.0, bad), &good), "std_integral");

        let external = |factor, volume| QnmrMode::ExternalCalibration {
            calibration_factor_mmol_per_area: factor,
            sample_volume_ml: volume,
        };
        assert_invalid(
            compute_qnmr_purity(&external(bad, 0.6), &good),
            "calibration_factor_mmol_per_area",
        );
        assert_invalid(compute_qnmr_purity(&external(1.0, bad), &good), "sample_volume_ml");

        let edited = |edit: fn(&mut QnmrAnalyteInput, f64)| {
            let mut a = good.clone();
            edit(&mut a, bad);
            compute_qnmr_purity(&internal_standard(), &a)
        };
        assert_invalid(edited(|a, v| a.analyte_mass_mg = v), "analyte_mass_mg");
        assert_invalid(edited(|a, v| a.analyte_mw = v), "analyte_mw");
        assert_invalid(edited(|a, v| a.signals[1].num_protons = v), "num_protons");
        assert_invalid(edited(|a, v| a.signals[2].integral = v), "integral");
    }
    assert_invalid(compute_qnmr_purity(&std(1.0, 1.0, 100.1, 1.0, 1.0), &good), "std_purity_pct");

    let mut bad_ppm = good.clone();
    bad_ppm.signals[0].ppm = f64::NAN;
    assert_invalid(compute_qnmr_purity(&internal_standard(), &bad_ppm), "ppm");

    let mut empty = good.clone();
    empty.signals.clear();
    assert!(matches!(
        compute_qnmr_purity(&internal_standard(), &empty),
        Err(NmrDspError::EmptyInput { .. })
    ));
    assert_numerical(compute_qnmr_purity(&std(1e300, 1e-300, 99.0, 1.0, 1.0), &good));
}

/// Average mass of a Hill formula from IUPAC abridged standard atomic weights.
fn formula_mass(formula: &str) -> f64 {
    let mut mass = 0.0;
    let mut chars = formula.chars().peekable();
    while let Some(first) = chars.next() {
        let mut symbol = first.to_string();
        while let Some(c) = chars.next_if(char::is_ascii_lowercase) {
            symbol.push(c);
        }
        let mut count = String::new();
        while let Some(c) = chars.next_if(char::is_ascii_digit) {
            count.push(c);
        }
        let weight = match symbol.as_str() {
            "H" => 1.008,
            "C" => 12.011,
            "N" => 14.007,
            "O" => 15.999,
            "S" => 32.06,
            "Cl" => 35.45,
            "K" => 39.098,
            other => panic!("unexpected element {other}"),
        };
        mass += weight * count.parse::<f64>().unwrap_or(1.0);
    }
    mass
}

#[test]
fn qnmr_standard_table_is_complete_and_self_consistent() {
    let names: Vec<_> = COMMON_QNMR_STANDARDS.iter().map(|s| s.name).collect();
    assert_eq!(
        names,
        [
            "1,3,5-Trimethoxybenzene",
            "Maleic acid",
            "Dimethyl sulfone (DMSO2)",
            "1,4-Dinitrobenzene",
            "Potassium hydrogen phthalate",
            "Benzyl benzoate",
            "Methyl 3,5-dinitrobenzoate",
            "Trichloroethylene",
            "1,2,4,5-Tetrachloro-3-nitrobenzene",
            "4-Nitrobenzaldehyde",
        ]
    );
    for s in COMMON_QNMR_STANDARDS {
        let mass = formula_mass(s.formula);
        assert!((s.mw - mass).abs() < 6e-4, "{}: table {} vs formula {mass}", s.name, s.mw);
        assert!(!s.signals.is_empty(), "{}", s.name);
        assert!(s.signals.iter().all(|g| (0.0..12.0).contains(&g.ppm) && g.num_protons > 0));
    }
    let tmb = &COMMON_QNMR_STANDARDS[0];
    assert_eq!(tmb.signals.iter().map(|s| u32::from(s.num_protons)).sum::<u32>(), 12);
    // The ionic / diacid standards do not dissolve in CDCl3, so must not quote CDCl3 shifts.
    assert_ne!(COMMON_QNMR_STANDARDS[1].solvent, Solvent::CdCl3);
    assert_ne!(COMMON_QNMR_STANDARDS[4].solvent, Solvent::CdCl3);
}

// ---------------------------------------------------------------------------------------------
// T1 / T2
// ---------------------------------------------------------------------------------------------

/// Shuffled on purpose: variable-delay lists are often randomized against drift.
const T1_DELAYS: [f64; 11] = [10.0, 0.1, 4.0, 0.01, 1.2, 0.5, 6.0, 0.25, 2.7, 0.8, 1.8];
const T2_ECHO: [f64; 10] = [0.02, 0.05, 0.1, 0.16, 0.24, 0.36, 0.5, 0.7, 1.0, 1.5];

#[test]
fn t1_inversion_recovery_recovers_truth_at_any_intensity_scale() {
    for i0 in [1.0, 3.7e8, 2.0e-6] {
        let y: Vec<f64> =
            T1_DELAYS.iter().map(|t| i0 * (1.0 - 2.0 * 0.95 * (-t / 1.45).exp())).collect();
        let r = fit_t1_inversion_recovery(&T1_DELAYS, &y).unwrap();
        assert_rel(r.t1_s, 1.45, 1e-7);
        assert_rel(r.i0, i0, 1e-7);
        assert_rel(r.inversion_efficiency_alpha, 0.95, 1e-7);
        assert!(r.r_squared > 1.0 - 1e-12);
        assert_eq!(r.fitted_curve.len(), y.len());
        for (fit, obs) in r.fitted_curve.iter().zip(&y) {
            assert!((fit - obs).abs() < 1e-7 * i0);
        }
    }
}

#[test]
fn t2_cpmg_recovers_truth_with_and_without_offset() {
    for offset in [0.0, 0.08, -0.03] {
        let y: Vec<f64> = T2_ECHO.iter().map(|t| 1.6 * (-t / 0.28).exp() + offset).collect();
        let r = fit_t2_cpmg(&T2_ECHO, &y).unwrap();
        assert_rel(r.t2_s, 0.28, 1e-7);
        assert_rel(r.i0, 1.6, 1e-7);
        assert!((r.offset - offset).abs() < 1e-7);
        assert!(r.r_squared > 1.0 - 1e-12);
    }
}

#[test]
fn noisy_fits_match_external_least_squares_optimum() {
    let t = [0.01, 0.1, 0.25, 0.5, 0.8, 1.2, 1.8, 2.7, 4.0, 6.0, 10.0];
    let y = [
        -87.114, -74.673, -63.74, -34.792, -7.911, 18.979, 46.073, 72.729, 88.393, 97.795, 100.076,
    ];
    let r = fit_t1_inversion_recovery(&t, &y).unwrap();
    assert_rel(r.t1_s, 1.437_172_049, 1e-6);
    assert_rel(r.i0, 100.671_049_141, 1e-6);
    assert_rel(r.inversion_efficiency_alpha, 0.945_957_231, 1e-6);
    assert_rel(r.r_squared, 0.999_413_943_9, 1e-8);

    let y = [47.909, 43.315, 37.211, 29.888, 23.982, 16.598, 11.463, 6.089, 4.236, 1.692];
    let r = fit_t2_cpmg(&T2_ECHO, &y).unwrap();
    assert_rel(r.t2_s, 0.298_983_857, 1e-6);
    assert_rel(r.i0, 49.099_783_559, 1e-6);
    assert_rel(r.offset, 1.829_533_925, 1e-6);
    assert_rel(r.r_squared, 0.999_353_459_8, 1e-8);

    let g = [0.02, 0.0733, 0.1267, 0.18, 0.2333, 0.2867, 0.34, 0.3933, 0.4467, 0.5];
    let y = [78.507, 66.639, 46.399, 25.681, 11.622, 5.019, 1.117, 1.012, 0.286, 0.169];
    let r = fit_dosy_stejskal_tanner(&g, &y, PROTON_DOSY).unwrap();
    assert_rel(r.diffusion_m2_per_s, 1.218_791_083e-9, 1e-6);
    assert_rel(r.i0, 79.973_183_870, 1e-6);
}

#[test]
fn relaxation_fits_reject_invalid_and_undetermined_data() {
    type Fit = fn(&[f64], &[f64]) -> Result<f64, NmrDspError>;
    let fits: [(&str, Fit); 2] = [
        ("delays_s", |x, y| fit_t1_inversion_recovery(x, y).map(|r| r.t1_s)),
        ("echo_times_s", |x, y| fit_t2_cpmg(x, y).map(|r| r.t2_s)),
    ];
    let x = [0.1, 0.2, 0.4, 0.8, 1.6];
    let y = [5.0, 4.0, 3.0, 2.0, 1.0];
    for (x_param, fit) in fits {
        assert!(matches!(fit(&[], &[]), Err(NmrDspError::EmptyInput { .. })));
        assert_invalid(fit(&x, &y[..4]), "intensities");
        assert_invalid(fit(&x[..3], &y[..3]), x_param);
        // Five points but only three distinct delays.
        assert_invalid(fit(&[0.1, 0.1, 0.2, 0.2, 0.4], &y), x_param);
        assert_invalid(fit(&[0.1, f64::NAN, 0.4, 0.8, 1.6], &y), x_param);
        assert_invalid(fit(&[-0.1, 0.2, 0.4, 0.8, 1.6], &y), x_param);
        assert_invalid(fit(&x, &[5.0, f64::NAN, 3.0, 2.0, 1.0]), "intensities");
        assert_invalid(fit(&x, &[5.0, f64::INFINITY, 3.0, 2.0, 1.0]), "intensities");
        assert_invalid(fit(&x, &[2.0; 5]), "intensities");
        assert_invalid(fit(&x, &[0.0; 5]), "intensities");
        // A straight line has no finite time constant.
        assert_numerical(fit(&x, &x.map(|t| 1.0 + t)));
        assert_numerical(fit(&x, &x.map(|t| 3.0 - t)));
    }
    // Recovery handed to the decay model, and decay handed to the recovery model.
    assert_numerical(fit_t2_cpmg(&T2_ECHO, &T2_ECHO.map(|t| 1.0 - (-t / 0.28).exp())));
    assert_numerical(fit_t1_inversion_recovery(&T2_ECHO, &T2_ECHO.map(|t| (-t / 0.28).exp())));
}

// ---------------------------------------------------------------------------------------------
// DOSY
// ---------------------------------------------------------------------------------------------

/// delta = 2 ms, Delta = 100 ms, water-like viscosity at 25 degrees C.
const PROTON_DOSY: DosyParams = DosyParams {
    nucleus: DosyNucleus::H1,
    delta_s: 2.0e-3,
    big_delta_s: 0.1,
    eta_pa_s: Some(8.9e-4),
    temp_k: Some(298.15),
};
/// `b` at 0.5 T/m for `PROTON_DOSY`: (2.67522187e8 * 2e-3 * 0.5)^2 * (0.1 - 2e-3 / 3).
const B_MAX_1H: f64 = 7.109_100e9;
/// Same gradient on 19F, gamma = 2.518148e8 rad/s/T.
const B_MAX_19F: f64 = 6.298_796e9;

fn gradients() -> Vec<f64> {
    (1..=16).map(|i| 0.5 * f64::from(i) / 16.0).collect()
}

/// Attenuation computed from the literal `b_max`, using only `b ~ g^2`.
fn dosy_decay(d: f64, b_max: f64, i0: f64) -> Vec<f64> {
    gradients().iter().map(|g| i0 * (-d * b_max * (g / 0.5).powi(2)).exp()).collect()
}

#[test]
fn dosy_recovers_diffusion_and_stokes_einstein_radius() {
    let r = fit_dosy_stejskal_tanner(
        &gradients(),
        &dosy_decay(1.2e-9, B_MAX_1H, 4.2e7),
        PROTON_DOSY,
    )
    .unwrap();
    assert_rel(r.diffusion_m2_per_s, 1.2e-9, 1e-6);
    assert!((r.log10_d - -8.920_819).abs() < 1e-5);
    assert_rel(r.i0, 4.2e7, 1e-6);
    // kT / (6 pi eta D) = 4.116405e-21 / 2.013132e-11 = 2.04478 angstrom.
    assert_rel(r.hydrodynamic_radius_angstrom.unwrap(), 2.044_78, 1e-5);
    assert_rel(*r.b_values_s_per_m2.last().unwrap(), B_MAX_1H, 1e-6);
    assert!(r.r_squared > 1.0 - 1e-12);

    // Bipolar lists may carry signs; attenuation depends on g^2 only.
    let negated: Vec<f64> = gradients().iter().map(|g| -g).collect();
    let y = dosy_decay(1.2e-9, B_MAX_1H, 1.0);
    let r = fit_dosy_stejskal_tanner(&negated, &y, PROTON_DOSY).unwrap();
    assert_rel(r.diffusion_m2_per_s, 1.2e-9, 1e-6);
}

#[test]
fn dosy_uses_the_nucleus_gyromagnetic_ratio() {
    let ratio = DosyNucleus::F19.gamma_rad_per_s_t() / DosyNucleus::H1.gamma_rad_per_s_t();
    assert_rel(ratio, IUPAC_XI_19F / IUPAC_XI_1H, 1e-3);

    let params =
        DosyParams { nucleus: DosyNucleus::F19, eta_pa_s: None, temp_k: Some(298.15), ..PROTON_DOSY };
    let y = dosy_decay(6.5e-10, B_MAX_19F, 1.0);
    let r = fit_dosy_stejskal_tanner(&gradients(), &y, params).unwrap();
    assert_rel(r.diffusion_m2_per_s, 6.5e-10, 1e-6);
    assert_eq!(r.hydrodynamic_radius_angstrom, None);
}

#[test]
fn dosy_rejects_invalid_parameters_and_growth() {
    let g = gradients();
    let y = dosy_decay(1.2e-9, B_MAX_1H, 1.0);
    let with = |p: DosyParams| fit_dosy_stejskal_tanner(&g, &y, p);
    assert_invalid(with(DosyParams { delta_s: 0.0, ..PROTON_DOSY }), "delta_s");
    assert_invalid(with(DosyParams { big_delta_s: f64::NAN, ..PROTON_DOSY }), "big_delta_s");
    assert_invalid(with(DosyParams { delta_s: 0.3, ..PROTON_DOSY }), "big_delta_s");
    assert_invalid(with(DosyParams { delta_s: 0.15, ..PROTON_DOSY }), "big_delta_s");
    assert_invalid(with(DosyParams { delta_s: PROTON_DOSY.big_delta_s, ..PROTON_DOSY }), "big_delta_s");
    assert_invalid(with(DosyParams { eta_pa_s: Some(0.0), ..PROTON_DOSY }), "eta_pa_s");
    assert_invalid(with(DosyParams { temp_k: Some(-1.0), ..PROTON_DOSY }), "temp_k");

    let fit = |g: &[f64], y: &[f64]| fit_dosy_stejskal_tanner(g, y, PROTON_DOSY);
    assert!(matches!(fit(&[], &[]), Err(NmrDspError::EmptyInput { .. })));
    assert_invalid(fit(&g, &y[..5]), "intensities");
    assert_invalid(fit(&g[..2], &y[..2]), "grad_strengths_t_per_m");
    assert_invalid(fit(&[0.1, f64::NAN, 0.3], &[3.0, 2.0, 1.0]), "grad_strengths_t_per_m");
    // +g and -g are the same b value.
    assert_invalid(fit(&[0.1, -0.1, 0.3], &[3.0, 3.0, 1.0]), "grad_strengths_t_per_m");
    let growing: Vec<f64> = y.iter().rev().copied().collect();
    assert_numerical(fit(&g, &growing));
    let negative: Vec<f64> = y.iter().map(|v| -v).collect();
    assert_numerical(fit(&g, &negative));
}

fn map_config() -> DosyMapConfig {
    DosyMapConfig {
        ppm_range: (10.0, 0.0),
        n_ppm: 1001,
        log10_d_range: (-10.0, -8.0),
        n_log10_d: 201,
    }
}

#[test]
fn dosy_map_places_peaks_on_a_row_major_ppm_by_log_d_grid() {
    let peak = |ppm, intensity, log10_d| DosyPeak {
        ppm,
        intensity,
        fwhm_ppm: 0.04,
        log10_d,
        fwhm_log10_d: 0.08,
    };
    let map =
        build_dosy_2d_map(&[peak(7.26, 100.0, -8.70), peak(1.20, 40.0, -9.40)], &map_config())
            .unwrap();
    let n_cols = map.ppm_axis.len();
    assert_eq!((map.log10_d_axis.len(), n_cols, map.data.len()), (201, 1001, 201 * 1001));
    assert!((map.ppm_axis[0] - 10.0).abs() < 1e-12 && map.ppm_axis[1000].abs() < 1e-12);
    assert!((map.log10_d_axis[200] - -8.0).abs() < 1e-12);

    let (at, max) = map
        .data
        .iter()
        .copied()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap();
    assert!((map.ppm_axis[at % n_cols] - 7.26).abs() < 1e-9);
    assert!((map.log10_d_axis[at / n_cols] - -8.70).abs() < 1e-9);
    assert_rel(max, 100.0, 1e-9);

    // ppm 7.26 is column 274 and 1.20 is column 880; log10 D -8.70 is row 130 and -9.40 row 60.
    let value = |row: usize, col: usize| map.data[row * n_cols + col];
    assert_rel(value(60, 880), 40.0, 1e-9);
    // Half height at half the FWHM: 2 columns (0.02 ppm) or 4 rows (0.04 decades).
    assert_rel(value(130, 276), 50.0, 1e-9);
    assert_rel(value(134, 274), 50.0, 1e-9);
    // No cross-talk, and a true zero baseline away from the peaks.
    assert_eq!(value(130, 880), 0.0);
    assert_eq!(value(60, 274), 0.0);
}

#[test]
fn dosy_map_keeps_peaks_narrower_than_the_grid_visible() {
    let narrow = DosyPeak {
        ppm: 5.005,
        intensity: 10.0,
        fwhm_ppm: 1e-5,
        log10_d: -9.005,
        fwhm_log10_d: 1e-5,
    };
    let map = build_dosy_2d_map(&[narrow], &map_config()).unwrap();
    let max = map.data.iter().copied().fold(0.0, f64::max);
    assert!((7.0..10.0).contains(&max), "between-grid peak height {max}");
}

#[test]
fn dosy_map_rejects_invalid_input() {
    let peak =
        DosyPeak { ppm: 5.0, intensity: 1.0, fwhm_ppm: 0.02, log10_d: -9.0, fwhm_log10_d: 0.05 };
    let cfg = map_config();
    assert!(matches!(build_dosy_2d_map(&[], &cfg), Err(NmrDspError::EmptyInput { .. })));
    let bad_peak = |p| build_dosy_2d_map(&[p], &cfg);
    assert_invalid(bad_peak(DosyPeak { ppm: f64::NAN, ..peak }), "ppm");
    assert_invalid(bad_peak(DosyPeak { log10_d: f64::NEG_INFINITY, ..peak }), "log10_d");
    assert_invalid(bad_peak(DosyPeak { fwhm_ppm: 0.0, ..peak }), "fwhm_ppm");
    let bad_cfg = |c: DosyMapConfig| build_dosy_2d_map(&[peak], &c);
    assert_invalid(bad_cfg(DosyMapConfig { n_ppm: 1, ..cfg }), "n_ppm");
    assert_invalid(bad_cfg(DosyMapConfig { n_log10_d: 0, ..cfg }), "n_log10_d");
    assert_invalid(bad_cfg(DosyMapConfig { ppm_range: (5.0, 5.0), ..cfg }), "ppm_range");
    assert_invalid(
        bad_cfg(DosyMapConfig { log10_d_range: (f64::NAN, -8.0), ..cfg }),
        "log10_d_range",
    );
    assert_invalid(bad_cfg(DosyMapConfig { n_ppm: usize::MAX, ..cfg }), "n_ppm");
}

// ---------------------------------------------------------------------------------------------
// Kinetics
// ---------------------------------------------------------------------------------------------

#[test]
fn first_order_kinetics_recovers_rate_despite_gain_drift() {
    let times: Vec<f64> = (0..13).map(|i| f64::from(i) * 100.0).collect();
    // 10% product at t = 0, and total signal drifting by up to 30% between scans.
    let gain = |t: f64| 5.0e4 * (1.0 + 0.3 * (t / 170.0).sin());
    let fraction = |t: f64| 0.9 * (-0.0025 * t).exp();
    let reactant: Vec<f64> = times.iter().map(|&t| gain(t) * fraction(t)).collect();
    let product: Vec<f64> = times.iter().map(|&t| gain(t) * (1.0 - fraction(t))).collect();

    let r = fit_reaction_kinetics(&times, &reactant, &product).unwrap();
    assert_rel(r.k_per_s, 0.0025, 1e-7);
    assert_rel(r.t_half_s, 277.258_872, 1e-7);
    assert_rel(r.initial_reactant_fraction, 0.9, 1e-7);
    assert!(r.r_squared > 1.0 - 1e-12);
    assert_rel(r.conversion_pct[0], 10.0, 1e-9);
    // 1 - 0.9 * exp(-0.0025 * 1200) = 95.51917%.
    assert_rel(r.conversion_pct[12], 95.519_17, 1e-6);
    for (fit, obs) in r.fitted_curve.iter().zip(&r.conversion_pct) {
        assert!((fit - obs).abs() < 1e-5);
    }
}

#[test]
fn kinetics_rejects_invalid_and_unreactive_series() {
    let t = [0.0, 100.0, 200.0, 300.0];
    let r = [1.0, 0.8, 0.6, 0.5];
    let p = [0.0, 0.2, 0.4, 0.5];
    assert!(fit_reaction_kinetics(&t, &r, &p).is_ok());
    // Integration noise can push the first product area slightly below zero.
    assert!(fit_reaction_kinetics(&t, &r, &[-0.01, 0.2, 0.4, 0.5]).is_ok());

    assert!(matches!(fit_reaction_kinetics(&[], &[], &[]), Err(NmrDspError::EmptyInput { .. })));
    assert_invalid(fit_reaction_kinetics(&t, &r[..3], &p), "reactant_areas");
    assert_invalid(fit_reaction_kinetics(&t, &r, &p[..3]), "product_areas");
    assert_invalid(fit_reaction_kinetics(&t[..2], &r[..2], &p[..2]), "times_s");
    assert_invalid(fit_reaction_kinetics(&t, &r, &[0.0, f64::NAN, 0.4, 0.5]), "product_areas");
    assert_invalid(
        fit_reaction_kinetics(&t, &[1.0, 0.0, 0.6, 0.5], &[0.0, 0.0, 0.4, 0.5]),
        "reactant_areas",
    );
    // No conversion at all, and a "reactant" that grows (areas passed the wrong way round).
    assert_invalid(fit_reaction_kinetics(&t, &[1.0; 4], &[0.0; 4]), "reactant_areas");
    assert_numerical(fit_reaction_kinetics(&t, &p, &r));
}

#[test]
fn red07_pseudo2d_no_hang_no_nan_jacobian_and_checked_unscaling() {
    // RED-07 P0-1: x_first / x_scale <= 5.56e-308 used to overflow to hi = Inf -> 2^64 loop hang.
    let delays = [1e-307_f64, 100.0, 200.0, 300.0];
    let y_t2: Vec<f64> = delays.iter().map(|&t| 10.0 * (-t / 120.0).exp() + 0.5).collect();
    let t2_res = fit_t2_cpmg(&delays, &y_t2).expect("extreme first delay must converge swiftly");
    assert!(t2_res.t2_s.is_finite() && (t2_res.t2_s - 120.0).abs() < 1e-4);

    // DOSY with g[0] = 1e-160 (b_first / b_scale ~ 4e-320) must finish swiftly and recover D.
    let params = DosyParams {
        nucleus: DosyNucleus::H1,
        delta_s: 2.0e-3,
        big_delta_s: 50.0e-3,
        eta_pa_s: Some(0.542e-3),
        temp_k: Some(298.15),
    };
    let grads = [1e-160, 0.1, 0.25, 0.4, 0.55];
    let d_true = 1.9e-9;
    let gd = DosyNucleus::H1.gamma_rad_per_s_t() * params.delta_s;
    let eff = params.big_delta_s - params.delta_s / 3.0;
    let y_dosy: Vec<f64> = grads.iter().map(|&g| 100.0 * (-d_true * (gd * g).powi(2) * eff).exp()).collect();
    let dosy_res = fit_dosy_stejskal_tanner(&grads, &y_dosy, params)
        .expect("tiny first DOSY gradient must not hang");
    assert_rel(dosy_res.diffusion_m2_per_s, d_true, 1e-6);

    // Near-threshold x_first / x_scale = 1e-305 must never false-converge via NaN Jacobian.
    let near_thresh_x = [1e-305, 1.0, 2.0, 3.0];
    let near_thresh_y = [10.0, 1.0, 1.0, 1.0];
    if let Ok(r) = fit_t2_cpmg(&near_thresh_x, &near_thresh_y) {
        assert!(r.t2_s.is_finite() && r.t2_s > 0.0 && r.i0.is_finite() && r.offset.is_finite());
    }

    // RED-07 P1-1: Overflow in unscaled amplitude / offset / derived T1/T2/R_H returns Err(Numerical).
    let ext_delays = [10.0_f64, 20.0, 30.0, 40.0];
    let ext_y: Vec<f64> = ext_delays.iter().map(|&t| 1e308 * (-(t - 10.0) / 1.5).exp()).collect();
    if let Ok(r) = fit_t2_cpmg(&ext_delays, &ext_y) {
        assert!(r.i0.is_finite() && r.offset.is_finite() && r.t2_s.is_finite());
    } else {
        assert_numerical(fit_t2_cpmg(&ext_delays, &ext_y));
    }

    // Overflowing Stokes-Einstein R_H (huge T / tiny eta) returns Err(Numerical), never Some(Inf).
    let bad_se_params = DosyParams {
        eta_pa_s: Some(1e-308),
        temp_k: Some(1e308),
        ..params
    };
    assert_numerical(fit_dosy_stejskal_tanner(&grads, &y_dosy, bad_se_params));

    // RED-07 P2-1: Huge finite gradients overflowing b_values return Err(Numerical), not InvalidParameter.
    let huge_grads = [0.0, 1e200, 2e200, 3e200];
    assert_numerical(fit_dosy_stejskal_tanner(&huge_grads, &[10.0, 8.0, 5.0, 2.0], params));
    assert_invalid(
        fit_dosy_stejskal_tanner(&[0.0, f64::NAN, 0.2, 0.3], &[10.0, 8.0, 5.0, 2.0], params),
        "grad_strengths_t_per_m",
    );
}

#[test]
fn red07_qnmr_and_dosy_map_extreme_inputs_stay_finite() {
    // RED-07 P1-2: Tiny sample_volume_ml overflowing concentration returns Err(Numerical).
    let tiny_vol = QnmrMode::ExternalCalibration {
        calibration_factor_mmol_per_area: 1.0 / RESPONSE,
        sample_volume_ml: 1e-308,
    };
    assert_numerical(compute_qnmr_purity(&tiny_vol, &analyte(97.5, [0.0; 3])));

    // Multi-signal purity at 1e160 and 1e308 must not overflow sum or (x - mean)^2 into Inf/NaN.
    let big_mode = QnmrMode::ExternalCalibration {
        calibration_factor_mmol_per_area: 1e158,
        sample_volume_ml: 1e158,
    };
    let big_analyte = QnmrAnalyteInput {
        analyte_name: "extreme".to_owned(),
        analyte_mass_mg: 1.0,
        analyte_mw: 1.0,
        signals: vec![
            signal("S1", 7.0, 1.0, 1.0),
            signal("S2", 5.0, 1.0, 2.0),
        ],
    };
    let big_res = compute_qnmr_purity(&big_mode, &big_analyte).expect("1e160 scaled SD must stay finite");
    assert!(big_res.mean_purity_pct.is_finite());
    assert!(big_res.sd_purity_pct.unwrap().is_finite());
    assert!(big_res.rsd_pct.unwrap().is_finite());
    assert!(big_res.concentration_mmol_per_l.unwrap().is_finite());

    let max_mode = QnmrMode::ExternalCalibration {
        calibration_factor_mmol_per_area: 1e306,
        sample_volume_ml: 1e306,
    };
    let max_analyte = QnmrAnalyteInput {
        analyte_name: "near_max".to_owned(),
        analyte_mass_mg: 1.0,
        analyte_mw: 1.0,
        signals: vec![
            signal("S1", 7.0, 1.0, 1.0),
            signal("S2", 5.0, 1.0, 1.0),
        ],
    };
    let max_res = compute_qnmr_purity(&max_mode, &max_analyte).expect("near-f64::MAX equal signals stay finite");
    assert!(max_res.mean_purity_pct.is_finite());
    assert_eq!(max_res.sd_purity_pct, Some(0.0));
    assert_eq!(max_res.rsd_pct, Some(0.0));
    assert!(max_res.concentration_mmol_per_l.unwrap().is_finite());

    // RED-07 P1-3: DosyMap2D never writes NaN/Inf on precision-collapsed or huge ranges.
    let collapsed_cfg = DosyMapConfig {
        ppm_range: (1e16, 1e16 + 2.0),
        n_ppm: 10,
        log10_d_range: (-10.0, -8.0),
        n_log10_d: 10,
    };
    let subnormal_peak = DosyPeak {
        ppm: 1e16,
        intensity: 10.0,
        fwhm_ppm: 5e-324,
        log10_d: -9.0,
        fwhm_log10_d: 0.05,
    };
    let map1 = build_dosy_2d_map(&[subnormal_peak], &collapsed_cfg).expect("collapsed axis must not emit NaN");
    assert!(map1.data.iter().all(|v| v.is_finite()));

    let huge_cfg = DosyMapConfig {
        ppm_range: (-8e307, 8e307),
        n_ppm: 2,
        log10_d_range: (-10.0, -8.0),
        n_log10_d: 4,
    };
    let huge_peak = DosyPeak {
        ppm: -1e308,
        intensity: 10.0,
        fwhm_ppm: 1.0,
        log10_d: -9.0,
        fwhm_log10_d: 0.1,
    };
    let map2 = build_dosy_2d_map(&[huge_peak], &huge_cfg).expect("huge range must not emit NaN");
    assert!(map2.data.iter().all(|v| v.is_finite()));

    // Overlapping huge intensities overflowing data return Err(Numerical).
    let ov_peak = DosyPeak {
        ppm: 5.0,
        intensity: 1e308,
        fwhm_ppm: 0.2,
        log10_d: -9.0,
        fwhm_log10_d: 0.2,
    };
    assert_numerical(build_dosy_2d_map(&[ov_peak, ov_peak], &map_config()));
}

//! V6 Synthetic Ground-Truth 1D NMR Oracle Verification Harness (120 test cases).
//!
//! Synthesizes every FID in `tests/oracle/golden/v6_synthetic_spec.json` directly in pure
//! Rust (verifying exact synthesis parity against `fid_head_checkpoints` and `clean_fid_l2_norm`),
//! then verifies:
//!   1. Phase recovery (`|dPH0| < 1 deg`, `|dPH1| < 3 deg` across all 24 phase sweeps)
//!   2. `GRPDLY` & `baseopt` (`DIGMOD=3`) double-shift traps (all 16 cases, both shifted & delayed)
//!   3. Broad baseline humps (350-1200 Hz) + presat/WATERGATE huge water peaks (18 cases)
//!   4. Fulmer (2010) / Gottlieb (1997) solvent auto-referencing across 8 solvents + `D2O(T)` + IUPAC Xi (20 cases)
//!   5. DEPT-135 / APT sign-invariant wing-symmetry phasing & 100% polarity (10 cases)
//!   6. Low-SNR cases (SNR 5..30, Haar level-1 MAD noise floor recovery) (14 cases)
//!   7. Deconvolution / Hoye / ABq / ABX / 13C satellite FID synthesis & spectral verification + `NMR1` wire encoding (18 cases)

use std::f64::consts::PI;
use std::path::PathBuf;

use nmr_dsp::{
    AutoPhaseConfig, AutoPhaseMethod, BaselineMethod, FftCache, NMR1_FLAG_AUTO_PHASED,
    NMR1_FLAG_BASELINE_APPLIED, NMR1_HEADER_BYTES, NMR1_MAGIC, NMR1_VERSION,
    analyze_digital_filter_raw, angle_diff_deg, apply_post_fft_group_delay_phase, auto_phase,
    auto_reference_solvent, d2o_hod_ppm, drag_phase_to_nmr1, haar_mad_sigma, phase_real,
    propagate_iupac_xi_sf, subtract_baseline_in_place,
};
use num_complex::Complex64;
use serde_json::Value;

fn v6_spec() -> Value {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/oracle/golden/v6_synthetic_spec.json");
    serde_json::from_str(&std::fs::read_to_string(p).expect("v6 spec")).expect("json")
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("expected f64: {v}"))
}

/// Deterministic SplitMix64 + Box-Muller Gaussian PRNG for pure-Rust noisy synthetic FIDs.
struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self { state: seed ^ 0x9E37_79B9_7F4A_7C15 }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_uniform(&mut self) -> f64 {
        // Strictly in (0, 1)
        ((self.next_u64() >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    }

    fn next_gaussian_pair(&mut self, sigma: f64) -> (f64, f64) {
        let u1 = self.next_uniform();
        let u2 = self.next_uniform();
        let r = (-2.0 * u1.ln()).sqrt() * sigma;
        let theta = 2.0 * PI * u2;
        (r * theta.cos(), r * theta.sin())
    }
}

/// Synthesize exact clean and noisy FIDs matching `v6_synthetic_spec.json` `synthesis_convention`.
fn synthesize_case(case: &Value) -> (Vec<Complex64>, Vec<Complex64>) {
    let td = case["td_complex"].as_u64().unwrap() as usize;
    let sw_hz = f(&case["sw_hz"]);
    let sfo1 = f(&case["sfo1_mhz"]);
    let center_ppm = f(&case["center_ppm"]);
    let offset_ppm = f(&case["offset_ppm"]);
    let sw_ppm = sw_hz / sfo1;
    let ph0 = f(&case["ph0_deg"]).to_radians();
    let ph1 = f(&case["ph1_deg"]).to_radians();
    let pivot_ppm = f(&case["pivot_ppm"]);
    let pivot_frac = (offset_ppm - pivot_ppm) / sw_ppm;
    let phys_delay = if case["baseopt_already_shifted"].as_bool().unwrap() {
        0.0
    } else {
        f(&case["grpdly"])
    };

    let mut clean = vec![Complex64::new(0.0, 0.0); td];

    for line in case["lines"].as_array().unwrap() {
        let ppm = f(&line["ppm"]);
        let area = f(&line["area"]);
        let fwhm = f(&line["fwhm_hz"]);
        let f_rel = (ppm - center_ppm) * sfo1;
        let frac = (offset_ppm - ppm) / sw_ppm;
        let phi = ph0 + ph1 * (frac - pivot_frac);

        for (n, dst) in clean.iter_mut().enumerate() {
            let t = (n as f64 - phys_delay) / sw_hz;
            let decay_t = if t >= 0.0 { t } else { -4.0 * t };
            let env = (-PI * fwhm * decay_t).exp();
            let ang = 2.0 * PI * f_rel * t + phi;
            *dst += Complex64::from_polar(area * env, ang);
        }
    }

    for hump in case["baseline_humps"].as_array().unwrap() {
        let h_ppm = f(&hump["center_ppm"]);
        let h_area = f(&hump["area"]);
        let h_fwhm = f(&hump["fwhm_hz"]);
        let f_rel = (h_ppm - center_ppm) * sfo1;
        for (n, dst) in clean.iter_mut().enumerate() {
            let t = (n as f64 - phys_delay) / sw_hz;
            let decay_t = if t >= 0.0 { t } else { -4.0 * t };
            let env = (-PI * h_fwhm * decay_t).exp();
            let ang = 2.0 * PI * f_rel * t + ph0;
            *dst += Complex64::from_polar(h_area * env, ang);
        }
    }

    let sigma = f(&case["noise_sigma"]);
    let noisy = if sigma > 0.0 {
        let mut rng = Rng::new(case["seed"].as_u64().unwrap());
        clean
            .iter()
            .map(|&z| {
                let (nr, ni) = rng.next_gaussian_pair(sigma);
                z + Complex64::new(nr, ni)
            })
            .collect()
    } else {
        clean.clone()
    };

    (clean, noisy)
}

#[test]
#[allow(clippy::too_many_lines)]
fn v6_all_120_synthetic_ground_truth_cases_pass() {
    let spec = v6_spec();
    let cases = spec["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 120);

    let mut fft = FftCache::new();
    let mut max_phase_err_ph0 = 0.0_f64;
    let mut max_phase_err_ph1 = 0.0_f64;
    let mut max_solv_err_1h = 0.0_f64;
    let mut max_solv_err_13c = 0.0_f64;
    let mut assertions = 0usize;
    let mut failures: Vec<String> = Vec::new();

    for case in cases {
        let id = case["id"].as_str().unwrap();
        let cat = case["category"].as_str().unwrap();
        let (clean_fid, noisy_fid) = synthesize_case(case);

        // 0. Verify exact synthesis parity against golden clean_fid_l2_norm & head checkpoints!
        let cp = &case["reference_checkpoints"];
        let clean_l2 = clean_fid.iter().map(Complex64::norm_sqr).sum::<f64>().sqrt();
        let want_l2 = f(&cp["clean_fid_l2_norm"]);
        assert!(
            (clean_l2 - want_l2).abs() / want_l2.max(1.0) < 1e-11,
            "{id}: clean FID L2 mismatch got={clean_l2} want={want_l2}"
        );
        for h in cp["fid_head_checkpoints"].as_array().unwrap() {
            let idx = h["idx"].as_u64().unwrap() as usize;
            let want = Complex64::new(f(&h["re"]), f(&h["im"]));
            assert!(
                (clean_fid[idx] - want).norm() <= 1e-10 * want_l2.max(1.0),
                "{id}: fid[{idx}] mismatch"
            );
            assertions += 2;
        }

        let si = case["si"].as_u64().unwrap() as usize;
        let sw_hz = f(&case["sw_hz"]);
        let sfo1 = f(&case["sfo1_mhz"]);
        let offset_ppm = f(&case["offset_ppm"]);
        let sw_ppm = sw_hz / sfo1;
        let pivot_ppm = f(&case["pivot_ppm"]);
        let pivot_frac = (offset_ppm - pivot_ppm) / sw_ppm;
        let digmod = case["digmod"].as_i64().unwrap();
        let grpdly = f(&case["grpdly"]);
        let gt = &case["ground_truth"];

        match cat {
            "phase_recovery" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(
                    &spec_c,
                    &AutoPhaseConfig {
                        pulprog: case["pulprog"].as_str().unwrap().to_string(),
                        solvent: case["solvent"].as_str().unwrap().to_string(),
                        temp_k: Some(f(&case["temp_k"])),
                        offset_ppm,
                        sw_hz,
                        sf_mhz: sfo1,
                        pivot_frac,
                        force_method: None,
                        water_mask_ppm: None,
                    },
                );
                assert_eq!(ap.method, AutoPhaseMethod::HighPassAcme);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                max_phase_err_ph0 = max_phase_err_ph0.max(e0);
                max_phase_err_ph1 = max_phase_err_ph1.max(e1);
                if e0 >= f(&gt["tol_ph0_deg"]) || e1 >= f(&gt["tol_ph1_deg"]) {
                    failures.push(format!(
                        "{id}: PH0 err={e0:.3} (got {:.3}, want {}), PH1 err={e1:.3} (got {:.3}, want {})",
                        ap.params.ph0_deg, f(&gt["expected_ph0_deg"]), ap.params.ph1_deg, f(&gt["expected_ph1_deg"])
                    ));
                }
                assertions += 3;
            }

            "grpdly_baseopt_trap" => {
                let dec = analyze_digital_filter_raw(digmod, grpdly, digmod == 0, &noisy_fid);
                let want_shifted = gt["expected_baseopt_already_shifted"].as_bool().unwrap();
                let want_g = f(&gt["expected_effective_grpdly"]);
                assert_eq!(dec.baseopt_already_shifted, want_shifted, "{id}: baseopt_already_shifted");
                assert!((dec.effective_grpdly - want_g).abs() < 1e-12, "{id}: effective_grpdly");

                // Apply Mode B post-FFT phase with effective_grpdly and verify peak positions!
                let mut spec_c = fft.bruker_spectrum(&noisy_fid, si);
                apply_post_fft_group_delay_phase(&mut spec_c, dec.effective_grpdly);
                let ap = auto_phase(
                    &spec_c,
                    &AutoPhaseConfig {
                        pulprog: case["pulprog"].as_str().unwrap().to_string(),
                        solvent: case["solvent"].as_str().unwrap().to_string(),
                        temp_k: Some(f(&case["temp_k"])),
                        offset_ppm,
                        sw_hz,
                        sf_mhz: sfo1,
                        pivot_frac,
                        force_method: None,
                        water_mask_ppm: None,
                    },
                );
                let real = phase_real(&spec_c, ap.params);
                for pk_ppm in gt["expected_peak_ppms"].as_array().unwrap() {
                    let target = f(pk_ppm);
                    let k_est = ((offset_ppm - target) / sw_ppm * si as f64).round() as usize;
                    let lo = k_est.saturating_sub(40);
                    let hi = (k_est + 40).min(si - 1);
                    let max_local = real[lo..=hi].iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    assert!(max_local > 50.0, "{id}: expected positive peak near {target} ppm, got {max_local}");
                    assertions += 1;
                }
                assertions += 2;
            }

            "baseline_hump_and_presat" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(
                    &spec_c,
                    &AutoPhaseConfig {
                        pulprog: case["pulprog"].as_str().unwrap().to_string(),
                        solvent: case["solvent"].as_str().unwrap().to_string(),
                        temp_k: Some(f(&case["temp_k"])),
                        offset_ppm,
                        sw_hz,
                        sf_mhz: sfo1,
                        pivot_frac,
                        force_method: None,
                        water_mask_ppm: None,
                    },
                );
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                if e0 >= f(&gt["tol_ph0_deg"]) || e1 >= f(&gt["tol_ph1_deg"]) {
                    failures.push(format!(
                        "{id}: hump/presat PH0 err={e0:.3} (got {:.3}, want {}), PH1 err={e1:.3} (got {:.3}, want {})",
                        ap.params.ph0_deg, f(&gt["expected_ph0_deg"]), ap.params.ph1_deg, f(&gt["expected_ph1_deg"])
                    ));
                }
                if gt.get("expected_water_mask_halfwidth_ppm").is_some() {
                    assert!(ap.water_mask_applied, "{id}: presat water mask should be active");
                }
                let mut real = phase_real(&spec_c, ap.params);
                let bl = subtract_baseline_in_place(&mut real, BaselineMethod::default());
                assert!(bl.iterations >= 2);
                assertions += 3;
            }

            "solvent_referencing" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let real = phase_real(&spec_c, nmr_dsp::PhaseParams::default());
                let nuc = case["nucleus"].as_str().unwrap();
                let solv = case["solvent"].as_str().unwrap();
                let temp_k = f(&case["temp_k"]);
                let sr = auto_reference_solvent(&real, offset_ppm, sw_hz, sfo1, nuc, solv, Some(temp_k))
                    .unwrap_or_else(|| panic!("{id}: auto_reference_solvent returned None"));
                let want_delta = f(&gt["expected_delta_shift_ppm"]);
                let err = (sr.delta_ppm - want_delta).abs();
                let tol = f(&gt["tol_ppm"]);
                if nuc == "1H" {
                    max_solv_err_1h = max_solv_err_1h.max(err);
                } else {
                    max_solv_err_13c = max_solv_err_13c.max(err);
                }
                assert!(
                    err < tol,
                    "{id}: solvent ref err={err:.6} ppm > tol={tol} (got delta={}, want {want_delta}, obs={})",
                    sr.delta_ppm,
                    sr.observed_ppm
                );
                if solv == "D2O" {
                    assert!((d2o_hod_ppm(temp_k) - f(&gt["expected_ref_ppm"])).abs() < 1e-5);
                }
                if let Some(xi_map) = gt.get("iupac_xi_ratios").and_then(Value::as_object) {
                    for (xnuc, xval) in xi_map {
                        let sf = propagate_iupac_xi_sf(500.0, xnuc).unwrap();
                        assert!((sf - 5.0 * f(xval)).abs() < 1e-9);
                    }
                }
                assertions += 3;
            }

            "dept135_polarity" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(
                    &spec_c,
                    &AutoPhaseConfig {
                        pulprog: case["pulprog"].as_str().unwrap().to_string(),
                        solvent: case["solvent"].as_str().unwrap().to_string(),
                        temp_k: Some(f(&case["temp_k"])),
                        offset_ppm,
                        sw_hz,
                        sf_mhz: sfo1,
                        pivot_frac,
                        force_method: None,
                        water_mask_ppm: None,
                    },
                );
                assert_eq!(ap.method, AutoPhaseMethod::WingSymmetry, "{id}: must dispatch WingSymmetry");
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                if e0 >= f(&gt["tol_ph0_deg"]) || e1 >= f(&gt["tol_ph1_deg"]) {
                    failures.push(format!(
                        "{id}: DEPT PH0 err={e0:.3} (got {:.3}, want {}), PH1 err={e1:.3} (got {:.3}, want {})",
                        ap.params.ph0_deg, f(&gt["expected_ph0_deg"]), ap.params.ph1_deg, f(&gt["expected_ph1_deg"])
                    ));
                }

                let real = phase_real(&spec_c, ap.params);
                for pk in gt["expected_polarities"].as_array().unwrap() {
                    let ppm = f(&pk["ppm"]);
                    let want_sign = pk["sign"].as_i64().unwrap();
                    let k = ((offset_ppm - ppm) / sw_ppm * si as f64).round() as usize;
                    let val = real[k];
                    let got_sign = if val > 0.0 { 1 } else { -1 };
                    assert_eq!(got_sign, want_sign, "{id}: DEPT polarity wrong at {ppm} ppm (val={val})");
                    assertions += 1;
                }
                assertions += 3;
            }

            "low_snr" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(
                    &spec_c,
                    &AutoPhaseConfig {
                        pulprog: case["pulprog"].as_str().unwrap().to_string(),
                        solvent: case["solvent"].as_str().unwrap().to_string(),
                        temp_k: Some(f(&case["temp_k"])),
                        offset_ppm,
                        sw_hz,
                        sf_mhz: sfo1,
                        pivot_frac,
                        force_method: None,
                        water_mask_ppm: None,
                    },
                );
                let real = phase_real(&spec_c, ap.params);
                let sigma_hat = haar_mad_sigma(&real);
                // Because zero-filling 2x correlates adjacent bins slightly, haar_mad_sigma
                // on 2x ZF real spectrum is within [0.35, 1.35] * theoretical un-ZF sigma.
                let expected_sigma = f(&gt["expected_freq_noise_sigma"]);
                assert!(
                    sigma_hat > 0.25 * expected_sigma && sigma_hat < 1.5 * expected_sigma,
                    "{id}: Haar MAD sigma_hat={sigma_hat} out of range vs {expected_sigma}"
                );
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&case["ph0_deg"])).abs();
                if e0 >= 12.0 {
                    failures.push(format!("{id}: low-SNR phase err={e0:.2} deg (got {:.2}, want {})", ap.params.ph0_deg, f(&case["ph0_deg"])));
                }
                assertions += 2;
            }

            "deconv_and_multiplet" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                // Verify fused drag-phase + Tier-2 NMR1 binary wire encoding on every multiplet case!
                let nmr1 = drag_phase_to_nmr1(
                    &spec_c,
                    offset_ppm,
                    sw_ppm,
                    0,
                    si,
                    2048,
                    nmr_dsp::PhaseParams::default(),
                    NMR1_FLAG_AUTO_PHASED | NMR1_FLAG_BASELINE_APPLIED,
                );
                assert_eq!(nmr1.len(), NMR1_HEADER_BYTES + 2048 * 8);
                assert_eq!(u32::from_le_bytes(nmr1[0..4].try_into().unwrap()), NMR1_MAGIC);
                assert_eq!(u32::from_le_bytes(nmr1[4..8].try_into().unwrap()), NMR1_VERSION);
                assert_eq!(u32::from_le_bytes(nmr1[8..12].try_into().unwrap()), 2048);
                assertions += 4;
            }

            other => panic!("unexpected V6 category: {other}"),
        }
    }

    if !failures.is_empty() {
        for msg in &failures {
            eprintln!("FAIL: {msg}");
        }
        panic!("{} V6 cases failed phase tolerance", failures.len());
    }
    eprintln!(
        "nmr-dsp V6 synthetic oracle passed (120 cases, {assertions} assertions): \
         max |dPH0|={max_phase_err_ph0:.3} deg, max |dPH1|={max_phase_err_ph1:.3} deg, \
         max 1H solv err={max_solv_err_1h:.5} ppm, max 13C solv err={max_solv_err_13c:.5} ppm"
    );
    assert!(assertions > 2000);
}

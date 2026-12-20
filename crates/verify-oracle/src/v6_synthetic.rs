//! V6 Synthetic Ground-Truth 1D NMR Oracle Suite (120 analytical cases).

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::path::Path;

use nmr_dsp::{
    AutoPhaseConfig, AutoPhaseMethod, BaselineMethod, FftCache, NMR1_FLAG_AUTO_PHASED,
    NMR1_FLAG_BASELINE_APPLIED, NMR1_HEADER_BYTES, NMR1_MAGIC, NMR1_VERSION, PhaseParams,
    analyze_digital_filter_raw, angle_diff_deg, apply_post_fft_group_delay_phase, auto_phase,
    auto_reference_solvent, d2o_hod_ppm, drag_phase_to_nmr1, haar_mad_sigma, phase_real,
    propagate_iupac_xi_sf, subtract_baseline_in_place,
};
use num_complex::Complex64;
use serde_json::Value;

use crate::{OracleError, SuiteReport};

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("expected f64: {v}"))
}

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

/// Run the full 120-case V6 synthetic 1D NMR oracle suite.
///
/// # Errors
/// Returns [`OracleError`] on missing files or malformed JSON.
#[allow(clippy::too_many_lines)]
pub fn run_v6_synthetic_nmr(oracle_root: &Path) -> Result<SuiteReport, OracleError> {
    let path = oracle_root.join("golden/v6_synthetic_spec.json");
    let raw = std::fs::read_to_string(&path).map_err(|e| OracleError::Io { path, source: e })?;
    let spec: Value = serde_json::from_str(&raw)?;
    let cases = spec["cases"]
        .as_array()
        .ok_or_else(|| OracleError::Schema("v6 missing cases array".into()))?;

    let mut fft = FftCache::new();
    let mut assertions = 0usize;
    let mut failures: Vec<String> = Vec::new();
    let mut max_ph0_err = 0.0_f64;
    let mut max_ph1_err = 0.0_f64;
    let mut max_1h_ref_err = 0.0_f64;
    let mut max_13c_ref_err = 0.0_f64;

    for case in cases {
        let id = case["id"].as_str().unwrap_or("?");
        let cat = case["category"].as_str().unwrap_or("?");
        let (clean_fid, noisy_fid) = synthesize_case(case);

        let cp = &case["reference_checkpoints"];
        let clean_l2 = clean_fid.iter().map(Complex64::norm_sqr).sum::<f64>().sqrt();
        let want_l2 = f(&cp["clean_fid_l2_norm"]);
        if (clean_l2 - want_l2).abs() / want_l2.max(1.0) >= 1e-11 {
            failures.push(format!("{id}: clean FID L2 mismatch"));
        }
        for h in cp["fid_head_checkpoints"].as_array().unwrap() {
            let idx = h["idx"].as_u64().unwrap() as usize;
            let want = Complex64::new(f(&h["re"]), f(&h["im"]));
            if (clean_fid[idx] - want).norm() > 1e-10 * want_l2.max(1.0) {
                failures.push(format!("{id}: fid checkpoint[{idx}] mismatch"));
            }
            assertions += 2;
        }
        assertions += 1;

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

        let cfg = AutoPhaseConfig {
            pulprog: case["pulprog"].as_str().unwrap().to_string(),
            solvent: case["solvent"].as_str().unwrap().to_string(),
            temp_k: Some(f(&case["temp_k"])),
            offset_ppm,
            sw_hz,
            sf_mhz: sfo1,
            pivot_frac,
            force_method: None,
            water_mask_ppm: None,
        };

        match cat {
            "phase_recovery" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(&spec_c, &cfg);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                max_ph0_err = max_ph0_err.max(e0);
                max_ph1_err = max_ph1_err.max(e1);
                if ap.method != AutoPhaseMethod::HighPassAcme
                    || e0 >= f(&gt["tol_ph0_deg"])
                    || e1 >= f(&gt["tol_ph1_deg"])
                {
                    failures.push(format!("{id}: phase recovery e0={e0:.3} e1={e1:.3}"));
                }
                assertions += 3;
            }
            "grpdly_baseopt_trap" => {
                let dec = analyze_digital_filter_raw(digmod, grpdly, digmod == 0, &noisy_fid);
                if dec.baseopt_already_shifted != gt["expected_baseopt_already_shifted"].as_bool().unwrap()
                    || (dec.effective_grpdly - f(&gt["expected_effective_grpdly"])).abs() >= 1e-12
                {
                    failures.push(format!("{id}: baseopt/grpdly guard mismatch"));
                }
                let mut spec_c = fft.bruker_spectrum(&noisy_fid, si);
                apply_post_fft_group_delay_phase(&mut spec_c, dec.effective_grpdly);
                let ap = auto_phase(&spec_c, &cfg);
                let real = phase_real(&spec_c, ap.params);
                for pk_ppm in gt["expected_peak_ppms"].as_array().unwrap() {
                    let target = f(pk_ppm);
                    let k_est = ((offset_ppm - target) / sw_ppm * si as f64).round() as usize;
                    let lo = k_est.saturating_sub(40);
                    let hi = (k_est + 40).min(si - 1);
                    let mx = real[lo..=hi].iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    if mx <= 50.0 {
                        failures.push(format!("{id}: missing positive peak at {target} ppm"));
                    }
                    assertions += 1;
                }
                assertions += 2;
            }
            "baseline_hump_and_presat" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(&spec_c, &cfg);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                if e0 >= f(&gt["tol_ph0_deg"]) || e1 >= f(&gt["tol_ph1_deg"]) {
                    failures.push(format!("{id}: hump/presat e0={e0:.3} e1={e1:.3}"));
                }
                if gt.get("expected_water_mask_halfwidth_ppm").is_some() && !ap.water_mask_applied {
                    failures.push(format!("{id}: expected presat water mask active"));
                }
                let mut real = phase_real(&spec_c, ap.params);
                let bl = subtract_baseline_in_place(&mut real, BaselineMethod::default());
                if bl.iterations < 2 {
                    failures.push(format!("{id}: arPLS iterations < 2"));
                }
                assertions += 3;
            }
            "solvent_referencing" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let real = phase_real(&spec_c, PhaseParams::default());
                let nuc = case["nucleus"].as_str().unwrap();
                let solv = case["solvent"].as_str().unwrap();
                let temp_k = f(&case["temp_k"]);
                if let Some(sr) = auto_reference_solvent(&real, offset_ppm, sw_hz, sfo1, nuc, solv, Some(temp_k)) {
                    let err = (sr.delta_ppm - f(&gt["expected_delta_shift_ppm"])).abs();
                    if nuc == "1H" {
                        max_1h_ref_err = max_1h_ref_err.max(err);
                    } else {
                        max_13c_ref_err = max_13c_ref_err.max(err);
                    }
                    if err >= f(&gt["tol_ppm"]) {
                        failures.push(format!("{id}: solvent ref err={err:.5} ppm"));
                    }
                    if solv == "D2O" && (d2o_hod_ppm(temp_k) - f(&gt["expected_ref_ppm"])).abs() >= 1e-5 {
                        failures.push(format!("{id}: D2O(T) mismatch"));
                    }
                    if let Some(xi_map) = gt.get("iupac_xi_ratios").and_then(Value::as_object) {
                        for (xnuc, xval) in xi_map {
                            let sf = propagate_iupac_xi_sf(500.0, xnuc).unwrap_or(0.0);
                            if (sf - 5.0 * f(xval)).abs() >= 1e-9 {
                                failures.push(format!("{id}: IUPAC Xi mismatch for {xnuc}"));
                            }
                        }
                    }
                } else {
                    failures.push(format!("{id}: auto_reference_solvent returned None"));
                }
                assertions += 3;
            }
            "dept135_polarity" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(&spec_c, &cfg);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                if ap.method != AutoPhaseMethod::WingSymmetry
                    || e0 >= f(&gt["tol_ph0_deg"])
                    || e1 >= f(&gt["tol_ph1_deg"])
                {
                    failures.push(format!("{id}: DEPT phase e0={e0:.3} e1={e1:.3}"));
                }
                let real = phase_real(&spec_c, ap.params);
                for pk in gt["expected_polarities"].as_array().unwrap() {
                    let ppm = f(&pk["ppm"]);
                    let want = pk["sign"].as_i64().unwrap();
                    let k = ((offset_ppm - ppm) / sw_ppm * si as f64).round() as usize;
                    let got = if real[k] > 0.0 { 1 } else { -1 };
                    if got != want {
                        failures.push(format!("{id}: DEPT polarity mismatch at {ppm} ppm"));
                    }
                    assertions += 1;
                }
                assertions += 3;
            }
            "low_snr" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let ap = auto_phase(&spec_c, &cfg);
                let real = phase_real(&spec_c, ap.params);
                let sig = haar_mad_sigma(&real);
                let want_sig = f(&gt["expected_freq_noise_sigma"]);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&case["ph0_deg"])).abs();
                if sig <= 0.25 * want_sig || sig >= 1.5 * want_sig || e0 >= 12.0 {
                    failures.push(format!("{id}: low-SNR sig={sig:.2} vs {want_sig:.2}, e0={e0:.2}"));
                }
                assertions += 2;
            }
            "deconv_and_multiplet" => {
                let spec_c = fft.bruker_spectrum(&noisy_fid, si);
                let nmr1 = drag_phase_to_nmr1(
                    &spec_c,
                    offset_ppm,
                    sw_ppm,
                    0,
                    si,
                    2048,
                    PhaseParams::default(),
                    NMR1_FLAG_AUTO_PHASED | NMR1_FLAG_BASELINE_APPLIED,
                );
                if nmr1.len() != NMR1_HEADER_BYTES + 2048 * 8
                    || u32::from_le_bytes(nmr1[0..4].try_into().unwrap()) != NMR1_MAGIC
                    || u32::from_le_bytes(nmr1[4..8].try_into().unwrap()) != NMR1_VERSION
                {
                    failures.push(format!("{id}: NMR1 wire encoding mismatch"));
                }
                assertions += 4;
            }
            other => failures.push(format!("{id}: unknown category {other}")),
        }
    }

    let mut metrics = BTreeMap::new();
    metrics.insert("cases_tested".into(), cases.len().to_string());
    metrics.insert("max_phase_err_ph0_deg".into(), format!("{max_ph0_err:.3}"));
    metrics.insert("max_phase_err_ph1_deg".into(), format!("{max_ph1_err:.3}"));
    metrics.insert("max_1h_solvent_err_ppm".into(), format!("{max_1h_ref_err:.5}"));
    metrics.insert("max_13c_solvent_err_ppm".into(), format!("{max_13c_ref_err:.5}"));

    Ok(SuiteReport {
        suite: "V6_synthetic_1d_nmr".into(),
        passed: failures.is_empty(),
        assertions,
        failures,
        metrics,
    })
}

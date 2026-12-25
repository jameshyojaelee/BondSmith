use num_complex::Complex64;
use nmr_dsp::{
    Apodization, DspRecipe1D, IntegralRegion1D, MAX_FINITE_SNR, Multiplet1D, MultipletConfig,
    MultipletQcCode, MultipletQcSeverity, PhaseParams, Pipeline1D, analyze_multiplets,
    apply_apodization, audit_integral_regions_qc, audit_multiplet_qc, is_phase_edited_pulprog,
    pick_peaks_1d,
};
use spectra_io::{AcquisitionParams, Bruker1D, ParamSet, RawDigests};

fn make_synthetic_bruker_1d(fid: Vec<Complex64>) -> Bruker1D {
    let acqus_txt = format!(
        "##$TD= {}\n\
         ##$DTYPA= 2\n\
         ##$BYTORDA= 0\n\
         ##$NC= 0\n\
         ##$SW= 12.0\n\
         ##$SW_h= 6000.0\n\
         ##$SFO1= 500.0\n\
         ##$BF1= 500.0\n\
         ##$O1= 2500.0\n\
         ##$DIGMOD= 0\n\
         ##$NUC1= <1H>\n\
         ##$SOLVENT= <CDCl3>\n\
         ##$PULPROG= <zg30>\n\
         ##END=\n",
        fid.len() * 2
    );
    let raw = ParamSet::parse(&acqus_txt);
    let acqus = AcquisitionParams::from_params(&raw).unwrap();
    let digests = RawDigests::compute(b"synthetic-fid", acqus_txt.as_bytes());
    Bruker1D::from_in_memory(
        std::path::PathBuf::from("synthetic"),
        acqus,
        raw,
        fid,
        digests,
    )
}

fn synthetic_lorentzian_spectrum(
    n: usize,
    offset_ppm: f64,
    sw_ppm: f64,
    peaks: &[(f64, f64, f64)], // (center_ppm, height, hwhm_ppm)
) -> Vec<f64> {
    (0..n)
        .map(|k| {
            let ppm = offset_ppm - (k as f64 / n as f64) * sw_ppm;
            let mut y = 0.0;
            for &(c, h, w) in peaks {
                let d = (ppm - c) / w;
                y += h / (1.0 + d * d);
            }
            y
        })
        .collect()
}

#[test]
fn p1_bs_2_pipeline_validates_non_finite_recipe_floats_and_gm_apodization_never_overflows() {
    let fid: Vec<Complex64> = (0..64)
        .map(|k| Complex64::new((-0.05 * k as f64).exp(), 0.0))
        .collect();
    let exp = make_synthetic_bruker_1d(fid.clone());
    let mut pipe = Pipeline1D::new();

    // Baseline clean recipe succeeds
    let base_recipe = DspRecipe1D::for_experiment(&exp);
    assert!(pipe.process_bruker(&exp, &base_recipe).is_ok());

    // 1. Non-finite or out-of-range `fcor`
    for bad_fcor in [f64::NAN, f64::INFINITY, -0.1, 2.5] {
        let mut r = base_recipe.clone();
        r.fcor = Some(bad_fcor);
        assert!(pipe.process_bruker(&exp, &r).is_err(), "fcor={bad_fcor} must fail");
    }

    // 2. Non-finite `manual_shift_delta_ppm`
    for bad_shift in [f64::NAN, f64::NEG_INFINITY] {
        let mut r = base_recipe.clone();
        r.manual_shift_delta_ppm = bad_shift;
        assert!(pipe.process_bruker(&exp, &r).is_err());
    }

    // 3. Non-finite or out-of-range `manual_phase`
    for bad_phase in [
        PhaseParams { ph0_deg: f64::NAN, ph1_deg: 0.0, pivot_frac: 0.5 },
        PhaseParams { ph0_deg: 0.0, ph1_deg: f64::INFINITY, pivot_frac: 0.5 },
        PhaseParams { ph0_deg: 0.0, ph1_deg: 0.0, pivot_frac: 1.5 },
    ] {
        let mut r = base_recipe.clone();
        r.manual_phase = Some(bad_phase);
        assert!(pipe.process_bruker(&exp, &r).is_err());
    }

    // 4. Non-finite / out-of-range apodization parameters
    for bad_apod in [
        Apodization::Em { lb_hz: f64::NAN },
        Apodization::Gm { lb_hz: -1.0, gb: f64::NAN },
        Apodization::Gm { lb_hz: -1.0, gb: 1.5 },
        Apodization::Sine { ssb: f64::INFINITY },
    ] {
        let mut r = base_recipe.clone();
        r.apodization = bad_apod;
        assert!(pipe.process_bruker(&exp, &r).is_err());
    }

    // 5. Extreme GM parameters producing `inf - inf = NaN` in `a*t - b*t*t` MUST NOT blow up to exp(700)!
    let mut work = fid.clone();
    apply_apodization(
        &mut work,
        1e-6,
        Apodization::Gm {
            lb_hz: 1.0e305,
            gb: 1.0e-6,
        },
    );
    assert!(
        work.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
        "Apodization::Gm produced non-finite sample(s)"
    );

    // 6. In-memory FID containing NaN MUST also be rejected by `Pipeline1D::process_bruker`!
    let mut nan_fid = fid;
    nan_fid[3] = Complex64::new(f64::NAN, 0.0);
    let nan_exp = make_synthetic_bruker_1d(nan_fid);
    assert!(pipe.process_bruker(&nan_exp, &base_recipe).is_err());
}

#[test]
fn p1_bs_4_noiseless_peak_picking_emits_finite_json_serializable_snr() {
    let n = 4096;
    let offset_ppm = 10.0;
    let sw_hz = 5000.0;
    let sf_mhz = 500.0;
    // Completely flat zero baseline outside compact narrow triangle peak -> stride4_mad_sigma == 0.0!
    let mut spec = vec![0.0_f64; n];
    spec[1500] = 25.0;
    spec[1501] = 100.0;
    spec[1502] = 25.0;

    let peaks = pick_peaks_1d(
        &spec,
        offset_ppm,
        sw_hz,
        sf_mhz,
        "CDCl3",
        &MultipletConfig::default(),
    );
    assert_eq!(peaks.len(), 1);
    assert!(peaks[0].snr.is_finite(), "Peak1D::snr must be finite, got {}", peaks[0].snr);
    assert!((peaks[0].snr - MAX_FINITE_SNR).abs() < 1.0);

    let json = serde_json::to_string(&peaks).expect("serialize Peak1D");
    assert!(!json.contains("null"), "SNR serialized to null: {json}");
    let roundtrip: Vec<nmr_dsp::Peak1D> = serde_json::from_str(&json).expect("deserialize Peak1D");
    assert_eq!(roundtrip.len(), 1);
}

#[test]
fn p2_bs_3_is_phase_edited_pulprog_excludes_adapt_and_capt_false_positives() {
    for genuine in ["apt", "<apt>", "crapt", "jmod", "dept135", "deptq", "zg_apt", "c13apt"] {
        assert!(
            is_phase_edited_pulprog(genuine),
            "expected `{genuine}` to be recognized as phase-edited"
        );
    }
    for non_edited in ["zg30", "zg_adapt", "adapt_1h", "capt", "dept45", "dept90"] {
        assert!(
            !is_phase_edited_pulprog(non_edited),
            "expected `{non_edited}` NOT to match phase-edited heuristic"
        );
    }
}

#[test]
fn feature_nmr_multiplet_overlap_baseline_roll_and_invalid_integral_qc() {
    let n = 8192;
    let offset_ppm = 10.0;
    let sw_ppm = 10.0;
    let sf_mhz = 500.0;
    let sw_hz = sw_ppm * sf_mhz;

    // 1. Clean well-separated 1H spectrum (peaks at 7.50 ppm and 2.20 ppm) -> status == "pass"
    let clean_spec = synthetic_lorentzian_spectrum(
        n,
        offset_ppm,
        sw_ppm,
        &[(7.50, 100.0, 0.002), (2.20, 150.0, 0.002)],
    );
    let cfg = MultipletConfig::default();
    let clean_mults = analyze_multiplets(&clean_spec, offset_ppm, sw_hz, sf_mhz, "D2O", &cfg);
    assert_eq!(clean_mults.len(), 2);
    let clean_qc = audit_multiplet_qc(&clean_spec, offset_ppm, sw_hz, sf_mhz, &clean_mults, false);
    assert_eq!(clean_qc.status, "pass", "expected clean pass, got {clean_qc:?}");
    assert!(clean_qc.issues.is_empty());

    // 2. Overlapping integration windows -> MultipletQcCode::RegionOverlap
    let overlapping_regions = vec![
        IntegralRegion1D {
            k_start: 1900,
            k_end: 2100,
            ppm_high: 7.68,
            ppm_low: 7.43,
            raw_area: 2.0,
            normalized_h: Some(2.0),
        },
        IntegralRegion1D {
            k_start: 2020,
            k_end: 2220,
            ppm_high: 7.53,
            ppm_low: 7.29,
            raw_area: 2.0,
            normalized_h: Some(2.0),
        },
    ];
    let overlap_qc = audit_integral_regions_qc(
        &clean_spec,
        offset_ppm,
        sw_hz,
        sf_mhz,
        &overlapping_regions,
        false,
    );
    assert_ne!(overlap_qc.status, "pass");
    assert_eq!(overlap_qc.overlapping_pairs, 1);
    assert!(
        overlap_qc
            .issues
            .iter()
            .any(|i| i.code == MultipletQcCode::RegionOverlap)
    );

    // 3. Two closely spaced broad singlets separated by > max_cluster_hz (25 Hz = 0.05 ppm at 500 MHz)
    // with broad HWHM = 0.025 ppm -> elevated unresolved saddle between M1 and M2!
    let saddle_spec = synthetic_lorentzian_spectrum(
        n,
        offset_ppm,
        sw_ppm,
        &[(4.05, 100.0, 0.025), (4.00, 100.0, 0.025)],
    );
    let saddle_mults = analyze_multiplets(&saddle_spec, offset_ppm, sw_hz, sf_mhz, "D2O", &cfg);
    assert_eq!(saddle_mults.len(), 2);
    let saddle_qc =
        audit_multiplet_qc(&saddle_spec, offset_ppm, sw_hz, sf_mhz, &saddle_mults, false);
    assert!(
        saddle_qc.overlapping_pairs >= 1,
        "expected unresolved valley saddle warning, got {saddle_qc:?}"
    );
    assert!(saddle_qc.max_saddle_overlap_ratio >= 0.18);

    // 4. Severe local baseline roll / linear tilt beneath an integrated region -> BaselineRoll
    let mut rolled_spec = clean_spec.clone();
    for (k, y) in rolled_spec.iter_mut().enumerate() {
        let u = k as f64 / n as f64;
        // Steep rolling hump + linear ramp across 7.5 ppm region
        *y += 45.0 * (1.0 - u) + 25.0 * (u * 12.0).sin();
    }
    let roll_regions = vec![IntegralRegion1D {
        k_start: 1950,
        k_end: 2150,
        ppm_high: 7.62,
        ppm_low: 7.37,
        raw_area: 10.0,
        normalized_h: Some(1.0),
    }];
    let roll_qc = audit_integral_regions_qc(
        &rolled_spec,
        offset_ppm,
        sw_hz,
        sf_mhz,
        &roll_regions,
        false,
    );
    assert!(
        roll_qc.baseline_roll_regions >= 1,
        "expected BaselineRoll issue, got {roll_qc:?}"
    );
    assert!(
        roll_qc
            .issues
            .iter()
            .any(|i| i.code == MultipletQcCode::BaselineRoll)
    );

    // 5. Negative integral in absorption mode -> InvalidIntegralRatio (Error / "fail"),
    // whereas inverted CH2 multiplet in phase_edited DEPT-135 mode is allowed!
    let neg_mult = vec![Multiplet1D {
        id: "M1".to_string(),
        k_start: 0,
        k_end: 0,
        ppm_center: 3.50,
        ppm_high: 3.55,
        ppm_low: 3.45,
        raw_area: -1.5,
        normalized_h: None,
        lines_hz: vec![1750.0],
        multiplicity: "s".to_string(),
        j_hz: vec![],
    }];
    let neg_abs_qc = audit_multiplet_qc(&[], 0.0, 0.0, 0.0, &neg_mult, false);
    assert_eq!(neg_abs_qc.status, "fail");
    assert_eq!(neg_abs_qc.invalid_integral_regions, 1);
    assert_eq!(neg_abs_qc.issues[0].severity, MultipletQcSeverity::Error);

    let dept_ok_qc = audit_multiplet_qc(&[], 0.0, 0.0, 0.0, &neg_mult, true);
    assert_eq!(dept_ok_qc.status, "pass");
}

//! Integration tests for Fulmer (2010) trace-impurity detection (`impurities`),
//! extended IUPAC 2001 `Xi` referencing (`reference`), and full heteronuclear 1D NMR
//! configuration, clustering, and experimental formatting (`heteronuclei`).

use nmr_dsp::heteronuclei::{
    NucleusSpec, TypicalJWindow, analyze_heteronuclear_multiplets, classify_heteronuclear_multiplet,
    format_heteronuclear_experimental, iupac_indirect_reference_sf, normalize_nucleus,
    nucleus_multiplet_config, nucleus_spec, supported_nuclei,
};
use nmr_dsp::impurities::{
    ImpurityMatch, ImpurityPeakRef, detect_trace_impurities, fulmer_impurities_for_solvent_name,
    fulmer_impurity_table, impurity_exclusion_windows, impurity_exclusion_windows_with_options,
    supported_impurity_compounds, supported_impurity_solvents,
};
use nmr_dsp::multiplet::{ExperimentalStyle, Multiplet1D, Peak1D, analyze_multiplets};
use nmr_dsp::reference::{
    IUPAC_XI_2H, IUPAC_XI_7LI, IUPAC_XI_11B, IUPAC_XI_15N, IUPAC_XI_19F, IUPAC_XI_29SI,
    IUPAC_XI_31P, Solvent, iupac_xi_ratio, propagate_iupac_xi_sf,
};

fn mk_peak(index: usize, ppm: f64, sf_mhz: f64, intensity: f64) -> Peak1D {
    Peak1D {
        index,
        ppm,
        hz_unrounded: ppm * sf_mhz,
        intensity,
        snr: 120.0,
    }
}

fn synth_lorentzian_spectrum(
    n: usize,
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    lines: &[(f64, f64, f64)], // (ppm, height, fwhm_hz)
) -> Vec<f64> {
    let sw_ppm = sw_hz / sf_mhz;
    let ppm_per_bin = sw_ppm / n as f64;
    let hz_per_bin = sw_hz / n as f64;
    let mut spec = vec![0.0_f64; n];
    for &(ppm, height, fwhm_hz) in lines {
        let center_k = (offset_ppm - ppm) / ppm_per_bin;
        let gamma_bins = (0.5 * fwhm_hz) / hz_per_bin;
        for (k, dst) in spec.iter_mut().enumerate() {
            let x = (k as f64 - center_k) / gamma_bins;
            *dst += height / (1.0 + x * x);
        }
    }
    spec
}

#[test]
fn fulmer_library_covers_all_10_solvents_and_22_ubiquitous_impurities() {
    let solvents = supported_impurity_solvents();
    assert_eq!(solvents.len(), 10);
    for expected in [
        Solvent::CdCl3,
        Solvent::DmsoD6,
        Solvent::Cd3Od,
        Solvent::D2O,
        Solvent::AcetoneD6,
        Solvent::Cd3Cn,
        Solvent::C6D6,
        Solvent::Cd2Cl2,
        Solvent::ThfD8,
        Solvent::TolueneD8,
    ] {
        assert!(solvents.contains(&expected), "missing solvent {expected:?}");
        assert!(
            !fulmer_impurity_table(expected, "1H").is_empty(),
            "empty 1H table for {expected:?}"
        );
        assert!(
            !fulmer_impurity_table(expected, "13C").is_empty(),
            "empty 13C table for {expected:?}"
        );
    }

    let compounds = supported_impurity_compounds();
    assert!(
        compounds.len() >= 20,
        "expected >= 20 impurities, got {}",
        compounds.len()
    );
    let cdcl3_refs = fulmer_impurities_for_solvent_name("CDCl3", "1H");
    for required_short in [
        "H2O",
        "EtOAc",
        "DCM",
        "Et2O",
        "THF",
        "n-hexane",
        "Toluene",
        "Acetone",
        "MeCN",
        "DMF",
        "DMSO",
        "MeOH",
        "EtOH",
        "iPrOH",
        "CHCl3",
        "AcOH",
        "Et3N",
        "H grease",
        "Silicone grease",
        "BHT",
        "1,4-Dioxane",
        "Pyridine",
    ] {
        assert!(
            cdcl3_refs.iter().any(|r| r.short_name == required_short),
            "missing impurity {required_short} in CDCl3 1H table"
        );
    }

    // Spot-check canonical Fulmer (2010) CDCl3 shifts for H grease and Silicone grease.
    let h_grease: Vec<f64> = cdcl3_refs
        .iter()
        .filter(|r| r.short_name == "H grease")
        .map(|r| r.shift_ppm)
        .collect();
    assert!(h_grease.contains(&1.26) && h_grease.contains(&0.86));
    let sil_grease: Vec<f64> = cdcl3_refs
        .iter()
        .filter(|r| r.short_name == "Silicone grease")
        .map(|r| r.shift_ppm)
        .collect();
    assert_eq!(sil_grease, vec![0.07]);
}

#[test]
fn detect_etoac_dcm_and_silicone_grease_in_cdcl3_with_multi_signal_confirmation() {
    let sf = 500.0;
    // Observed CDCl3 peaks: DCM (5.30), EtOAc (4.12 q, 2.05 s, 1.26 t), Silicone grease (0.07),
    // plus an unrelated analyte singlet at 6.45 ppm.
    let peaks = vec![
        mk_peak(100, 6.45, sf, 120.0),
        mk_peak(200, 5.302, sf, 85.0),
        mk_peak(300, 4.121, sf, 60.0),
        mk_peak(400, 2.049, sf, 90.0),
        mk_peak(500, 1.258, sf, 95.0),
        mk_peak(600, 0.071, sf, 110.0),
    ];

    let matches = detect_trace_impurities(&peaks, "CDCl3", "1H", 0.03);
    assert!(!matches.is_empty());

    let etoac = matches
        .iter()
        .find(|m| m.short_name == "EtOAc")
        .expect("EtOAc must be detected in CDCl3");
    let dcm = matches
        .iter()
        .find(|m| m.short_name == "DCM")
        .expect("DCM must be detected in CDCl3");
    let silicone = matches
        .iter()
        .find(|m| m.short_name == "Silicone grease")
        .expect("Silicone grease must be detected in CDCl3");

    // All 3 EtOAc peaks matched -> full multi-signal confirmation.
    assert_eq!(etoac.matched_signal_count, 3);
    assert_eq!(etoac.expected_signal_count, 3);
    assert!((etoac.coverage - 1.0).abs() < 1e-12);
    assert!(etoac.multi_signal_confirmed);
    assert!(
        etoac.confidence > 0.90,
        "3/3 EtOAc confidence should exceed 0.90, got {}",
        etoac.confidence
    );

    // Multi-signal EtOAc outranks both single-signal compounds AND single-peak coincidences.
    assert!(
        etoac.confidence > dcm.confidence,
        "multi-signal EtOAc ({}) must outrank single-signal DCM ({})",
        etoac.confidence,
        dcm.confidence
    );
    assert!(
        etoac.confidence > silicone.confidence,
        "multi-signal EtOAc ({}) must outrank single-signal silicone grease ({})",
        etoac.confidence,
        silicone.confidence
    );
    assert_eq!(matches[0].short_name, "EtOAc");

    // Single-peak coincidence check: compare against a spectrum with ONLY the 1.26 ppm peak
    // (1/3 of EtOAc, 1/2 of H grease).
    let single_peak_only = vec![mk_peak(500, 1.260, sf, 95.0)];
    let coincidence_matches = detect_trace_impurities(&single_peak_only, "CDCl3", "1H", 0.03);
    let etoac_coincidence = coincidence_matches
        .iter()
        .find(|m| m.short_name == "EtOAc")
        .expect("single-peak EtOAc coincidence should still be scored");
    assert_eq!(etoac_coincidence.matched_signal_count, 1);
    assert!(!etoac_coincidence.multi_signal_confirmed);
    assert!(
        etoac.confidence > etoac_coincidence.confidence + 0.50,
        "confirmed 3/3 EtOAc ({}) must vastly outscore 1/3 coincidence ({})",
        etoac.confidence,
        etoac_coincidence.confidence
    );

    // Exclusion windows cover EtOAc (4.12, 2.05, 1.26), DCM (5.30), silicone grease (0.07),
    // and do NOT cover the unrelated analyte at 6.45 ppm.
    let windows = impurity_exclusion_windows(&matches);
    assert_eq!(windows.len(), 5, "expected 5 merged exclusion windows, got {windows:?}");
    let in_win = |ppm: f64| windows.iter().any(|&(lo, hi)| ppm >= lo && ppm <= hi);
    assert!(in_win(5.302));
    assert!(in_win(4.121));
    assert!(in_win(2.049));
    assert!(in_win(1.258));
    assert!(in_win(0.071));
    assert!(!in_win(6.45), "analyte at 6.45 ppm must not be excluded");

    // Unconfirmed single-peak coincidence alone should not generate default exclusion windows.
    assert!(
        impurity_exclusion_windows(&coincidence_matches).is_empty(),
        "1-of-N coincidence alone should not mask analyte peaks by default"
    );
    assert!(
        !impurity_exclusion_windows_with_options(&coincidence_matches, 0.10, Some(0.05)).is_empty()
    );
}

#[test]
fn detect_etoac_dcm_and_silicone_grease_in_dmso_d6_and_13c() {
    let sf_1h = 500.0;
    // DMSO-d6 Fulmer (2010) 1H shifts: DCM 5.76, EtOAc 4.03 / 1.99 / 1.17, Silicone grease -0.06.
    let dmso_peaks = vec![
        mk_peak(100, 5.762, sf_1h, 70.0),
        mk_peak(200, 4.028, sf_1h, 55.0),
        mk_peak(300, 1.991, sf_1h, 80.0),
        mk_peak(400, 1.169, sf_1h, 85.0),
        mk_peak(500, -0.062, sf_1h, 95.0),
    ];

    let matches = detect_trace_impurities(&dmso_peaks, "DMSO-d6", "1H", 0.03);
    let etoac = matches
        .iter()
        .find(|m| m.short_name == "EtOAc")
        .expect("EtOAc must be detected in DMSO-d6");
    let dcm = matches
        .iter()
        .find(|m| m.short_name == "DCM")
        .expect("DCM must be detected in DMSO-d6");
    let silicone = matches
        .iter()
        .find(|m| m.short_name == "Silicone grease")
        .expect("Silicone grease must be detected in DMSO-d6");

    assert_eq!(etoac.solvent, Solvent::DmsoD6);
    assert_eq!(etoac.matched_signal_count, 3);
    assert!(etoac.multi_signal_confirmed);
    assert!(etoac.confidence > dcm.confidence);
    assert!(etoac.confidence > silicone.confidence);

    // Compare against 1-peak coincidence at 1.99 ppm in DMSO-d6.
    let single_hit = detect_trace_impurities(&[mk_peak(300, 1.99, sf_1h, 80.0)], "DMSO-d6", "1H", 0.03);
    let etoac_single = single_hit
        .iter()
        .find(|m| m.short_name == "EtOAc")
        .expect("single-peak EtOAc hit in DMSO-d6");
    assert!(etoac.confidence > etoac_single.confidence + 0.50);

    // 13C EtOAc detection in CDCl3 (171.36, 60.49, 21.04, 14.19 ppm) + DCM (53.52 ppm).
    let sf_13c = 125.76;
    let c13_peaks = vec![
        mk_peak(10, 171.35, sf_13c, 50.0),
        mk_peak(20, 60.50, sf_13c, 75.0),
        mk_peak(30, 53.51, sf_13c, 80.0),
        mk_peak(40, 21.05, sf_13c, 70.0),
        mk_peak(50, 14.20, sf_13c, 72.0),
    ];
    let c13_matches = detect_trace_impurities(&c13_peaks, "CDCl3", "13C{1H}", 0.25);
    let c13_etoac = c13_matches
        .iter()
        .find(|m| m.short_name == "EtOAc")
        .expect("13C EtOAc must be detected in CDCl3");
    assert_eq!(c13_etoac.matched_signal_count, 4);
    assert_eq!(c13_etoac.expected_signal_count, 4);
    assert!(c13_etoac.multi_signal_confirmed);
    assert!(c13_etoac.confidence > 0.95);
    assert!(c13_matches.iter().any(|m| m.short_name == "DCM"));
}

#[test]
fn iupac_xi_indirect_referencing_from_500_mhz_1h_reference() {
    let sf_1h = 500.0;

    // Exact IUPAC 2001 Xi ratios (%)
    assert_eq!(iupac_xi_ratio("19F"), Some(IUPAC_XI_19F));
    assert_eq!(iupac_xi_ratio("31P"), Some(IUPAC_XI_31P));
    assert_eq!(iupac_xi_ratio("11B"), Some(IUPAC_XI_11B));
    assert_eq!(iupac_xi_ratio("15N"), Some(IUPAC_XI_15N));
    assert_eq!(iupac_xi_ratio("29Si"), Some(IUPAC_XI_29SI));
    assert_eq!(iupac_xi_ratio("2H"), Some(IUPAC_XI_2H));
    assert_eq!(iupac_xi_ratio("7Li"), Some(IUPAC_XI_7LI));

    // Propagated frequencies from 500.000000 MHz 1H TMS reference
    let expected = [
        ("19F", "F19", 500.0 * 0.940_940_11),
        ("31P", "P31", 500.0 * 0.404_807_42),
        ("11B", "B11", 500.0 * 0.320_839_74),
        ("15N", "N15", 500.0 * 0.101_329_12),
        ("29Si", "Si29", 500.0 * 0.198_671_87),
        ("2H", "H2", 500.0 * 0.153_506_09),
        ("7Li", "Li7", 500.0 * 0.388_637_97),
    ];

    for (canon, alias, want_mhz) in expected {
        let sf_a = propagate_iupac_xi_sf(sf_1h, canon).expect("canon xi propagation");
        let sf_b = propagate_iupac_xi_sf(sf_1h, alias).expect("alias xi propagation");
        let sf_c = iupac_indirect_reference_sf(sf_1h, alias).expect("heteronuclei xi propagation");
        assert!(
            (sf_a - want_mhz).abs() < 1e-9,
            "{canon}: got {sf_a}, want {want_mhz}"
        );
        assert!((sf_b - want_mhz).abs() < 1e-9);
        assert!((sf_c - want_mhz).abs() < 1e-9);
    }

    // Verify NucleusSpec Unicode labels & IUPAC Xi agreement across all 7 nuclei.
    assert_eq!(nucleus_spec("F19").unwrap().pretty_unicode, "¹⁹F");
    assert_eq!(nucleus_spec("P31").unwrap().pretty_unicode, "³¹P");
    assert_eq!(nucleus_spec("B11").unwrap().pretty_unicode, "¹¹B");
    assert_eq!(nucleus_spec("N15").unwrap().pretty_unicode, "¹⁵N");
    assert_eq!(nucleus_spec("Si29").unwrap().pretty_unicode, "²⁹Si");
    assert_eq!(nucleus_spec("11B").unwrap().default_reference_compound, "BF3·OEt2");
    assert_eq!(nucleus_spec("29Si").unwrap().default_reference_compound, "TMS");
    assert_eq!(normalize_nucleus("19f"), "19F");
    assert_eq!(normalize_nucleus("Si29"), "29Si");
    assert_eq!(supported_nuclei().len(), 7);
}

#[test]
fn f19_doublet_47_2_hz_and_p31_triplet_18_4_hz_clustering_and_journal_formatting() {
    // --- 1. 19F NMR at 470.59 MHz (500.13 MHz 1H spectrometer): doublet with J = 47.2 Hz ---
    let sf_19f = iupac_indirect_reference_sf(500.13, "19F").unwrap(); // 470.592 MHz -> 471 MHz
    let sw_hz_19f = 94_000.0; // ~200 ppm
    let offset_19f = -20.0;
    let n_19f = 131_072; // ~0.72 Hz/bin
    let center_f_ppm = -113.45;
    let j_f_hz = 47.2;
    let f_lines = vec![
        ((center_f_ppm * sf_19f + 0.5 * j_f_hz) / sf_19f, 100.0, 4.0),
        ((center_f_ppm * sf_19f - 0.5 * j_f_hz) / sf_19f, 100.0, 4.0),
    ];
    let spec_19f = synth_lorentzian_spectrum(n_19f, offset_19f, sw_hz_19f, sf_19f, &f_lines);

    let cfg_19f = nucleus_multiplet_config("F19", sf_19f);
    assert!(cfg_19f.max_cluster_hz >= 280.0);
    assert!(!cfg_19f.exclude_solvent_and_ref);

    // Core clustering check via `analyze_multiplets` (confirms both lines cluster together)
    // AND full heteronuclear classification via `analyze_heteronuclear_multiplets`.
    let raw_f_clusters = analyze_multiplets(&spec_19f, offset_19f, sw_hz_19f, sf_19f, "CDCl3", &cfg_19f);
    assert_eq!(raw_f_clusters.len(), 1, "19F doublet lines must cluster into 1 multiplet");
    assert_eq!(raw_f_clusters[0].lines_hz.len(), 2);

    let f_mults = analyze_heteronuclear_multiplets(
        &spec_19f,
        offset_19f,
        sw_hz_19f,
        sf_19f,
        "CDCl3",
        "19F",
        Some(&cfg_19f),
    );
    assert_eq!(f_mults.len(), 1, "expected 1 19F doublet, got {f_mults:?}");
    assert_eq!(f_mults[0].multiplicity, "d");
    assert_eq!(f_mults[0].j_hz.len(), 1);
    assert!(
        (f_mults[0].j_hz[0] - 47.2).abs() < 0.2,
        "expected 19F J = 47.2 Hz, got {}",
        f_mults[0].j_hz[0]
    );
    assert!((f_mults[0].ppm_center - center_f_ppm).abs() < 0.01);
    assert!(f_mults[0].normalized_h.is_none());

    let f_acs = format_heteronuclear_experimental(
        "19F",
        sf_19f,
        "CDCl3",
        &f_mults,
        ExperimentalStyle::Acs,
    );
    let f_nature = format_heteronuclear_experimental(
        "F19",
        sf_19f,
        "CDCl3",
        &f_mults,
        ExperimentalStyle::Nature,
    );
    let f_rsc = format_heteronuclear_experimental(
        "19f",
        sf_19f,
        "CDCl3",
        &f_mults,
        ExperimentalStyle::Rsc,
    );
    assert_eq!(f_acs, "19F NMR (471 MHz, CDCl3) δ -113.45 (d, J = 47.2 Hz).");
    assert_eq!(f_nature, "19F NMR (471 MHz, CDCl3): δ -113.45 (d, J = 47.2 Hz).");
    assert_eq!(f_rsc, "δF (471 MHz, CDCl3) -113.45 (d, J = 47.2 Hz).");

    // --- 2. 31P NMR at 202.46 MHz (500.13 MHz 1H spectrometer): triplet with J = 18.4 Hz ---
    let sf_31p = iupac_indirect_reference_sf(500.13, "31P").unwrap(); // 202.456 MHz -> 202 MHz
    let sw_hz_31p = 40_000.0; // ~198 ppm
    let offset_31p = 100.0;
    let n_31p = 131_072; // ~0.305 Hz/bin
    let center_p_ppm = 24.60;
    let j_p_hz = 18.4;
    let p_lines = vec![
        ((center_p_ppm * sf_31p + j_p_hz) / sf_31p, 50.0, 2.5),
        (center_p_ppm, 100.0, 2.5),
        ((center_p_ppm * sf_31p - j_p_hz) / sf_31p, 50.0, 2.5),
    ];
    let spec_31p = synth_lorentzian_spectrum(n_31p, offset_31p, sw_hz_31p, sf_31p, &p_lines);

    let cfg_31p = nucleus_multiplet_config("P31", sf_31p);
    assert!(cfg_31p.max_cluster_hz >= 800.0);
    assert!(!cfg_31p.exclude_solvent_and_ref);

    let p_mults = analyze_heteronuclear_multiplets(
        &spec_31p,
        offset_31p,
        sw_hz_31p,
        sf_31p,
        "CDCl3",
        "31P",
        Some(&cfg_31p),
    );
    assert_eq!(p_mults.len(), 1, "expected 1 31P triplet, got {p_mults:?}");
    assert_eq!(p_mults[0].multiplicity, "t");
    assert_eq!(p_mults[0].j_hz.len(), 1);
    assert!(
        (p_mults[0].j_hz[0] - 18.4).abs() < 0.2,
        "expected 31P J = 18.4 Hz, got {}",
        p_mults[0].j_hz[0]
    );
    assert!((p_mults[0].ppm_center - center_p_ppm).abs() < 0.01);
    assert!(p_mults[0].normalized_h.is_none());

    // Also verify large 1J_PH (680 Hz) doublet classification on 31P.
    let (p_big_mult, p_big_j) = classify_heteronuclear_multiplet(
        &[5000.0 + 340.0, 5000.0 - 340.0],
        &[90.0, 92.0],
        cfg_31p.max_cluster_hz,
        cfg_31p.j_tolerance_hz,
    );
    assert_eq!(p_big_mult, "d");
    assert!((p_big_j[0] - 680.0).abs() < 1e-6);

    let p_acs = format_heteronuclear_experimental(
        "31P",
        sf_31p,
        "CDCl3",
        &p_mults,
        ExperimentalStyle::Acs,
    );
    let p_nature = format_heteronuclear_experimental(
        "P31",
        sf_31p,
        "CDCl3",
        &p_mults,
        ExperimentalStyle::Nature,
    );
    let p_rsc = format_heteronuclear_experimental(
        "31P{1H}",
        sf_31p,
        "CDCl3",
        &p_mults,
        ExperimentalStyle::Rsc,
    );
    assert_eq!(p_acs, "31P NMR (202 MHz, CDCl3) δ 24.60 (t, J = 18.4 Hz).");
    assert_eq!(p_nature, "31P NMR (202 MHz, CDCl3): δ 24.60 (t, J = 18.4 Hz).");
    assert_eq!(p_rsc, "δP (202 MHz, CDCl3) 24.60 (t, J = 18.4 Hz).");

    // --- 3. 11B broad quadrupolar singlet (FWHM = 120 Hz) ---
    let sf_11b = iupac_indirect_reference_sf(500.0, "11B").unwrap(); // ~160.42 MHz -> 160 MHz
    let sw_hz_11b = 32_000.0; // ~200 ppm
    let offset_11b = 100.0;
    let n_11b = 32_768;
    let spec_11b = synth_lorentzian_spectrum(
        n_11b,
        offset_11b,
        sw_hz_11b,
        sf_11b,
        &[(29.4, 80.0, 120.0)],
    );
    let cfg_11b = nucleus_multiplet_config("B11", sf_11b);
    assert_eq!(cfg_11b.max_cluster_hz, 0.0);
    let b_mults = analyze_heteronuclear_multiplets(
        &spec_11b,
        offset_11b,
        sw_hz_11b,
        sf_11b,
        "CDCl3",
        "11B",
        Some(&cfg_11b),
    );
    assert_eq!(b_mults.len(), 1);
    assert_eq!(b_mults[0].multiplicity, "br s");
    let b_acs = format_heteronuclear_experimental(
        "11B",
        sf_11b,
        "CDCl3",
        &b_mults,
        ExperimentalStyle::Acs,
    );
    assert_eq!(b_acs, "11B NMR (160 MHz, CDCl3) δ 29.4 (br s).");
}

#[test]
fn all_exported_structs_derive_debug_clone_serialize_deserialize() {
    let peak_ref = ImpurityPeakRef {
        compound: "Ethyl acetate".into(),
        short_name: "EtOAc".into(),
        signal_label: "CH2 (q)".into(),
        nucleus: "1H".into(),
        shift_ppm: 4.12,
        multiplicity: "q".into(),
        j_hz: Some(7.1),
    };
    let peak_ref_json = serde_json::to_string(&peak_ref).expect("serialize ImpurityPeakRef");
    let peak_ref_back: ImpurityPeakRef =
        serde_json::from_str(&peak_ref_json).expect("deserialize ImpurityPeakRef");
    assert_eq!(peak_ref_back, peak_ref.clone());
    assert!(!format!("{peak_ref:?}").is_empty());

    let pks = vec![mk_peak(1, 5.30, 500.0, 100.0)];
    let matches = detect_trace_impurities(&pks, "CDCl3", "1H", 0.05);
    let matches_json = serde_json::to_string(&matches).expect("serialize ImpurityMatch");
    let matches_back: Vec<ImpurityMatch> =
        serde_json::from_str(&matches_json).expect("deserialize ImpurityMatch");
    assert_eq!(matches_back, matches);

    let spec = nucleus_spec("19F").unwrap();
    let spec_json = serde_json::to_string(&spec).expect("serialize NucleusSpec");
    let spec_back: NucleusSpec = serde_json::from_str(&spec_json).expect("deserialize NucleusSpec");
    assert_eq!(spec_back, spec);

    let jw = TypicalJWindow {
        label: "^2J_FF".into(),
        min_hz: 150.0,
        max_hz: 280.0,
    };
    let jw_json = serde_json::to_string(&jw).expect("serialize TypicalJWindow");
    let jw_back: TypicalJWindow =
        serde_json::from_str(&jw_json).expect("deserialize TypicalJWindow");
    assert_eq!(jw_back, jw);

    // Ensure non-1H heteronuclear formatting never emits proton `nH` even if `normalized_h` is populated.
    let m_with_h = vec![Multiplet1D {
        id: "M1".into(),
        k_start: 0,
        k_end: 10,
        ppm_center: -62.40,
        ppm_high: -62.35,
        ppm_low: -62.45,
        raw_area: 3.0,
        normalized_h: Some(3.0),
        lines_hz: vec![-62.40 * 470.59],
        multiplicity: "s".into(),
        j_hz: vec![],
    }];
    let formatted = format_heteronuclear_experimental(
        "19F",
        470.59,
        "CDCl3",
        &m_with_h,
        ExperimentalStyle::Acs,
    );
    assert_eq!(formatted, "19F NMR (471 MHz, CDCl3) δ -62.40 (s).");
    assert!(!formatted.contains("3H"));
}

#[test]
fn red06_fulmer_table_fixes_and_unconfirmed_partial_exclusion_guard() {
    let shift_of = |sv: Solvent, nuc: &str, short: &str, sig: &str| -> f64 {
        fulmer_impurity_table(sv, nuc)
            .into_iter()
            .find(|r| r.short_name == short && r.signal_label == sig)
            .unwrap_or_else(|| panic!("missing {short} {sig} in {sv:?} {nuc}"))
            .shift_ppm
    };

    // RED-06 P1-3: Verified Fulmer (2010) Table 1 / Table 2 shifts.
    assert_eq!(shift_of(Solvent::DmsoD6, "1H", "Silicone grease", "CH3 (s)"), -0.06);
    assert_eq!(shift_of(Solvent::ThfD8, "1H", "DMSO", "CH3 (s)"), 2.45);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "DMSO", "CH3 (s)"), 1.64);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "EtOAc", "CH2 (q)"), 3.87);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "EtOAc", "CH3CO (s)"), 1.69);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "EtOAc", "CH3 (t)"), 0.94);
    assert_eq!(shift_of(Solvent::Cd2Cl2, "1H", "BHT", "ArH (s)"), 6.97);
    assert_eq!(shift_of(Solvent::ThfD8, "1H", "BHT", "ArH (s)"), 6.92);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "BHT", "ArH (s)"), 6.99);
    assert_eq!(shift_of(Solvent::Cd2Cl2, "1H", "BHT", "OH (s)"), 5.00);
    assert_eq!(shift_of(Solvent::ThfD8, "1H", "BHT", "OH (s)"), 5.81);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "BHT", "OH (s)"), 4.72);
    assert_eq!(shift_of(Solvent::Cd2Cl2, "1H", "BHT", "ArCH3 (s)"), 2.25);
    assert_eq!(shift_of(Solvent::ThfD8, "1H", "BHT", "ArCH3 (s)"), 2.21);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "BHT", "ArCH3 (s)"), 2.23);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "BHT", "t-Bu (s)"), 1.34);
    assert_eq!(shift_of(Solvent::ThfD8, "13C", "Et2O", "CH2"), 66.14);
    assert_eq!(shift_of(Solvent::Cd2Cl2, "1H", "iPrOH", "CH (sept)"), 3.97);
    assert_eq!(shift_of(Solvent::TolueneD8, "1H", "iPrOH", "CH (sept)"), 3.65);

    // RED-06 P2-7: Unicode superscripts work in Fulmer impurity lookup.
    assert!(!fulmer_impurity_table(Solvent::CdCl3, "¹H").is_empty());
    assert!(!fulmer_impurity_table(Solvent::CdCl3, "¹³C").is_empty());

    // RED-06 P1-4: Unconfirmed partial multi-signal hits (2/5 13C Toluene, 3/7 13C BHT)
    // must stay below DEFAULT_EXCLUSION_MIN_CONFIDENCE (0.45) and NOT mask analyte carbons.
    let sf_c = 125.76;
    let tol_2_of_5 = vec![
        mk_peak(10, 129.07, sf_c, 80.0), // Toluene CH(2,6) in CDCl3
        mk_peak(20, 128.26, sf_c, 80.0), // Toluene CH(3,5) in CDCl3
    ];
    let tol_matches = detect_trace_impurities(&tol_2_of_5, "CDCl3", "13C", 0.25);
    let tol = tol_matches.iter().find(|m| m.short_name == "Toluene").expect("Toluene hit");
    assert!(!tol.multi_signal_confirmed);
    assert!(tol.confidence < 0.45, "unconfirmed 2/5 Toluene confidence {} >= 0.45", tol.confidence);
    assert!(
        impurity_exclusion_windows(&tol_matches).is_empty(),
        "unconfirmed 2/5 Toluene must not generate exclusion windows"
    );

    let bht_3_of_7 = vec![
        mk_peak(10, 151.55, sf_c, 80.0),
        mk_peak(20, 135.87, sf_c, 80.0),
        mk_peak(30, 125.55, sf_c, 80.0),
    ];
    let bht_matches = detect_trace_impurities(&bht_3_of_7, "CDCl3", "13C", 0.25);
    let bht = bht_matches.iter().find(|m| m.short_name == "BHT").expect("BHT hit");
    assert!(!bht.multi_signal_confirmed);
    assert!(bht.confidence < 0.45, "unconfirmed 3/7 BHT confidence {} >= 0.45", bht.confidence);
    assert!(
        impurity_exclusion_windows(&bht_matches).is_empty(),
        "unconfirmed 3/7 BHT must not generate exclusion windows"
    );
}

#[test]
fn red06_heteronuclei_mixed_11b_noisy_broad_scale_and_multiplet_validation() {
    // RED-06 P1-5 & P1-6: Mixed sharp tetrahedral (-1.0 ppm, FWHM 6 Hz) + broad trigonal
    // (29.4 ppm, FWHM 220 Hz) 11B spectrum with noise must detect BOTH peaks cleanly without
    // dropping the broad peak or shattering it into false ripples.
    let sf_11b = iupac_indirect_reference_sf(500.0, "11B").unwrap();
    let sw_hz = 32_000.0;
    let offset = 100.0;
    let n = 32_768usize;
    let mut spec = synth_lorentzian_spectrum(
        n,
        offset,
        sw_hz,
        sf_11b,
        &[(29.4, 30.0, 220.0), (-1.0, 100.0, 6.0)],
    );
    // Deterministic Gaussian-like noise (sigma ~ 0.8) so raw ripples sit on top of the 220 Hz peak.
    let mut rng_state = 0x1234_5678_9ABC_DEF0_u64;
    let mut next_u = || {
        rng_state ^= rng_state << 13;
        rng_state ^= rng_state >> 7;
        rng_state ^= rng_state << 17;
        (rng_state >> 11) as f64 / (1u64 << 53) as f64
    };
    for v in &mut spec {
        let g = ((0..4).map(|_| next_u()).sum::<f64>() - 2.0) * 1.732;
        *v += 0.8 * g;
    }

    let mults = analyze_heteronuclear_multiplets(&spec, offset, sw_hz, sf_11b, "CDCl3", "11B", None);
    assert_eq!(mults.len(), 2, "expected 1 broad + 1 sharp 11B peak, got {mults:?}");
    let broad = mults.iter().find(|m| (m.ppm_center - 29.4).abs() < 1.0).expect("broad 11B peak");
    let sharp = mults.iter().find(|m| (m.ppm_center - (-1.0)).abs() < 0.5).expect("sharp 11B peak");
    assert_eq!(broad.multiplicity, "br s");
    assert_eq!(sharp.multiplicity, "s");

    // RED-06 P1-6: Scale invariance below 1e-12 for broad 11B peak detection.
    let tiny_spec: Vec<f64> = synth_lorentzian_spectrum(
        n,
        offset,
        sw_hz,
        sf_11b,
        &[(29.4, 1e-16, 150.0)],
    );
    let tiny_mults =
        analyze_heteronuclear_multiplets(&tiny_spec, offset, sw_hz, sf_11b, "CDCl3", "11B", None);
    assert_eq!(tiny_mults.len(), 1, "tiny-scale 11B broad peak failed: {tiny_mults:?}");
    assert_eq!(tiny_mults[0].multiplicity, "br s");

    // RED-06 P1-7: classify_heteronuclear_multiplet rejects NaN/negative heights and J=0.0 lines.
    assert_eq!(
        classify_heteronuclear_multiplet(&[100.0, 50.0], &[10.0, f64::NAN], 280.0, 1.0),
        ("m".to_string(), Vec::new())
    );
    assert_eq!(
        classify_heteronuclear_multiplet(
            &[130.0, 120.0, 110.0, 100.0],
            &[-10.0, -3.0, -3.0, -10.0],
            280.0,
            1.0
        ),
        ("m".to_string(), Vec::new())
    );
    assert_eq!(
        classify_heteronuclear_multiplet(&[100.0, 100.0], &[10.0, 10.0], 280.0, 1.0),
        ("m".to_string(), Vec::new())
    );

    // RED-06 P2-4, P2-5, P2-6: 31P{1H} narrower cluster window, overlapping dt, no "-0.00".
    let cfg_p_dec = nucleus_multiplet_config("31P{1H}", 202.45);
    assert!((cfg_p_dec.max_cluster_hz - 80.0).abs() < 1e-9);
    let cfg_p_coup = nucleus_multiplet_config("31P", 202.45);
    assert!((cfg_p_coup.max_cluster_hz - 800.0).abs() < 1e-9);

    // Overlapping dt: J_d = 50 Hz, J_t = 30 Hz (J_t < J_d < 2*J_t) -> offsets {-55, -25, -5, +5, +25, +55}
    let dt_lines = [55.0, 25.0, 5.0, -5.0, -25.0, -55.0];
    let dt_heights = [10.0, 20.0, 10.0, 10.0, 20.0, 10.0];
    let (dt_m, dt_j) = classify_heteronuclear_multiplet(&dt_lines, &dt_heights, 280.0, 1.5);
    assert_eq!(dt_m, "dt");
    assert_eq!(dt_j.len(), 2);
    assert!((dt_j[0] - 50.0).abs() < 1e-6 && (dt_j[1] - 30.0).abs() < 1e-6);

    // Near-zero negative shift must not print "-0.00".
    let near_zero = vec![Multiplet1D {
        id: "M1".into(),
        k_start: 0,
        k_end: 4,
        ppm_center: -0.0001,
        ppm_high: 0.001,
        ppm_low: -0.001,
        raw_area: 1.0,
        normalized_h: None,
        lines_hz: vec![-0.02],
        multiplicity: "s".into(),
        j_hz: vec![],
    }];
    let txt = format_heteronuclear_experimental("31P", 202.0, "CDCl3", &near_zero, ExperimentalStyle::Acs);
    assert!(!txt.contains("-0.00"), "formatted negative zero: {txt}");
    assert!(txt.contains("δ 0.00 (s)."), "unexpected zero format: {txt}");
}

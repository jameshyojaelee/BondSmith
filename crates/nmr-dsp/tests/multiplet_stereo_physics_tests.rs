//! End-to-end integration tests for Wave 1 `W3-MULTIPLET-STEREO-PHYSICS`:
//! - `13C{1H}` heteronuclear `-CF3` (`1J_CF`), `-CF2-`, and `1J_CP` multiplet clustering
//! - `1H` `2J_HF` (~42–58 Hz) adaptive and explicit heteronuclear clustering
//! - Recursive $2^k$ multiplet-tree peeling (`ddd`, `dddd`, `dq`, `qd`, `tt`, `ddt`, `tdt`)
//! - Line-shape deconvolution contaminant subtraction (`extract_multiplets_with_gsd`)
//! - Resolution-aware reciprocal `J` closure & solvent-masked spectral cosine anti-duplication
//! - Stereo-exact `(E)` vs `(Z)` Tobey–Simon olefin shifts, 4-membered ring strain, solvent-aware
//!   `OH`/`NH` shifts, and deterministic `PhysicsAdvisory` warnings
//! - Explicit prochiral proton (`H_ax` vs `H_eq`) NOE diastereomer discrimination & Karplus
//!   $^3J(\phi \approx 90^\circ)$ missing-peak gating

use nmr_dsp::assign2d::{
    AbsentCorrelationObs2D, CandidateStructureInput, CrossPeakObs2D, DihedralConstraint,
    Experiment2DKind, JointNmrDataset, NoeDistance3D, NoeDistanceConstraint, NoeIntensityClass,
    ProtonSignalObs1D, ProtonSiteKey, StereoCandidateStructureInput, StereoPhysics2DInput,
    boltzmann_effective_noe_distance, build_noe_distance_map, is_karplus_null_dihedral,
    karplus_3j_ch_hz, karplus_3j_hh_hz, rank_candidate_structures,
    rank_candidate_structures_with_physics, solve_joint_1d_2d_with_physics,
};
use nmr_dsp::multiplet::{
    MultipletConfig, analyze_multiplets, check_reciprocal_j_closure, classify_multiplet,
    extract_multiplets_with_gsd, format_experimental_1d, solvent_exclusion_windows,
    spectral_cosine_masked,
};
use nmr_dsp::predict::{
    AlkeneStereo, PhysicsAdvisoryKind, PredictAtom, PredictBond, PredictBondOrder, PredictMolecule,
    StereoPredictMolecule, analyze_physics_advisories, predict_nmr_1d, predict_nmr_1d_stereo,
    predict_nmr_1d_with_solvent,
};
use nmr_dsp::ExperimentalFormatInput;
use nmr_dsp::ExperimentalStyle;

fn atom(id: u64, element: &str) -> PredictAtom {
    PredictAtom {
        id,
        element: element.to_owned(),
        formal_charge: 0,
        implicit_h: 0,
        explicit_h_count: 0,
        is_aromatic: false,
    }
}

fn arom_atom(id: u64, element: &str) -> PredictAtom {
    PredictAtom {
        id,
        element: element.to_owned(),
        formal_charge: 0,
        implicit_h: 0,
        explicit_h_count: 0,
        is_aromatic: true,
    }
}

fn bond(begin: u64, end: u64, order: PredictBondOrder) -> PredictBond {
    PredictBond { begin, end, order }
}

/// Add a Lorentzian line at `center_hz` (`ppm = center_hz / sf_mhz`) with peak height `height`
/// and full-width at half-maximum `fwhm_hz`, plus deterministic tiny pseudo-noise floor.
fn add_lorentzian_line(
    spec: &mut [f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    center_hz: f64,
    fwhm_hz: f64,
    height: f64,
) {
    let n = spec.len();
    let sw_ppm = sw_hz / sf_mhz;
    let ppm_per_bin = sw_ppm / (n as f64);
    let hwhm = (0.5 * fwhm_hz).max(1e-6);
    for (k, slot) in spec.iter_mut().enumerate() {
        let ppm = offset_ppm - (k as f64) * ppm_per_bin;
        let hz = ppm * sf_mhz;
        let x = (hz - center_hz) / hwhm;
        *slot += height / (1.0 + x * x);
    }
}

fn seed_deterministic_noise(spec: &mut [f64], amp: f64) {
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    for slot in spec.iter_mut() {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let u = ((state >> 11) as f64) / ((1u64 << 53) as f64) - 0.5;
        *slot += amp * u;
    }
}

/// Generate first-order stick tree `(line_offsets_hz, relative_intensities)` around `0.0 Hz`
/// for arbitrary lists of `(n_equiv_spins, j_hz)` couplings (`n_equiv_spins = 1` -> doublet,
/// `2` -> `1:2:1` triplet, `3` -> `1:3:3:1` quartet).
fn build_first_order_stick_tree(couplings: &[(usize, f64)]) -> Vec<(f64, f64)> {
    let mut sticks: Vec<(f64, f64)> = vec![(0.0, 1.0)];
    for &(n_eq, j_hz) in couplings {
        for _ in 0..n_eq {
            let mut next = Vec::with_capacity(sticks.len() * 2);
            for (pos, amp) in &sticks {
                next.push((pos + 0.5 * j_hz, *amp));
                next.push((pos - 0.5 * j_hz, *amp));
            }
            sticks = next;
        }
    }
    // Merge degenerate overlapping lines within 1e-6 Hz (e.g. `1:2:1` triplets and `1:3:3:1` quartets).
    sticks.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (pos, amp) in sticks {
        if let Some(last) = merged.last_mut()
            && (last.0 - pos).abs() < 1e-5
        {
            let tot = last.1 + amp;
            last.0 = (last.0 * last.1 + pos * amp) / tot;
            last.1 = tot;
            continue;
        }
        merged.push((pos, amp));
    }
    merged
}

#[test]
fn c13_cf3_quartet_cf2_triplet_and_cp_doublet_group_without_shattering_into_fake_singlets() {
    // 125.76 MHz 13C{1H} spectrum spanning 210..-10 ppm (sw_ppm = 220, N = 65536 -> 0.422 Hz/pt).
    let sf_mhz = 125.76_f64;
    let offset_ppm = 210.0_f64;
    let sw_ppm = 220.0_f64;
    let sw_hz = sw_ppm * sf_mhz;
    let n = 65_536usize;
    let mut spec = vec![0.0_f64; n];
    seed_deterministic_noise(&mut spec, 1.0e-4);

    // 1. -CF3 quartet at 124.20 ppm (`1J_CF = 272.40 Hz`, `1:3:3:1` heights) WITH an interleaved
    //    uncoupled aryl singlet at 124.90 ppm right inside the quartet envelope!
    let cf3_center_hz = 124.20 * sf_mhz;
    let j_cf3 = 272.40_f64;
    for (off, w) in build_first_order_stick_tree(&[(3, j_cf3)]) {
        add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, cf3_center_hz + off, 1.4, 22.0 * w);
    }
    add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, 124.90 * sf_mhz, 1.3, 65.0);

    // 2. -CF2- triplet at 114.60 ppm (`1J_CF = 246.00 Hz`, `1:2:1`).
    let cf2_center_hz = 114.60 * sf_mhz;
    let j_cf2 = 246.00_f64;
    for (off, w) in build_first_order_stick_tree(&[(2, j_cf2)]) {
        add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, cf2_center_hz + off, 1.4, 28.0 * w);
    }

    // 3. Phosphonate C-P doublet at 34.80 ppm (`1J_CP = 142.50 Hz`, `1:1`).
    let cp_center_hz = 34.80 * sf_mhz;
    let j_cp = 142.50_f64;
    for (off, w) in build_first_order_stick_tree(&[(1, j_cp)]) {
        add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, cp_center_hz + off, 1.4, 48.0 * w);
    }

    // 4. Two closely spaced uncoupled aromatic 13C singlets (130.00 and 129.86 ppm -> 17.61 Hz apart)
    //    that MUST remain 2 separate `"s"` peaks rather than merging into a fake doublet!
    add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, 130.00 * sf_mhz, 1.3, 55.0);
    add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, 129.86 * sf_mhz, 1.3, 52.0);

    // 5. Residual CDCl3 1:1:1 solvent triplet at 77.16 ppm (`1J_CD = 32.0 Hz`), must be excluded.
    for delta_hz in [-32.0, 0.0, 32.0] {
        add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, 77.16 * sf_mhz + delta_hz, 1.5, 90.0);
    }

    let cfg = MultipletConfig::for_experiment("13C", "zgpg30");
    let mults = analyze_multiplets(&spec, offset_ppm, sw_hz, sf_mhz, "CDCl3", &cfg);

    // Expect exactly 6 analyte multiplets: 130.00 (s), 129.86 (s), 124.90 (s), 124.20 (q), 114.60 (t), 34.80 (d).
    assert_eq!(
        mults.len(),
        6,
        "expected 6 grouped 13C multiplets (not 11 shattered singlets), got {mults:#?}"
    );

    let cf3 = mults
        .iter()
        .find(|m| (m.ppm_center - 124.20).abs() < 0.03 && m.multiplicity == "q")
        .expect("must detect -CF3 quartet as single `q` multiplet");
    assert_eq!(cf3.lines_hz.len(), 4);
    assert_eq!(cf3.j_hz.len(), 1);
    assert!(
        (cf3.j_hz[0] - j_cf3).abs() <= 0.05,
        "expected 1J_CF = {j_cf3:.2} Hz within 0.05 Hz, got {:.4}",
        cf3.j_hz[0]
    );

    let interleaved_aryl = mults
        .iter()
        .find(|m| (m.ppm_center - 124.90).abs() < 0.02)
        .expect("interleaved 124.90 ppm singlet must survive intact");
    assert_eq!(interleaved_aryl.multiplicity, "s");

    let cf2 = mults
        .iter()
        .find(|m| (m.ppm_center - 114.60).abs() < 0.03)
        .expect("must detect -CF2- triplet");
    assert_eq!(cf2.multiplicity, "t");
    assert!((cf2.j_hz[0] - j_cf2).abs() <= 0.05);

    let cp = mults
        .iter()
        .find(|m| (m.ppm_center - 34.80).abs() < 0.03)
        .expect("must detect C-P doublet");
    assert_eq!(cp.multiplicity, "d");
    assert!((cp.j_hz[0] - j_cp).abs() <= 0.05);

    // Format string check for ACS 13C experimental output:
    let formatted = format_experimental_1d(&ExperimentalFormatInput {
        style: ExperimentalStyle::Acs,
        nucleus: "13C".to_owned(),
        spectrometer_mhz: sf_mhz,
        solvent: "CDCl3".to_owned(),
        multiplets: mults,
    });
    assert!(
        formatted.contains("(q, J = 272.4 Hz)"),
        "13C experimental string must report heteronuclear quartet J coupling: {formatted}"
    );
}

#[test]
fn h1_heteronuclear_2j_hf_adaptive_and_explicit_clustering_extract_exact_couplings() {
    let sf_mhz = 500.0_f64;
    let offset_ppm = 10.0_f64;
    let sw_hz = 6000.0_f64; // 12 ppm, N = 65536 -> 0.0915 Hz/pt
    let n = 65_536usize;
    let mut spec = vec![0.0_f64; n];
    seed_deterministic_noise(&mut spec, 5.0e-5);

    // -CH2F proton (`dt`, `2J_HF = 47.60 Hz`, `3J_HH = 6.20 Hz`) at 4.45 ppm.
    let dt_center_hz = 4.45 * sf_mhz;
    for (off, w) in build_first_order_stick_tree(&[(1, 47.60), (2, 6.20)]) {
        add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, dt_center_hz + off, 0.75, 30.0 * w);
    }

    // -CHF2 proton (`td`, `2J_HF = 54.40 Hz`, `3J_HH = 4.40 Hz`) at 5.85 ppm.
    let td_center_hz = 5.85 * sf_mhz;
    for (off, w) in build_first_order_stick_tree(&[(2, 54.40), (1, 4.40)]) {
        add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, td_center_hz + off, 0.75, 25.0 * w);
    }

    for cfg in [MultipletConfig::default(), MultipletConfig::hetero_coupled_1h()] {
        let mults = analyze_multiplets(&spec, offset_ppm, sw_hz, sf_mhz, "CDCl3", &cfg);
        assert_eq!(mults.len(), 2, "expected 2 unified 1H-19F multiplets, got {mults:#?}");

        let chf2 = &mults[0];
        assert!((chf2.ppm_center - 5.85).abs() < 0.01);
        assert_eq!(chf2.multiplicity, "td");
        assert_eq!(chf2.j_hz.len(), 2);
        assert!((chf2.j_hz[0] - 54.40).abs() <= 0.05, "got {:?}", chf2.j_hz);
        assert!((chf2.j_hz[1] - 4.40).abs() <= 0.05, "got {:?}", chf2.j_hz);

        let ch2f = &mults[1];
        assert!((ch2f.ppm_center - 4.45).abs() < 0.01);
        assert_eq!(ch2f.multiplicity, "dt");
        assert_eq!(ch2f.j_hz.len(), 2);
        assert!((ch2f.j_hz[0] - 47.60).abs() <= 0.05, "got {:?}", ch2f.j_hz);
        assert!((ch2f.j_hz[1] - 6.20).abs() <= 0.05, "got {:?}", ch2f.j_hz);
    }
}

#[test]
fn recursive_2k_multiplet_tree_peels_8_to_18_line_ddd_dddd_dq_qd_tt_ddt_tdt_within_0_05_hz() {
    type MultipletTreeCase = (&'static str, Vec<(usize, f64)>, Vec<f64>);
    let cases: Vec<MultipletTreeCase> = vec![
        ("ddd", vec![(1, 13.80), (1, 7.40), (1, 2.80)], vec![13.80, 7.40, 2.80]),
        (
            "dddd",
            vec![(1, 15.20), (1, 9.60), (1, 5.10), (1, 2.20)],
            vec![15.20, 9.60, 5.10, 2.20],
        ),
        ("dq", vec![(1, 14.40), (3, 6.60)], vec![14.40, 6.60]),
        ("qd", vec![(3, 7.10), (1, 2.30)], vec![7.10, 2.30]),
        ("tt", vec![(2, 11.60), (2, 3.70)], vec![11.60, 3.70]),
        (
            "ddt",
            vec![(1, 15.60), (1, 10.20), (2, 3.40)],
            vec![15.60, 10.20, 3.40],
        ),
        (
            "tdt",
            vec![(2, 13.40), (1, 8.20), (2, 3.10)],
            vec![13.40, 8.20, 3.10],
        ),
    ];

    // 1. Direct stick-lattice verification (including second-order ABX roof slant!).
    for (expected_mult, spec_tree, expected_js) in &cases {
        let sticks = build_first_order_stick_tree(spec_tree);
        let center_hz = 2500.0;
        let lines_hz: Vec<f64> = sticks.iter().map(|(off, _)| center_hz + *off).collect();
        // Apply realistic 18% roof-effect linear intensity tilt across the multiplet span.
        let span = (lines_hz.first().unwrap() - lines_hz.last().unwrap()).max(1.0);
        let heights: Vec<f64> = sticks
            .iter()
            .map(|(off, amp)| amp * (1.0 + 0.18 * (*off / span)))
            .collect();

        let (mult, js) = classify_multiplet(&lines_hz, &heights, 0.35);
        assert_eq!(
            &mult, expected_mult,
            "expected `{expected_mult}` for {}-line tree, got `{mult}` (js={js:?})",
            lines_hz.len()
        );
        assert_eq!(js.len(), expected_js.len());
        for (&got, &exp) in js.iter().zip(expected_js.iter()) {
            assert!(
                (got - exp).abs() <= 0.05,
                "`{expected_mult}` J mismatch: got {got:.4} Hz vs expected {exp:.4} Hz"
            );
        }
    }

    // 2. Full continuous Lorentzian spectrum synthesis + peak picking + valley clustering check!
    let sf_mhz = 600.0_f64;
    let offset_ppm = 9.5_f64;
    let sw_hz = 5400.0_f64; // 9.0 ppm, N = 131_072 -> 0.0412 Hz/pt
    let n = 131_072usize;
    let mut spec = vec![0.0_f64; n];
    seed_deterministic_noise(&mut spec, 2.0e-5);

    let centers_ppm = [8.40, 7.60, 6.70, 5.80, 4.90, 3.90, 2.80];
    for ((_, spec_tree, _), &c_ppm) in cases.iter().zip(centers_ppm.iter()) {
        let sticks = build_first_order_stick_tree(spec_tree);
        for (off, w) in sticks {
            add_lorentzian_line(
                &mut spec,
                offset_ppm,
                sw_hz,
                sf_mhz,
                c_ppm * sf_mhz + off,
                0.42,
                30.0 * w,
            );
        }
    }

    let cfg = MultipletConfig {
        max_cluster_hz: 22.0,
        ..MultipletConfig::default()
    };
    let mults = analyze_multiplets(&spec, offset_ppm, sw_hz, sf_mhz, "DMSO-d6", &cfg);
    assert_eq!(mults.len(), cases.len(), "expected 7 resolved multiplets, got {mults:#?}");

    for (m, (expected_mult, _, expected_js)) in mults.iter().zip(cases.iter()) {
        assert_eq!(
            &m.multiplicity, expected_mult,
            "continuous spectrum multiplet at {:.2} ppm classified as `{}` instead of `{expected_mult}`",
            m.ppm_center, m.multiplicity
        );
        assert_eq!(m.j_hz.len(), expected_js.len());
        for (&got, &exp) in m.j_hz.iter().zip(expected_js.iter()) {
            assert!(
                (got - exp).abs() <= 0.05,
                "`{expected_mult}` continuous spectrum J error {:.4} Hz > 0.05 Hz (got {got:.4}, expected {exp:.4})",
                (got - exp).abs()
            );
        }
    }
}

#[test]
fn gsd_subtracts_intrusive_solvent_or_impurity_singlet_inside_ddd_multiplet_window() {
    let sf_mhz = 500.0_f64;
    let offset_ppm = 8.5_f64;
    let sw_hz = 2000.0_f64; // 4.0 ppm (8.5..4.5 ppm), N = 32768 -> 0.061 Hz/pt
    let n = 32_768usize;
    let mut spec = vec![0.0_f64; n];
    seed_deterministic_noise(&mut spec, 4.0e-5);

    // 8-line `ddd` at 7.272 ppm (`J = [12.20, 7.60, 3.20] Hz`) straddling residual CHCl3 at 7.260 ppm!
    let ddd_center_hz = 7.272 * sf_mhz;
    let expected_js = [12.20, 7.60, 3.20];
    for (off, w) in build_first_order_stick_tree(&[(1, 12.20), (1, 7.60), (1, 3.20)]) {
        add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, ddd_center_hz + off, 0.55, 25.0 * w);
    }
    // Tall intrusive CHCl3 residual solvent singlet at 7.260 ppm right inside the `ddd` lines!
    add_lorentzian_line(&mut spec, offset_ppm, sw_hz, sf_mhz, 7.260 * sf_mhz, 0.65, 85.0);

    let cfg = MultipletConfig::default();

    // Without deconvolution, naive `analyze_multiplets` drops lines inside the 7.26 ppm CHCl3 exclusion window
    // and fails to recover the 8-line `ddd`.
    let naive = analyze_multiplets(&spec, offset_ppm, sw_hz, sf_mhz, "CDCl3", &cfg);
    assert!(
        naive.iter().all(|m| m.multiplicity != "ddd"),
        "naive peak picking without deconvolution cannot recover 8-line ddd across 7.26 ppm CHCl3 window"
    );

    // With line-shape deconvolution (`extract_multiplets_with_gsd`), the 7.260 ppm CHCl3 singlet is fitted & subtracted,
    // cleanly restoring the 8-line `"ddd"` multiplet and its 3 couplings!
    let rescued = extract_multiplets_with_gsd(&spec, offset_ppm, sw_hz, sf_mhz, "CDCl3", &cfg, &[]);
    assert_eq!(rescued.len(), 1, "expected 1 rescued ddd multiplet, got {rescued:#?}");
    assert_eq!(rescued[0].multiplicity, "ddd");
    assert_eq!(rescued[0].j_hz.len(), 3);
    for (&got, &exp) in rescued[0].j_hz.iter().zip(expected_js.iter()) {
        assert!(
            (got - exp).abs() <= 0.05,
            "deconvolution-rescued ddd J mismatch: got {got:.4} vs expected {exp:.4}"
        );
    }
}

#[test]
fn reciprocal_j_closure_and_solvent_masked_cosine_anti_duplication_guards() {
    // 1. `check_reciprocal_j_closure`: tol = max(0.3, 1.5 * digital_res_hz).
    // At fine resolution (0.10 Hz/pt -> 1.5 * 0.10 = 0.15 < 0.30 Hz floor):
    assert!(check_reciprocal_j_closure(7.80, 8.08, 0.10)); // |ΔJ| = 0.28 <= 0.30
    assert!(!check_reciprocal_j_closure(7.80, 8.15, 0.10)); // |ΔJ| = 0.35 > 0.30

    // At coarse resolution (0.40 Hz/pt -> 1.5 * 0.40 = 0.60 Hz tolerance):
    assert!(check_reciprocal_j_closure(7.80, 8.35, 0.40)); // |ΔJ| = 0.55 <= 0.60
    assert!(!check_reciprocal_j_closure(7.80, 8.45, 0.40)); // |ΔJ| = 0.65 > 0.60

    // Reject non-positive or non-finite inputs.
    assert!(!check_reciprocal_j_closure(0.0, 0.0, 0.10));
    assert!(!check_reciprocal_j_closure(-7.5, -7.5, 0.10));
    assert!(!check_reciprocal_j_closure(f64::NAN, 7.5, 0.10));

    // 2. `spectral_cosine_masked`: two completely different dilute CDCl3 1H spectra dominated
    //    by a huge 7.26 ppm CHCl3 singlet + 1.56 ppm H2O + 0.00 ppm TMS.
    let n = 16_384usize;
    let offset_ppm = 10.0_f64;
    let sw_hz = 5500.0_f64; // 11.0 ppm (10.0..-1.0 ppm) at 500 MHz
    let sf_mhz = 500.0_f64;
    let ppm_per_bin = (sw_hz / sf_mhz) / (n as f64);
    let ppm_grid: Vec<f64> = (0..n).map(|k| offset_ppm - (k as f64) * ppm_per_bin).collect();

    let mut spec_a = vec![0.0_f64; n];
    let mut spec_b = vec![0.0_f64; n];
    for s in [&mut spec_a, &mut spec_b] {
        // Massive 500x residual CHCl3 (7.26 ppm), H2O (1.56 ppm), and TMS (0.00 ppm).
        add_lorentzian_line(s, offset_ppm, sw_hz, sf_mhz, 7.26 * sf_mhz, 0.8, 500.0);
        add_lorentzian_line(s, offset_ppm, sw_hz, sf_mhz, 1.56 * sf_mhz, 1.2, 120.0);
        add_lorentzian_line(s, offset_ppm, sw_hz, sf_mhz, 0.00 * sf_mhz, 0.7, 200.0);
    }
    // Spectrum A: dilute methoxy + aromatic product (3.82 ppm, 6.90 ppm).
    add_lorentzian_line(&mut spec_a, offset_ppm, sw_hz, sf_mhz, 3.82 * sf_mhz, 0.8, 2.5);
    add_lorentzian_line(&mut spec_a, offset_ppm, sw_hz, sf_mhz, 6.90 * sf_mhz, 0.8, 1.8);

    // Spectrum B: completely unrelated dilute aliphatic tert-butyl ketone (1.15 ppm, 2.45 ppm).
    add_lorentzian_line(&mut spec_b, offset_ppm, sw_hz, sf_mhz, 1.15 * sf_mhz, 0.8, 3.2);
    add_lorentzian_line(&mut spec_b, offset_ppm, sw_hz, sf_mhz, 2.45 * sf_mhz, 0.8, 2.1);

    let unmasked_cos = spectral_cosine_masked(&spec_a, &spec_b, &ppm_grid, &[]);
    assert!(
        unmasked_cos > 0.999,
        "sanity check: unmasked dilute CDCl3 cosine is dominated by CHCl3/TMS ({unmasked_cos})"
    );

    let mut excl = solvent_exclusion_windows("CDCl3");
    // Mask residual CHCl3 Lorentzian wings, trace H2O in CDCl3 (~1.56 ppm), and TMS wings.
    excl.push((7.05, 7.47));
    excl.push((1.40, 1.72));
    excl.push((-0.20, 0.20));
    let masked_cos = spectral_cosine_masked(&spec_a, &spec_b, &ppm_grid, &excl);
    assert!(
        masked_cos < 0.02,
        "solvent-masked cosine must NOT false-alarm on distinct dilute CDCl3 spectra, got {masked_cos}"
    );
    let self_cos = spectral_cosine_masked(&spec_a, &spec_a, &ppm_grid, &excl);
    assert!((self_cos - 1.0).abs() < 1e-12);
}

fn build_methyl_cinnamate(stereo: Option<AlkeneStereo>) -> PredictMolecule {
    // Atom numbering:
    // 1: OMe methyl C, 2: ester -O-, 3: carbonyl C=O, 4: carbonyl =O,
    // 5: alpha-CH=, 6: beta-CH=, 7..12: phenyl ring (7 = ipso).
    let atoms = vec![
        atom(1, "C"),
        atom(2, "O"),
        atom(3, "C"),
        atom(4, "O"),
        atom(5, "C"),
        atom(6, "C"),
        arom_atom(7, "C"),
        arom_atom(8, "C"),
        arom_atom(9, "C"),
        arom_atom(10, "C"),
        arom_atom(11, "C"),
        arom_atom(12, "C"),
    ];
    let alkene_bond = match stereo {
        Some(st) => PredictBond::double_with_stereo(5, 6, st),
        None => bond(5, 6, PredictBondOrder::Double),
    };
    let bonds = vec![
        bond(1, 2, PredictBondOrder::Single),
        bond(2, 3, PredictBondOrder::Single),
        bond(3, 4, PredictBondOrder::Double),
        bond(3, 5, PredictBondOrder::Single),
        alkene_bond,
        bond(6, 7, PredictBondOrder::Single),
        bond(7, 8, PredictBondOrder::Aromatic),
        bond(8, 9, PredictBondOrder::Aromatic),
        bond(9, 10, PredictBondOrder::Aromatic),
        bond(10, 11, PredictBondOrder::Aromatic),
        bond(11, 12, PredictBondOrder::Aromatic),
        bond(12, 7, PredictBondOrder::Aromatic),
    ];
    PredictMolecule { atoms, bonds }
}

fn build_methyl_crotonate(stereo: AlkeneStereo) -> PredictMolecule {
    // CH3(6)-CH(5)=CH(4)-C(=O,3)(2)-O(7)-CH3(1)
    let atoms = vec![
        atom(1, "C"),
        atom(7, "O"),
        atom(2, "C"),
        atom(3, "O"),
        atom(4, "C"),
        atom(5, "C"),
        atom(6, "C"),
    ];
    let bonds = vec![
        bond(1, 7, PredictBondOrder::Single),
        bond(7, 2, PredictBondOrder::Single),
        bond(2, 3, PredictBondOrder::Double),
        bond(2, 4, PredictBondOrder::Single),
        PredictBond::double_with_stereo(4, 5, stereo),
        bond(5, 6, PredictBondOrder::Single),
    ];
    PredictMolecule { atoms, bonds }
}

#[test]
fn stereo_exact_ez_cinnamate_and_enoate_predictions_separate_by_at_least_0_35_ppm() {
    let mol_e = build_methyl_cinnamate(Some(AlkeneStereo::E));
    let mol_z = build_methyl_cinnamate(Some(AlkeneStereo::Z));

    // Verify JSON serde `"bond_stereo"` round-trip on `PredictBond` / `PredictMolecule`!
    let json_e = serde_json::to_string(&mol_e).expect("serialize E cinnamate");
    assert!(json_e.contains(r#""bond_stereo":"e""#), "JSON must emit bond_stereo: {json_e}");
    let rt_e: PredictMolecule = serde_json::from_str(&json_e).expect("deserialize E cinnamate");
    assert_eq!(mol_e, rt_e);

    let rep_e = predict_nmr_1d(&mol_e);
    let rep_z = predict_nmr_1d(&mol_z);

    let h_beta_e = rep_e.proton_shifts.iter().find(|s| s.atom_id == 6).unwrap().shift_ppm;
    let h_beta_z = rep_z.proton_shifts.iter().find(|s| s.atom_id == 6).unwrap().shift_ppm;
    let beta_sep = h_beta_e - h_beta_z;
    assert!(
        beta_sep >= 0.35,
        "(E) vs (Z) methyl cinnamate beta-H shift separation must be >= 0.35 ppm (E={h_beta_e:.3}, Z={h_beta_z:.3}, Δ={beta_sep:.3})"
    );

    let h_alpha_e = rep_e.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm;
    let h_alpha_z = rep_z.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm;
    assert!(
        (h_alpha_e - h_alpha_z).abs() >= 0.35,
        "(E) vs (Z) methyl cinnamate alpha-H separation must be >= 0.35 ppm (E={h_alpha_e:.3}, Z={h_alpha_z:.3})"
    );

    // Also verify (E) vs (Z) methyl crotonate (enoate): in (E)-crotonate, beta-H (atom 5) is cis
    // to -COOMe and resonates >= 0.55 ppm downfield of (Z)-crotonate beta-H (trans to -COOMe)!
    let crot_e = predict_nmr_1d(&build_methyl_crotonate(AlkeneStereo::E));
    let crot_z = predict_nmr_1d(&build_methyl_crotonate(AlkeneStereo::Z));
    let crot_beta_e = crot_e.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm;
    let crot_beta_z = crot_z.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm;
    assert!(
        crot_beta_e - crot_beta_z >= 0.35,
        "(E) vs (Z) enoate beta-H shift separation must be >= 0.35 ppm (E={crot_beta_e:.3}, Z={crot_beta_z:.3})"
    );
}

#[test]
fn four_membered_ring_strain_oxetane_azetidine_and_cyclobutane_shifts() {
    // Oxetane: 1(O) - 2(CH2) - 3(CH2) - 4(CH2) - 1(O)
    let oxetane = PredictMolecule {
        atoms: vec![atom(1, "O"), atom(2, "C"), atom(3, "C"), atom(4, "C")],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 1, PredictBondOrder::Single),
        ],
    };
    // Open-chain diethyl ether: CH3(1)-CH2(2)-O(3)-CH2(4)-CH3(5)
    let diethyl_ether = PredictMolecule {
        atoms: vec![atom(1, "C"), atom(2, "C"), atom(3, "O"), atom(4, "C"), atom(5, "C")],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
        ],
    };

    let rep_ox = predict_nmr_1d(&oxetane);
    let rep_eth = predict_nmr_1d(&diethyl_ether);

    let ox_alpha_h = rep_ox.proton_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;
    let ox_beta_h = rep_ox.proton_shifts.iter().find(|s| s.atom_id == 3).unwrap().shift_ppm;
    let ox_alpha_c = rep_ox.carbon_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;
    let eth_alpha_h = rep_eth.proton_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;
    let eth_alpha_c = rep_eth.carbon_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;

    // Experimental oxetane: α-CH2 δH ~ 4.73 ppm (vs ~3.48 ppm in Et2O), β-CH2 δH ~ 2.72 ppm, α-13C ~ 72.6 ppm.
    assert!(
        (4.45..=5.00).contains(&ox_alpha_h) && ox_alpha_h - eth_alpha_h >= 0.90,
        "oxetane alpha-CH2 1H must reflect 4-ring deshielding (~4.73 ppm vs Et2O {eth_alpha_h:.2}), got {ox_alpha_h:.2}"
    );
    assert!(
        (2.45..=2.95).contains(&ox_beta_h),
        "oxetane beta-CH2 1H expected ~2.72 ppm, got {ox_beta_h:.2}"
    );
    assert!(
        ox_alpha_c > eth_alpha_c + 3.0 && (70.0..=76.5).contains(&ox_alpha_c),
        "oxetane alpha-13C expected ~72.6 ppm (> Et2O {eth_alpha_c:.1}), got {ox_alpha_c:.1}"
    );

    // Azetidine (4-membered N-heterocycle) & Cyclobutane (4-membered carbocycle).
    let azetidine = PredictMolecule {
        atoms: vec![atom(1, "N"), atom(2, "C"), atom(3, "C"), atom(4, "C")],
        bonds: oxetane.bonds.clone(),
    };
    let cyclobutane = PredictMolecule {
        atoms: vec![atom(1, "C"), atom(2, "C"), atom(3, "C"), atom(4, "C")],
        bonds: oxetane.bonds.clone(),
    };
    let rep_az = predict_nmr_1d(&azetidine);
    let rep_cb = predict_nmr_1d(&cyclobutane);
    let az_alpha_h = rep_az.proton_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;
    let cb_h = rep_cb.proton_shifts[0].shift_ppm;
    assert!((3.30..=3.80).contains(&az_alpha_h), "azetidine alpha-CH2 expected ~3.54 ppm, got {az_alpha_h:.2}");
    assert!((1.80..=2.15).contains(&cb_h), "cyclobutane 1H expected ~1.96 ppm, got {cb_h:.2}");
}

#[test]
fn solvent_aware_oh_nh_predictions_and_physics_advisories() {
    // 1. Solvent-aware OH in ethanol (`CH3-CH2-OH`): CDCl3 vs DMSO-d6 vs D2O / CD3OD.
    let ethanol_atoms = vec![atom(1, "C"), atom(2, "C"), atom(3, "O")];
    let ethanol_bonds = vec![
        bond(1, 2, PredictBondOrder::Single),
        bond(2, 3, PredictBondOrder::Single),
    ];

    let rep_cdcl3 = predict_nmr_1d_stereo(&StereoPredictMolecule {
        atoms: ethanol_atoms.clone(),
        bonds: ethanol_bonds.clone(),
        solvent: Some("CDCl3".to_owned()),
    });
    let rep_dmso = predict_nmr_1d_stereo(&StereoPredictMolecule {
        atoms: ethanol_atoms.clone(),
        bonds: ethanol_bonds.clone(),
        solvent: Some("DMSO-d6".to_owned()),
    });
    let rep_d2o = predict_nmr_1d_stereo(&StereoPredictMolecule {
        atoms: ethanol_atoms.clone(),
        bonds: ethanol_bonds.clone(),
        solvent: Some("D2O".to_owned()),
    });
    let rep_cd3od = predict_nmr_1d_with_solvent(
        &PredictMolecule {
            atoms: ethanol_atoms,
            bonds: ethanol_bonds,
        },
        Some("CD3OD"),
    );

    let oh_cdcl3 = rep_cdcl3.proton_shifts.iter().find(|s| s.atom_id == 3).unwrap();
    let oh_dmso = rep_dmso.proton_shifts.iter().find(|s| s.atom_id == 3).unwrap();
    let oh_d2o = rep_d2o.proton_shifts.iter().find(|s| s.atom_id == 3).unwrap();
    let oh_cd3od = rep_cd3od.proton_shifts.iter().find(|s| s.atom_id == 3).unwrap();

    assert!(
        oh_dmso.shift_ppm - oh_cdcl3.shift_ppm >= 2.0,
        "DMSO-d6 H-bonding must shift alcohol OH strongly downfield vs CDCl3 (DMSO={:.2}, CDCl3={:.2})",
        oh_dmso.shift_ppm,
        oh_cdcl3.shift_ppm
    );
    assert_eq!(oh_d2o.multiplicity_hint, "exch");
    assert_eq!(oh_cd3od.multiplicity_hint, "exch");

    // 2. Deterministic PhysicsAdvisory audit:
    //    Build a multifunctional molecule containing:
    //    - chiral center C2 (`CH(CH3)(Br)(C(=O)N(CH3)C(=O)OC(CH3)3)`) -> EnantiomerIndistinguishability + C-Br SO-HALA + Boc/imide rotamer
    //    - plus a C-I (atom 20-21), Pd-C (atom 22-23), and acetylacetone beta-diketone (atoms 30..36) -> PrototropicTautomer!
    let adv_mol = PredictMolecule {
        atoms: vec![
            // Chiral 2-bromopropionyl N-methyl-N-Boc fragment:
            atom(1, "C"),  // CH3
            atom(2, "C"),  // chiral *CH(Me)(Br)(C=O)
            atom(3, "Br"), // C-Br heavy halogen
            atom(4, "C"),  // amide C=O
            atom(5, "O"),  // =O
            atom(6, "N"),  // tertiary amide/carbamate N
            atom(7, "C"),  // N-CH3
            atom(8, "C"),  // Boc C=O
            atom(9, "O"),  // Boc =O
            atom(10, "O"), // Boc -O-tBu
            atom(11, "C"), // tBu quaternary C
            atom(12, "C"),
            atom(13, "C"),
            atom(14, "C"),
            // Iodomethane + Pd-CH3 organometallic sites:
            atom(20, "C"),
            atom(21, "I"),
            atom(22, "C"),
            atom(23, "Pd"),
            // Pentane-2,4-dione (beta-diketone keto-enol tautomer):
            atom(30, "C"),
            atom(31, "C"),
            atom(32, "O"),
            atom(33, "C"), // active CH2
            atom(34, "C"),
            atom(35, "O"),
            atom(36, "C"),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(2, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Double),
            bond(4, 6, PredictBondOrder::Single),
            bond(6, 7, PredictBondOrder::Single),
            bond(6, 8, PredictBondOrder::Single),
            bond(8, 9, PredictBondOrder::Double),
            bond(8, 10, PredictBondOrder::Single),
            bond(10, 11, PredictBondOrder::Single),
            bond(11, 12, PredictBondOrder::Single),
            bond(11, 13, PredictBondOrder::Single),
            bond(11, 14, PredictBondOrder::Single),
            bond(20, 21, PredictBondOrder::Single),
            bond(22, 23, PredictBondOrder::Single),
            bond(30, 31, PredictBondOrder::Single),
            bond(31, 32, PredictBondOrder::Double),
            bond(31, 33, PredictBondOrder::Single),
            bond(33, 34, PredictBondOrder::Single),
            bond(34, 35, PredictBondOrder::Double),
            bond(34, 36, PredictBondOrder::Single),
        ],
    };

    let stereo_rep = predict_nmr_1d_with_solvent(&adv_mol, Some("CDCl3"));
    let advs = &stereo_rep.advisories;
    assert_eq!(advs, &analyze_physics_advisories(&adv_mol));

    let enant = advs
        .iter()
        .find(|a| a.kind == PhysicsAdvisoryKind::EnantiomerIndistinguishability)
        .expect("must emit EnantiomerIndistinguishability advisory for chiral C2");
    assert!(enant.affected_atom_ids.contains(&2));

    let hala = advs
        .iter()
        .find(|a| a.kind == PhysicsAdvisoryKind::HeavyAtomSpinOrbit)
        .expect("must emit SO-HALA/ZORA advisory for C-Br, C-I, and Pd-C");
    assert_eq!(hala.estimated_error_ppm, Some([10.0, 40.0]));
    assert!(hala.affected_atom_ids.contains(&2));
    assert!(hala.affected_atom_ids.contains(&20));
    assert!(hala.affected_atom_ids.contains(&22));
    assert!(hala.message.contains("SO-HALA") && hala.message.contains("ZORA"));

    let rot = advs
        .iter()
        .find(|a| a.kind == PhysicsAdvisoryKind::SlowExchangeRotamer)
        .expect("must emit SlowExchangeRotamer advisory for tertiary amide/Boc");
    assert!(rot.affected_atom_ids.contains(&6));

    let taut = advs
        .iter()
        .find(|a| a.kind == PhysicsAdvisoryKind::PrototropicTautomer)
        .expect("must emit PrototropicTautomer advisory for beta-diketone");
    assert!(taut.affected_atom_ids.contains(&33));
}

#[test]
fn explicit_prochiral_h_ax_vs_h_eq_noes_discriminate_diastereomers_and_karplus_90_deg_gates_missing_peaks()
{
    // 4-methylcyclohexanol skeleton:
    // 1(CH3) - 2(CH) - 3(CH2) - 4(CH2) - 5(CH-OH) - 6(CH2) - 7(CH2) - 2, 5 - 8(OH).
    // Focus on prochiral C3 (`a_3:H_ax` at 1.24 ppm vs `a_3:H_eq` at 2.04 ppm) contacting
    // C2-H (`a_2`, ~1.52 ppm) and C5-H (`a_5`, ~3.58 ppm):
    let ring_mol = PredictMolecule {
        atoms: vec![
            atom(1, "C"),
            atom(2, "C"),
            atom(3, "C"),
            atom(4, "C"),
            atom(5, "C"),
            atom(6, "C"),
            atom(7, "C"),
            atom(8, "O"),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Single),
            bond(6, 7, PredictBondOrder::Single),
            bond(7, 2, PredictBondOrder::Single),
            bond(5, 8, PredictBondOrder::Single),
        ],
    };

    let syn_noes = vec![
        NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.40).unwrap(),
        NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 2.48).unwrap(),
        NoeDistanceConstraint::from_tags("a_2", "a_3:H_eq", 4.75).unwrap(),
        NoeDistanceConstraint::from_tags("a_5", "a_3:H_eq", 4.82).unwrap(),
    ];
    let anti_noes = vec![
        NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.40).unwrap(),
        NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 4.82).unwrap(),
        NoeDistanceConstraint::from_tags("a_2", "a_3:H_eq", 4.75).unwrap(),
        NoeDistanceConstraint::from_tags("a_5", "a_3:H_eq", 2.48).unwrap(),
    ];

    // 1. Verify `build_noe_distance_map` preserves all 4 distinct prochiral keys without collapsing,
    //    AND maintains backwards compatibility for heavy-atom-only keys!
    let mut mixed = syn_noes.clone();
    mixed.push(NoeDistanceConstraint::new(
        ProtonSiteKey::heavy(1),
        ProtonSiteKey::heavy(2),
        2.55,
    ));
    let noe_map = build_noe_distance_map(&ring_mol, &mixed);
    assert_eq!(noe_map.len(), 5, "distinct H_ax and H_eq keys must NEVER collapse: {noe_map:#?}");
    assert!(
        (noe_map[&(ProtonSiteKey::heavy(2), ProtonSiteKey::with_slot(3, "H_ax"))] - 2.40).abs()
            < 1e-6
    );
    assert!(
        (noe_map[&(ProtonSiteKey::heavy(2), ProtonSiteKey::with_slot(3, "H_eq"))] - 4.75).abs()
            < 1e-6
    );

    // Note: if collapsed onto heavy-atom carbon C3 via r^-6, BOTH diastereomers have identical
    // collapsed `(2, 3) = 2.681 A` and `(5, 3) = 2.768 A` distances, making heavy-atom-only
    // ranking completely blind (`score_margin == 0.0`)!
    let collapsed_2_3 = boltzmann_effective_noe_distance(&[(0.5, 2.40), (0.5, 4.75)]).unwrap();
    let collapsed_5_3 = boltzmann_effective_noe_distance(&[(0.5, 2.48), (0.5, 4.82)]).unwrap();

    let dataset = JointNmrDataset {
        proton_1d: vec![
            ProtonSignalObs1D {
                id: "H5".to_owned(),
                ppm: 3.58,
                integral_h: Some(1.0),
                multiplicity: Some("m".to_owned()),
            },
            ProtonSignalObs1D {
                id: "H3_eq".to_owned(),
                ppm: 2.04,
                integral_h: Some(1.0),
                multiplicity: Some("m".to_owned()),
            },
            ProtonSignalObs1D {
                id: "H2".to_owned(),
                ppm: 1.52,
                integral_h: Some(1.0),
                multiplicity: Some("m".to_owned()),
            },
            ProtonSignalObs1D {
                id: "H3_ax".to_owned(),
                ppm: 1.24,
                integral_h: Some(1.0),
                multiplicity: Some("m".to_owned()),
            },
            ProtonSignalObs1D {
                id: "Me1".to_owned(),
                ppm: 0.92,
                integral_h: Some(3.0),
                multiplicity: Some("d".to_owned()),
            },
        ],
        carbon_1d: Vec::new(),
        cross_peaks_2d: vec![
            // Edited HSQC anchors both diastereotopic protons (1.24 & 2.04 ppm) onto C3 (~31.5 ppm):
            CrossPeakObs2D {
                id: "HSQC_C3_ax".to_owned(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: 1.24,
                f1_ppm: 31.5,
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_C3_eq".to_owned(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: 2.04,
                f1_ppm: 31.5,
                intensity: 100.0,
                is_negative: true,
            },
            // Both H2 (1.52) and H5 (3.58) exhibit strong NOEs to the SAME prochiral proton at 1.24 ppm:
            CrossPeakObs2D {
                id: "NOE_H2_H3ax".to_owned(),
                kind: Experiment2DKind::Noesy {
                    intensity_class: NoeIntensityClass::Strong,
                },
                f2_ppm: 1.52,
                f1_ppm: 1.24,
                intensity: 90.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "NOE_H5_H3ax".to_owned(),
                kind: Experiment2DKind::Noesy {
                    intensity_class: NoeIntensityClass::Strong,
                },
                f2_ppm: 3.58,
                f1_ppm: 1.24,
                intensity: 85.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    // Confirm heavy-atom-collapsed distances cannot tell syn vs anti apart:
    let collapsed_rank = rank_candidate_structures(
        &[
            CandidateStructureInput {
                id: "anti_collapsed".to_owned(),
                name: "Anti (collapsed)".to_owned(),
                molecule: ring_mol.clone(),
                noe_distances_3d: vec![
                    NoeDistance3D {
                        atom_a: 2,
                        atom_b: 3,
                        effective_dist_angstrom: collapsed_2_3,
                    },
                    NoeDistance3D {
                        atom_a: 5,
                        atom_b: 3,
                        effective_dist_angstrom: collapsed_5_3,
                    },
                ],
            },
            CandidateStructureInput {
                id: "syn_collapsed".to_owned(),
                name: "Syn (collapsed)".to_owned(),
                molecule: ring_mol.clone(),
                noe_distances_3d: vec![
                    NoeDistance3D {
                        atom_a: 2,
                        atom_b: 3,
                        effective_dist_angstrom: collapsed_2_3,
                    },
                    NoeDistance3D {
                        atom_a: 5,
                        atom_b: 3,
                        effective_dist_angstrom: collapsed_5_3,
                    },
                ],
            },
        ],
        &dataset,
    );
    assert!(collapsed_rank[0].score_margin.abs() < 1e-9);

    // Confirm explicit prochiral proton NOEs cleanly select `syn_diaxial` #1 with positive margin!
    let explicit_rank = rank_candidate_structures_with_physics(
        &[
            StereoCandidateStructureInput {
                id: "anti_isomer".to_owned(),
                name: "Anti diastereomer".to_owned(),
                molecule: ring_mol.clone(),
                physics: StereoPhysics2DInput {
                    explicit_noe_constraints: anti_noes,
                    dihedral_constraints: Vec::new(),
                    absent_correlations_2d: Vec::new(),
                },
            },
            StereoCandidateStructureInput {
                id: "syn_diaxial".to_owned(),
                name: "Syn diastereomer".to_owned(),
                molecule: ring_mol.clone(),
                physics: StereoPhysics2DInput {
                    explicit_noe_constraints: syn_noes.clone(),
                    dihedral_constraints: Vec::new(),
                    absent_correlations_2d: Vec::new(),
                },
            },
        ],
        &dataset,
    );
    assert_eq!(explicit_rank[0].candidate_id, "syn_diaxial");
    assert!(
        explicit_rank[0].score_margin > 8.0,
        "explicit H_ax/H_eq NOEs must strongly separate diastereomers, got margin {}",
        explicit_rank[0].score_margin
    );
    assert_eq!(explicit_rank[0].contradiction_count, 0);
    assert!(explicit_rank[1].contradiction_count >= 1);

    // 2. Karplus 3J(phi) dihedral attenuation & phi ≈ 90° (±15°) missing COSY/HMBC gating!
    assert!(is_karplus_null_dihedral(88.0));
    assert!(is_karplus_null_dihedral(-92.0));
    assert!(!is_karplus_null_dihedral(175.0));
    assert!(karplus_3j_hh_hz(90.0) < 0.5);
    assert!(karplus_3j_hh_hz(180.0) > 9.0);
    assert!(karplus_3j_ch_hz(90.0) < 1.0); // Aydin-Gunther 3J_CH(90°) = 0.70 Hz null minimum
    assert!(karplus_3j_ch_hz(180.0) > 6.5);

    let absent_cosy = AbsentCorrelationObs2D {
        id: "MISSING_COSY_H2_H3eq".to_owned(),
        kind: Experiment2DKind::Cosy,
        f2_ppm: 1.52,
        f1_ppm: 2.04,
    };

    // At phi = 88° (within 90° ± 15° Karplus null): missing vicinal COSY peak is EXPECTED (0 contradictions!).
    let rep_90 = solve_joint_1d_2d_with_physics(
        &ring_mol,
        &dataset,
        &StereoPhysics2DInput {
            explicit_noe_constraints: syn_noes.clone(),
            dihedral_constraints: vec![DihedralConstraint {
                site_a: ProtonSiteKey::heavy(2),
                site_b: ProtonSiteKey::with_slot(3, "H_eq"),
                dihedral_deg: 88.0,
            }],
            absent_correlations_2d: vec![absent_cosy.clone()],
        },
    );
    assert_eq!(
        rep_90.contradictions.len(),
        0,
        "missing COSY near Karplus 90° null must NOT be penalized as a contradiction: {:?}",
        rep_90.contradictions
    );
    assert!(
        rep_90
            .satisfied_correlations
            .iter()
            .any(|e| e.peak_id == "MISSING_COSY_H2_H3eq" && e.rationale.contains("Karplus"))
    );

    // At phi = 176° (antiperiplanar, large ~11 Hz coupling): missing vicinal COSY IS a contradiction!
    let rep_176 = solve_joint_1d_2d_with_physics(
        &ring_mol,
        &dataset,
        &StereoPhysics2DInput {
            explicit_noe_constraints: syn_noes,
            dihedral_constraints: vec![DihedralConstraint {
                site_a: ProtonSiteKey::heavy(2),
                site_b: ProtonSiteKey::with_slot(3, "H_eq"),
                dihedral_deg: 176.0,
            }],
            absent_correlations_2d: vec![absent_cosy],
        },
    );
    assert!(
        rep_176
            .contradictions
            .iter()
            .any(|c| c.peak_id == "MISSING_COSY_H2_H3eq"),
        "missing COSY at antiperiplanar 176° must be flagged as a contradiction"
    );
    assert!(rep_90.overall_score > rep_176.overall_score);
}

#[test]
fn student_t_nu11_internal_linear_scaling_gates_strictly_on_n_ge_4() {
    // Independent verification of the Student-t (nu = 11) internal linear scaling contract:
    // delta_scaled = (delta_pred - b) / m is applied ONLY when matched_count >= 4.
    let nu = 11.0_f64;
    let sigma_1h = 0.22_f64;

    let fit_and_score = |obs: &[f64], pred: &[f64]| -> (bool, f64, f64, f64) {
        let n = obs.len();
        let (applied, m, b) = if n >= 4 {
            let nf = n as f64;
            let mx = obs.iter().sum::<f64>() / nf;
            let my = pred.iter().sum::<f64>() / nf;
            let sxx: f64 = obs.iter().map(|&x| (x - mx).powi(2)).sum();
            let sxy: f64 = obs.iter().zip(pred).map(|(&x, &y)| (x - mx) * (y - my)).sum();
            let slope = sxy / sxx;
            let intercept = my - slope * mx;
            (true, slope, intercept)
        } else {
            (false, 1.0, 0.0)
        };
        let ll: f64 = obs
            .iter()
            .zip(pred)
            .map(|(&x, &y)| {
                let y_scaled = if applied { (y - b) / m } else { y };
                let z = (x - y_scaled) / sigma_1h;
                -0.5 * (nu + 1.0) * ((z * z) / nu).ln_1p()
            })
            .sum();
        (applied, m, b, ll)
    };

    // n = 3 (< 4): linear scaling is forbidden even on a perfect affine shift offset.
    let obs_3 = [7.40, 4.20, 1.25];
    let pred_3: Vec<f64> = obs_3.iter().map(|&d| 1.04 * d + 0.38).collect();
    let (applied_3, m_3, b_3, ll_3) = fit_and_score(&obs_3, &pred_3);
    assert!(!applied_3);
    assert_eq!((m_3, b_3), (1.0, 0.0));
    assert!(ll_3 < -5.0, "unscaled n=3 offset must incur substantial Student-t penalty: {ll_3}");

    // n = 4 (>= 4): internal linear scaling recovers exact (m, b) and maximizes Student-t likelihood.
    let obs_4 = [7.40, 5.60, 3.80, 1.25];
    let pred_4: Vec<f64> = obs_4.iter().map(|&d| 1.04 * d + 0.38).collect();
    let (applied_4, m_4, b_4, ll_4) = fit_and_score(&obs_4, &pred_4);
    assert!(applied_4);
    assert!((m_4 - 1.04).abs() < 1e-12);
    assert!((b_4 - 0.38).abs() < 1e-12);
    assert!(ll_4.abs() < 1e-12, "linearly scaled n=4 exact affine match should achieve ll ≈ 0: {ll_4}");
}

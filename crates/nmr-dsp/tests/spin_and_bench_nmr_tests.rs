//! Integration tests and release-mode timing checks for exact spin-Hamiltonian
//! simulation/fitting (`spin_sim`) and benchtop/high-field 1D NMR experiments (`bench_nmr`).

use std::f64::consts::PI;
use std::time::Instant;

use nmr_dsp::bench_nmr::{
    D2oShakeConfig, IrradiationSpec, NoeDistanceTier, PureShiftStitchConfig, Selective1DConfig,
    Selective1DExperiment, VtFitConfig, VtSpectrumTrace, WideSweepConfig, WideSweepRegion,
    analyze_d2o_shake, analyze_selective_1d, analyze_wide_sweep_1d,
    bloch_mcconnell_2site_lineshape, coalescence_rate_approx, fit_vt_bloch_mcconnell_eyring,
    process_wide_sweep_fid_1d, stitch_pureshift_chunks,
};
use nmr_dsp::fft::{FftCache, fftshift, zero_fill_to};
use nmr_dsp::spin_sim::{
    MAX_INTERACTIVE_FIT_BLOCKS, SpinCoupling, SpinFitConfig, SpinGroup, SpinIsotope, SpinSystem,
    composite_spin_irreps, fit_spin_system, simulate_spin_system, simulate_spin_transitions,
};
use num_complex::Complex64;

fn linspace(start: f64, end: f64, n: usize) -> Vec<f64> {
    let step = (end - start) / ((n - 1) as f64);
    (0..n).map(|i| start + (i as f64) * step).collect()
}

fn add_lorentzian(axis: &[f64], out: &mut [f64], center: f64, area: f64, fwhm: f64) {
    let g = 0.5 * fwhm;
    let g2 = g * g;
    let pref = area * g / PI;
    for (y, &x) in out.iter_mut().zip(axis.iter()) {
        let dx = x - center;
        *y += pref / (dx * dx + g2);
    }
}

fn count_leaves(node: &nmr_dsp::spin_sim::JTreeNode) -> usize {
    if node.children.is_empty() {
        1
    } else {
        node.children.iter().map(count_leaves).sum()
    }
}

// ============================================================================
// 1. Exact Spin-Hamiltonian Simulation & Iterative Fitting Tests
// ============================================================================

#[test]
fn ab_strong_coupling_analytical_and_interactive_fit() {
    let sf = 500.0;
    let nu_a_hz = 1500.0;
    let nu_b_hz = 1518.0; // delta = 18 Hz, J = 12 Hz -> strong roof effect
    let j_ab = 12.0;
    let true_sys = SpinSystem {
        observe: SpinIsotope::H1,
        sf_mhz: sf,
        spins: vec![
            SpinGroup::single("HA", SpinIsotope::H1, nu_a_hz / sf),
            SpinGroup::single("HB", SpinIsotope::H1, nu_b_hz / sf),
        ],
        couplings: vec![SpinCoupling::new(0, 1, j_ab)],
        fwhm_hz: 1.0,
    };

    let freq_hz = linspace(1470.0, 1548.0, 512);
    let sim = simulate_spin_system(&true_sys, &freq_hz).expect("AB sim");
    assert_eq!(sim.transitions.len(), 4, "AB quartet must have 4 lines");

    // Exact closed-form AB analytical check.
    let avg = 0.5 * (nu_a_hz + nu_b_hz);
    let delta = nu_b_hz - nu_a_hz;
    let c = 0.5 * (delta * delta + j_ab * j_ab).sqrt();
    let expected_freqs = [
        avg - c - 0.5 * j_ab,
        avg - c + 0.5 * j_ab,
        avg + c - 0.5 * j_ab,
        avg + c + 0.5 * j_ab,
    ];
    let sin2th = j_ab / (2.0 * c);
    let expected_ints = [
        0.5 * (1.0 - sin2th),
        0.5 * (1.0 + sin2th),
        0.5 * (1.0 + sin2th),
        0.5 * (1.0 - sin2th),
    ];
    for (tr, (&ef, &ei)) in sim
        .transitions
        .iter()
        .zip(expected_freqs.iter().zip(expected_ints.iter()))
    {
        assert!((tr.freq_hz - ef).abs() < 1e-9, "AB freq mismatch: {} vs {}", tr.freq_hz, ef);
        assert!((tr.intensity - ei).abs() < 1e-9, "AB int mismatch: {} vs {}", tr.intensity, ei);
    }

    // Perturbed initial guess for interactive fitting.
    let mut init = true_sys.clone();
    init.spins[0].shift_ppm = (nu_a_hz - 1.8) / sf;
    init.spins[1].shift_ppm = (nu_b_hz + 1.5) / sf;
    init.couplings[0].j_hz = j_ab - 1.4;
    init.fwhm_hz = 1.3;

    let t0 = Instant::now();
    let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default())
        .expect("AB fit");
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1e3;
    println!("AB fit: {elapsed_ms:.3} ms, iters={}, norm_rms={:.2e}", fit.iterations, fit.normalized_rms);

    let err_a = (fit.refined_shifts_hz[0] - nu_a_hz).abs();
    let err_b = (fit.refined_shifts_hz[1] - nu_b_hz).abs();
    let err_j = (fit.refined_couplings[0].j_hz - j_ab).abs();
    assert!(err_a <= 0.03, "AB |d_nu_A| = {err_a:.5} Hz > 0.03 Hz");
    assert!(err_b <= 0.03, "AB |d_nu_B| = {err_b:.5} Hz > 0.03 Hz");
    assert!(err_j <= 0.05, "AB |d_J| = {err_j:.5} Hz > 0.05 Hz");
    #[cfg(not(debug_assertions))]
    assert!(elapsed_ms < 16.0, "AB release fit took {elapsed_ms:.2} ms >= 16 ms");
}

#[test]
fn abx_three_spin_simulation_and_interactive_fit() {
    let sf = 500.0;
    let nu_a = 1800.0;
    let nu_b = 1824.0;
    let nu_x = 2400.0;
    let j_ab = 14.2;
    let j_ax = 6.8;
    let j_bx = 3.4;

    let true_sys = SpinSystem {
        observe: SpinIsotope::H1,
        sf_mhz: sf,
        spins: vec![
            SpinGroup::single("HA", SpinIsotope::H1, nu_a / sf),
            SpinGroup::single("HB", SpinIsotope::H1, nu_b / sf),
            SpinGroup::single("HX", SpinIsotope::H1, nu_x / sf),
        ],
        couplings: vec![
            SpinCoupling::new(0, 1, j_ab),
            SpinCoupling::new(0, 2, j_ax),
            SpinCoupling::new(1, 2, j_bx),
        ],
        fwhm_hz: 1.0,
    };

    // Fit across the AB + X region using a focused grid covering both multiplets.
    let mut freq_hz = linspace(1765.0, 1860.0, 320);
    freq_hz.extend(linspace(2370.0, 2430.0, 192));
    let sim = simulate_spin_system(&true_sys, &freq_hz).expect("ABX sim");
    let total_int: f64 = sim.transitions.iter().map(|t| t.intensity).sum();
    assert!((total_int - 3.0).abs() < 1e-6, "ABX total area should equal 3.0, got {total_int}");

    let mut init = true_sys.clone();
    init.spins[0].shift_ppm = (nu_a + 1.1) / sf;
    init.spins[1].shift_ppm = (nu_b - 1.0) / sf;
    init.spins[2].shift_ppm = (nu_x + 0.9) / sf;
    init.couplings[0].j_hz = j_ab - 0.9;
    init.couplings[1].j_hz = j_ax + 0.8;
    init.couplings[2].j_hz = j_bx - 0.7;

    let t0 = Instant::now();
    let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default())
        .expect("ABX fit");
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1e3;
    println!("ABX fit: {elapsed_ms:.3} ms, iters={}, norm_rms={:.2e}", fit.iterations, fit.normalized_rms);

    for (k, &truth) in [nu_a, nu_b, nu_x].iter().enumerate() {
        let err = (fit.refined_shifts_hz[k] - truth).abs();
        assert!(err <= 0.03, "ABX |d_nu[{k}]| = {err:.5} Hz > 0.03 Hz");
    }
    for (k, &truth) in [j_ab, j_ax, j_bx].iter().enumerate() {
        let err = (fit.refined_couplings[k].j_hz - truth).abs();
        assert!(err <= 0.05, "ABX |d_J[{k}]| = {err:.5} Hz > 0.05 Hz");
    }
    #[cfg(not(debug_assertions))]
    assert!(elapsed_ms < 16.0, "ABX release fit took {elapsed_ms:.2} ms >= 16 ms");
}

#[test]
fn aabb_prime_four_spin_symmetry_and_interactive_fit() {
    let sf = 500.0;
    let nu_a = 3650.0; // 7.30 ppm
    let nu_b = 3510.0; // 7.02 ppm
    let j_ortho = 8.6;
    let j_para = 0.5;
    let j_meta_aa = 2.4;
    let j_meta_bb = 2.1;

    let true_sys = SpinSystem {
        observe: SpinIsotope::H1,
        sf_mhz: sf,
        spins: vec![
            SpinGroup::single("HA", SpinIsotope::H1, nu_a / sf),
            SpinGroup::single("HA'", SpinIsotope::H1, nu_a / sf),
            SpinGroup::single("HB", SpinIsotope::H1, nu_b / sf),
            SpinGroup::single("HB'", SpinIsotope::H1, nu_b / sf),
        ],
        couplings: vec![
            SpinCoupling::new(0, 2, j_ortho),
            SpinCoupling::new(1, 3, j_ortho),
            SpinCoupling::new(0, 3, j_para),
            SpinCoupling::new(1, 2, j_para),
            SpinCoupling::new(0, 1, j_meta_aa),
            SpinCoupling::new(2, 3, j_meta_bb),
        ],
        fwhm_hz: 1.0,
    };

    let freq_hz = linspace(3480.0, 3680.0, 480);
    let sim = simulate_spin_system(&true_sys, &freq_hz).expect("AA'BB' sim");
    let total_int: f64 = sim.transitions.iter().map(|t| t.intensity).sum();
    assert!((total_int - 4.0).abs() < 1e-6, "AA'BB' total area should equal 4.0, got {total_int}");
    assert!(
        sim.transitions.len() >= 12,
        "AA'BB' must exhibit second-order splitting (>12 lines), got {}",
        sim.transitions.len()
    );

    // Perturbed initial guess preserving AA'BB' chemical symmetry ties.
    let mut init = true_sys.clone();
    init.spins[0].shift_ppm = (nu_a + 1.0) / sf;
    init.spins[1].shift_ppm = (nu_a + 1.0) / sf;
    init.spins[2].shift_ppm = (nu_b - 1.1) / sf;
    init.spins[3].shift_ppm = (nu_b - 1.1) / sf;
    init.couplings[0].j_hz = j_ortho - 0.7;
    init.couplings[1].j_hz = j_ortho - 0.7;
    init.couplings[2].j_hz = j_para + 0.4;
    init.couplings[3].j_hz = j_para + 0.4;
    init.couplings[4].j_hz = j_meta_aa + 0.4;
    init.couplings[5].j_hz = j_meta_bb - 0.3;

    let cfg = SpinFitConfig {
        tie_identical_initial_params: true,
        ..SpinFitConfig::default()
    };

    let t0 = Instant::now();
    let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &cfg).expect("AA'BB' fit");
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1e3;
    println!(
        "AA'BB' fit: {elapsed_ms:.3} ms, iters={}, norm_rms={:.2e}",
        fit.iterations, fit.normalized_rms
    );

    assert!((fit.refined_shifts_hz[0] - nu_a).abs() <= 0.03);
    assert!((fit.refined_shifts_hz[2] - nu_b).abs() <= 0.03);
    assert!((fit.refined_couplings[0].j_hz - j_ortho).abs() <= 0.05);
    assert!((fit.refined_couplings[2].j_hz - j_para).abs() <= 0.05);
    // In exact AA'BB', K = J_AA' + J_BB' and |M| = |J_AA' - J_BB'| are uniquely determined.
    let k_fit = fit.refined_couplings[4].j_hz + fit.refined_couplings[5].j_hz;
    let k_true = j_meta_aa + j_meta_bb;
    assert!((k_fit - k_true).abs() <= 0.05, "AA'BB' |dK| = {:.5}", (k_fit - k_true).abs());
    #[cfg(not(debug_assertions))]
    assert!(elapsed_ms < 16.0, "AA'BB' release fit took {elapsed_ms:.2} ms >= 16 ms");
}

#[test]
fn ddd_multiplet_jtree_and_interactive_fit() {
    let sf = 500.0;
    let nu_obs = 2600.0; // 5.20 ppm observed CH
    let j1 = 11.4;
    let j2 = 6.2;
    let j3 = 2.5;
    let true_sys = SpinSystem {
        observe: SpinIsotope::H1,
        sf_mhz: sf,
        spins: vec![
            SpinGroup::single("H_obs", SpinIsotope::H1, nu_obs / sf),
            SpinGroup::single("H_a", SpinIsotope::H1, 1.80),
            SpinGroup::single("H_b", SpinIsotope::H1, 2.75),
            SpinGroup::single("H_c", SpinIsotope::H1, 7.20),
        ],
        couplings: vec![
            SpinCoupling::new(0, 1, j1),
            SpinCoupling::new(0, 2, j2),
            SpinCoupling::new(0, 3, j3),
        ],
        fwhm_hz: 0.9,
    };

    let freq_hz = linspace(nu_obs - 25.0, nu_obs + 25.0, 400);
    let sim = simulate_spin_system(&true_sys, &freq_hz).expect("ddd sim");
    assert_eq!(count_leaves(&sim.j_trees[0]), 8, "ddd J-tree must have 8 leaves");

    let mut init = true_sys.clone();
    init.spins[0].shift_ppm = (nu_obs - 1.2) / sf;
    init.couplings[0].j_hz = j1 + 0.8;
    init.couplings[1].j_hz = j2 - 0.6;
    init.couplings[2].j_hz = j3 + 0.5;

    let t0 = Instant::now();
    let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default())
        .expect("ddd fit");
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1e3;
    println!("ddd fit: {elapsed_ms:.3} ms, iters={}, norm_rms={:.2e}", fit.iterations, fit.normalized_rms);

    assert!((fit.refined_shifts_hz[0] - nu_obs).abs() <= 0.03);
    assert!((fit.refined_couplings[0].j_hz - j1).abs() <= 0.05);
    assert!((fit.refined_couplings[1].j_hz - j2).abs() <= 0.05);
    assert!((fit.refined_couplings[2].j_hz - j3).abs() <= 0.05);
    assert_eq!(count_leaves(&fit.j_trees[0]), 8);
    #[cfg(not(debug_assertions))]
    assert!(elapsed_ms < 16.0, "ddd release fit took {elapsed_ms:.2} ms >= 16 ms");
}

#[test]
fn heteronuclear_1h_19f_cf3_composite_symmetry_and_fit() {
    let sf = 500.0;
    let nu_h = 2150.0; // 4.30 ppm
    let j_hf = 8.8; // ^3J_HF quartet splitting from -CF3

    let true_sys = SpinSystem {
        observe: SpinIsotope::H1,
        sf_mhz: sf,
        spins: vec![
            SpinGroup::single("H_alpha", SpinIsotope::H1, nu_h / sf),
            SpinGroup::composite("CF3", SpinIsotope::F19, -62.5, 3),
        ],
        couplings: vec![SpinCoupling::new(0, 1, j_hf)],
        fwhm_hz: 1.0,
    };

    // Verify exact composite spin symmetry sub-blocks: spin-3/2 (weight 1) + spin-1/2 (weight 2).
    assert_eq!(composite_spin_irreps(3), vec![(3, 1), (1, 2)]);
    assert_eq!(composite_spin_irreps(2), vec![(2, 1), (0, 1)]);
    assert_eq!(true_sys.composite_symmetry_subblocks(), vec![(vec![1, 3], 1), (vec![1, 1], 2)]);

    let freq_hz = linspace(nu_h - 35.0, nu_h + 35.0, 400);
    let sim = simulate_spin_system(&true_sys, &freq_hz).expect("1H-19F CF3 sim");
    assert_eq!(sim.secular_heteronuclear_couplings, 1);
    assert_eq!(sim.symmetry_subblock_count, 2);
    assert_eq!(sim.transitions.len(), 4, "1H coupled to CF3 must be a 1:3:3:1 quartet");

    // Verify exact 1:3:3:1 intensities summing to 1.0.
    let expected_ints = [0.125, 0.375, 0.375, 0.125];
    for (tr, &ei) in sim.transitions.iter().zip(expected_ints.iter()) {
        assert!((tr.intensity - ei).abs() < 1e-9, "CF3 quartet ratio mismatch: {} vs {ei}", tr.intensity);
    }
    let spacing = sim.transitions[1].freq_hz - sim.transitions[0].freq_hz;
    assert!((spacing - j_hf).abs() < 1e-9);

    let mut init = true_sys.clone();
    init.spins[0].shift_ppm = (nu_h + 1.5) / sf;
    init.couplings[0].j_hz = j_hf - 1.1;

    let t0 = Instant::now();
    let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default())
        .expect("1H-19F CF3 fit");
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1e3;
    println!(
        "1H-19F CF3 fit: {elapsed_ms:.3} ms, iters={}, norm_rms={:.2e}",
        fit.iterations, fit.normalized_rms
    );

    assert!((fit.refined_shifts_hz[0] - nu_h).abs() <= 0.03);
    assert!((fit.refined_couplings[0].j_hz - j_hf).abs() <= 0.05);
    #[cfg(not(debug_assertions))]
    assert!(elapsed_ms < 16.0, "1H-19F CF3 release fit took {elapsed_ms:.2} ms >= 16 ms");
}

#[test]
fn interactive_fit_rejects_over_6_blocks_while_forward_sim_supports_8() {
    let sf = 500.0;
    let spins_7: Vec<SpinGroup> = (0..7)
        .map(|i| SpinGroup::single(format!("H{i}"), SpinIsotope::H1, 1.0 + 0.4 * (i as f64)))
        .collect();
    let couplings_7: Vec<SpinCoupling> = (0..6).map(|i| SpinCoupling::new(i, i + 1, 7.0)).collect();
    let sys7 = SpinSystem {
        observe: SpinIsotope::H1,
        sf_mhz: sf,
        spins: spins_7,
        couplings: couplings_7,
        fwhm_hz: 1.0,
    };
    let freq = linspace(450.0, 2000.0, 256);
    let sim7 = simulate_spin_system(&sys7, &freq).expect("7-spin forward sim must succeed");
    assert!(!sim7.transitions.is_empty());

    // Interactive fit MUST reject > 6 effective spin blocks.
    assert_eq!(MAX_INTERACTIVE_FIT_BLOCKS, 6);
    let err = fit_spin_system(&sys7, &freq, &sim7.spectrum, &SpinFitConfig::default())
        .expect_err("7-block interactive fit must be rejected");
    let msg = err.to_string();
    assert!(
        msg.contains("6") && msg.contains("forward-sim"),
        "error message should cite 6-block cap and forward-sim mode, got: {msg}"
    );

    // 8 coupled spin-1/2 nuclei must succeed in forward-sim mode.
    let mut sys8 = sys7;
    sys8.spins.push(SpinGroup::single("H7", SpinIsotope::H1, 4.2));
    sys8.couplings.push(SpinCoupling::new(6, 7, 6.5));
    let tr8 = simulate_spin_transitions(&sys8).expect("8-spin forward sim must succeed");
    let area8: f64 = tr8.iter().map(|t| t.intensity).sum();
    assert!((area8 - 8.0).abs() < 1e-4, "8-spin total intensity should be 8.0, got {area8}");
}

// ============================================================================
// 2. Real Bench NMR Experiments Tests
// ============================================================================

#[test]
fn selective_1d_noesy_recovers_percent_noe_and_distance_tiers() {
    let ppm = linspace(10.0, 0.0, 10_001); // descending standard NMR order
    let mut spec = vec![0.0_f64; ppm.len()];

    // Irradiated peak at 3.80 ppm (inverted, area = -100.0)
    add_lorentzian(&ppm, &mut spec, 3.80, -100.0, 0.012);
    // Strong NOE (+6.4%) at 7.10 ppm
    add_lorentzian(&ppm, &mut spec, 7.10, 6.4, 0.012);
    // Medium NOE (+2.8%) at 2.15 ppm
    add_lorentzian(&ppm, &mut spec, 2.15, 2.8, 0.012);
    // Weak NOE (+0.9%) at 1.25 ppm
    add_lorentzian(&ppm, &mut spec, 1.25, 0.9, 0.012);

    // Specify irradiation via SPOFFS + O1 (500 MHz, O1 = 2500 Hz = 5.0 ppm, SPOFFS = -600 Hz -> 3.80 ppm).
    let mut cfg = Selective1DConfig::new(
        Selective1DExperiment::Noesy,
        IrradiationSpec::SpoffsHz {
            spoffs_hz: -600.0,
            o1_hz: 2500.0,
            sf_mhz: 500.0,
        },
    );
    cfg.reference_peak_ppm = Some(7.10);
    cfg.reference_distance_angstrom = Some(2.20);

    let res = analyze_selective_1d(&ppm, &spec, &cfg).expect("selective 1D NOESY");
    assert!((res.detected_irradiated_ppm - 3.80).abs() < 0.005);
    assert!((res.irradiated_normalized_pct - (-100.0)).abs() < 1e-9);
    assert!(res.distance_calibrated_from_reference);
    assert_eq!(res.signals.len(), 3);

    // Sorted descending by |% NOE|: 7.10 ppm (6.4%), 2.15 ppm (2.8%), 1.25 ppm (0.9%).
    assert!((res.signals[0].ppm - 7.10).abs() < 0.005);
    assert!((res.signals[0].enhancement_pct - 6.4).abs() < 0.25);
    assert_eq!(res.signals[0].distance_tier, Some(NoeDistanceTier::Strong));
    assert!((res.signals[0].estimated_distance_angstrom.unwrap() - 2.20).abs() < 0.02);

    assert!((res.signals[1].ppm - 2.15).abs() < 0.005);
    assert!((res.signals[1].enhancement_pct - 2.8).abs() < 0.20);
    assert_eq!(res.signals[1].distance_tier, Some(NoeDistanceTier::Medium));
    let expected_r1 = 2.20 * (6.4_f64 / 2.8_f64).powf(1.0 / 6.0);
    assert!((res.signals[1].estimated_distance_angstrom.unwrap() - expected_r1).abs() < 0.08);

    assert!((res.signals[2].ppm - 1.25).abs() < 0.005);
    assert!((res.signals[2].enhancement_pct - 0.9).abs() < 0.15);
    assert_eq!(res.signals[2].distance_tier, Some(NoeDistanceTier::Weak));
}

#[test]
fn d2o_shake_identifies_exchangeable_oh_and_nh_after_alignment() {
    let ppm = linspace(11.0, 0.0, 11_001);
    let mut neat = vec![0.0_f64; ppm.len()];
    let mut d2o = vec![0.0_f64; ppm.len()];

    // Non-exchangeable peaks on neat: aromatic 7.35 ppm (area 5.0), methyl 1.30 ppm (area 3.0)
    add_lorentzian(&ppm, &mut neat, 7.35, 5.0, 0.015);
    add_lorentzian(&ppm, &mut neat, 1.30, 3.0, 0.015);
    // Exchangeable peaks on neat: amide NH at 8.40 ppm (area 1.0), alcohol OH at 3.65 ppm (area 1.0)
    add_lorentzian(&ppm, &mut neat, 8.40, 1.0, 0.025);
    add_lorentzian(&ppm, &mut neat, 3.65, 1.0, 0.025);
    // Trace water at 4.78 ppm
    add_lorentzian(&ppm, &mut neat, 4.78, 0.3, 0.020);

    // D2O-shaken trace: shifted by +0.015 ppm, diluted by 0.85x, OH attenuated 92%, NH attenuated 84%, HOD grows!
    let drift = 0.015;
    let dil = 0.85;
    add_lorentzian(&ppm, &mut d2o, 7.35 + drift, 5.0 * dil, 0.015);
    add_lorentzian(&ppm, &mut d2o, 1.30 + drift, 3.0 * dil, 0.015);
    add_lorentzian(&ppm, &mut d2o, 8.40 + drift, 1.0 * dil * 0.16, 0.025);
    add_lorentzian(&ppm, &mut d2o, 3.65 + drift, 1.0 * dil * 0.08, 0.025);
    add_lorentzian(&ppm, &mut d2o, 4.78 + drift, 4.5 * dil, 0.025);

    let cfg = D2oShakeConfig {
        reference_region_ppm: Some((1.10, 1.50)),
        ..D2oShakeConfig::default()
    };
    let res = analyze_d2o_shake(&ppm, &neat, &d2o, &cfg).expect("D2O shake");

    assert!((res.normalization_scale - (1.0 / dil)).abs() < 0.03);
    assert!(res.hod_growth_integral > 3.0, "HOD signal must grow after D2O addition");
    assert_eq!(
        res.exchangeable_signals.len(),
        2,
        "exactly OH and NH should be flagged (>60% attenuated), got {:?}",
        res.exchangeable_signals
    );

    let nh = res
        .exchangeable_signals
        .iter()
        .find(|r| (r.ppm_center - 8.40).abs() < 0.05)
        .expect("NH peak at 8.40 ppm");
    let oh = res
        .exchangeable_signals
        .iter()
        .find(|r| (r.ppm_center - 3.65).abs() < 0.05)
        .expect("OH peak at 3.65 ppm");
    assert!(nh.attenuation_pct > 80.0 && nh.attenuation_pct < 89.0);
    assert!(oh.attenuation_pct > 88.0 && oh.attenuation_pct < 96.0);
    assert!(nh.integral_drop > 0.75);
    assert!(oh.integral_drop > 0.85);

    // Non-exchangeable peaks must have < 5% attenuation.
    let arom = res
        .all_regions
        .iter()
        .find(|r| (r.ppm_center - 7.35).abs() < 0.05)
        .expect("aromatic region");
    assert!(!arom.is_exchangeable && arom.attenuation_pct.abs() < 5.0);
}

#[test]
fn vt_bloch_mcconnell_unequal_75_25_boc_rotamer_eyring_and_guardrails() {
    // Ground-truth activation parameters for a 75:25 Boc rotamer barrier:
    // dH‡ = 14.50 kcal/mol, dS‡ = -3.00 cal/(mol*K) -> dG‡(298.15 K) = 15.39445 kcal/mol.
    let dh_true_kcal = 14.50_f64;
    let ds_true_cal = -3.00_f64;
    let t_ref = 298.15_f64;
    let dg_true_298_kcal = dh_true_kcal - t_ref * (ds_true_cal * 1e-3);

    let kb = 1.380_649e-23_f64;
    let h = 6.626_070_15e-34_f64;
    let r_kcal = 8.314_462_618_153_24 / 4184.0;

    let nu_a = 1500.0;
    let nu_b = 1575.0; // 75 Hz separation (0.15 ppm at 500 MHz)
    let pop_a = 0.75; // 75:25 unequal populations!
    let fwhm_a = 2.0;
    let fwhm_b = 2.0;
    let freq_hz = linspace(1440.0, 1635.0, 400);

    // 5 temperatures spanning slow -> intermediate -> coalesced -> fast exchange.
    let temps_k = [285.0, 298.0, 310.0, 323.0, 338.0];
    let mut traces = Vec::new();
    for &t in &temps_k {
        let dg_t = dh_true_kcal - t * (ds_true_cal * 1e-3);
        let k_ab = (kb * t / h) * (-dg_t / (r_kcal * t)).exp();
        let spec = bloch_mcconnell_2site_lineshape(&freq_hz, nu_a, nu_b, pop_a, k_ab, fwhm_a, fwhm_b)
            .expect("synthetic Bloch-McConnell");
        traces.push(VtSpectrumTrace {
            te_k: t,
            freq_hz: freq_hz.clone(),
            spectrum: spec,
            pop_a_override: None,
        });
    }

    // Mandatory guardrail: naive single-point coalescence MUST refuse 75:25 populations!
    let coal_err = coalescence_rate_approx((nu_b - nu_a).abs(), 0.75, 0.25)
        .expect_err("75:25 unequal populations must refuse naive single-point coalescence");
    assert!(coal_err.to_string().contains("0.05"));
    assert!(coalescence_rate_approx(75.0, 0.50, 0.50).is_ok());
    let mut cfg_coal = VtFitConfig::new(nu_a, nu_b, pop_a, fwhm_a, fwhm_b);
    cfg_coal.use_single_point_coalescence = true;
    assert!(fit_vt_bloch_mcconnell_eyring(&traces, &cfg_coal).is_err());

    let cfg = VtFitConfig::new(nu_a, nu_b, pop_a, fwhm_a, fwhm_b);
    let res = fit_vt_bloch_mcconnell_eyring(&traces, &cfg).expect("VT Bloch-McConnell Eyring");

    println!(
        "VT 75:25 Eyring: dH={:.3}+/-{:.3} kcal/mol, dS={:.2}+/-{:.2} cal/(mol*K), \
         dG(298K)={:.3}+/-{:.3} kcal/mol (truth {:.3}), R2={:.6}",
        res.delta_h_kcal_mol,
        res.sigma_delta_h_kcal_mol,
        res.delta_s_cal_mol_k,
        res.sigma_delta_s_cal_mol_k,
        res.delta_g_298k_kcal_mol,
        res.sigma_delta_g_298k_kcal_mol,
        dg_true_298_kcal,
        res.eyring_r_squared
    );

    assert!((res.delta_g_298k_kcal_mol - dg_true_298_kcal).abs() <= 0.15);
    assert!((res.delta_h_kcal_mol - dh_true_kcal).abs() <= 0.15);
    assert!((res.delta_s_cal_mol_k - ds_true_cal).abs() <= 0.5);
    assert!(res.eyring_r_squared > 0.999);

    // Mandatory ±1.0 K uncertainty propagation & thermometer calibration warning.
    assert!((res.propagated_temp_uncertainty_k - 1.0).abs() < 1e-9);
    assert!(res.sigma_delta_s_cal_mol_k > 0.5, "±1.0 K must propagate onto ΔS‡");
    assert!(res.sigma_delta_g_298k_kcal_mol > 0.01, "±1.0 K must propagate onto ΔG‡");
    let warn = res
        .thermometer_calibration_warning
        .as_deref()
        .expect("uncalibrated thermometer must emit mandatory warning");
    assert!(warn.contains("methanol") && warn.contains("ethylene glycol"));

    // Confirming thermometer calibration clears the warning.
    let mut cfg_cal = cfg;
    cfg_cal.thermometer_calibrated = true;
    let res_cal = fit_vt_bloch_mcconnell_eyring(&traces, &cfg_cal).expect("calibrated VT fit");
    assert!(res_cal.thermometer_calibration_warning.is_none());
}

#[test]
fn psyche_pureshift_chunk_stitching_collapses_dd_into_single_peak() {
    let sw_hz = 2000.0;
    let dt = 1.0 / sw_hz;
    let nu0 = 240.0; // Hz offset from carrier
    let j1 = 10.0;
    let j2 = 5.0;
    let t2 = 0.25;
    let si = 4096usize;

    // Reference conventional 1D FID of a dd (4 lines).
    let n_fid = 1024usize;
    let conv_fid: Vec<Complex64> = (0..n_fid)
        .map(|k| {
            let t = (k as f64) * dt;
            let j_mod = (PI * j1 * t).cos() * (PI * j2 * t).cos();
            let decay = (-t / t2).exp() * if k == 0 { 0.5 } else { 1.0 };
            Complex64::from_polar(j_mod * decay, 2.0 * PI * nu0 * t)
        })
        .collect();
    let mut fft = FftCache::new();
    let mut conv_buf = zero_fill_to(&conv_fid, si);
    fft.inverse_unnormalized(&mut conv_buf);
    fftshift(&mut conv_buf);
    let conv_spec: Vec<f64> = conv_buf.into_iter().map(|z| z.re).collect();
    let conv_max = conv_spec.iter().copied().fold(0.0_f64, f64::max);
    let conv_peaks: Vec<usize> = (1..(si - 1))
        .filter(|&i| {
            conv_spec[i] > 0.35 * conv_max
                && conv_spec[i] >= conv_spec[i - 1]
                && conv_spec[i] > conv_spec[i + 1]
        })
        .collect();
    assert_eq!(conv_peaks.len(), 4, "conventional dd must show 4 peaks, got {}", conv_peaks.len());

    // Build chunked pure-shift interferogram (32 chunks, step 32 pts = 16 ms, overlap 8 pts)
    // with refocused J-coupling per chunk + realistic inter-chunk phase & amplitude jitter!
    let step_pts = 32usize;
    let overlap_pts = 8usize;
    let chunk_len = step_pts + overlap_pts;
    let n_chunks = 32usize;
    let mut chunks: Vec<Vec<Complex64>> = Vec::with_capacity(n_chunks);
    for c in 0..n_chunks {
        let t_start_idx = c * step_pts;
        let phase_jitter = if c == 0 { 0.0 } else { 0.35 * ((c as f64) * 1.7).sin() };
        let amp_jitter = if c == 0 { 1.0 } else { 1.0 + 0.14 * ((c as f64) * 1.3).cos() };
        let jitter = Complex64::from_polar(amp_jitter, phase_jitter);
        let mut ch = Vec::with_capacity(chunk_len);
        for local_k in 0..chunk_len {
            let global_k = t_start_idx + local_k;
            let t_global = (global_k as f64) * dt;
            // J-coupling refocused at chunk center (small local residual modulation only).
            let tau = ((local_k as f64) - 0.5 * (chunk_len as f64)) * dt;
            let j_res = (PI * j1 * tau).cos() * (PI * j2 * tau).cos();
            let decay = (-t_global / t2).exp();
            let sample = Complex64::from_polar(j_res * decay, 2.0 * PI * nu0 * t_global) * jitter;
            ch.push(sample);
        }
        chunks.push(ch);
    }

    let cfg = PureShiftStitchConfig {
        overlap_points: overlap_pts,
        heal_phase: true,
        heal_amplitude: true,
        zero_fill_size: Some(si),
        em_lb_hz: Some(1.0),
        sw_hz: Some(sw_hz),
        ..PureShiftStitchConfig::default()
    };
    let stitched = stitch_pureshift_chunks(&chunks, &cfg).expect("pure-shift stitch");
    assert!(
        stitched.max_boundary_jump_after < 0.25 * stitched.max_boundary_jump_before,
        "boundary healing should slash discontinuities: before={:.4}, after={:.4}",
        stitched.max_boundary_jump_before,
        stitched.max_boundary_jump_after
    );

    let ps_spec = stitched.spectrum_real.as_ref().expect("FFT spectrum");
    let ps_max = ps_spec.iter().copied().fold(0.0_f64, f64::max);
    let ps_peaks: Vec<usize> = (1..(si - 1))
        .filter(|&i| {
            ps_spec[i] > 0.15 * ps_max && ps_spec[i] >= ps_spec[i - 1] && ps_spec[i] > ps_spec[i + 1]
        })
        .collect();
    assert_eq!(
        ps_peaks.len(),
        1,
        "pure-shift stitched dd must collapse into 1 sharp singlet, got {} peaks",
        ps_peaks.len()
    );
    // Peak position must match nu0 = +240 Hz -> bin = si/2 - round(nu0 / sw_hz * si).
    let expected_bin = (si as f64) * 0.5 - (nu0 / sw_hz) * (si as f64);
    assert!(
        ((ps_peaks[0] as f64) - expected_bin).abs() <= 1.5,
        "singlet bin {} vs expected {expected_bin:.1}",
        ps_peaks[0]
    );
}

#[test]
fn wide_sweep_organometallic_hydride_and_paramagnetic_unclipped() {
    let sf_mhz = 400.0;
    let sw_ppm = 300.0; // covers -90 .. +210 ppm centered at +60 ppm
    let sw_hz = sw_ppm * sf_mhz;
    let carrier_ppm = 60.0;
    let n_fid = 8192usize;
    let dt = 1.0 / sw_hz;

    // Resonances spanning -80..+200 ppm:
    // -64.0 ppm (high-upfield hydride), -18.5 ppm (Ru-H hydride), +5.1 ppm (diamagnetic Cp),
    // +48.0 ppm (paramagnetic ligand), +165.0 ppm (broad paramagnetic hyperfine shift).
    let resonances = [
        (-64.0_f64, 1.0_f64, 8.0_f64),
        (-18.5_f64, 1.5_f64, 6.0_f64),
        (5.1_f64, 2.0_f64, 5.0_f64),
        (48.0_f64, 1.8_f64, 45.0_f64),
        (165.0_f64, 2.5_f64, 90.0_f64),
    ];

    let mut fid = vec![Complex64::new(0.0, 0.0); n_fid];
    for (k, slot) in fid.iter_mut().enumerate() {
        let t = (k as f64) * dt;
        let mut sum = Complex64::new(0.0, 0.0);
        for &(ppm, amp, lw_hz) in &resonances {
            let offset_hz = (ppm - carrier_ppm) * sf_mhz;
            sum += Complex64::from_polar(amp * (-PI * lw_hz * t).exp(), 2.0 * PI * offset_hz * t);
        }
        *slot = sum;
    }

    let cfg = WideSweepConfig::default(); // -80..+200 ppm
    let (ppm_axis, spectrum, res) =
        process_wide_sweep_fid_1d(&fid, sw_hz, sf_mhz, carrier_ppm, 16_384, 2.0, &cfg)
            .expect("wide-sweep FID processing");

    assert!(res.ppm_bounds_observed.0 < -80.0 && res.ppm_bounds_observed.1 > 200.0);
    assert_eq!(res.hydride_peaks.len(), 2, "must detect both upfield hydrides without clipping");
    assert_eq!(
        res.paramagnetic_peaks.len(),
        2,
        "must detect both downfield paramagnetic peaks without clipping"
    );
    assert_eq!(res.peaks.len(), 5);

    for &(true_ppm, _, _) in &resonances {
        let found = res
            .peaks
            .iter()
            .find(|p| (p.ppm - true_ppm).abs() < 0.25)
            .unwrap_or_else(|| panic!("missing wide-sweep resonance at {true_ppm} ppm"));
        assert_eq!(found.region, WideSweepRegion::classify(true_ppm));
    }

    // Also test direct spectrum analysis entrypoint directly on the unclipped axis.
    let direct = analyze_wide_sweep_1d(&ppm_axis, &spectrum, sf_mhz, &cfg).expect("direct wide-sweep");
    assert_eq!(direct.peaks.len(), 5);
}

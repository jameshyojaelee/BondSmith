//! Wave 1 (`W2-SOLVENT-HETERO-QNMR`) verification suite:
//! (a) Carrier-anchored (`o1p`) presaturation auto-phasing & baseline masking in wet `DMSO-d6`
//!     (`3.33 ppm`) and wet `CD3CN` (`2.13 ppm`) preserving vinylic peaks at `4.8 ppm`;
//! (b) Multi-frequency `$FQ1LIST` WET dual-solvent masking and opt-in time-domain convolution
//!     solvent-suppression notch filtering (`Gaussian` & `MovingAverage`);
//! (c) `11B` first-points backward Linear Prediction (`LPbr`) stripping broad borosilicate
//!     probe/glass humps while enforcing the `ADV-4` `FWHM > 300 Hz` non-quantitative guardrail;
//! (d) Sibling-`expno` IUPAC 2001/2008 `Xi` indirect referencing for `19F`, `31P`, `11B`, `15N`,
//!     `29Si`, and `13C`;
//! (e) `D1 + AQ < 5 * T1` `qNMR` Ernst-equation longitudinal saturation auditing.

use std::f64::consts::PI;
use std::path::{Path, PathBuf};

use nmr_dsp::heteronuclei::{
    DEFAULT_11B_NON_QUANT_FWHM_HZ, Lpbr11BConfig, apply_11b_probe_background_lpbr,
    propagate_iupac_xi_from_sibling_expno, propagate_iupac_xi_reference,
};
use nmr_dsp::phase::{
    AutoPhaseConfig, angle_diff_deg, auto_phase_with_carrier, phase_real,
    solvent_suppression_mask_ranges,
};
use nmr_dsp::pipeline::{
    DspRecipe1D, Pipeline1D, SolventNotchConfig, SolventNotchKernel,
    apply_time_domain_solvent_notch, presat_water_exclusion_ranges,
};
use nmr_dsp::qnmr::{
    QNMR_DEFAULT_CONSERVATIVE_T1_S, QnmrAnalyteInput, QnmrInput, QnmrMode, QnmrSignal,
    QnmrWarning, compute_qnmr_purity_with_input, ernst_fractional_saturation,
};
use nmr_dsp::reference::{
    IUPAC_XI_11B, IUPAC_XI_13C, IUPAC_XI_15N, IUPAC_XI_19F, IUPAC_XI_29SI, IUPAC_XI_31P,
};
use nmr_dsp::{BaselineMethod, DigitalFilterMode, FftCache, PhaseParams};
use num_complex::Complex64;
use spectra_io::Bruker1D;

/// Deterministic Box-Muller pseudo-random Gaussian sequence (zero external crate deps).
fn deterministic_gaussian(n: usize, sigma: f64, seed: u64) -> Vec<f64> {
    let mut state = seed ^ 0x9E37_79B9_7F4A_7C15;
    let mut next_u01 = || -> f64 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        ((state >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    };
    let mut out = Vec::with_capacity(n);
    while out.len() < n {
        let u1 = next_u01().max(1e-15);
        let u2 = next_u01();
        let r = (-2.0 * u1.ln()).sqrt() * sigma;
        let th = 2.0 * PI * u2;
        out.push(r * th.cos());
        if out.len() < n {
            out.push(r * th.sin());
        }
    }
    out
}

/// Add a causal damped Lorentzian resonance at `ppm` with initial amplitude `amp`, full-width
/// `fwhm_hz`, and phase `phase_deg` onto a Bruker-convention complex FID (`carrier_ppm` at `0 Hz`).
#[allow(clippy::too_many_arguments)]
fn add_fid_lorentzian(
    fid: &mut [Complex64],
    sw_hz: f64,
    sf_mhz: f64,
    carrier_ppm: f64,
    ppm: f64,
    amp: f64,
    fwhm_hz: f64,
    phase_deg: f64,
) {
    let freq_hz = (ppm - carrier_ppm) * sf_mhz;
    let r2 = PI * fwhm_hz;
    let phi0 = phase_deg.to_radians();
    for (i, dst) in fid.iter_mut().enumerate() {
        let t = i as f64 / sw_hz;
        let env = amp * (-r2 * t).exp();
        let angle = 2.0 * PI * freq_hz * t + phi0;
        *dst += Complex64::from_polar(env, angle);
    }
}

/// Write a self-contained Bruker 1D experiment (`acqus` + `DTYPA=2` little-endian `f64` `fid`,
/// optional `pdata/1/procs`) to `dir`.
#[allow(clippy::too_many_arguments)]
fn write_bruker_1d_folder(
    dir: &Path,
    nuc1: &str,
    solvent: &str,
    pulprog: &str,
    bf1_mhz: f64,
    o1_hz: f64,
    sw_hz: f64,
    d1_s: f64,
    extra_acqus: &str,
    fid: &[Complex64],
    procs_sf_offset: Option<(f64, f64)>,
) {
    std::fs::create_dir_all(dir).expect("create exp dir");
    let td = fid.len() * 2;
    let sfo1 = bf1_mhz + o1_hz * 1.0e-6;
    let sw_ppm = sw_hz / bf1_mhz;
    let acqus = format!(
        "##TITLE= Synthetic W2 Verification\n\
         ##JCAMPDX= 5.0\n\
         ##$DTYPA= 2\n\
         ##$BYTORDA= 0\n\
         ##$NC= 0\n\
         ##$TD= {td}\n\
         ##$SW= {sw_ppm:.12}\n\
         ##$SW_h= {sw_hz:.8}\n\
         ##$SFO1= {sfo1:.12}\n\
         ##$BF1= {bf1_mhz:.12}\n\
         ##$O1= {o1_hz:.8}\n\
         ##$DIGMOD= 0\n\
         ##$DSPFVS= 0\n\
         ##$DECIM= 0\n\
         ##$AQ_mod= 3\n\
         ##$NUC1= <{nuc1}>\n\
         ##$SOLVENT= <{solvent}>\n\
         ##$PULPROG= <{pulprog}>\n\
         ##$TE= 298.15\n\
         ##$D= (0..3)\n\
         0.00002 {d1_s:.6} 0.0 0.0\n\
         {extra_acqus}\
         ##END=\n"
    );
    std::fs::write(dir.join("acqus"), acqus).expect("write acqus");

    let mut fid_bytes = Vec::with_capacity(fid.len() * 16);
    for z in fid {
        fid_bytes.extend_from_slice(&z.re.to_le_bytes());
        fid_bytes.extend_from_slice(&z.im.to_le_bytes());
    }
    std::fs::write(dir.join("fid"), fid_bytes).expect("write fid");

    if let Some((sf_mhz, offset_ppm)) = procs_sf_offset {
        let pdir = dir.join("pdata").join("1");
        std::fs::create_dir_all(&pdir).expect("create pdata/1");
        let si = (fid.len() * 2).next_power_of_two();
        let procs = format!(
            "##TITLE= Synthetic W2 Procs\n\
             ##JCAMPDX= 5.0\n\
             ##$SI= {si}\n\
             ##$DTYPP= 2\n\
             ##$BYTORDP= 0\n\
             ##$NC_proc= 0\n\
             ##$SW_p= {sw_hz:.8}\n\
             ##$SF= {sf_mhz:.12}\n\
             ##$OFFSET= {offset_ppm:.8}\n\
             ##$PHC0= 0\n\
             ##$PHC1= 0\n\
             ##$LB= 0.3\n\
             ##$WDW= 1\n\
             ##$BC_mod= 0\n\
             ##$PKNL= no\n\
             ##$FCOR= 0.5\n\
             ##END=\n"
        );
        std::fs::write(pdir.join("procs"), procs).expect("write procs");
        // Write valid dummy 1r of length SI so resolve_pdata_dir recognizes pdata/1.
        let dummy_1r = vec![0u8; si * 8];
        std::fs::write(pdir.join("1r"), dummy_1r).expect("write 1r");
    }
}

fn scratch_dir(label: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bondsmith-w2-test-{label}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    dir
}

fn bin_of_ppm(offset_ppm: f64, sw_ppm: f64, n: usize, target_ppm: f64) -> usize {
    (((offset_ppm - target_ppm) / sw_ppm) * n as f64)
        .round()
        .clamp(0.0, (n - 1) as f64) as usize
}

// ============================================================================
// (a) Wet DMSO-d6 (o1p = 3.33 ppm) and wet CD3CN (o1p = 2.13 ppm) zgpr phasing
// ============================================================================

#[test]
fn wet_dmso_and_cd3cn_zgpr_autophase_within_3_deg_and_preserve_vinylic_4_8_ppm() {
    let td_complex = 8192usize;
    let bf1 = 500.0_f64;
    let sw_hz = 8000.0_f64; // 16.0 ppm window
    let sw_ppm = sw_hz / bf1;

    for (tag, solvent, o1p, true_ph0) in [
        ("dmso", "DMSO-d6", 3.33_f64, 43.5_f64),
        ("cd3cn", "CD3CN", 2.13_f64, -51.0_f64),
    ] {
        let o1_hz = o1p * bf1;
        let offset_ppm = o1p + 0.5 * sw_ppm;
        let mut fid = vec![Complex64::new(0.0, 0.0); td_complex];

        // Clean analyte signals at true_ph0, including vinylic =CH- peak right at 4.80 ppm!
        add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 7.45, 12.0, 1.8, true_ph0);
        add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 4.80, 10.0, 1.8, true_ph0);
        add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 1.15, 15.0, 1.8, true_ph0);

        // Huge dispersive/out-of-phase residual presaturated water glitch right at carrier o1p
        // (+108 deg anomalous phase shift + negative lobe that ruins phasing if o1p is unmasked!).
        add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, o1p, 320.0, 6.5, true_ph0 + 108.0);
        add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, o1p + 0.02, -260.0, 9.0, true_ph0 - 75.0);

        let nr = deterministic_gaussian(td_complex, 0.04, 101);
        let ni = deterministic_gaussian(td_complex, 0.04, 102);
        for (z, (r, im)) in fid.iter_mut().zip(nr.into_iter().zip(ni)) {
            *z += Complex64::new(r, im);
        }

        let dir = scratch_dir(&format!("zgpr-{tag}"));
        write_bruker_1d_folder(
            &dir, "1H", solvent, "zgpr", bf1, o1_hz, sw_hz, 2.0, "", &fid, None,
        );
        let exp = Bruker1D::read(&dir).expect("read synthetic zgpr");
        let mut pipe = Pipeline1D::new();
        let recipe = DspRecipe1D {
            digital_filter: DigitalFilterMode::None,
            auto_reference: false,
            ..DspRecipe1D::default()
        };
        let proc = pipe.process_bruker(&exp, &recipe).expect("process zgpr");
        let _ = std::fs::remove_dir_all(&dir);

        let ap = proc.auto_phase.expect("auto_phase executed");
        assert!(ap.water_mask_applied, "{tag}: presat mask must be active");

        let ph0_err = angle_diff_deg(proc.phase.ph0_deg, true_ph0).abs();
        assert!(
            ph0_err <= 3.0,
            "{tag}: |ΔPH0| = {ph0_err:.3} deg exceeds 3.0 deg (got {:.2}, want {true_ph0:.2})",
            proc.phase.ph0_deg
        );

        // Verify mask covers o1p (3.33 or 2.13 ppm) and does NOT mask vinylic 4.80 ppm!
        let n = proc.real.len();
        let masks = presat_water_exclusion_ranges(&exp.acqus, &[], offset_ppm, sw_hz, bf1, n);
        assert_eq!(masks.len(), 1);
        let k_water = bin_of_ppm(offset_ppm, sw_ppm, n, o1p);
        let k_vinyl = bin_of_ppm(offset_ppm, sw_ppm, n, 4.80);
        assert!(
            k_water >= masks[0].0 && k_water < masks[0].1,
            "{tag}: water carrier {o1p} ppm must lie inside exclusion mask {:?}",
            masks[0]
        );
        assert!(
            k_vinyl < masks[0].0 || k_vinyl >= masks[0].1,
            "{tag}: vinylic 4.80 ppm (bin {k_vinyl}) must NOT be masked by {:?}",
            masks[0]
        );

        // Verify the vinylic peak at 4.80 ppm is a clean, strong positive absorption peak
        // (~5/6 of the 7.45 ppm height since amp 10 vs 12 with identical linewidth!).
        let k_arom = bin_of_ppm(offset_ppm, sw_ppm, n, 7.45);
        let h_arom = proc.real[k_arom.saturating_sub(4)..=(k_arom + 4).min(n - 1)]
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        let h_vinyl = proc.real[k_vinyl.saturating_sub(4)..=(k_vinyl + 4).min(n - 1)]
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        let ratio = h_vinyl / h_arom;
        assert!(
            (0.72..=0.95).contains(&ratio),
            "{tag}: vinylic 4.80 ppm peak distorted or suppressed (h_vinyl={h_vinyl:.1}, h_arom={h_arom:.1}, ratio={ratio:.3})"
        );
    }

    // Verify fallback rule: absent o1p falls back to D2O HOD ONLY for D2O / H2O+D2O, never for DMSO-d6!
    let base_cfg = AutoPhaseConfig {
        pulprog: "zgpr".to_string(),
        solvent: "DMSO-d6".to_string(),
        temp_k: Some(298.15),
        offset_ppm: 12.0,
        sw_hz: 8000.0,
        sf_mhz: 500.0,
        pivot_frac: 0.0,
        force_method: None,
        water_mask_ppm: None,
    };
    assert!(
        solvent_suppression_mask_ranges(&base_cfg, None, &[], 16_384).is_empty(),
        "absent o1p on DMSO-d6 must not fall back to D2O 4.79 ppm"
    );
    let mut d2o_cfg = base_cfg;
    d2o_cfg.solvent = "H2O+D2O".to_string();
    let d2o_masks = solvent_suppression_mask_ranges(&d2o_cfg, None, &[], 16_384);
    assert_eq!(d2o_masks.len(), 1, "absent o1p on H2O+D2O must fall back to d2o_hod_ppm");
}

// ============================================================================
// (b) Multi-frequency FQ1LIST WET dual-solvent masking + time-domain notch
// ============================================================================

#[test]
fn multifrequency_fq1list_wet_dual_solvent_masking_and_time_domain_notch() {
    let td_complex = 8192usize;
    let bf1 = 500.0_f64;
    let sw_hz = 8000.0_f64; // 16.0 ppm
    let sw_ppm = sw_hz / bf1;
    // Dual-solvent No-D WET: primary carrier O1P at 1.94 ppm (MeCN) and second WET offset
    // at +1450.0 Hz -> 1.94 + 1450 / 500 = 4.84 ppm (MeOH/water), leaving analyte peak at
    // 3.40 ppm completely unmasked between the two exclusion bands!
    let o1p = 1.94_f64;
    let o1_hz = o1p * bf1;
    let wet_offset_hz = 1450.0_f64;
    let wet2_ppm = o1p + wet_offset_hz / bf1; // 4.84 ppm
    let offset_ppm = o1p + 0.5 * sw_ppm;
    let true_ph0 = 36.0_f64;

    let mut fid_clean_only = vec![Complex64::new(0.0, 0.0); td_complex];
    // Three clean analyte peaks (7.25 ppm, 3.40 ppm right between both WET bands, 0.80 ppm).
    add_fid_lorentzian(&mut fid_clean_only, sw_hz, bf1, o1p, 7.25, 11.0, 1.8, true_ph0);
    add_fid_lorentzian(&mut fid_clean_only, sw_hz, bf1, o1p, 3.40, 10.5, 1.8, true_ph0);
    add_fid_lorentzian(&mut fid_clean_only, sw_hz, bf1, o1p, 0.80, 13.0, 1.8, true_ph0);

    let mut fid = fid_clean_only.clone();
    // Massive out-of-phase dispersive dual-solvent WET residuals at BOTH 1.94 ppm and 4.84 ppm.
    add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, o1p, 400.0, 5.0, true_ph0 + 98.0);
    add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, wet2_ppm, 380.0, 5.0, true_ph0 - 115.0);

    let dir = scratch_dir("wet-fq1list");
    let extra_acqus = format!("##$FQ1LIST= (0..1)\n0.0 {wet_offset_hz:.3}\n");
    write_bruker_1d_folder(
        &dir, "1H", "CD3CN", "wet1d", bf1, o1_hz, sw_hz, 2.0, &extra_acqus, &fid, None,
    );
    let exp = Bruker1D::read(&dir).expect("read wet1d");
    assert_eq!(exp.acq_params.fq1list_hz, vec![0.0, wet_offset_hz]);

    let si = 16_384usize;
    let masks = presat_water_exclusion_ranges(
        &exp.acqus,
        &exp.acq_params.fq1list_hz,
        offset_ppm,
        sw_hz,
        bf1,
        si,
    );
    assert_eq!(
        masks.len(),
        2,
        "expected 2 disjoint WET exclusion bands (1.94±0.8 and 4.84±0.8 ppm), got {masks:?}"
    );
    let k_s1 = bin_of_ppm(offset_ppm, sw_ppm, si, o1p);
    let k_s2 = bin_of_ppm(offset_ppm, sw_ppm, si, wet2_ppm);
    let k_mid = bin_of_ppm(offset_ppm, sw_ppm, si, 3.40);
    assert!(masks.iter().any(|&(lo, hi)| k_s1 >= lo && k_s1 < hi));
    assert!(masks.iter().any(|&(lo, hi)| k_s2 >= lo && k_s2 < hi));
    assert!(
        masks.iter().all(|&(lo, hi)| k_mid < lo || k_mid >= hi),
        "inter-band analyte peak at 3.40 ppm must remain unmasked: masks={masks:?}, k_mid={k_mid}"
    );

    let mut pipe = Pipeline1D::new();
    let base_recipe = DspRecipe1D {
        digital_filter: DigitalFilterMode::None,
        auto_reference: false,
        ..DspRecipe1D::default()
    };
    let proc_unfiltered = pipe.process_bruker(&exp, &base_recipe).expect("process wet1d");
    let ph0_err = angle_diff_deg(proc_unfiltered.phase.ph0_deg, true_ph0).abs();
    assert!(
        ph0_err <= 3.0,
        "dual-WET |ΔPH0| = {ph0_err:.3} deg > 3.0 deg (got {:.2}, want {true_ph0:.2})",
        proc_unfiltered.phase.ph0_deg
    );

    // Build clean solvent-free ground-truth experiment to verify exact analyte peak recovery
    // (unnotched raw spectrum has +1,238 dispersive 1/f solvent skirt contamination at 3.40 ppm).
    let clean_dir = scratch_dir("wet-fq1list-clean-gt");
    write_bruker_1d_folder(
        &clean_dir,
        "1H",
        "CD3CN",
        "wet1d",
        bf1,
        o1_hz,
        sw_hz,
        2.0,
        "",
        &fid_clean_only,
        None,
    );
    let clean_exp = Bruker1D::read(&clean_dir).expect("read clean ground truth");
    let _ = std::fs::remove_dir_all(&clean_dir);

    // Verify opt-in time-domain convolution solvent notch filter (both Gaussian and MovingAverage)
    // suppresses BOTH solvent lines by > 98% while recovering the exact solvent-free ground-truth
    // height of the 3.40 ppm inter-band analyte peak within < 1%!
    for kernel in [SolventNotchKernel::Gaussian, SolventNotchKernel::MovingAverage] {
        let mut notch_recipe = base_recipe.clone();
        notch_recipe.manual_phase = Some(PhaseParams {
            ph0_deg: true_ph0,
            ph1_deg: 0.0,
            pivot_frac: 0.0,
        });
        notch_recipe.baseline = BaselineMethod::None;
        notch_recipe.solvent_notch = Some(SolventNotchConfig {
            notch_fwhm_hz: 55.0,
            kernel,
            include_carrier: true,
            extra_offsets_hz: Vec::new(), // uses exp.acq_params.fq1list_hz automatically!
        });
        let proc_notched = pipe
            .process_bruker(&exp, &notch_recipe)
            .expect("process notched");

        let mut unnotched_recipe = notch_recipe.clone();
        unnotched_recipe.solvent_notch = None;
        let proc_raw = pipe
            .process_bruker(&exp, &unnotched_recipe)
            .expect("process unnotched");
        let proc_gt = pipe
            .process_bruker(&clean_exp, &unnotched_recipe)
            .expect("process clean ground truth");

        let peak_abs = |arr: &[f64], k: usize| -> f64 {
            arr[k.saturating_sub(6)..=(k + 6).min(arr.len() - 1)]
                .iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max)
        };
        let raw_s1 = peak_abs(&proc_raw.real, k_s1);
        let raw_s2 = peak_abs(&proc_raw.real, k_s2);
        let gt_mid = peak_abs(&proc_gt.real, k_mid);

        let cut_s1 = peak_abs(&proc_notched.real, k_s1);
        let cut_s2 = peak_abs(&proc_notched.real, k_s2);
        let cut_mid = peak_abs(&proc_notched.real, k_mid);

        assert!(
            cut_s1 < 0.02 * raw_s1,
            "{kernel:?}: primary carrier solvent not suppressed (before={raw_s1:.1}, after={cut_s1:.1})"
        );
        assert!(
            cut_s2 < 0.02 * raw_s2,
            "{kernel:?}: FQ1LIST +1450 Hz solvent not suppressed (before={raw_s2:.1}, after={cut_s2:.1})"
        );
        assert!(
            (cut_mid - gt_mid).abs() < 0.01 * gt_mid,
            "{kernel:?}: inter-band analyte at 3.40 ppm deviated from solvent-free ground truth (gt={gt_mid:.1}, after={cut_mid:.1})"
        );
    }

    // Also test direct standalone `apply_time_domain_solvent_notch` function.
    let mut direct_fid = fid.clone();
    apply_time_domain_solvent_notch(
        &mut direct_fid,
        sw_hz,
        &[0.0, wet_offset_hz],
        55.0,
        SolventNotchKernel::Gaussian,
    );
    assert!(direct_fid.iter().all(|z| z.re.is_finite() && z.im.is_finite()));
    let _ = std::fs::remove_dir_all(&dir);
}

// ============================================================================
// (c) 11B LPbr removes borosilicate glass hump & enforces ADV-4 >300 Hz guard
// ============================================================================

#[test]
fn b11_lpbr_strips_borosilicate_glass_hump_and_flags_broad_over_300_hz_adv4() {
    let n_td = 2048usize;
    let si = 4096usize;
    let sf_11b = 160.419_87_f64; // 11B on 500 MHz magnet
    let sw_hz = 32_083.974_f64; // 200.0 ppm sweep width (-100 .. +100 ppm)
    let carrier_ppm = 0.0_f64;
    let offset_ppm = 100.0_f64;
    let sw_ppm = sw_hz / sf_11b;
    let cfg = Lpbr11BConfig::from_carrier(sw_hz, sf_11b, carrier_ppm);
    let mut fft = FftCache::new();

    // 1. Quantitative 11B case: two clean 11B analytes (+28.0 ppm, FWHM=35 Hz; +3.0 ppm inside
    //    glass band, FWHM=45 Hz <= 300 Hz) sitting on a massive borosilicate probe hump at -1.0 ppm
    //    (FWHM = 3,800 Hz, initial time-domain amplitude 12x larger than analytes!).
    let mut fid_clean_analytes = vec![Complex64::new(0.0, 0.0); n_td];
    add_fid_lorentzian(&mut fid_clean_analytes, sw_hz, sf_11b, carrier_ppm, 28.0, 10.0, 35.0, 0.0);
    add_fid_lorentzian(&mut fid_clean_analytes, sw_hz, sf_11b, carrier_ppm, 3.0, 10.0, 45.0, 0.0);
    let mut fid_with_glass = fid_clean_analytes.clone();
    add_fid_lorentzian(&mut fid_with_glass, sw_hz, sf_11b, carrier_ppm, -1.0, 120.0, 3800.0, 0.0);

    let nr = deterministic_gaussian(n_td, 0.015, 301);
    let ni = deterministic_gaussian(n_td, 0.015, 302);
    for (z, (r, im)) in fid_with_glass.iter_mut().zip(nr.into_iter().zip(ni)) {
        *z += Complex64::new(r, im);
    }

    let res_quant = apply_11b_probe_background_lpbr(&fid_with_glass, &cfg);
    assert!(res_quant.replaced_points >= 8);
    assert!(
        !res_quant.is_non_quantitative,
        "45 Hz 11B peak inside -20..+20 ppm must NOT trigger >300 Hz ADV-4 flag: {:?}",
        res_quant.overlapping_broad_peaks
    );
    assert!(res_quant.warnings.is_empty());

    // Measure borosilicate hump suppression at -10.0 ppm (analyte-free glass wing region).
    let raw_spec = phase_real(&fft.bruker_spectrum(&fid_with_glass, si), PhaseParams::default());
    let lp_spec = phase_real(
        &fft.bruker_spectrum(&res_quant.cleaned_fid, si),
        PhaseParams::default(),
    );
    let k_wing = bin_of_ppm(offset_ppm, sw_ppm, si, -10.0);
    let wing_raw = raw_spec[k_wing - 10..=k_wing + 10].iter().sum::<f64>() / 21.0;
    let wing_lp = lp_spec[k_wing - 10..=k_wing + 10].iter().sum::<f64>() / 21.0;
    assert!(
        wing_lp.abs() < 0.08 * wing_raw.abs(),
        "LPbr must strip >92% of broad borosilicate glass hump at -10 ppm (before={wing_raw:.2}, after={wing_lp:.2})"
    );

    // Verify both 28.0 ppm and 3.0 ppm sharp/moderate 11B peaks remain strong and intact.
    let k_p28 = bin_of_ppm(offset_ppm, sw_ppm, si, 28.0);
    let k_p3 = bin_of_ppm(offset_ppm, sw_ppm, si, 3.0);
    assert!(lp_spec[k_p28] > 150.0 && lp_spec[k_p3] > 110.0);

    // 2. ADV-4 non-quantitative case: broad quadrupolar 11B analyte at +5.5 ppm with FWHM = 480 Hz
    //    (> 300 Hz, overlapping -20..+20 ppm) + sharp reference at +34.0 ppm + borosilicate hump,
    //    tested at arbitrary non-zero phase (PH0 = 58 deg)!
    let ph0 = 58.0_f64;
    let mut fid_broad = vec![Complex64::new(0.0, 0.0); n_td];
    add_fid_lorentzian(&mut fid_broad, sw_hz, sf_11b, carrier_ppm, 34.0, 10.0, 30.0, ph0);
    add_fid_lorentzian(&mut fid_broad, sw_hz, sf_11b, carrier_ppm, 5.5, 25.0, 480.0, ph0);
    add_fid_lorentzian(&mut fid_broad, sw_hz, sf_11b, carrier_ppm, -1.0, 120.0, 3800.0, ph0);

    let res_adv4 = apply_11b_probe_background_lpbr(&fid_broad, &cfg);
    assert!(
        res_adv4.is_non_quantitative,
        "480 Hz 11B analyte at +5.5 ppm overlapping -20..+20 ppm must set is_non_quantitative = true"
    );
    assert!(
        !res_adv4.overlapping_broad_peaks.is_empty(),
        "must report overlapping broad peak detail"
    );
    let hit = &res_adv4.overlapping_broad_peaks[0];
    assert!((hit.ppm - 5.5).abs() < 2.0, "expected hit near 5.5 ppm, got {}", hit.ppm);
    assert!(
        hit.fwhm_hz > DEFAULT_11B_NON_QUANT_FWHM_HZ && hit.fwhm_hz < 750.0,
        "expected measured FWHM ~480 Hz (> 300 Hz), got {:.1} Hz",
        hit.fwhm_hz
    );
    assert!(
        res_adv4.warnings.iter().any(|w| w.contains("ADV-4")),
        "expected explicit ADV-4 warning, got {:?}",
        res_adv4.warnings
    );

    // 3. Broad 480 Hz trialkylborane peak at +82.0 ppm (far outside -20..+20 ppm) must NOT trigger ADV-4.
    let mut fid_far_broad = vec![Complex64::new(0.0, 0.0); n_td];
    add_fid_lorentzian(&mut fid_far_broad, sw_hz, sf_11b, carrier_ppm, 82.0, 25.0, 480.0, 0.0);
    add_fid_lorentzian(&mut fid_far_broad, sw_hz, sf_11b, carrier_ppm, -1.0, 100.0, 3800.0, 0.0);
    let res_far = apply_11b_probe_background_lpbr(&fid_far_broad, &cfg);
    assert!(
        !res_far.is_non_quantitative,
        "broad 11B peak at +82 ppm does not overlap -20..+20 ppm and must stay quantitative: {:?}",
        res_far.overlapping_broad_peaks
    );
}

// ============================================================================
// (d) Sibling-expno IUPAC Xi indirect referencing for 19F / 31P / 11B / 15N
// ============================================================================

#[test]
fn sibling_expno_iupac_xi_referencing_for_19f_31p_11b_15n_and_13c() {
    // 1. Direct analytical check of IUPAC 2001/2008 Xi propagation + ppm shift correction.
    let bf1_1h = 500.130_000_f64;
    // Suppose 1H TMS calibration shifted SF(1H) down by 125.0325 Hz (-0.250000 ppm -> +0.250000 ppm additive delta).
    let sf_1h_locked = bf1_1h / (1.0 + 0.25e-6);

    for (nuc, want_xi, want_std) in [
        ("19F", IUPAC_XI_19F, "CFCl3"),
        ("31P", IUPAC_XI_31P, "85% H3PO4"),
        ("11B", IUPAC_XI_11B, "BF3·OEt2"),
        ("15N", IUPAC_XI_15N, "liq. NH3"),
        ("13C", IUPAC_XI_13C, "TMS"),
        ("29Si", IUPAC_XI_29SI, "TMS"),
    ] {
        let r = propagate_iupac_xi_reference(sf_1h_locked, Some(bf1_1h), nuc, None)
            .unwrap_or_else(|| panic!("Xi propagation failed for {nuc}"));
        assert_eq!(r.target_nucleus, nuc);
        assert_eq!(r.xi_ratio_pct, want_xi);
        assert_eq!(r.reference_compound, want_std);
        assert!((r.sf_x_mhz - sf_1h_locked * (want_xi / 100.0)).abs() < 1e-12);
        assert!(
            (r.delta_ppm_correction - 0.25).abs() < 1e-9,
            "{nuc}: expected +0.25 ppm correction from 1H lock shift, got {}",
            r.delta_ppm_correction
        );
    }

    // 2. Real sibling Bruker `expno` folder hierarchy on disk:
    //    <study>/1 = calibrated 1H reference experiment
    //    <study>/2 = 19F, <study>/3 = 31P, <study>/4 = 11B, <study>/5 = 15N
    let study_dir = scratch_dir("sibling-xi-study");
    let small_fid = vec![Complex64::new(1.0, 0.0); 64];

    // Expno 1: 1H with calibrated procs SF = 500.129800 MHz (vs BF1 = 500.130000 MHz -> +0.400 ppm shift).
    write_bruker_1d_folder(
        &study_dir.join("1"),
        "1H",
        "CDCl3",
        "zg30",
        500.130_000,
        2500.0,
        8000.0,
        2.0,
        "",
        &small_fid,
        Some((500.129_800, 13.0)),
    );

    let hetero_cases = [
        ("2", "19F", IUPAC_XI_19F, 470.592_377, -47_000.0, 94_000.0),
        ("3", "31P", IUPAC_XI_31P, 202.456_335, 0.0, 40_000.0),
        ("4", "11B", IUPAC_XI_11B, 160.461_579, 0.0, 32_000.0),
        ("5", "15N", IUPAC_XI_15N, 50.696_000, 5_000.0, 25_000.0), // BF1 intentionally offset (e.g. CH3NO2 hardware table)
    ];

    for (expno, nuc, xi_pct, bf1_x, o1_x, sw_x) in hetero_cases {
        let exp_dir = study_dir.join(expno);
        write_bruker_1d_folder(
            &exp_dir, nuc, "CDCl3", "zg", bf1_x, o1_x, sw_x, 2.0, "", &small_fid, None,
        );
        let target_exp = Bruker1D::read(&exp_dir).expect("read hetero expno");
        let (found_1h_dir, xi_ref) = propagate_iupac_xi_from_sibling_expno(&target_exp)
            .unwrap_or_else(|| panic!("failed to discover sibling 1H for expno {expno} ({nuc})"));

        assert_eq!(found_1h_dir, study_dir.join("1"));
        assert_eq!(xi_ref.target_nucleus, nuc);
        let want_sf_x = 500.129_800 * (xi_pct / 100.0);
        assert!(
            (xi_ref.sf_x_mhz - want_sf_x).abs() < 1e-11,
            "{nuc}: sf_x_mhz={} want={want_sf_x}",
            xi_ref.sf_x_mhz
        );
        let want_delta = ((bf1_x - want_sf_x) / want_sf_x) * 1.0e6;
        assert!(
            (xi_ref.delta_ppm_correction - want_delta).abs() < 1e-9,
            "{nuc}: delta_ppm={} want={want_delta}",
            xi_ref.delta_ppm_correction
        );
    }

    let _ = std::fs::remove_dir_all(&study_dir);
}

// ============================================================================
// (e) D1 = 1 s qNMR relaxation delay triggers InsufficientRelaxationDelay
// ============================================================================

#[test]
fn qnmr_d1_1s_triggers_insufficient_relaxation_delay_with_exact_ernst_saturation() {
    let mode = QnmrMode::InternalStandard {
        std_name: "1,3,5-Trimethoxybenzene".to_string(),
        std_mass_mg: 10.0,
        std_mw: 168.192,
        std_purity_pct: 99.8,
        std_protons: 3.0,
        std_integral: 3.000,
    };
    let analyte = QnmrAnalyteInput {
        analyte_name: "Ibuprofen".to_string(),
        analyte_mass_mg: 12.26,
        analyte_mw: 206.285,
        signals: vec![
            QnmrSignal {
                label: "Ar-2H".to_string(),
                ppm: 7.22,
                num_protons: 2.0,
                integral: 1.980,
            },
            QnmrSignal {
                label: "CH-CH3".to_string(),
                ppm: 3.71,
                num_protons: 1.0,
                integral: 0.991,
            },
        ],
    };

    // 1. D1 = 1.0 s, AQ = 2.0 s, unspecified T1 (defaults to conservative 5.0 s -> 5*T1 = 25.0 s)
    //    at 90 deg flip angle: Ernst saturation = exp(-3.0 / 5.0) = exp(-0.6) ≈ 0.5488116.
    let req_90 = QnmrInput {
        mode: mode.clone(),
        analyte: analyte.clone(),
        d1_s: Some(1.0),
        aq_s: Some(2.0),
        estimated_t1_s: None,
        flip_angle_deg: None,
    };
    let res_90 = compute_qnmr_purity_with_input(&req_90).expect("qNMR D1=1s");
    let sat_warn = res_90
        .warnings
        .iter()
        .find_map(|w| match w {
            QnmrWarning::InsufficientRelaxationDelay {
                recycle_time_s,
                required_recycle_s,
                assumed_t1_s,
                flip_angle_deg,
                ernst_saturation_fraction,
            } => Some((
                *recycle_time_s,
                *required_recycle_s,
                *assumed_t1_s,
                *flip_angle_deg,
                *ernst_saturation_fraction,
            )),
            _ => None,
        })
        .expect("D1=1s must emit QnmrWarning::InsufficientRelaxationDelay");

    assert!((sat_warn.0 - 3.0).abs() < 1e-12);
    assert!((sat_warn.1 - 25.0).abs() < 1e-12);
    assert!((sat_warn.2 - QNMR_DEFAULT_CONSERVATIVE_T1_S).abs() < 1e-12);
    assert!((sat_warn.3 - 90.0).abs() < 1e-12);
    let expected_sat_90 = (-3.0_f64 / 5.0).exp();
    assert!(
        (sat_warn.4 - expected_sat_90).abs() < 1e-12,
        "Ernst 90-deg saturation got {} want {expected_sat_90}",
        sat_warn.4
    );

    // 2. D1 = 1.0 s with 30-deg flip angle (`zg30`) via `QnmrInput::from_bruker` end-to-end!
    let dir = scratch_dir("qnmr-d1-1s");
    let fid = vec![Complex64::new(1.0, 0.0); 16_000]; // TD=32000, SW_h=8000 -> AQ = 2.0 s
    write_bruker_1d_folder(
        &dir, "1H", "CDCl3", "zg30", 500.0, 2500.0, 8000.0, 1.0, "", &fid, None,
    );
    let exp = Bruker1D::read(&dir).expect("read qnmr bruker");
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(exp.acq_params.d1_s, Some(1.0));
    assert_eq!(exp.acq_params.aq_s, Some(2.0));

    let req_bruker = QnmrInput::from_bruker(mode.clone(), analyte.clone(), &exp, Some(4.0));
    let res_30 = req_bruker.compute().expect("compute from_bruker");
    let e1 = (-3.0_f64 / 4.0).exp();
    let cos30 = 30.0_f64.to_radians().cos();
    let expected_sat_30 = 1.0 - (1.0 - e1) / (1.0 - e1 * cos30);
    assert!((ernst_fractional_saturation(3.0, 4.0, 30.0).unwrap() - expected_sat_30).abs() < 1e-12);
    assert!(res_30.warnings.iter().any(|w| matches!(
        w,
        QnmrWarning::InsufficientRelaxationDelay {
            flip_angle_deg,
            ernst_saturation_fraction,
            ..
        } if (*flip_angle_deg - 30.0).abs() < 1e-12
            && (*ernst_saturation_fraction - expected_sat_30).abs() < 1e-12
    )));

    // 3. Quantitative recycle delay (D1 = 28.0 s, AQ = 2.0 s -> 30.0 s >= 5 * 5.0 s) emits NO saturation warning,
    //    and legacy JSON without d1_s/aq_s deserializes cleanly via #[serde(default)].
    let req_ok = QnmrInput {
        mode,
        analyte,
        d1_s: Some(28.0),
        aq_s: Some(2.0),
        estimated_t1_s: Some(5.0),
        flip_angle_deg: Some(90.0),
    };
    let res_ok = req_ok.compute().expect("quantitative D1=28s");
    assert!(
        !res_ok
            .warnings
            .iter()
            .any(|w| matches!(w, QnmrWarning::InsufficientRelaxationDelay { .. })),
        "D1+AQ = 30s >= 25s must not warn: {:?}",
        res_ok.warnings
    );

    let legacy_json = serde_json::json!({
        "mode": req_ok.mode,
        "analyte": req_ok.analyte
    });
    let legacy_in: QnmrInput = serde_json::from_value(legacy_json).expect("serde default QnmrInput");
    assert_eq!(legacy_in.d1_s, None);
    assert_eq!(legacy_in.aq_s, None);
    assert!(legacy_in.compute().unwrap().warnings.is_empty());

    // Suppress unused import warning on direct auto_phase_with_carrier symbol check.
    let _ = auto_phase_with_carrier;
}

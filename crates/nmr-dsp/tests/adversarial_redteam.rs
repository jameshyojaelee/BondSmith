//! Adversarial red-team regression tests for `nmr-dsp`.
//!
//! Every case here feeds degenerate or hostile input (tiny / empty / all-zero / NaN spectra,
//! extreme phases, out-of-range viewports, spectra with no solvent peak, non-finite acqus
//! parameters) and asserts the library neither panics nor emits non-finite axis/phase values.

use std::f64::consts::PI;
use std::path::{Path, PathBuf};

use nmr_dsp::{
    AutoPhaseConfig, AutoPhaseMethod, DspRecipe1D, MinMaxPyramid, PhaseParams, Pipeline1D,
    auto_phase, auto_reference_solvent, bin_real_viewport, drag_phase_to_nmr1,
    phase_and_bin_viewport, phase_real,
};
use num_complex::Complex64;
use spectra_io::Bruker1D;

fn cfg(n_hint_sw_hz: f64, method: Option<AutoPhaseMethod>) -> AutoPhaseConfig {
    AutoPhaseConfig {
        pulprog: "zg30".to_owned(),
        solvent: "CDCl3".to_owned(),
        temp_k: Some(298.0),
        offset_ppm: 12.0,
        sw_hz: n_hint_sw_hz,
        sf_mhz: 400.13,
        pivot_frac: 0.0,
        force_method: method,
        water_mask_ppm: None,
    }
}

fn lorentzian_spectrum(n: usize, centers: &[f64], ph0_deg: f64) -> Vec<Complex64> {
    let rot = Complex64::from_polar(1.0, ph0_deg.to_radians());
    (0..n)
        .map(|k| {
            let mut z = Complex64::new(0.0, 0.0);
            for &c in centers {
                let x = (k as f64 - c * n as f64) / 1.5;
                z += Complex64::new(1.0, -x) / (1.0 + x * x);
            }
            z * rot
        })
        .collect()
}

/// RED-TEAM P0: `auto_phase` used `clamp(16, n / 12)` which panics (`min > max`) whenever
/// `8 <= n < 192` (e.g. a 64-point zero-filled FID or a tiny `SI` in `procs`).
#[test]
fn auto_phase_small_spectra_never_panic() {
    for n in [8usize, 9, 15, 16, 31, 64, 100, 128, 191, 192, 193, 256] {
        let spec = lorentzian_spectrum(n, &[0.3, 0.7], 40.0);
        for method in [
            None,
            Some(AutoPhaseMethod::HighPassAcme),
            Some(AutoPhaseMethod::WingSymmetry),
        ] {
            let res = auto_phase(&spec, &cfg(6000.0, method));
            assert!(res.params.ph0_deg.is_finite(), "n={n}: ph0 not finite");
            assert!(res.params.ph1_deg.is_finite(), "n={n}: ph1 not finite");
        }
    }
}

#[test]
fn auto_phase_flat_nan_and_inf_spectra_return_finite_params() {
    let n = 4096;
    let zero = vec![Complex64::new(0.0, 0.0); n];
    let mut nan = lorentzian_spectrum(n, &[0.4], 0.0);
    nan[100] = Complex64::new(f64::NAN, 0.0);
    let mut inf = lorentzian_spectrum(n, &[0.4], 0.0);
    inf[200] = Complex64::new(f64::INFINITY, f64::NEG_INFINITY);
    for (name, spec) in [("zero", zero), ("nan", nan), ("inf", inf)] {
        for method in [
            Some(AutoPhaseMethod::HighPassAcme),
            Some(AutoPhaseMethod::WingSymmetry),
        ] {
            let res = auto_phase(&spec, &cfg(6000.0, method));
            assert!(
                res.params.ph0_deg.is_finite() && res.params.ph1_deg.is_finite(),
                "{name}/{method:?}: non-finite phase {:?}",
                res.params
            );
        }
    }
}

#[test]
fn extreme_manual_phases_stay_finite_and_periodic() {
    let spec = lorentzian_spectrum(1024, &[0.25, 0.75], 0.0);
    let base = phase_real(
        &spec,
        PhaseParams {
            ph0_deg: 0.0,
            ph1_deg: 0.0,
            pivot_frac: 0.0,
        },
    );
    for (ph0, ph1) in [
        (180.0, 0.0),
        (-180.0, 0.0),
        (360.0, 0.0),
        (-360.0, 0.0),
        (0.0, 360.0),
        (0.0, -360.0),
        (1e6, -1e6),
    ] {
        let r = phase_real(
            &spec,
            PhaseParams {
                ph0_deg: ph0,
                ph1_deg: ph1,
                pivot_frac: 0.5,
            },
        );
        assert!(
            r.iter().all(|v| v.is_finite()),
            "non-finite output for ph0={ph0} ph1={ph1}"
        );
    }
    // A full 360 deg zero-order rotation is the identity.
    let full = phase_real(
        &spec,
        PhaseParams {
            ph0_deg: 360.0,
            ph1_deg: 0.0,
            pivot_frac: 0.0,
        },
    );
    for (a, b) in base.iter().zip(&full) {
        assert!((a - b).abs() < 1e-9);
    }
    // 180 deg flips the sign.
    let flip = phase_real(
        &spec,
        PhaseParams {
            ph0_deg: 180.0,
            ph1_deg: 0.0,
            pivot_frac: 0.0,
        },
    );
    for (a, b) in base.iter().zip(&flip) {
        assert!((a + b).abs() < 1e-9);
    }
}

#[test]
fn viewport_binning_degenerate_ranges_never_panic() {
    let spec = lorentzian_spectrum(512, &[0.5], 0.0);
    let real = phase_real(&spec, PhaseParams::default());
    let p = PhaseParams {
        ph0_deg: 10.0,
        ph1_deg: -20.0,
        pivot_frac: 0.3,
    };
    let cases: [(usize, usize, usize); 8] = [
        (0, 512, 0),     // num_bins = 0
        (100, 100, 64),  // k_start == k_end
        (300, 100, 64),  // k_start > k_end
        (0, 10_000, 64), // k_end > len
        (511, 512, 64),  // single point, many bins
        (600, 900, 64),  // fully out of range
        (0, 512, 1),     // one bin
        (0, 512, 4096),  // more bins than points
    ];
    for &(ks, ke, nb) in &cases {
        let mut out = vec![0.0_f32; nb * 2];
        let _ = phase_and_bin_viewport(&spec, ks, ke, p, &mut out);
        let _ = bin_real_viewport(&real, ks, ke, &mut out);
        let bytes = drag_phase_to_nmr1(&spec, 12.0, 15.0, ks, ke, nb, p, 0);
        assert_eq!(bytes.len(), 32 + nb * 8, "case {ks}..{ke} bins={nb}");
    }
    // Empty spectrum.
    let mut out = vec![0.0_f32; 16];
    assert_eq!(phase_and_bin_viewport(&[], 0, 10, p, &mut out), (0.0, 0.0));
    assert_eq!(
        drag_phase_to_nmr1(&[], 12.0, 15.0, 0, 10, 8, p, 0).len(),
        32 + 64
    );
    // Odd-length output buffer.
    let mut odd = vec![0.0_f32; 7];
    let _ = phase_and_bin_viewport(&spec, 0, 512, p, &mut odd);
}

/// RED-TEAM P1: `MinMaxPyramid::query` checked `k_start >= k_end` *before* clamping `k_end`
/// to the spectrum length, so `k_start > len` underflowed `k_end - k_start` (panic in debug,
/// out-of-bounds slice panic in release).
#[test]
fn pyramid_query_with_start_beyond_length_returns_empty() {
    let real: Vec<f64> = (0..4096).map(|i| (i as f64 * 0.01).sin()).collect();
    let pyr = MinMaxPyramid::build(&real);
    let mut out = vec![0.0_f32; 2 * 64];
    assert_eq!(pyr.query(&real, 5000, 9000, &mut out), (0.0, 0.0));
    assert_eq!(pyr.query(&real, 4096, 9000, &mut out), (0.0, 0.0));
    let (lo, hi) = pyr.query(&real, 4000, 9000, &mut out);
    assert!(lo <= hi);
}

fn gaussian_noise(n: usize, sigma: f64, seed: u64) -> Vec<f64> {
    let mut s = seed;
    let mut next = || {
        s = s
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((s >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| {
            let (u1, u2) = (next(), next());
            sigma * (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
        })
        .collect()
}

/// RED-TEAM P1: with NO solvent residual present, `auto_reference_solvent` locked onto the
/// tallest noise spike inside the search window and silently shifted the ppm axis by up to
/// `+-0.5 ppm` (1H) / `+-3 ppm` (13C). It must refuse instead.
#[test]
fn auto_reference_refuses_noise_only_window() {
    let n = 32_768;
    let sw_hz = 8000.0;
    let sf = 400.13;
    let offset = 14.0;
    for seed in 1..=20u64 {
        let spec = gaussian_noise(n, 1.0, seed);
        for (nuc, solv) in [
            ("1H", "CDCl3"),
            ("1H", "DMSO"),
            ("13C", "CDCl3"),
            ("1H", "D2O"),
        ] {
            let sw = if nuc == "13C" { 30_000.0 } else { sw_hz };
            let sfx = if nuc == "13C" { 100.6 } else { sf };
            let off = if nuc == "13C" { 220.0 } else { offset };
            let r = auto_reference_solvent(&spec, off, sw, sfx, nuc, solv, Some(298.0));
            assert!(
                r.is_none(),
                "seed {seed} {nuc}/{solv}: noise-only window locked: {r:?}"
            );
        }
    }
    // All-zero and all-NaN spectra.
    assert!(
        auto_reference_solvent(&vec![0.0; n], offset, sw_hz, sf, "1H", "CDCl3", None).is_none()
    );
    assert!(
        auto_reference_solvent(&vec![f64::NAN; n], offset, sw_hz, sf, "1H", "CDCl3", None)
            .is_none()
    );
    // Non-finite axis parameters.
    let noise = gaussian_noise(n, 1.0, 99);
    for (off, sw, sfx) in [
        (f64::NAN, sw_hz, sf),
        (offset, f64::INFINITY, sf),
        (offset, sw_hz, f64::NAN),
    ] {
        let r = auto_reference_solvent(&noise, off, sw, sfx, "1H", "CDCl3", None);
        assert!(
            r.is_none(),
            "non-finite axis accepted: off={off} sw={sw} sf={sfx}"
        );
    }
}

/// The SNR gate must not regress real solvent locking: a clear CDCl3 singlet on top of noise
/// (SNR ~ 40) is still found, with the shift computed correctly.
#[test]
fn auto_reference_still_locks_real_residual_peak_above_noise() {
    let n = 32_768;
    let sw_hz = 8000.0;
    let sf = 400.13;
    let offset = 14.0;
    let sw_ppm = sw_hz / sf;
    let true_ppm = 7.26 + 0.12; // miscalibrated by 0.12 ppm
    let c = (offset - true_ppm) / sw_ppm * n as f64;
    let mut spec = gaussian_noise(n, 1.0, 7);
    for (k, v) in spec.iter_mut().enumerate() {
        let x = (k as f64 - c) / 2.0;
        *v += 40.0 / (1.0 + x * x);
    }
    let r = auto_reference_solvent(&spec, offset, sw_hz, sf, "1H", "CDCl3", Some(298.0))
        .expect("residual peak must lock");
    assert!((r.delta_ppm + 0.12).abs() < 0.01, "delta {}", r.delta_ppm);
}

// ------------------------------------------------------------------------------------------
// Full pipeline on hostile on-disk Bruker experiments.
// ------------------------------------------------------------------------------------------

fn scratch_dir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "bondsmith-redteam-nmr-{tag}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn write_exp(dir: &Path, td: usize, sw_h: &str, bf1: &str, fid: &[Complex64], extra: &str) {
    let acqus = format!(
        "##TITLE= redteam\n##$TD= {td}\n##$SW= 20.0\n##$SW_h= {sw_h}\n##$SFO1= {bf1}\n##$BF1= {bf1}\n\
         ##$O1= 2800.0\n##$DTYPA= 2\n##$BYTORDA= 0\n##$NC= 0\n##$DIGMOD= 1\n##$DSPFVS= 20\n\
         ##$DECIM= 16\n##$NUC1= <1H>\n##$SOLVENT= <CDCl3>\n##$PULPROG= <zg30>\n##$TE= 298.0\n{extra}##END=\n"
    );
    std::fs::write(dir.join("acqus"), acqus).unwrap();
    let mut bytes = Vec::with_capacity(fid.len() * 16);
    for z in fid {
        bytes.extend_from_slice(&z.re.to_le_bytes());
        bytes.extend_from_slice(&z.im.to_le_bytes());
    }
    std::fs::write(dir.join("fid"), bytes).unwrap();
}

fn synthetic_fid(n: usize, sw_hz: f64) -> Vec<Complex64> {
    (0..n)
        .map(|i| {
            let t = i as f64 / sw_hz;
            Complex64::from_polar(1000.0 * (-t * 3.0).exp(), 2.0 * PI * 400.0 * t)
                + Complex64::from_polar(500.0 * (-t * 3.0).exp(), -2.0 * PI * 1200.0 * t)
        })
        .collect()
}

fn assert_processed_sane(tag: &str, exp: &Bruker1D, recipe: &DspRecipe1D) {
    let mut pipe = Pipeline1D::new();
    match pipe.process_bruker(exp, recipe) {
        Ok(p) => {
            assert!(
                p.offset_ppm.is_finite(),
                "{tag}: offset_ppm {}",
                p.offset_ppm
            );
            assert!(p.sw_ppm.is_finite(), "{tag}: sw_ppm {}", p.sw_ppm);
            assert!(
                p.phase.ph0_deg.is_finite() && p.phase.ph1_deg.is_finite(),
                "{tag}: phase {:?}",
                p.phase
            );
            let _ = p.viewport_to_nmr1(0, p.real.len(), 256);
            let _ = p.drag_phase_to_nmr1(0, p.real.len(), 256, p.phase);
        }
        Err(e) => eprintln!("{tag}: rejected cleanly: {e}"),
    }
}

#[test]
fn pipeline_tiny_fids_never_panic() {
    for td_complex in [1usize, 2, 4, 8, 16, 32, 48, 64, 95, 96] {
        let dir = scratch_dir(&format!("tiny{td_complex}"));
        write_exp(
            &dir,
            td_complex * 2,
            "8000.0",
            "400.13",
            &synthetic_fid(td_complex, 8000.0),
            "",
        );
        let exp = Bruker1D::read(&dir).expect("read");
        assert_processed_sane(&format!("td={td_complex}"), &exp, &DspRecipe1D::default());
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn pipeline_all_zero_and_nan_fids_never_panic_or_shift_axis() {
    let n = 4096;
    let dir = scratch_dir("zero");
    write_exp(
        &dir,
        n * 2,
        "8000.0",
        "400.13",
        &vec![Complex64::new(0.0, 0.0); n],
        "",
    );
    let exp = Bruker1D::read(&dir).expect("read");
    let mut pipe = Pipeline1D::new();
    let p = pipe
        .process_bruker(&exp, &DspRecipe1D::default())
        .expect("flat FID processes");
    assert!(p.real.iter().all(|v| v.is_finite()));
    assert!(
        p.solvent_ref.is_none(),
        "flat spectrum must not be solvent-referenced"
    );
    let _ = std::fs::remove_dir_all(&dir);

    let mut fid = synthetic_fid(n, 8000.0);
    fid[10] = Complex64::new(f64::NAN, f64::INFINITY);
    let dir = scratch_dir("nan");
    write_exp(&dir, n * 2, "8000.0", "400.13", &fid, "");
    let exp = Bruker1D::read(&dir).expect("read");
    assert_processed_sane("nan-fid", &exp, &DspRecipe1D::default());
    let _ = std::fs::remove_dir_all(&dir);
}

/// RED-TEAM P1: `SW_h`/`BF1` were only checked with `<= 0.0`, so `NaN`/`inf` (both accepted by
/// Rust's `f64::from_str`, e.g. a corrupted `##$SW_h= nan`) sailed through and produced a NaN ppm
/// axis. They must be rejected with an error.
#[test]
fn pipeline_rejects_non_finite_sw_and_bf1() {
    let n = 1024;
    for (sw, bf) in [
        ("nan", "400.13"),
        ("inf", "400.13"),
        ("8000.0", "NaN"),
        ("8000.0", "inf"),
        ("-8000", "400.13"),
    ] {
        let dir = scratch_dir(&format!("nf-{sw}-{bf}"));
        write_exp(&dir, n * 2, sw, bf, &synthetic_fid(n, 8000.0), "");
        let exp = Bruker1D::read(&dir).expect("read");
        let mut pipe = Pipeline1D::new();
        assert!(
            pipe.process_bruker(&exp, &DspRecipe1D::default()).is_err(),
            "SW_h={sw} BF1={bf} must be rejected"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn pipeline_hostile_group_delays_never_panic() {
    let n = 2048;
    for grp in ["0.0", "-5.0", "1e9", "nan", "inf", "4096.0", "2047.9"] {
        let dir = scratch_dir(&format!("grp{grp}"));
        write_exp(
            &dir,
            n * 2,
            "8000.0",
            "400.13",
            &synthetic_fid(n, 8000.0),
            &format!("##$GRPDLY= {grp}\n"),
        );
        let exp = Bruker1D::read(&dir).expect("read");
        assert_processed_sane(&format!("grpdly={grp}"), &exp, &DspRecipe1D::default());
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// RED-TEAM P1: in 13C DEPT/INEPT spectra the deuterated solvent carbon (no attached H) is
/// invisible, so solvent auto-referencing locked onto an analyte CH/CH2/CH3 peak and silently
/// shifted the ppm axis (BMRB bmse000100 DEPT-90: +2.54 ppm; bmse001169 DEPT-135: +2.53 ppm).
#[test]
fn dept_13c_is_never_solvent_referenced() {
    let n = 16_384;
    let sw = 25_000.0;
    let bf = 100.6;
    // Strong analyte peak at ~77.5 ppm (0.34 ppm from the CDCl3 13C reference of 77.16 ppm).
    let f_hz = 77.5 * bf;
    let fid: Vec<Complex64> = (0..n)
        .map(|i| {
            let t = i as f64 / sw;
            Complex64::from_polar(1.0e6 * (-t * 2.0).exp(), 2.0 * PI * f_hz * t)
        })
        .collect();
    let base = "##$NUC1= <13C>\n##$SOLVENT= <CDCl3>\n##$DIGMOD= 0\n";
    let run = |pulprog: &str| {
        let dir = scratch_dir(&format!("dept-{pulprog}"));
        let extra = format!("{base}##$PULPROG= <{pulprog}>\n");
        write_exp(
            &dir,
            n * 2,
            &format!("{sw}"),
            &format!("{bf}"),
            &fid,
            &extra,
        );
        let exp = Bruker1D::read(&dir).expect("read");
        let (raw_left, _) = exp.acqus.raw_ppm_limits();
        let p = Pipeline1D::new()
            .process_bruker(&exp, &DspRecipe1D::default())
            .expect("process");
        let _ = std::fs::remove_dir_all(&dir);
        (p, raw_left)
    };
    for pulprog in ["dept135", "dept90", "deptsp135", "ineptrd"] {
        let (p, raw_left) = run(pulprog);
        assert!(
            p.solvent_ref.is_none(),
            "{pulprog}: DEPT spectrum was solvent-referenced: {:?}",
            p.solvent_ref
        );
        assert!(
            (p.offset_ppm - raw_left).abs() < 1e-9,
            "{pulprog}: ppm axis moved"
        );
    }
    // Control: the identical data acquired as a plain decoupled 13C (`zgpg30`) is still
    // eligible for referencing (the guard is pulse-program specific, not a blanket disable).
    let (p, _) = run("zgpg30");
    assert!(
        p.solvent_ref.is_some(),
        "control zgpg30 should still attempt and lock"
    );
}

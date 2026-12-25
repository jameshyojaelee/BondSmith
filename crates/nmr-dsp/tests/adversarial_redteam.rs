//! Adversarial red-team regression tests for `nmr-dsp`.
//!
//! Every case here feeds degenerate or hostile input (tiny / empty / all-zero / NaN spectra,
//! extreme phases, out-of-range viewports, spectra with no solvent peak, non-finite acqus
//! parameters) and asserts the library neither panics nor emits non-finite axis/phase values.

use std::f64::consts::PI;
use std::path::{Path, PathBuf};

use nmr_dsp::{
    Apodization, AutoPhaseConfig, AutoPhaseMethod, BaselineMethod, DEFAULT_MAX_CACHE_BYTES,
    DigitalFilterMode, DspRecipe1D, FftCache, MinMaxPyramid, NMR1_FLAG_BASELINE_APPLIED,
    PhaseParams, Pipeline1D, Solvent, analyze_digital_filter_raw, angle_diff_deg,
    angle_diff_mod180_deg, auto_phase, auto_reference_solvent, bin_real_viewport,
    drag_phase_to_nmr1, drag_phase_with_baseline_to_nmr1, is_phase_edited_pulprog, parse_solvent,
    phase_and_bin_viewport, phase_real, subtract_baseline_in_place,
    subtract_baseline_with_mask_in_place,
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

/// `auto_phase` must never panic on small spectra (`8 <= n < 192`, e.g. a 64-point
/// zero-filled FID or a tiny `SI` in `procs`).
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

/// `MinMaxPyramid::query` must clamp `k_end` before checking `k_start >= k_end` so
/// `k_start > len` returns `(0.0, 0.0)` instead of underflowing.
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

/// With no solvent residual present, `auto_reference_solvent` must refuse to lock onto
/// noise spikes inside the search window rather than silently shifting the ppm axis.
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
    // P1-BS-1: On-disk NaN/Inf FID is rejected cleanly by `Bruker1D::read`
    assert!(
        Bruker1D::read(&dir).is_err(),
        "Bruker1D::read must reject non-finite F64 FID samples"
    );
    let _ = std::fs::remove_dir_all(&dir);

    // And an in-memory mutated `Bruker1D` carrying NaN/Inf FID samples is rejected cleanly by `Pipeline1D::process_bruker`
    let mut mem_nan_exp = exp;
    mem_nan_exp.fid = fid;
    assert!(
        pipe.process_bruker(&mem_nan_exp, &DspRecipe1D::default())
            .is_err(),
        "Pipeline1D::process_bruker must reject non-finite FID samples"
    );
}

/// Non-finite or non-positive `SW_h`/`BF1` values (`NaN`/`inf`/negative) in a corrupted
/// `acqus` must be rejected with an error instead of producing a `NaN` ppm axis.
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
        // 1. On-disk corrupted acqus is now rejected immediately by Bruker1D::read.
        let dir = scratch_dir(&format!("nf-{sw}-{bf}"));
        write_exp(&dir, n * 2, sw, bf, &synthetic_fid(n, 8000.0), "");
        assert!(
            Bruker1D::read(&dir).is_err(),
            "Bruker1D::read must reject SW_h={sw} BF1={bf}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    // 2. In-memory mutated Bruker1D with non-finite / non-positive SW_h or BF1 is also
    //    rejected cleanly by Pipeline1D::process_bruker.
    let dir_ok = scratch_dir("nf-valid-base");
    write_exp(&dir_ok, n * 2, "8000.0", "400.13", &synthetic_fid(n, 8000.0), "");
    let base = Bruker1D::read(&dir_ok).expect("valid base read");
    let _ = std::fs::remove_dir_all(&dir_ok);

    let mut pipe = Pipeline1D::new();
    for (sw_hz, bf1) in [
        (f64::NAN, 400.13),
        (f64::INFINITY, 400.13),
        (8000.0, f64::NAN),
        (8000.0, f64::INFINITY),
        (-8000.0, 400.13),
    ] {
        let mut exp = base.clone();
        exp.acqus.sw_hz = sw_hz;
        exp.acqus.bf1 = bf1;
        assert!(
            pipe.process_bruker(&exp, &DspRecipe1D::default()).is_err(),
            "Pipeline1D must reject SW_h={sw_hz} BF1={bf1}"
        );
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

/// In 13C DEPT/INEPT spectra the deuterated solvent carbon carries no protons and is
/// absent, so solvent auto-referencing must be skipped to avoid locking onto analyte peaks.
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

fn oracle_bmrb_dir(id: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/oracle/fixtures/bmrb")
        .join(id)
}

/// `pdata/1/1r`-only Bruker folders (no raw `fid`) must process cleanly through
/// `Pipeline1D::process_bruker`, bypassing FFT/auto-phase while supporting optional baseline,
/// referencing, `MinMaxPyramid`, and `NMR1` rendering.
#[test]
fn pipeline_processed_1r_only_fast_path() {
    let src = oracle_bmrb_dir("bmse000001_13C");
    let dst = scratch_dir("1r-only-bmse");
    let p1 = dst.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::copy(src.join("acqus"), dst.join("acqus")).unwrap();
    std::fs::copy(src.join("pdata/1/procs"), p1.join("procs")).unwrap();
    std::fs::copy(src.join("pdata/1/1r"), p1.join("1r")).unwrap();

    let exp = Bruker1D::read(&dst).expect("1r-only read must succeed");
    assert!(!exp.has_fid());
    assert!(exp.pdata_1r_available());

    let mut pipe = Pipeline1D::new();
    let recipe = DspRecipe1D {
        baseline: BaselineMethod::None,
        ..DspRecipe1D::default()
    };
    let p_raw = pipe.process_bruker(&exp, &recipe).expect("1r fast path (no baseline)");
    assert_eq!(p_raw.phase.ph0_deg, 0.0);
    assert_eq!(p_raw.phase.ph1_deg, 0.0);
    assert!(p_raw.auto_phase.is_none());
    assert_eq!(p_raw.real.len(), exp.processed.as_ref().unwrap().real.len());
    assert_eq!(&*p_raw.real, exp.processed.as_ref().unwrap().real.as_slice());

    // Default recipe (with arPLS ON) must also succeed cleanly and render NMR1.
    let p_def = pipe.process_bruker(&exp, &DspRecipe1D::default()).expect("1r fast path (default)");
    assert_eq!(p_def.phase.ph0_deg, 0.0);
    assert_eq!(p_def.phase.ph1_deg, 0.0);
    assert!(p_def.real.iter().all(|v| v.is_finite()));
    let nmr1 = p_def.viewport_to_nmr1(0, p_def.real.len(), 512);
    assert_eq!(nmr1.len(), 32 + 512 * 8);
    let drag = p_def.drag_phase_to_nmr1(0, p_def.real.len(), 512, p_def.phase);
    assert_eq!(drag.len(), 32 + 512 * 8);

    let _ = std::fs::remove_dir_all(&dst);
}

/// Default `arPLS` must NOT erase negative CH2 peaks in real BMRB
/// `bmse000427_DEPT135` or synthetic DEPT-135, and must zero-weight masked presat water trenches.
#[test]
fn dept135_baseline_preserves_negative_ch2_and_masks_presat_water() {
    // 1. Real BMRB bmse000427_DEPT135: negative CH2 peak at ~57.05 ppm must retain >95% height.
    let dept_exp = Bruker1D::read(oracle_bmrb_dir("bmse000427_DEPT135")).expect("read DEPT135");
    let mut pipe = Pipeline1D::new();
    let p_with_bl = pipe
        .process_bruker(&dept_exp, &DspRecipe1D::default())
        .expect("DEPT135 default");
    let no_bl_recipe = DspRecipe1D {
        baseline: BaselineMethod::None,
        manual_phase: Some(p_with_bl.phase),
        ..DspRecipe1D::default()
    };
    let p_no_bl = pipe.process_bruker(&dept_exp, &no_bl_recipe).expect("DEPT135 no bl");

    let n = p_no_bl.real.len();
    let k_lo = ((p_no_bl.offset_ppm - 57.3) / p_no_bl.sw_ppm * n as f64).floor().max(0.0) as usize;
    let k_hi = ((p_no_bl.offset_ppm - 56.8) / p_no_bl.sw_ppm * n as f64).ceil().min((n - 1) as f64) as usize;
    let ch2_no_bl = p_no_bl.real[k_lo..=k_hi].iter().copied().fold(f64::INFINITY, f64::min);
    let ch2_with_bl = p_with_bl.real[k_lo..=k_hi].iter().copied().fold(f64::INFINITY, f64::min);
    assert!(ch2_no_bl < -1e6, "expected strong negative CH2 peak, got {ch2_no_bl}");
    let retention = ch2_with_bl / ch2_no_bl;
    assert!(
        retention > 0.95 && retention < 1.05,
        "BMRB DEPT-135 negative CH2 peak retention={retention:.4} (with_bl={ch2_with_bl:.1}, no_bl={ch2_no_bl:.1})"
    );

    // 2. Synthetic DEPT-135: flat 0 baseline + width-15 negative CH2 peak (-100) + positive CH (+100).
    let sn = 8192usize;
    let mut y = vec![0.0_f64; sn];
    for (i, v) in y.iter_mut().enumerate() {
        let d_pos = (i as f64 - 2400.0) / 7.5;
        let d_neg = (i as f64 - 5200.0) / 7.5;
        *v = 100.0 / (1.0 + d_pos * d_pos) - 100.0 / (1.0 + d_neg * d_neg);
    }
    let bl = subtract_baseline_in_place(
        &mut y,
        BaselineMethod::SymmetricArPls { lambda: Some(1.0e5), ratio: 1e-3, max_iter: 12 },
    );
    assert!(bl.iterations >= 1);
    assert!(
        y[5200] < -95.0 && y[5200] > -105.0,
        "synthetic DEPT-135 negative CH2 peak erased: got {} (want ~-100)",
        y[5200]
    );
    assert!(
        y[2400] > 95.0 && y[2400] < 105.0,
        "synthetic DEPT-135 positive CH peak distorted: got {} (want ~100)",
        y[2400]
    );

    // 3. Real BMRB bmse000427_1H (zgpr presat): water exclusion mask prevents deep negative trench.
    let h1_exp = Bruker1D::read(oracle_bmrb_dir("bmse000427_1H")).expect("read bmse000427_1H");
    let p_h1 = pipe.process_bruker(&h1_exp, &DspRecipe1D::default()).expect("process zgpr");
    let max_sig = p_h1.real.iter().copied().fold(0.0_f64, f64::max);
    let min_bl = p_h1.baseline.baseline.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(
        min_bl.abs() < 0.25 * max_sig,
        "presat baseline trench too deep: min_bl={min_bl:.1}, max_sig={max_sig:.1}"
    );

    // 4. Direct exclusion mask test + two-pass variance stability under large constant offset.
    let mut y_off = vec![1.0e8_f64; 2048];
    for v in &mut y_off[900..1100] {
        *v -= 5000.0; // negative presat water lobe
    }
    let res_mask = subtract_baseline_with_mask_in_place(
        &mut y_off,
        BaselineMethod::ArPls { lambda: Some(1.0e5), ratio: 1e-3, max_iter: 12 },
        &[(880, 1120)],
    );
    assert!(res_mask.baseline.iter().all(|v| v.is_finite()));
    assert!(
        (res_mask.baseline[1000] - 1.0e8).abs() < 1.0,
        "masked presat trench pulled baseline away from 1e8: got {}",
        res_mask.baseline[1000]
    );
}

/// Skip D2O auto-ref on presat (`bmse000001_1H`), reject zero-filled pure noise (0/30),
/// prevent aromatic phenyl hijack of `CDCl3` 1H, and find `13C` `CDCl3` triplet beneath a tall peak.
#[test]
fn solvent_auto_reference_fixes_d2o_presat_cdcl3_aromatic_noise_and_13c_triplet() {
    // 1. Bundled bmse000001_1H (D2O, zgcppr presat): must NOT apply -0.446 ppm false shift.
    let exp = Bruker1D::read(oracle_bmrb_dir("bmse000001_1H")).expect("read bmse000001_1H");
    let mut pipe = Pipeline1D::new();
    let proc = pipe.process_bruker(&exp, &DspRecipe1D::default()).expect("process");
    assert!(
        proc.solvent_ref.is_none(),
        "D2O presat (zgcppr) must skip auto-reference, got {:?}",
        proc.solvent_ref
    );
    let want_offset = exp.procs().unwrap().offset_ppm;
    assert!(
        (proc.offset_ppm - want_offset).abs() < 1e-9,
        "bmse000001_1H axis shifted from {want_offset} to {}",
        proc.offset_ppm
    );

    // 2. Zero-filled pure-noise FIDs: 0/30 false locks on 2x ZF + EM 0.3 Hz AND 4x unapodized ZF.
    let mut fft = FftCache::new();
    for seed in 1..=30u64 {
        let td = 4096;
        let nr = gaussian_noise(td, 1.0, seed * 2);
        let ni = gaussian_noise(td, 1.0, seed * 2 + 1);
        let fid: Vec<Complex64> = nr.into_iter().zip(ni).map(|(r, i)| Complex64::new(r, i)).collect();

        // 2x ZF + EM 0.3 Hz (through full Pipeline1D::default())
        let dir = scratch_dir(&format!("noise-zf-{seed}"));
        write_exp(&dir, td * 2, "8000.0", "400.13", &fid, "##$DIGMOD= 0\n");
        let nexp = Bruker1D::read(&dir).unwrap();
        let np = pipe.process_bruker(&nexp, &DspRecipe1D::default()).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        assert!(
            np.solvent_ref.is_none(),
            "seed {seed}: 2x ZF + EM pure noise falsely locked: {:?}",
            np.solvent_ref
        );

        // 4x unapodized ZF
        let spec4 = fft.bruker_spectrum(&fid, td * 4);
        let real4 = phase_real(&spec4, PhaseParams::default());
        let r4 = auto_reference_solvent(&real4, 14.0, 8000.0, 400.13, "1H", "CDCl3", Some(298.0));
        assert!(r4.is_none(), "seed {seed}: 4x ZF pure noise falsely locked: {r4:?}");
    }

    // 3. Aromatic phenyl peak at 7.45 ppm (height 100) must NOT hijack CHCl3 at 7.26 ppm (height 30).
    let n = 32_768;
    let sw_hz = 8000.0;
    let sf = 400.13;
    let offset = 14.0;
    let sw_ppm = sw_hz / sf;
    let mut spec = gaussian_noise(n, 0.5, 42);
    let add_lorentz = |buf: &mut [f64], ppm: f64, height: f64, w_bins: f64| {
        let c = (offset - ppm) / sw_ppm * buf.len() as f64;
        for (k, v) in buf.iter_mut().enumerate() {
            let x = (k as f64 - c) / w_bins;
            *v += height / (1.0 + x * x);
        }
    };
    add_lorentz(&mut spec, 7.45, 100.0, 2.5);
    add_lorentz(&mut spec, 7.26, 30.0, 2.0);
    let sr = auto_reference_solvent(&spec, offset, sw_hz, sf, "1H", "CDCl3", Some(298.0))
        .expect("CHCl3 must lock");
    assert!(
        sr.delta_ppm.abs() < 0.005,
        "aromatic phenyl hijacked CDCl3 lock: observed={} delta={}",
        sr.observed_ppm,
        sr.delta_ppm
    );

    // 4. 13C CDCl3 triplet (height 40) under a 25x taller analyte peak at 75.5 ppm (height 1000).
    let n_c = 65_536;
    let sw_c = 25_000.0;
    let sf_c = 100.6;
    let off_c = 220.0;
    let sw_ppm_c = sw_c / sf_c;
    let j_ppm = 32.0 / sf_c;
    let mut spec_c = gaussian_noise(n_c, 1.0, 77);
    let add_c = |buf: &mut [f64], ppm: f64, height: f64| {
        let c = (off_c - ppm) / sw_ppm_c * buf.len() as f64;
        for (k, v) in buf.iter_mut().enumerate() {
            let x = (k as f64 - c) / 1.8;
            *v += height / (1.0 + x * x);
        }
    };
    add_c(&mut spec_c, 75.5, 1000.0); // 25x taller than triplet (4% of win_max < old 8% cutoff!)
    let center_obs = 77.35;
    add_c(&mut spec_c, center_obs - j_ppm, 40.0);
    add_c(&mut spec_c, center_obs, 40.0);
    add_c(&mut spec_c, center_obs + j_ppm, 40.0);
    let sr_c = auto_reference_solvent(&spec_c, off_c, sw_c, sf_c, "13C", "CDCl3", Some(298.0))
        .expect("13C CDCl3 triplet must lock despite 25x taller analyte peak");
    assert!(sr_c.multiplet_verified, "CDCl3 13C triplet must be multiplet_verified");
    let want_delta = 77.16 - center_obs;
    assert!(
        (sr_c.delta_ppm - want_delta).abs() < 0.02,
        "13C CDCl3 delta={} want={want_delta}",
        sr_c.delta_ppm
    );
}

/// `DEPTQ`/`CRAPT`/`PEND` dispatch `WingSymmetry`, and low-SNR (`SNR ~ 20`) spectra
/// with substantial `PH1` (`(30°, 120°)`) retain `PH1` instead of zeroing it.
#[test]
fn deptq_and_low_snr_ph1_auto_phase() {
    for pp in ["deptq135", "deptqgpsp", "deptqgpsp.2", "crapt", "pend", "pendant"] {
        assert!(is_phase_edited_pulprog(pp), "{pp} must be detected as phase-edited");
    }

    // 1. DEPTQ with (PH0 = 45 deg, PH1 = -60 deg) and mixed positive/negative peaks (causal FID).
    let td = 8192usize;
    let si = 16_384usize;
    let sw_hz = 20_000.0;
    let sf = 100.6;
    let offset = 200.0;
    let sw_ppm = sw_hz / sf;
    let center_ppm = offset - 0.5 * sw_ppm;
    let ph0_true = 45.0_f64;
    let ph1_true = -60.0_f64;
    let mut deptq_fid = vec![Complex64::new(0.0, 0.0); td];
    for &(ppm, area) in &[(172.0, 120.0), (128.0, 100.0), (62.0, -110.0), (38.0, -95.0), (18.0, 140.0)] {
        let f_rel = (ppm - center_ppm) * sf;
        let x_frac = (offset - ppm) / sw_ppm;
        let phi = (ph0_true + ph1_true * x_frac).to_radians();
        for (i, dst) in deptq_fid.iter_mut().enumerate() {
            let t = i as f64 / sw_hz;
            *dst += Complex64::from_polar(area * (-PI * 2.5 * t).exp(), 2.0 * PI * f_rel * t + phi);
        }
    }
    let mut fft = FftCache::new();
    let deptq_spec = fft.bruker_spectrum(&deptq_fid, si);
    let ap_deptq = auto_phase(
        &deptq_spec,
        &AutoPhaseConfig {
            pulprog: "deptqgpsp.2".into(),
            solvent: "CDCl3".into(),
            temp_k: Some(298.0),
            offset_ppm: offset,
            sw_hz,
            sf_mhz: sf,
            pivot_frac: 0.0,
            force_method: None,
            water_mask_ppm: None,
        },
    );
    assert_eq!(ap_deptq.method, AutoPhaseMethod::WingSymmetry);
    assert!(
        angle_diff_mod180_deg(ap_deptq.params.ph0_deg, ph0_true).abs() < 2.0,
        "DEPTQ PH0 got {} want {ph0_true}",
        ap_deptq.params.ph0_deg
    );
    assert!(
        (ap_deptq.params.ph1_deg - ph1_true).abs() < 5.0,
        "DEPTQ PH1 got {} want {ph1_true}",
        ap_deptq.params.ph1_deg
    );

    // 2. Low-SNR (SNR ~ 20) spectrum with (PH0 = 30 deg, PH1 = 120 deg) must NOT zero PH1.
    let td_lo = 4096usize;
    let si_lo = 8192usize;
    let sw_lo = 6000.0;
    let sf_lo = 400.13;
    let off_lo = 12.0;
    let sw_ppm_lo = sw_lo / sf_lo;
    let center_lo = off_lo - 0.5 * sw_ppm_lo;
    let mut lo_fid = vec![Complex64::new(0.0, 0.0); td_lo];
    for &(ppm, area) in &[(9.5, 1.0), (6.8, 0.95), (3.6, 1.05), (1.1, 1.0)] {
        let f_rel = (ppm - center_lo) * sf_lo;
        let x_frac = (off_lo - ppm) / sw_ppm_lo;
        let phi = (30.0_f64 + 120.0 * x_frac).to_radians();
        for (i, dst) in lo_fid.iter_mut().enumerate() {
            let t = i as f64 / sw_lo;
            *dst += Complex64::from_polar(area * (-PI * 2.0 * t).exp(), 2.0 * PI * f_rel * t + phi);
        }
    }
    // Scale noise so frequency-domain peak SNR is ~20 (inside the max_snr <= 35.0 low-SNR regime).
    let clean_spec = fft.bruker_spectrum(&lo_fid, si_lo);
    let peak_h = clean_spec.iter().map(|z| z.norm()).fold(0.0_f64, f64::max);
    let td_noise_sigma = (peak_h / 20.0) / (td_lo as f64).sqrt();
    let nr = gaussian_noise(td_lo, td_noise_sigma, 301);
    let ni = gaussian_noise(td_lo, td_noise_sigma, 302);
    for (dst, (r, i)) in lo_fid.iter_mut().zip(nr.into_iter().zip(ni)) {
        *dst += Complex64::new(r, i);
    }
    let lo_spec = fft.bruker_spectrum(&lo_fid, si_lo);
    let ap_lo = auto_phase(
        &lo_spec,
        &AutoPhaseConfig {
            pulprog: "zg30".into(),
            solvent: "CDCl3".into(),
            temp_k: Some(298.0),
            offset_ppm: off_lo,
            sw_hz: sw_lo,
            sf_mhz: sf_lo,
            pivot_frac: 0.0,
            force_method: None,
            water_mask_ppm: None,
        },
    );
    assert!(
        angle_diff_deg(ap_lo.params.ph0_deg, 30.0).abs() < 8.0,
        "low-SNR PH0 got {} want 30",
        ap_lo.params.ph0_deg
    );
    assert!(
        (ap_lo.params.ph1_deg - 120.0).abs() < 12.0,
        "low-SNR PH1 got {} want 120 (must not collapse to 0)",
        ap_lo.params.ph1_deg
    );
}

/// `drag_phase_with_baseline_to_nmr1` and `Processed1D::drag_phase_to_nmr1` subtract
/// the cached baseline so the trace does not jump vertically on `pointerdown`.
#[test]
fn drag_phase_with_baseline_eliminates_pointerdown_jump() {
    let n = 4096usize;
    let baseline: Vec<f64> = (0..n)
        .map(|i| 50.0 * (-((i as f64 - 2048.0) / 600.0).powi(2)).exp())
        .collect();
    let spec: Vec<Complex64> = (0..n)
        .map(|i| {
            let x = (i as f64 - 1600.0) / 3.0;
            let pk = 100.0 * Complex64::new(1.0, -x) / (1.0 + x * x);
            pk + Complex64::new(baseline[i], 0.0)
        })
        .collect();
    let params = PhaseParams::default();
    let with_bl = drag_phase_with_baseline_to_nmr1(
        &spec,
        Some(&baseline),
        12.0,
        15.0,
        0,
        n,
        256,
        params,
        NMR1_FLAG_BASELINE_APPLIED,
    );
    let without_bl = drag_phase_to_nmr1(&spec, 12.0, 15.0, 0, n, 256, params, 0);

    let y_max_with = f32::from_le_bytes(with_bl[28..32].try_into().unwrap());
    let y_max_without = f32::from_le_bytes(without_bl[28..32].try_into().unwrap());
    let flags_with = u32::from_le_bytes(with_bl[12..16].try_into().unwrap());
    assert_eq!(flags_with & NMR1_FLAG_BASELINE_APPLIED, NMR1_FLAG_BASELINE_APPLIED);
    assert!((y_max_with - 100.0).abs() < 1.0, "expected ~100 after baseline subtraction, got {y_max_with}");
    assert!(
        y_max_without > 120.0,
        "without baseline should include hump (~130), got {y_max_without}"
    );
}

/// `GRPDLY = inf` in Mode B never emits NaN, and a `DIGMOD = 1` point-0
/// ADC glitch never triggers the `baseopt` double-shift guard.
#[test]
fn grpdly_inf_mode_b_and_digmod1_adc_glitch_guard() {
    // 1. GRPDLY = inf in ModeBTopSpinPostFft must not wipe spectrum to NaN.
    let n = 1024;
    let dir = scratch_dir("grpdly-inf-modeb");
    write_exp(&dir, n * 2, "8000.0", "400.13", &synthetic_fid(n, 8000.0), "##$GRPDLY= inf\n");
    let exp = Bruker1D::read(&dir).expect("read");
    let recipe = DspRecipe1D {
        digital_filter: DigitalFilterMode::ModeBTopSpinPostFft,
        ..DspRecipe1D::default()
    };
    let proc = Pipeline1D::new().process_bruker(&exp, &recipe).expect("Mode B with inf GRPDLY");
    assert!(
        proc.real.iter().all(|v| v.is_finite()),
        "Mode B with GRPDLY=inf emitted non-finite samples"
    );
    let _ = std::fs::remove_dir_all(&dir);

    // 2. DIGMOD = 1 FID with GRPDLY = 68 and a huge ADC glitch at fid[0] must NOT skip filter removal.
    let mut fid: Vec<Complex64> = (0..512)
        .map(|k| {
            let d = k as f64 - 68.0;
            let amp = if d >= 0.0 { (-0.02 * d).exp() } else { (0.2 * d).exp() };
            Complex64::new(amp, 0.0)
        })
        .collect();
    fid[0] = Complex64::new(50.0, 0.0); // ADC spike at sample 0
    let dec = analyze_digital_filter_raw(1, 68.0, false, &fid);
    assert!(
        !dec.baseopt_already_shifted,
        "DIGMOD=1 point-0 glitch must NOT trigger baseopt guard"
    );
    assert!((dec.effective_grpdly - 68.0).abs() < 1e-12);
}

/// Common Bruker `edlock` solvent aliases & `+TMS`/`_salt`/`-d<n>` suffixes parse cleanly.
#[test]
fn parse_solvent_bruker_edlock_aliases_and_suffixes() {
    let cases = [
        ("MeOD-d4", Solvent::Cd3Od),
        ("CDCl3+TMS", Solvent::CdCl3),
        ("<CDCl3+TMS>", Solvent::CdCl3),
        ("D2O_salt", Solvent::D2O),
        ("H2O+D2O_salt", Solvent::D2O),
        ("D2O+H2O", Solvent::D2O),
        ("C5D5N", Solvent::PyridineD5),
        ("C7D8", Solvent::TolueneD8),
        ("C4D8O", Solvent::ThfD8),
        ("C3D6O", Solvent::AcetoneD6),
        ("CD3SOCD3", Solvent::DmsoD6),
        ("Tol-d8", Solvent::TolueneD8),
        ("Pyr-d5", Solvent::PyridineD5),
        ("DMSO-d6_salt", Solvent::DmsoD6),
    ];
    for (raw, want) in cases {
        assert_eq!(parse_solvent(raw), Some(want), "parse_solvent({raw:?})");
    }
}

/// `DspRecipe1D::for_experiment` applies nucleus/pulse-program-aware `LB >= 1.0 Hz` on
/// 13C and phase-edited experiments so real BMRB `bmse000427_DEPT135` recovers the negative
/// CH2 peak at `57.05 ppm` with `SNR <= -8.0 sigma` (matching TopSpin phasing).
#[test]
fn for_experiment_recovers_dept135_negative_ch2_at_topspin_snr() {
    let exp = Bruker1D::read(oracle_bmrb_dir("bmse000427_DEPT135")).expect("read DEPT135");
    let recipe = DspRecipe1D::for_experiment(&exp);
    match recipe.apodization {
        nmr_dsp::Apodization::Em { lb_hz } => {
            assert!(lb_hz >= 1.0, "expected LB >= 1.0 Hz for DEPT-135, got {lb_hz}");
        }
        other => panic!("expected Em apodization for DEPT-135, got {other:?}"),
    }

    let mut pipe = Pipeline1D::new();
    let proc = pipe
        .process_bruker(&exp, &recipe)
        .expect("process DEPT135 with for_experiment");

    let n = proc.real.len();
    let k_lo = ((proc.offset_ppm - 57.3) / proc.sw_ppm * n as f64)
        .floor()
        .max(0.0) as usize;
    let k_hi = ((proc.offset_ppm - 56.8) / proc.sw_ppm * n as f64)
        .ceil()
        .min((n - 1) as f64) as usize;
    let ch2_min = proc.real[k_lo..=k_hi]
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);

    let sigma_haar = nmr_dsp::haar_mad_sigma(&proc.real);
    let snr_haar = ch2_min / sigma_haar;
    assert!(
        snr_haar <= -8.0,
        "DEPT-135 CH2 at 57.05 ppm SNR={snr_haar:.2} sigma (want <= -8.0 sigma; ph0={:.1}, ph1={:.1})",
        proc.phase.ph0_deg,
        proc.phase.ph1_deg
    );

    // Whole-spectrum correlation with TopSpin 1r must also be high (vs ~0.37 at LB 0.3 Hz).
    let topspin_1r = &exp.processed.as_ref().expect("TopSpin 1r").real;
    assert_eq!(proc.real.len(), topspin_1r.len());
    let nf = n as f64;
    let ma = proc.real.iter().sum::<f64>() / nf;
    let mb = topspin_1r.iter().sum::<f64>() / nf;
    let (mut num, mut da, mut db) = (0.0, 0.0, 0.0);
    for (&a, &b) in proc.real.iter().zip(topspin_1r.iter()) {
        let xa = a - ma;
        let yb = b - mb;
        num += xa * yb;
        da += xa * xa;
        db += yb * yb;
    }
    let r = num / (da.sqrt() * db.sqrt());
    assert!(
        r > 0.85,
        "DEPT-135 whole-spectrum correlation vs TopSpin 1r too low: r={r:.4} (want > 0.85)"
    );
}

/// Weak residual `CHCl3` (height 4, 4% of a concentrated aromatic analyte of height 100 at
/// `7.40`, `7.36`, `7.20`, or `7.10 ppm`) must either lock cleanly at `7.260 ± 0.005 ppm`
/// or leave the axis unshifted — never lock onto the aromatic peak. Under calibrated `procs`
/// (tight window), an absent `CHCl3` signal must also refuse to lock onto a nearby aromatic.
#[test]
fn weak_cdcl3_singlet_never_locks_onto_concentrated_aromatic_peaks() {
    use nmr_dsp::auto_reference_solvent_with_window;

    let n = 32_768usize;
    let sw_hz = 8000.0;
    let sf = 400.13;
    let offset = 14.0;
    let sw_ppm = sw_hz / sf;

    let add_lorentz = |buf: &mut [f64], ppm: f64, height: f64, w_bins: f64| {
        let c = (offset - ppm) / sw_ppm * buf.len() as f64;
        for (k, v) in buf.iter_mut().enumerate() {
            let x = (k as f64 - c) / w_bins;
            *v += height / (1.0 + x * x);
        }
    };

    for &arom_ppm in &[7.40, 7.36, 7.20, 7.10] {
        // 1. Weak CHCl3 (height 4, SNR ~ 8 sigma) + concentrated aromatic (height 100).
        let mut spec = gaussian_noise(n, 0.5, 101);
        add_lorentz(&mut spec, arom_ppm, 100.0, 2.5);
        add_lorentz(&mut spec, 7.26, 4.0, 2.0);

        for win in [None, Some(0.20)] {
            let sr = auto_reference_solvent_with_window(
                &spec,
                offset,
                sw_hz,
                sf,
                "1H",
                "CDCl3",
                Some(298.0),
                win,
            );
            if let Some(res) = sr {
                assert!(
                    (res.observed_ppm - 7.26).abs() <= 0.005,
                    "arom={arom_ppm} win={win:?}: hijacked lock at {:.4} ppm (delta={:.4})",
                    res.observed_ppm,
                    res.delta_ppm
                );
            }
        }

        // 2. Absent CHCl3 + calibrated `procs` tight window (Some(0.20)): must return None.
        let mut no_chcl3 = gaussian_noise(n, 0.5, 202);
        add_lorentz(&mut no_chcl3, arom_ppm, 100.0, 2.5);
        let sr_absent = auto_reference_solvent_with_window(
            &no_chcl3,
            offset,
            sw_hz,
            sf,
            "1H",
            "CDCl3",
            Some(298.0),
            Some(0.20),
        );
        assert!(
            sr_absent.is_none(),
            "arom={arom_ppm}: absent CHCl3 under tight procs window locked onto {sr_absent:?}"
        );
    }
}

/// Extreme `NC_proc = 99999` on a processed `1r`-only dataset stays finite through `arPLS`
/// baseline correction and `NMR1` `f32` viewport encoding.
#[test]
fn huge_nc_proc_1r_stays_finite_through_arpls_and_nmr1() {
    let dir = scratch_dir("ncproc-99999-arpls");
    let acqus = "##TITLE= x\n##$TD= 4096\n##$SW= 20.0\n##$SW_h= 8000.0\n##$SFO1= 400.13\n\
                 ##$BF1= 400.13\n##$DTYPA= 0\n##$BYTORDA= 0\n##$NC= 0\n##$NUC1= <1H>\n\
                 ##$SOLVENT= <CDCl3>\n##$PULPROG= <zg30>\n##END=\n";
    std::fs::write(dir.join("acqus"), acqus).unwrap();
    let p1 = dir.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    let n = 4096usize;
    let procs = format!(
        "##TITLE= p\n##$SI= {n}\n##$DTYPP= 0\n##$BYTORDP= 0\n##$NC_proc= 99999\n\
         ##$SW_p= 8000.0\n##$SF= 400.13\n##$OFFSET= 12.0\n##$PHC0= 0.0\n##$PHC1= 0.0\n\
         ##$LB= 0.3\n##$WDW= 1\n##$BC_mod= 0\n##$PKNL= yes\n##$FCOR= 0.5\n##END=\n"
    );
    std::fs::write(p1.join("procs"), procs).unwrap();
    let mut raw_1r = Vec::with_capacity(n * 4);
    for k in 0..n {
        let v: i32 = if k == 2048 { 1_000_000_000 } else { (k as i32 % 17) - 8 };
        raw_1r.extend_from_slice(&v.to_le_bytes());
    }
    std::fs::write(p1.join("1r"), raw_1r).unwrap();

    let exp = Bruker1D::read(&dir).expect("read huge NC_proc");
    let proc = Pipeline1D::new()
        .process_bruker(&exp, &DspRecipe1D::default())
        .expect("process huge NC_proc with arPLS");
    assert!(
        proc.real.iter().all(|v| v.is_finite()),
        "arPLS produced non-finite values under NC_proc=99999"
    );
    assert!(
        proc.baseline.baseline.iter().all(|v| v.is_finite()),
        "baseline produced non-finite values under NC_proc=99999"
    );
    let nmr1 = proc.viewport_to_nmr1(0, proc.real.len(), 256);
    let y_min = f32::from_le_bytes(nmr1[24..28].try_into().unwrap());
    let y_max = f32::from_le_bytes(nmr1[28..32].try_into().unwrap());
    assert!(y_min.is_finite() && y_max.is_finite(), "NMR1 envelope overflowed: {y_min}..{y_max}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `arPLS` and `SymmetricArPls` must produce identical finite baselines at both
/// `n = 16_384` (direct solver) and `n = 16_385` (decimated 8K solver) even when `y`
/// contains `NaN`/`Inf` samples or `lambda` is `NaN`/`<= 0.0`/`Inf`.
#[test]
fn arpls_nan_inf_inputs_and_bad_lambda_at_decimation_boundary() {
    use nmr_dsp::estimate_baseline;

    for &n in &[16_384usize, 16_385usize] {
        let mut y: Vec<f64> = (0..n)
            .map(|i| {
                let x = i as f64 / n as f64;
                let hump = 3.0 * (-((x - 0.5) / 0.2).powi(2)).exp();
                let d = (x - 0.3) / 0.001;
                hump + 20.0 / (1.0 + d * d)
            })
            .collect();
        // Inject NaN, +Inf, -Inf into the spectrum.
        y[100] = f64::NAN;
        y[n / 2] = f64::INFINITY;
        y[n - 101] = f64::NEG_INFINITY;

        for method in [
            BaselineMethod::ArPls { lambda: None, ratio: 1e-3, max_iter: 12 },
            BaselineMethod::ArPls { lambda: Some(f64::NAN), ratio: 1e-3, max_iter: 12 },
            BaselineMethod::ArPls { lambda: Some(0.0), ratio: 1e-3, max_iter: 12 },
            BaselineMethod::ArPls { lambda: Some(-1e5), ratio: 1e-3, max_iter: 12 },
            BaselineMethod::ArPls { lambda: Some(f64::INFINITY), ratio: 1e-3, max_iter: 12 },
            BaselineMethod::SymmetricArPls { lambda: None, ratio: 1e-3, max_iter: 12 },
            BaselineMethod::SymmetricArPls { lambda: Some(f64::NAN), ratio: 1e-3, max_iter: 12 },
            BaselineMethod::AsLs { lambda: f64::NAN, p: f64::NAN, max_iter: 10 },
        ] {
            let res = estimate_baseline(&y, method);
            assert_eq!(res.baseline.len(), n);
            assert!(
                res.lambda.is_finite() && res.lambda > 0.0,
                "n={n} {method:?}: bad effective lambda {}",
                res.lambda
            );
            assert!(
                res.baseline.iter().all(|v| v.is_finite()),
                "n={n} {method:?}: baseline contained non-finite values"
            );
            // Smooth hump near center (~3.0) must still be tracked reasonably despite Inf at n/2.
            assert!(
                (res.baseline[n / 2] - 3.0).abs() < 1.0,
                "n={n} {method:?}: center baseline drifted to {}",
                res.baseline[n / 2]
            );
        }
    }
}

/// Mutating an interior FID sample (while keeping `fid[0]`, `fid[len/2]`, `fid[len-1]` and
/// `digests.fid_sha256` untouched) AND changing digital-filter parameters (`digmod`/`grpdly`)
/// must both invalidate `Pipeline1D` caches rather than returning stale spectra.
#[test]
fn pipeline_interior_fid_mutation_and_digital_filter_params_invalidate_cache() {
    let mut exp = Bruker1D::read(oracle_bmrb_dir("bmse000001_1H")).expect("read bmse000001_1H");
    let recipe = DspRecipe1D {
        manual_phase: Some(PhaseParams::default()),
        baseline: BaselineMethod::None,
        auto_reference: false,
        ..DspRecipe1D::default()
    };

    let mut pipe = Pipeline1D::new();
    let p1 = pipe.process_bruker(&exp, &recipe).expect("first pass");
    let p1_cached = pipe.process_bruker(&exp, &recipe).expect("cached pass");
    assert_eq!(p1_cached.cache_hits, 2, "identical input should hit td + freq caches");

    // 1. Mutate an interior FID sample (not 0, len/2, or len-1) without touching digests!
    let interior_idx = 37;
    assert_ne!(interior_idx, 0);
    assert_ne!(interior_idx, exp.fid_td().len() / 2);
    assert_ne!(interior_idx, exp.fid_td().len() - 1);
    let mut exp_mut = exp.clone();
    exp_mut.fid[interior_idx] += Complex64::new(1.0e7, -5.0e6);
    assert_eq!(exp_mut.digests.fid_sha256, exp.digests.fid_sha256);

    let p_mut = pipe.process_bruker(&exp_mut, &recipe).expect("mutated interior fid");
    assert_eq!(p_mut.cache_hits, 0, "interior FID mutation must invalidate td and freq caches");
    assert_ne!(p_mut.raw_blake3, p1.raw_blake3, "raw_blake3 must change on interior mutation");
    assert_ne!(&*p_mut.real, &*p1.real, "spectrum must reflect interior FID mutation");

    // 2. Changing digital-filter settings on identical FID bytes must invalidate td_cache!
    exp.acqus.digmod = 0;
    let p_digmod0 = pipe.process_bruker(&exp, &recipe).expect("digmod=0");
    assert_eq!(
        p_digmod0.cache_hits, 0,
        "changing DIGMOD on identical FID must miss td_cache"
    );
    assert_eq!(p_digmod0.digital_filter.effective_grpdly, 0.0);
    assert_ne!(&*p_digmod0.real, &*p1.real);
}

#[test]
fn topspin_mode_b_non_em_window_emits_explicit_warning() {
    let base = Bruker1D::read(oracle_bmrb_dir("bmse000001_1H")).expect("read bmse000001_1H");
    let mut pipe = Pipeline1D::new();

    // WDW=2 (GM) and WDW=3 (SINE) must emit an explicit warning instead of silently pretending
    // the window was applied in Mode B.
    for wdw in [2i64, 3i64] {
        let mut exp = base.clone();
        exp.processed.as_mut().expect("fixture has procs").procs.wdw = wdw;

        let (recipe, recipe_warnings) = DspRecipe1D::topspin_mode_b_with_warnings(&exp);
        assert_eq!(recipe.apodization, Apodization::None);
        assert_eq!(recipe_warnings.len(), 1, "WDW={wdw} must emit one warning");
        assert!(
            recipe_warnings[0].contains(&format!("WDW={wdw}")),
            "warning must mention WDW={wdw}: {:?}",
            recipe_warnings[0]
        );

        let proc = pipe.process_bruker(&exp, &recipe).expect("process Mode B");
        assert!(
            proc.warnings.iter().any(|w| w.contains(&format!("WDW={wdw}"))),
            "Processed1D.warnings must surface WDW={wdw} fallback warning, got {:?}",
            proc.warnings
        );
    }

    // WDW=1 with LB > 0 (EM) and WDW=0 (no window) are exact in Mode B and emit zero warnings.
    for (wdw, lb) in [(0i64, 0.0), (1i64, 0.3)] {
        let mut exp = base.clone();
        let pr = &mut exp.processed.as_mut().expect("fixture has procs").procs;
        pr.wdw = wdw;
        pr.lb = lb;

        let (recipe, recipe_warnings) = DspRecipe1D::topspin_mode_b_with_warnings(&exp);
        assert!(recipe_warnings.is_empty(), "WDW={wdw} LB={lb} should emit no warnings");
        let proc = pipe.process_bruker(&exp, &recipe).expect("process Mode B");
        assert!(proc.warnings.is_empty(), "WDW={wdw} LB={lb} should emit no warnings");
    }
}

#[test]
fn pipeline_with_max_cache_bytes_strictly_caps_cached_bytes() {
    let exp = Bruker1D::read(oracle_bmrb_dir("bmse000001_1H")).expect("read bmse000001_1H");
    assert_eq!(DEFAULT_MAX_CACHE_BYTES, 128 * 1024 * 1024);

    // Budget sized to hold roughly 2 complex stages (TD + 1-2 FFT spectra) so repeated
    // processing must evict older stages rather than growing unboundedly.
    let single_freq_bytes = exp.procs().unwrap().si * std::mem::size_of::<Complex64>();
    let td_bytes = std::mem::size_of_val(exp.fid_td());
    let budget = td_bytes + single_freq_bytes * 2;
    let mut pipe = Pipeline1D::with_max_cache_bytes(budget);
    assert_eq!(pipe.max_cache_bytes(), budget);
    assert_eq!(pipe.cached_bytes(), 0);

    for step in 0..8 {
        let recipe = DspRecipe1D {
            apodization: Apodization::Em { lb_hz: 0.2 + 0.1 * step as f64 },
            manual_phase: Some(PhaseParams::default()),
            baseline: BaselineMethod::None,
            auto_reference: false,
            ..DspRecipe1D::default()
        };
        let _ = pipe.process_bruker(&exp, &recipe).expect("process within byte cap");
        assert!(
            pipe.cached_bytes() <= budget,
            "step {step}: cached_bytes {} exceeded max_cache_bytes {budget}",
            pipe.cached_bytes()
        );
    }
    assert!(pipe.cached_bytes() > 0, "valid stages smaller than budget should be cached");

    // Shrinking the byte cap immediately evicts oldest entries.
    pipe.set_max_cache_bytes(single_freq_bytes);
    assert!(pipe.cached_bytes() <= single_freq_bytes);

    // A budget smaller than any single stage skips caching altogether without panic.
    let tiny_budget = 64;
    let mut tiny_pipe = Pipeline1D::with_max_cache_bytes(tiny_budget);
    let recipe = DspRecipe1D {
        manual_phase: Some(PhaseParams::default()),
        baseline: BaselineMethod::None,
        auto_reference: false,
        ..DspRecipe1D::default()
    };
    let _ = tiny_pipe.process_bruker(&exp, &recipe).expect("process with tiny budget");
    assert_eq!(tiny_pipe.cached_bytes(), 0);
    assert_eq!(tiny_pipe.cached_td_entries(), 0);
    assert_eq!(tiny_pipe.cached_freq_entries(), 0);
}

#[test]
fn fix4_fulmer_solvents_doublet_cap_dept_pulprog_and_gm_guard() {
    use nmr_dsp::{
        MultipletConfig, analyze_multiplets, apply_apodization,
        solvent_exclusion_windows_for_nucleus,
    };

    // 1. All 12 Fulmer solvents present in solvent_exclusion_windows_for_nucleus (1H & 13C).
    let in_win = |ppm: f64, wins: &[(f64, f64)]| wins.iter().any(|&(lo, hi)| ppm >= lo && ppm <= hi);
    for (solv, h1_pts, c13_pts) in [
        ("CDCl3", &[7.26][..], &[77.16][..]),
        ("DMSO-d6", &[2.50, 3.33][..], &[39.52][..]),
        ("CD3OD", &[3.31, 4.87][..], &[49.00][..]),
        ("D2O", &[4.79][..], &[][..]),
        ("Acetone-d6", &[2.05][..], &[29.84, 206.26][..]),
        ("C6D6", &[7.16][..], &[128.06][..]),
        ("CD2Cl2", &[5.32][..], &[53.84][..]),
        ("CD3CN", &[1.94][..], &[1.32, 118.26][..]),
        ("THF-d8", &[3.58, 1.72][..], &[67.21, 25.31][..]),
        ("DMF-d7", &[8.03, 2.92, 2.75][..], &[163.15, 34.89, 29.76][..]),
        ("Toluene-d8", &[2.08, 7.09, 7.00, 6.97][..], &[20.43, 137.48, 128.87, 127.96, 125.13][..]),
        ("Pyridine-d5", &[8.74, 7.58, 7.22][..], &[150.35, 135.91, 123.87][..]),
    ] {
        let w1h = solvent_exclusion_windows_for_nucleus(solv, Some("1H"));
        for &ppm in h1_pts {
            assert!(in_win(ppm, &w1h), "{solv} 1H missing window for {ppm} ppm: {w1h:?}");
        }
        let w13c = solvent_exclusion_windows_for_nucleus(solv, Some("13C"));
        for &ppm in c13_pts {
            assert!(in_win(ppm, &w13c), "{solv} 13C missing window for {ppm} ppm: {w13c:?}");
        }
    }

    // 2. Default max_cluster_hz is 18.5 Hz: unrelated singlets 22 Hz apart stay separate singlets,
    //    and unequal-height lines (ratio 0.25 < 0.35) do not classify as a doublet.
    let def_cfg = MultipletConfig::default();
    assert!((def_cfg.max_cluster_hz - 18.5).abs() < 1e-12);

    let n = 65_536usize;
    let sf = 500.0;
    let sw_hz = 6000.0;
    let offset_ppm = 10.0;
    let sw_ppm = sw_hz / sf;
    let ppm_per_bin = sw_ppm / n as f64;
    let hz_per_bin = sw_hz / n as f64;
    let synth = |lines: &[(f64, f64)]| -> Vec<f64> {
        let mut s = vec![0.0_f64; n];
        for &(ppm, h) in lines {
            let ck = (offset_ppm - ppm) / ppm_per_bin;
            let g = 0.6 / hz_per_bin;
            for (k, dst) in s.iter_mut().enumerate() {
                let x = (k as f64 - ck) / g;
                *dst += h / (1.0 + x * x);
            }
        }
        s
    };

    // Two singlets 22 Hz apart (at 5.000 ppm and 5.000 - 22/500 = 4.956 ppm)
    let spec_22hz = synth(&[(5.000, 100.0), (5.000 - 22.0 / sf, 100.0)]);
    let cfg = MultipletConfig {
        exclude_solvent_and_ref: false,
        ..MultipletConfig::default()
    };
    let mults_22 = analyze_multiplets(&spec_22hz, offset_ppm, sw_hz, sf, "CDCl3", &cfg);
    assert_eq!(mults_22.len(), 2, "22 Hz apart singlets must NOT merge: {mults_22:?}");
    assert_eq!(mults_22[0].multiplicity, "s");
    assert_eq!(mults_22[1].multiplicity, "s");

    // Even if max_cluster_hz is manually widened to 25 Hz, 22 Hz spacing cannot classify as "d".
    let wide_cfg = MultipletConfig {
        max_cluster_hz: 25.0,
        exclude_solvent_and_ref: false,
        ..MultipletConfig::default()
    };
    let mults_22_wide = analyze_multiplets(&spec_22hz, offset_ppm, sw_hz, sf, "CDCl3", &wide_cfg);
    assert_eq!(mults_22_wide.len(), 1);
    assert_eq!(mults_22_wide[0].multiplicity, "m");

    // Two lines 8 Hz apart with 1:4 height ratio (0.25 < 0.35) must NOT classify as "d".
    let spec_uneq = synth(&[(5.000, 100.0), (5.000 - 8.0 / sf, 25.0)]);
    let mults_uneq = analyze_multiplets(&spec_uneq, offset_ppm, sw_hz, sf, "CDCl3", &cfg);
    assert_eq!(mults_uneq.len(), 1);
    assert_eq!(mults_uneq[0].multiplicity, "m");

    // 3. Bare "DEPT" / "dept" triggers phase-edited detection, excluding dept45 and dept90.
    assert!(is_phase_edited_pulprog("DEPT"));
    assert!(is_phase_edited_pulprog("dept"));
    assert!(is_phase_edited_pulprog("<DEPT>"));
    assert!(is_phase_edited_pulprog("dept135"));
    assert!(!is_phase_edited_pulprog("dept45"));
    assert!(!is_phase_edited_pulprog("DEPT45"));
    assert!(!is_phase_edited_pulprog("dept90"));
    assert!(!is_phase_edited_pulprog("DEPT90"));

    // 4. Apodization::Gm guard: lb_hz >= 0.0 never overflows to +Inf / NaN; lb_hz == 0.0 is no-op;
    //    positive lb_hz matches safe negative -lb_hz.abs().
    let orig = vec![Complex64::new(1.0, 0.5); 4096];
    let mut fid_zero = orig.clone();
    apply_apodization(&mut fid_zero, 5000.0, Apodization::Gm { lb_hz: 0.0, gb: 0.2 });
    assert_eq!(fid_zero, orig, "Gm with lb_hz=0.0 must be a no-op");

    let mut fid_pos = orig.clone();
    let mut fid_neg = orig.clone();
    apply_apodization(&mut fid_pos, 5000.0, Apodization::Gm { lb_hz: 5.0, gb: 0.2 });
    apply_apodization(&mut fid_neg, 5000.0, Apodization::Gm { lb_hz: -5.0, gb: 0.2 });
    assert!(
        fid_pos.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
        "positive lb_hz in Gm must never overflow to Inf/NaN"
    );
    assert_eq!(fid_pos, fid_neg, "positive lb_hz in Gm must match -lb_hz.abs()");

    let mut fid_huge = orig;
    apply_apodization(&mut fid_huge, 100.0, Apodization::Gm { lb_hz: 500.0, gb: 0.1 });
    assert!(
        fid_huge.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
        "extreme lb_hz in Gm must stay finite"
    );
}

/// RED-06 P0-1, P0-2, P2-2, P2-3: Non-finite / unphysical `temp_k` for `D2O`, `±Inf` samples
/// in `spec`, `13C{1H}` / Unicode nucleus normalization, and `propagate_iupac_xi_sf` validation.
#[test]
fn red06_reference_non_finite_temp_inf_samples_and_xi_guards() {
    use nmr_dsp::reference::{
        auto_reference_solvent_with_window, d2o_hod_ppm, iupac_xi_ratio, propagate_iupac_xi_sf,
    };

    let n = 4096usize;
    let sw_hz = 6000.0;
    let sf = 500.0;
    let offset = 10.0;
    let sw_ppm = sw_hz / sf;
    let ppm_per_bin = sw_ppm / n as f64;
    let hod_298 = d2o_hod_ppm(298.15);

    let mut d2o_spec = vec![0.0_f64; n];
    let ck = ((offset - hod_298) / ppm_per_bin).round() as usize;
    for (k, dst) in d2o_spec.iter_mut().enumerate() {
        let x = (k as f64 - ck as f64) / 4.0;
        *dst = 100.0 / (1.0 + x * x);
    }

    // P0-1 & P2-3: NaN, +Inf, -Inf, and unphysical 0.0 K must fall back cleanly to 298.15 K.
    for bad_t in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, -50.0, 900.0] {
        let res = auto_reference_solvent_with_window(
            &d2o_spec,
            offset,
            sw_hz,
            sf,
            "1H",
            "D2O",
            Some(bad_t),
            Some(0.20),
        )
        .unwrap_or_else(|| panic!("D2O with bad temp {bad_t} should fall back to 298.15 K"));
        assert!(res.target_ppm.is_finite());
        assert!(res.observed_ppm.is_finite());
        assert!(res.delta_ppm.is_finite());
        assert!((res.target_ppm - hod_298).abs() < 1e-12);
        assert!(res.delta_ppm.abs() < 0.01);
    }

    // P0-2: +Inf spike inside search window must NOT hijack referencing.
    let mut inf_spike = d2o_spec.clone();
    let bogus_k = ((offset - (hod_298 + 0.15)) / ppm_per_bin).round() as usize;
    inf_spike[bogus_k] = f64::INFINITY;
    let res_inf = auto_reference_solvent(&inf_spike, offset, sw_hz, sf, "1H", "D2O", Some(298.15))
        .expect("real HOD peak should still win over +Inf spike");
    assert!(res_inf.observed_ppm.is_finite() && res_inf.delta_ppm.is_finite());
    assert!((res_inf.observed_ppm - hod_298).abs() < 0.01);

    // P0-2: Finite peak adjacent to -Inf must never produce NaN observed_ppm / delta_ppm.
    let mut neg_inf_adj = vec![0.0_f64; n];
    neg_inf_adj[ck] = 100.0;
    neg_inf_adj[ck - 1] = f64::NEG_INFINITY;
    let res_adj = auto_reference_solvent(&neg_inf_adj, offset, sw_hz, sf, "1H", "D2O", Some(298.15));
    if let Some(r) = res_adj {
        assert!(r.observed_ppm.is_finite() && r.delta_ppm.is_finite());
    }

    // P2-3 & P2-7: Decoupled "13C{1H}" and Unicode "¹³C" / "¹⁹F" work in reference helpers.
    let mut c13_spec = vec![0.0_f64; n];
    let sf_c = 125.76;
    let sw_c = 25_000.0;
    let off_c = 150.0;
    let ppb_c = (sw_c / sf_c) / n as f64;
    let ck_c = ((off_c - 77.16) / ppb_c).round() as usize;
    let j_bins = (32.0 / (sw_c / n as f64)).round() as usize;
    for center in [ck_c - j_bins, ck_c, ck_c + j_bins] {
        for (k, dst) in c13_spec.iter_mut().enumerate() {
            let x = (k as f64 - center as f64) / 2.0;
            *dst += 100.0 / (1.0 + x * x);
        }
    }
    assert!(auto_reference_solvent(&c13_spec, off_c, sw_c, sf_c, "13C{1H}", "CDCl3", None).is_some());
    assert!(auto_reference_solvent(&c13_spec, off_c, sw_c, sf_c, "¹³C", "CDCl3", None).is_some());
    assert!(iupac_xi_ratio("¹⁹F").is_some());
    assert!(iupac_xi_ratio("¹³C{¹H}").is_some());

    // P2-2: propagate_iupac_xi_sf rejects non-finite and non-positive sf_1h_mhz.
    for bad_sf in [0.0, -500.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(propagate_iupac_xi_sf(bad_sf, "13C"), None);
    }
}

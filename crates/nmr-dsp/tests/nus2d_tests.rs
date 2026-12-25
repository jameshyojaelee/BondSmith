//! Integration tests for pure-Rust `IST-S` 2D Non-Uniform Sampling (`NUS`) reconstruction,
//! `FnTYPE=2` zero-uniform-FFT enforcement, `IN0` half-dwell `(-90°, +180°)` F1 phase derivation,
//! and F1-edge / narrow-`SW` folding warning detection.

use std::f64::consts::PI;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use nmr_dsp::nus2d::{IstConfig, reconstruct_ist_s, reconstruct_ist_s_column, validate_nus_schedule};
use nmr_dsp::pipeline2d::{
    AxisParams2D, DspRecipe2D, Pipeline2D, Processed2D, QuadMode2D, RawMatrix2D,
    derive_default_f1_phase,
};
use nmr_dsp::NmrDspError;
use num_complex::Complex64;
use spectra_io::bruker2d::Bruker2D;

static TEST_SEQ: AtomicU64 = AtomicU64::new(0);

struct TempBrukerDir {
    path: PathBuf,
}

impl TempBrukerDir {
    fn new(tag: &str) -> Self {
        let id = TEST_SEQ.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bondsmith-nus2d-test-{tag}-{}-{id}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).expect("create temp bruker2d dir");
        Self { path }
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempBrukerDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

#[derive(Clone, Copy)]
struct CrossPeak {
    f2_ppm: f64,
    f1_ppm: f64,
    amp: f64,
}

const fn cross_peak(f2_ppm: f64, f1_ppm: f64, amp: f64) -> CrossPeak {
    CrossPeak {
        f2_ppm,
        f1_ppm,
        amp,
    }
}

const F2_1H: AxisParams2D = AxisParams2D {
    sw_hz: 5000.0,
    sf_mhz: 500.0,
    carrier_ppm: 5.0,
    reversed: false,
};

const F1_13C: AxisParams2D = AxisParams2D {
    sw_hz: 20_000.0,
    sf_mhz: 125.0,
    carrier_ppm: 80.0,
    reversed: false,
};

/// Deterministic SplitMix64 + Box-Muller Gaussian noise source.
struct Rng(u64);

impl Rng {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }

    fn complex_gauss(&mut self, sigma: f64) -> Complex64 {
        let r = sigma * (-2.0 * self.uniform().ln()).sqrt();
        Complex64::from_polar(r, 2.0 * PI * self.uniform())
    }
}

/// Deterministic Poisson-gap-like exponentially weighted NUS schedule of `n_samples` unique
/// sorted `t1` increments in `0..n_full` (always anchored at `t1 = 0`).
fn deterministic_nus_schedule(n_full: usize, n_samples: usize, seed: u64) -> Vec<usize> {
    assert!(n_samples >= 1 && n_samples <= n_full);
    let mut rng = Rng(seed);
    let mut candidates: Vec<usize> = (1..n_full).collect();
    let mut schedule = Vec::with_capacity(n_samples);
    schedule.push(0);
    for _ in 1..n_samples {
        let weights: Vec<f64> = candidates
            .iter()
            .map(|&c| (-1.4 * c as f64 / n_full as f64).exp())
            .collect();
        let total: f64 = weights.iter().sum();
        let target = rng.uniform() * total;
        let mut acc = 0.0;
        let mut pick_pos = candidates.len() - 1;
        for (pos, &w) in weights.iter().enumerate() {
            acc += w;
            if acc >= target {
                pick_pos = pos;
                break;
            }
        }
        schedule.push(candidates.remove(pick_pos));
    }
    schedule.sort_unstable();
    schedule
}

/// Synthesize a dense 2D time-domain dataset (`n_f1_full` complex `t1` increments × `cols_f2`
/// complex `t2` points) with optional initial `t1(0)` delay `t1_init_s`.
#[allow(clippy::too_many_arguments)]
fn synthesize_dense_2d(
    quad: QuadMode2D,
    peaks: &[CrossPeak],
    n_f1_full: usize,
    cols_f2: usize,
    f2: AxisParams2D,
    f1: AxisParams2D,
    t1_init_s: f64,
    pulprog: &str,
) -> RawMatrix2D {
    let sense_f2 = if f2.reversed { -1.0 } else { 1.0 };
    let sense_f1 = if f1.reversed { -1.0 } else { 1.0 };
    let rows_per_inc = quad.rows_per_increment();
    let total_rows = n_f1_full * rows_per_inc;
    let mut data = Vec::with_capacity(total_rows * cols_f2);

    let f2_traces: Vec<Vec<Complex64>> = peaks
        .iter()
        .map(|p| {
            let w2 = sense_f2 * 2.0 * PI * (p.f2_ppm - f2.carrier_ppm) * f2.sf_mhz;
            (0..cols_f2)
                .map(|n| {
                    let t2 = n as f64 / f2.sw_hz;
                    Complex64::from_polar(p.amp * (-PI * 10.0 * t2).exp(), w2 * t2)
                })
                .collect()
        })
        .collect();

    for k in 0..n_f1_full {
        let t1 = t1_init_s + k as f64 / f1.sw_hz;
        let decay1 = (-PI * 45.0 * t1).exp();
        let alt = if k % 2 == 1 { -1.0 } else { 1.0 };

        match quad {
            QuadMode2D::States | QuadMode2D::StatesTppi => {
                let sign = if quad == QuadMode2D::StatesTppi {
                    alt
                } else {
                    1.0
                };
                let mut cos_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                let mut sin_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                for (p, trace2) in peaks.iter().zip(&f2_traces) {
                    let w1 = sense_f1 * 2.0 * PI * (p.f1_ppm - f1.carrier_ppm) * f1.sf_mhz;
                    let c_mod = sign * decay1 * (w1 * t1).cos();
                    let s_mod = sign * decay1 * (w1 * t1).sin();
                    for n in 0..cols_f2 {
                        cos_row[n] += trace2[n] * c_mod;
                        sin_row[n] += trace2[n] * s_mod;
                    }
                }
                data.extend_from_slice(&cos_row);
                data.extend_from_slice(&sin_row);
            }
            QuadMode2D::EchoAntiecho => {
                let mut p_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                let mut n_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                for (p, trace2) in peaks.iter().zip(&f2_traces) {
                    let w1 = sense_f1 * 2.0 * PI * (p.f1_ppm - f1.carrier_ppm) * f1.sf_mhz;
                    let ep = Complex64::from_polar(decay1, w1 * t1);
                    let en = Complex64::from_polar(decay1, -w1 * t1);
                    for n in 0..cols_f2 {
                        p_row[n] += trace2[n] * ep;
                        n_row[n] += trace2[n] * en;
                    }
                }
                data.extend_from_slice(&p_row);
                data.extend_from_slice(&n_row);
            }
            QuadMode2D::MagnitudeQF => {
                let mut row = vec![Complex64::new(0.0, 0.0); cols_f2];
                for (p, trace2) in peaks.iter().zip(&f2_traces) {
                    let w1 = sense_f1 * 2.0 * PI * (p.f1_ppm - f1.carrier_ppm) * f1.sf_mhz;
                    let m = Complex64::from_polar(decay1, w1 * t1);
                    for n in 0..cols_f2 {
                        row[n] += trace2[n] * m;
                    }
                }
                data.extend_from_slice(&row);
            }
            QuadMode2D::Tppi => unreachable!("heteronuclear NUS tests use quadrature modes"),
        }
    }

    RawMatrix2D {
        rows: total_rows,
        cols: cols_f2,
        data,
        quad_f1: quad,
        f2,
        f1,
        pulprog: pulprog.to_owned(),
    }
}

/// Subsample a dense `RawMatrix2D` according to a 0-indexed `t1` `nus_schedule`.
///
/// Important: for `States-TPPI`, Bruker TopSpin alternates phase `(-1)^j` by **acquired** pair
/// index `j = 0..M` (not by grid index `schedule[j]`), because `transform_f2` un-alternates by
/// acquired pair index `k`! So we subsample from `States` or re-apply `(-1)^j` vs `(-1)^sched[j]`.
fn subsample_nus(dense: &RawMatrix2D, schedule: &[usize]) -> RawMatrix2D {
    let rpi = dense.quad_f1.rows_per_increment();
    let cols = dense.cols;
    let mut sub_data = Vec::with_capacity(schedule.len() * rpi * cols);
    for (acq_k, &grid_idx) in schedule.iter().enumerate() {
        // In Bruker States-TPPI NUS (`FnMODE = 5`, `FnTYPE = 2`), TopSpin's pulse program advances
        // the States-TPPI phase cycle on each acquired increment `acq_k`, so `(-1)^acq_k` is stored
        // in `ser` and undone by `transform_f2`'s `k % 2` alternation.
        let fix_sign = if dense.quad_f1 == QuadMode2D::StatesTppi
            && (acq_k % 2) != (grid_idx % 2)
        {
            -1.0
        } else {
            1.0
        };
        for r in 0..rpi {
            let src_row = grid_idx * rpi + r;
            let slice = &dense.data[src_row * cols..(src_row + 1) * cols];
            for &z in slice {
                sub_data.push(z * fix_sign);
            }
        }
    }
    RawMatrix2D {
        rows: schedule.len() * rpi,
        cols,
        data: sub_data,
        quad_f1: dense.quad_f1,
        f2: dense.f2,
        f1: dense.f1,
        pulprog: dense.pulprog.clone(),
    }
}

fn pearson_r(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let n = a.len() as f64;
    let mean_a = a.iter().sum::<f64>() / n;
    let mean_b = b.iter().sum::<f64>() / n;
    let (mut cov, mut var_a, mut var_b) = (0.0, 0.0, 0.0);
    for (&x, &y) in a.iter().zip(b) {
        let dx = x - mean_a;
        let dy = y - mean_b;
        cov += dx * dy;
        var_a += dx * dx;
        var_b += dy * dy;
    }
    cov / (var_a.sqrt() * var_b.sqrt())
}

fn nearest_bin(axis: &[f64], target_ppm: f64) -> usize {
    (0..axis.len())
        .min_by(|&i, &j| {
            (axis[i] - target_ppm)
                .abs()
                .total_cmp(&(axis[j] - target_ppm).abs())
        })
        .unwrap()
}

fn local_apex(spec: &Processed2D, f2_ppm: f64, f1_ppm: f64) -> (usize, usize, f64) {
    let i0 = nearest_bin(&spec.f1_ppm_axis, f1_ppm);
    let j0 = nearest_bin(&spec.f2_ppm_axis, f2_ppm);
    let mut best = (i0, j0, 0.0_f64);
    for i in i0.saturating_sub(4)..=(i0 + 4).min(spec.rows_f1 - 1) {
        for j in j0.saturating_sub(4)..=(j0 + 4).min(spec.cols_f2 - 1) {
            let v = spec.real[i * spec.cols_f2 + j];
            if v.abs() > best.2.abs() {
                best = (i, j, v);
            }
        }
    }
    best
}

// ================================================================================================
// (a) 25% NUS 256x128 multiplicity-edited HSQC IST-S reconstruction (Pearson r >= 0.98)
// ================================================================================================

#[test]
fn ist_s_reconstructs_25pct_nus_256x128_edited_hsqc_above_r_098() {
    let cols_f2 = 256usize;
    let n_f1_full = 128usize;
    let n_nus = 32usize; // 25% NUS sampling density (32 / 128 complex t1 increments)

    // Multiplicity-edited 1H-13C HSQC spin system:
    // CH / CH3 positive (+), CH2 negative (-), including overlapping F2 and diastereotopic F1 pairs!
    let peaks = [
        cross_peak(7.42, 129.4, 1.00),  // Aromatic CH (+)
        cross_peak(7.18, 126.8, 0.92),  // Aromatic CH (+)
        cross_peak(5.82, 136.2, 0.85),  // Olefinic CH (+)
        cross_peak(4.15, 64.5, -0.95),  // O-CH2 (-)
        cross_peak(3.68, 71.2, 0.88),   // O-CH (+)
        cross_peak(2.58, 35.4, -0.82),  // Aliphatic CH2 (-), shares F2=2.58 with second F1 peak!
        cross_peak(2.58, 52.0, 0.72),   // Overlapping-F2 CH (+)
        cross_peak(1.94, 28.6, -0.78),  // Diastereotopic CH2 proton A (-)
        cross_peak(1.62, 28.6, -0.76),  // Diastereotopic CH2 proton B (-)
        cross_peak(1.18, 18.4, 1.15),   // Methyl CH3 (+)
    ];

    let schedule = deterministic_nus_schedule(n_f1_full, n_nus, 20_261_225);
    assert_eq!(schedule.len(), 32);

    let mut dense = synthesize_dense_2d(
        QuadMode2D::StatesTppi,
        &peaks,
        n_f1_full,
        cols_f2,
        F2_1H,
        F1_13C,
        0.0,
        "hsqcedetgpsisp2.3",
    );
    // Add deterministic thermal noise to the full matrix before NUS subsampling.
    let mut rng = Rng(0xC0FF_EE42);
    for z in &mut dense.data {
        *z += rng.complex_gauss(0.004);
    }
    let nus_raw = subsample_nus(&dense, &schedule);
    assert_eq!(nus_raw.rows, 64); // 32 States-TPPI pairs
    assert_eq!(nus_raw.cols, 256);

    let dense_recipe = DspRecipe2D {
        f2_zf_size: Some(256),
        f1_zf_size: Some(128),
        ..DspRecipe2D::default()
    };
    let nus_recipe = DspRecipe2D {
        fn_type: Some(2),
        nus_schedule: Some(schedule.clone()),
        nus_f1_full_points: Some(n_f1_full),
        ..dense_recipe.clone()
    };

    let mut pipe = Pipeline2D::new();
    let gt = pipe
        .process(&dense, &dense_recipe)
        .expect("dense ground truth processes");

    let t0 = Instant::now();
    let recon = pipe
        .process(&nus_raw, &nus_recipe)
        .expect("25% NUS IST-S processes");
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    assert_eq!((recon.rows_f1, recon.cols_f2), (128, 256));
    assert!(recon.is_phase_edited, "multiplicity-edited HSQC flag preserved");
    assert!(
        recon.f1_folding_warnings.is_empty(),
        "interior edited-HSQC peaks must not emit false folding warnings: {:?}",
        recon.f1_folding_warnings
    );

    let r = pearson_r(&gt.real, &recon.real);
    eprintln!(
        "[W1-NUS-2D] 25% NUS 256x128 edited-HSQC IST-S Pearson r = {r:.6} (runtime = {elapsed_ms:.2} ms)"
    );
    assert!(
        r >= 0.98,
        "expected IST-S Pearson r >= 0.98 vs dense 256x128 ground truth, got {r:.6}"
    );

    // Every CH/CH3 (+) and CH2 (-) peak must land within 1 bin with exact preserved polarity!
    let f2_bin_ppm = (recon.f2_ppm_axis[0] - recon.f2_ppm_axis[1]).abs();
    let f1_bin_ppm = (recon.f1_ppm_axis[0] - recon.f1_ppm_axis[1]).abs();
    for p in &peaks {
        let (ri, rj, rv) = local_apex(&recon, p.f2_ppm, p.f1_ppm);
        let (_, _, gv) = local_apex(&gt, p.f2_ppm, p.f1_ppm);
        assert!(
            (recon.f2_ppm_axis[rj] - p.f2_ppm).abs() <= f2_bin_ppm,
            "F2 drift at ({}, {}) ppm",
            p.f2_ppm,
            p.f1_ppm
        );
        assert!(
            (recon.f1_ppm_axis[ri] - p.f1_ppm).abs() <= f1_bin_ppm,
            "F1 drift at ({}, {}) ppm",
            p.f2_ppm,
            p.f1_ppm
        );
        assert_eq!(
            rv.signum(),
            p.amp.signum(),
            "multiplicity sign flipped at ({}, {}) ppm: got {rv}, expected sign of {}",
            p.f2_ppm,
            p.f1_ppm,
            p.amp
        );
        assert!(
            (rv / gv - 1.0).abs() < 0.20,
            "peak intensity mismatch at ({}, {}): recon={rv:.3}, gt={gv:.3}",
            p.f2_ppm,
            p.f1_ppm
        );
    }

    // Also confirm Echo-Antiecho and States 25% NUS achieve r >= 0.98.
    for quad in [QuadMode2D::States, QuadMode2D::EchoAntiecho] {
        let d_q = synthesize_dense_2d(
            quad,
            &peaks,
            n_f1_full,
            cols_f2,
            F2_1H,
            F1_13C,
            0.0,
            "hsqcedetgpsisp2.3",
        );
        let n_q = subsample_nus(&d_q, &schedule);
        let gt_q = pipe.process(&d_q, &dense_recipe).unwrap();
        let rec_q = pipe.process(&n_q, &nus_recipe).unwrap();
        let r_q = pearson_r(&gt_q.real, &rec_q.real);
        assert!(r_q >= 0.98, "{quad:?} 25% NUS Pearson r = {r_q:.6} < 0.98");
    }
}

// ================================================================================================
// (b) Zero-uniform-FFT enforcement when FnTYPE=2 lacks nuslist (or schedule is corrupt)
// ================================================================================================

#[test]
fn fntype2_without_nuslist_or_with_corrupt_schedule_never_runs_uniform_fft() {
    let peaks = [cross_peak(7.25, 128.0, 1.0)];
    let sparse_raw = synthesize_dense_2d(
        QuadMode2D::StatesTppi,
        &peaks,
        16,
        32,
        F2_1H,
        F1_13C,
        0.0,
        "hsqcetgpsisp2.2",
    );

    let mut pipe = Pipeline2D::new();

    // 1. FnTYPE=2 without nus_schedule MUST return a descriptive NmrDspError and never cache.
    let err_missing = pipe
        .process(
            &sparse_raw,
            &DspRecipe2D {
                fn_type: Some(2),
                nus_schedule: None,
                ..DspRecipe2D::default()
            },
        )
        .expect_err("FnTYPE=2 without nuslist must be rejected");
    match err_missing {
        NmrDspError::InvalidParameter { param, reason } => {
            assert_eq!(param, "nus_schedule");
            assert!(
                reason.contains("FnTYPE") && reason.contains("nuslist"),
                "expected descriptive FnTYPE=2 error, got: {reason}"
            );
        }
        other => panic!("unexpected error variant: {other:?}"),
    }
    assert_eq!(pipe.cached_entries(), 0);

    // 2. Corrupt schedules (empty, duplicate, non-monotonic, out-of-bounds, length mismatch).
    let bad_schedules: Vec<Vec<usize>> = vec![
        vec![],
        vec![0, 2, 2, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29], // duplicate
        vec![0, 4, 3, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30], // non-monotonic
        vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 64],     // >= n_f1_full=64
        vec![0, 2, 4, 6], // 4 increments != 16 acquired increments in sparse_raw
    ];
    for bad in bad_schedules {
        let err = pipe
            .process(
                &sparse_raw,
                &DspRecipe2D {
                    fn_type: Some(2),
                    nus_schedule: Some(bad.clone()),
                    nus_f1_full_points: Some(64),
                    ..DspRecipe2D::default()
                },
            )
            .expect_err("corrupt nus_schedule must be rejected");
        assert!(
            matches!(
                err,
                NmrDspError::InvalidParameter {
                    param: "nus_schedule",
                    ..
                }
            ),
            "unexpected error for {bad:?}: {err:?}"
        );
    }

    // 3. End-to-end Bruker2D directory with FnTYPE=2 and missing nuslist rejected by process_bruker2d.
    let dir = TempBrukerDir::new("fntype2-missing-nuslist");
    std::fs::write(
        dir.path().join("acqus"),
        "##TITLE= NUS Missing List\n\
         ##$TD= 16\n##$DTYPA= 2\n##$BYTORDA= 0\n##$NC= 0\n\
         ##$SW= 10.0\n##$SW_h= 5000.0\n##$SFO1= 500.0025\n##$BF1= 500.0\n##$O1= 2500.0\n\
         ##$NUC1= <1H>\n##$PULPROG= <hsqcetgpsisp2.2>\n##$FnTYPE= 2\n##END=\n",
    )
    .unwrap();
    std::fs::write(
        dir.path().join("acqu2s"),
        "##TITLE= Indirect\n\
         ##$TD= 8\n##$SW= 160.0\n##$SW_h= 20000.0\n##$SFO1= 125.01\n##$BF1= 125.0\n\
         ##$NUC1= <13C>\n##$FnMODE= 5\n##END=\n",
    )
    .unwrap();
    // 8 rows of 8 complex f64 (128 bytes/row -> padded to 1024 bytes/row).
    let mut ser_bytes = vec![0u8; 8 * 1024];
    for r in 0..8 {
        ser_bytes[r * 1024..r * 1024 + 8].copy_from_slice(&1.0_f64.to_le_bytes());
    }
    std::fs::write(dir.path().join("ser"), ser_bytes).unwrap();

    let b2d = Bruker2D::read(dir.path()).expect("Bruker2D::read parses header and warns");
    assert!(b2d.is_nus());
    assert!(b2d.nus_schedule.is_none());
    let dsp_err = pipe
        .process_bruker2d(&b2d, None)
        .expect_err("process_bruker2d must block uniform FFT on FnTYPE=2 without nuslist");
    assert!(matches!(
        dsp_err,
        NmrDspError::InvalidParameter {
            param: "nus_schedule",
            ..
        }
    ));

    // Direct nus2d unit validation checks as well.
    assert!(validate_nus_schedule(&[0, 3, 7], 15).is_err()); // non-power-of-two n_f1_full
    assert!(reconstruct_ist_s_column(&[Complex64::new(1.0, 0.0)], &[0, 2], 8, &IstConfig::default()).is_err());
    assert!(reconstruct_ist_s(&[], 0, &[0], 8, &IstConfig::default()).is_err());
}

// ================================================================================================
// (c) IN0 half-dwell (-90 deg, +180 deg) vs zero-delay (0 deg, 0 deg) F1 phase derivation
// ================================================================================================

#[test]
fn in0_half_dwell_derives_minus90_plus180_and_auto_phases_f1() {
    let sw1_hz = 20_000.0; // DW1 = 50 us
    let dw1_s = 1.0 / sw1_hz;

    // 1. Direct unit tests on derive_default_f1_phase:
    // Half-dwell initial t1(0) delay (both single-d0 IN0 = DW1 and split-d0 IN0 = 0.5 * DW1).
    assert_eq!(derive_default_f1_phase(Some(dw1_s), sw1_hz, true), (-90.0, 180.0));
    assert_eq!(
        derive_default_f1_phase(Some(0.5 * dw1_s), sw1_hz, true),
        (-90.0, 180.0)
    );
    assert_eq!(derive_default_f1_phase(None, sw1_hz, true), (-90.0, 180.0));

    // Zero initial t1(0) delay -> (0.0, 0.0).
    assert_eq!(derive_default_f1_phase(Some(dw1_s), sw1_hz, false), (0.0, 0.0));
    assert_eq!(
        derive_default_f1_phase(Some(0.5 * dw1_s), sw1_hz, false),
        (0.0, 0.0)
    );
    assert_eq!(derive_default_f1_phase(Some(0.0), sw1_hz, false), (0.0, 0.0));
    assert_eq!(derive_default_f1_phase(None, sw1_hz, false), (0.0, 0.0));

    // Non-finite or nonsensical inputs safely fall back to (0.0, 0.0).
    assert_eq!(derive_default_f1_phase(Some(f64::NAN), sw1_hz, true), (0.0, 0.0));
    assert_eq!(derive_default_f1_phase(Some(dw1_s), 0.0, true), (0.0, 0.0));

    // 2. End-to-end Pipeline2D verification on a Bruker half-dwell acquisition:
    // TopSpin's indirect evolution convention introduces initial phase `-pi * nu / SW1 =
    // -(90 deg - 180 deg * k / N)` across the F1 sweep (equivalent to `-0.5 * dw1_s` under
    // Pipeline2D's `+i * w * t` convention), which `(-90 deg, +180 deg)` cancels to pure
    // positive absorption across the entire F1 axis.
    let edge_and_quarter_peaks = [
        cross_peak(7.30, 148.0, 1.0), // +68 ppm above carrier (~-76.5 deg initial F1 phase)
        cross_peak(2.10, 16.0, 1.0),  // -64 ppm below carrier (~+72.0 deg initial F1 phase)
    ];
    let raw_half_dwell = synthesize_dense_2d(
        QuadMode2D::StatesTppi,
        &edge_and_quarter_peaks,
        64,
        128,
        F2_1H,
        F1_13C,
        -0.5 * dw1_s,
        "hsqcetgpsisp2.2",
    );

    let raw_zero_delay_ref = synthesize_dense_2d(
        QuadMode2D::StatesTppi,
        &edge_and_quarter_peaks,
        64,
        128,
        F2_1H,
        F1_13C,
        0.0,
        "hsqcetgpsisp2.2",
    );

    let mut pipe = Pipeline2D::new();
    let zero_delay_ref = pipe
        .process(
            &raw_zero_delay_ref,
            &DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                ..DspRecipe2D::default()
            },
        )
        .unwrap();
    let unphased = pipe
        .process(
            &raw_half_dwell,
            &DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                ..DspRecipe2D::default()
            },
        )
        .unwrap();
    let auto_phased = pipe
        .process(
            &raw_half_dwell,
            &DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                in0_s: Some(0.5 * dw1_s),
                initial_delay_half_dwell: true,
                // f1_ph0_deg & f1_ph1_deg left at default (0.0, 0.0) -> auto-applies (-90, +180)!
                ..DspRecipe2D::default()
            },
        )
        .unwrap();
    let explicit_zero = pipe
        .process(
            &raw_half_dwell,
            &DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                in0_s: Some(0.5 * dw1_s),
                initial_delay_half_dwell: true,
                f1_phase_explicit: true,
                ..DspRecipe2D::default()
            },
        )
        .unwrap();
    assert_eq!(unphased.real, explicit_zero.real, "f1_phase_explicit preserves (0, 0)");

    let r_unphased = pearson_r(&zero_delay_ref.real, &unphased.real);
    let r_auto = pearson_r(&zero_delay_ref.real, &auto_phased.real);
    assert!(
        r_unphased < 0.35 && r_auto > 0.99,
        "expected (-90, +180) auto-phase to restore absorptive parity (r_auto={r_auto:.5} vs r_unphased={r_unphased:.5})"
    );
    for p in &edge_and_quarter_peaks {
        let (_, _, v_unphased) = local_apex(&unphased, p.f2_ppm, p.f1_ppm);
        let (_, _, v_auto) = local_apex(&auto_phased, p.f2_ppm, p.f1_ppm);
        assert!(
            v_auto > 0.0 && v_auto > 1.25 * v_unphased.abs(),
            "half-dwell auto-phase failed at F1={} ppm: auto={v_auto:.3}, unphased={v_unphased:.3}",
            p.f1_ppm
        );
    }
}

// ================================================================================================
// (d) F1-edge folding warning trigger & narrow-SW opposite-phase anomaly warning
// ================================================================================================

#[test]
fn f1_folding_guard_flags_3pct_sweep_edge_peaks_and_narrow_sw_opposite_phase_anomalies() {
    let mut pipe = Pipeline2D::new();

    // 1. Cross-peaks within 3% of the high-ppm and low-ppm F1 sweep edges ([0.0, 160.0] ppm,
    //    3% = 4.8 ppm -> >= 155.2 ppm or <= 4.8 ppm).
    let edge_peaks = [
        cross_peak(7.35, 158.2, 1.0), // 1.1% from high-ppm F1 edge (160 ppm)
        cross_peak(1.25, 2.1, 0.9),   // 1.3% from low-ppm F1 edge (0 ppm)
        cross_peak(3.70, 72.0, 1.0),  // safe interior control peak
    ];
    let raw_edge = synthesize_dense_2d(
        QuadMode2D::StatesTppi,
        &edge_peaks,
        64,
        128,
        F2_1H,
        F1_13C,
        0.0,
        "hsqcetgpsisp2.2",
    );
    let proc_edge = pipe
        .process(
            &raw_edge,
            &DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                ..DspRecipe2D::default()
            },
        )
        .unwrap();
    assert!(
        proc_edge
            .f1_folding_warnings
            .iter()
            .any(|w| w.contains("high-ppm F1 sweep boundary")),
        "missing high-ppm F1 edge warning: {:?}",
        proc_edge.f1_folding_warnings
    );
    assert!(
        proc_edge
            .f1_folding_warnings
            .iter()
            .any(|w| w.contains("low-ppm F1 sweep boundary")),
        "missing low-ppm F1 edge warning: {:?}",
        proc_edge.f1_folding_warnings
    );

    // 2. Narrow-SW (50 ppm, [45..95] ppm) non-edited HSQC with an inverted folded cross-peak
    //    well inside the window (far from the 3% boundaries) triggers opposite-phase warning,
    //    while the exact same peaks on multiplicity-edited HSQC do NOT!
    let f1_narrow = AxisParams2D {
        sw_hz: 6250.0, // 50 ppm at 125 MHz (< 125 ppm narrow-SW threshold)
        sf_mhz: 125.0,
        carrier_ppm: 70.0,
        reversed: false,
    };
    let folded_peaks = [
        cross_peak(3.85, 65.0, 1.0),  // in-band CH (+)
        cross_peak(7.28, 78.0, -0.85), // aromatic CH folded into aliphatic window with inverted phase (-)
    ];
    let raw_non_edited = synthesize_dense_2d(
        QuadMode2D::StatesTppi,
        &folded_peaks,
        64,
        128,
        F2_1H,
        f1_narrow,
        0.0,
        "hsqcetgpsisp2.2",
    );
    let proc_non_edited = pipe
        .process(&raw_non_edited, &DspRecipe2D::default())
        .unwrap();
    assert!(!proc_non_edited.is_phase_edited);
    assert!(
        proc_non_edited
            .f1_folding_warnings
            .iter()
            .any(|w| w.contains("opposite-phase")),
        "expected narrow-SW opposite-phase folding warning, got: {:?}",
        proc_non_edited.f1_folding_warnings
    );

    let mut raw_edited = raw_non_edited;
    raw_edited.pulprog = "hsqcedetgpsisp2.3".to_owned();
    let proc_edited = pipe.process(&raw_edited, &DspRecipe2D::default()).unwrap();
    assert!(proc_edited.is_phase_edited);
    assert!(
        proc_edited.f1_folding_warnings.is_empty(),
        "multiplicity-edited HSQC negative CH2 peaks must not trigger opposite-phase folding warnings: {:?}",
        proc_edited.f1_folding_warnings
    );
}

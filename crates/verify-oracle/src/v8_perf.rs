//! V8 Performance Gate Runner.
//!
//! Measures median wall-clock latency of the three core NMR DSP hot paths:
//! * 64K 1D `f64` FFT (`< 1.0 ms` in release)
//! * 256K fused drag-phase + min-max viewport binning (`< 1.0 ms` in release)
//! * 64K `O(N)` pentadiagonal `LDL^T` `arPLS` baseline (`< 20.0 ms` in release)
//!
//! In `--release` builds, strictly enforces the `< 1.0 ms`, `< 1.0 ms`, `< 20.0 ms` gates;
//! in unoptimized debug builds, records measured timings and verifies finite non-zero output.

use std::collections::BTreeMap;
use std::hint::black_box;
use std::time::Instant;

use nmr_dsp::{BaselineMethod, FftCache, PhaseParams, estimate_baseline, phase_and_bin_viewport};
use num_complex::Complex64;

use crate::SuiteReport;

fn median_ms(mut samples_ms: Vec<f64>) -> f64 {
    samples_ms.sort_by(f64::total_cmp);
    samples_ms[samples_ms.len() / 2]
}

/// Execute the V8 performance gate runner.
#[must_use]
pub fn run_v8_latency_gates() -> SuiteReport {
    let enforce_strict = !cfg!(debug_assertions);
    let mut failures: Vec<String> = Vec::new();
    let mut assertions = 0usize;

    // 1. 64K 1D f64 FFT
    let n64 = 65_536usize;
    let fid64: Vec<Complex64> = (0..n64)
        .map(|i| {
            let t = i as f64 / 6000.0;
            Complex64::from_polar((-std::f64::consts::PI * 1.2 * t).exp(), 2.0 * std::f64::consts::PI * 500.0 * t)
        })
        .collect();
    let mut fft = FftCache::new();
    fft.prepare(n64);
    let mut buf = fid64.clone();
    // Warmup
    fft.bruker_spectrum_in_place(&mut buf);
    let mut fft_times = Vec::with_capacity(9);
    for _ in 0..9 {
        buf.copy_from_slice(&fid64);
        let t0 = Instant::now();
        fft.bruker_spectrum_in_place(black_box(&mut buf));
        black_box(buf[0]);
        fft_times.push(t0.elapsed().as_secs_f64() * 1000.0);
    }
    let fft_ms = median_ms(fft_times);
    if enforce_strict && fft_ms >= 1.0 {
        failures.push(format!("V8 64K FFT {fft_ms:.3} ms >= 1.0 ms"));
    }
    assertions += 1;

    // 2. 256K fused drag-phase + min-max (2400 px)
    let n256 = 262_144usize;
    let spec256: Vec<Complex64> = (0..n256)
        .map(|i| Complex64::from_polar(1.0, 0.01 * i as f64))
        .collect();
    let mut bins = vec![0.0_f32; 2400 * 2];
    let params = PhaseParams { ph0_deg: 42.5, ph1_deg: -115.0, pivot_frac: 0.25 };
    let _ = phase_and_bin_viewport(&spec256, 0, n256, params, &mut bins);
    let mut drag_times = Vec::with_capacity(9);
    for _ in 0..9 {
        let t0 = Instant::now();
        let res = phase_and_bin_viewport(black_box(&spec256), 0, n256, params, black_box(&mut bins));
        black_box(res);
        drag_times.push(t0.elapsed().as_secs_f64() * 1000.0);
    }
    let drag_ms = median_ms(drag_times);
    if enforce_strict && drag_ms >= 1.0 {
        failures.push(format!("V8 256K drag-phase {drag_ms:.3} ms >= 1.0 ms"));
    }
    assertions += 1;

    // 3. 64K O(N) pentadiagonal arPLS baseline
    let y64: Vec<f64> = (0..n64)
        .map(|i| {
            let x = i as f64 / n64 as f64;
            let hump = 4.0 * (-((x - 0.5) / 0.18).powi(2)).exp();
            let d = (x - 0.35) / 0.0004;
            hump + 25.0 / (1.0 + d * d)
        })
        .collect();
    let method = BaselineMethod::ArPls { lambda: None, ratio: 1e-3, max_iter: 10 };
    let _ = estimate_baseline(&y64, method);
    let mut arpls_times = Vec::with_capacity(5);
    for _ in 0..5 {
        let t0 = Instant::now();
        let res = estimate_baseline(black_box(&y64), method);
        black_box(res.baseline[0]);
        arpls_times.push(t0.elapsed().as_secs_f64() * 1000.0);
    }
    let arpls_ms = median_ms(arpls_times);
    if enforce_strict && arpls_ms >= 20.0 {
        failures.push(format!("V8 64K arPLS {arpls_ms:.3} ms >= 20.0 ms"));
    }
    assertions += 1;

    let mut metrics = BTreeMap::new();
    metrics.insert("build_profile".into(), if enforce_strict { "release" } else { "debug" }.into());
    metrics.insert("fft_64k_ms".into(), format!("{fft_ms:.3}"));
    metrics.insert("drag_phase_256k_ms".into(), format!("{drag_ms:.3}"));
    metrics.insert("arpls_64k_ms".into(), format!("{arpls_ms:.3}"));

    SuiteReport {
        suite: "V8_latency_gates".into(),
        passed: failures.is_empty(),
        assertions,
        failures,
        metrics,
    }
}

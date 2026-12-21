//! Criterion latency gates for `nmr-dsp`:
//! * 64K 1D `f64` FFT: `< 1.0 ms`
//! * 256K fused drag-phase + min-max viewport binning: `< 1.0 ms`
//! * 64K `O(N)` pentadiagonal `LDL^T` `arPLS` baseline: `< 20.0 ms`

use std::hint::black_box;

use criterion::{Criterion, criterion_group, criterion_main};
use nmr_dsp::{
    BaselineMethod, FftCache, PhaseParams, estimate_baseline, phase_and_bin_viewport,
};
use num_complex::Complex64;

fn make_synthetic_fid(n: usize) -> Vec<Complex64> {
    (0..n)
        .map(|i| {
            let t = i as f64 / 6000.0;
            let e = (-std::f64::consts::PI * 1.2 * t).exp();
            Complex64::from_polar(e, 2.0 * std::f64::consts::PI * 750.0 * t)
                + Complex64::from_polar(0.7 * e, -2.0 * std::f64::consts::PI * 420.0 * t)
        })
        .collect()
}

fn bench_fft_64k(c: &mut Criterion) {
    let n = 65_536usize;
    let template = make_synthetic_fid(n);
    let mut cache = FftCache::new();
    cache.prepare(n);
    let mut buf = template.clone();

    c.bench_function("fft_1d_f64_64k", |b| {
        b.iter(|| {
            buf.copy_from_slice(&template);
            cache.bruker_spectrum_in_place(black_box(&mut buf));
            black_box(buf[0]);
        });
    });
}

fn bench_drag_phase_256k(c: &mut Criterion) {
    let n = 262_144usize;
    let spec = make_synthetic_fid(n);
    let mut out_bins = vec![0.0_f32; 2400 * 2];
    let params = PhaseParams { ph0_deg: 42.5, ph1_deg: -115.0, pivot_frac: 0.25 };

    c.bench_function("drag_phase_minmax_256k_2400px", |b| {
        b.iter(|| {
            let res = phase_and_bin_viewport(
                black_box(&spec),
                0,
                n,
                black_box(params),
                black_box(&mut out_bins),
            );
            black_box(res);
        });
    });
}

fn bench_arpls_64k(c: &mut Criterion) {
    let n = 65_536usize;
    let y: Vec<f64> = (0..n)
        .map(|i| {
            let x = i as f64 / n as f64;
            let hump = 4.0 * (-((x - 0.5) / 0.18).powi(2)).exp();
            let d = (x - 0.35) / 0.0004;
            let peak = 25.0 / (1.0 + d * d);
            hump + peak
        })
        .collect();
    let method = BaselineMethod::ArPls { lambda: None, ratio: 1e-3, max_iter: 10 };

    c.bench_function("arpls_baseline_64k", |b| {
        b.iter(|| {
            let res = estimate_baseline(black_box(&y), method);
            black_box(res.baseline[0]);
        });
    });
}

/// Realistic variant: same hump + peak plus deterministic Gaussian-ish noise, using the
/// production default (`BaselineMethod::default()`, auto lambda, max 12 iterations).
fn bench_arpls_64k_noisy_default(c: &mut Criterion) {
    let n = 65_536usize;
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut uniform = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let y: Vec<f64> = (0..n)
        .map(|i| {
            let x = i as f64 / n as f64;
            let hump = 4.0 * (-((x - 0.5) / 0.18).powi(2)).exp();
            let d = (x - 0.35) / 0.0004;
            let peak = 25.0 / (1.0 + d * d);
            // Sum of 4 uniforms ~ Gaussian, sigma ~ 0.05.
            let noise = 0.05 * ((0..4).map(|_| uniform()).sum::<f64>() - 2.0) * 1.732;
            hump + peak + noise
        })
        .collect();
    let method = BaselineMethod::default();
    let iters = estimate_baseline(&y, method).iterations;
    eprintln!("arpls_baseline_64k_noisy_default: {iters} iterations");
    c.bench_function("arpls_baseline_64k_noisy_default", |b| {
        b.iter(|| {
            let res = estimate_baseline(black_box(&y), method);
            black_box(res.baseline[0]);
        });
    });
}

fn bench_arpls_256k_decimated(c: &mut Criterion) {
    let n = 262_144usize;
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut uniform = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let y: Vec<f64> = (0..n)
        .map(|i| {
            let x = i as f64 / n as f64;
            let hump = 4.0 * (-((x - 0.5) / 0.18).powi(2)).exp();
            let d = (x - 0.35) / 0.0002;
            let peak = 25.0 / (1.0 + d * d);
            let noise = 0.05 * ((0..4).map(|_| uniform()).sum::<f64>() - 2.0) * 1.732;
            hump + peak + noise
        })
        .collect();
    let method = BaselineMethod::default();
    c.bench_function("arpls_baseline_256k_decimated", |b| {
        b.iter(|| {
            let res = estimate_baseline(black_box(&y), method);
            black_box(res.baseline[0]);
        });
    });
}

criterion_group!(
    benches,
    bench_fft_64k,
    bench_drag_phase_256k,
    bench_arpls_64k,
    bench_arpls_64k_noisy_default,
    bench_arpls_256k_decimated
);
criterion_main!(benches);

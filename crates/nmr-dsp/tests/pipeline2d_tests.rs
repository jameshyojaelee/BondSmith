//! 2D pipeline tests on synthetic time-domain data.
//!
//! Every matrix is generated from first principles (acquired `cos` / `sin` / `P` / `N` rows of
//! damped oscillators), never from pipeline helpers, and peaks sit off-grid with opposite-sign
//! F1 and F2 offsets so that a mirrored or swapped axis cannot pass.

use std::f64::consts::PI;
use std::sync::Arc;

use nmr_dsp::NmrDspError;
use nmr_dsp::pipeline2d::{
    Apodization2D, AxisParams2D, DEFAULT_MAX_CACHE_2D_BYTES, DspRecipe2D, MAX_F1_POINTS,
    MAX_F2_POINTS, Pipeline2D, Processed2D, QuadMode2D, RawMatrix2D,
};
use num_complex::Complex64;

/// 1H at 400 MHz, 10 ppm wide, centred at 5 ppm.
const F2: AxisParams2D = AxisParams2D {
    sw_hz: 4000.0,
    sf_mhz: 400.0,
    carrier_ppm: 5.0,
    reversed: false,
};
/// 13C at 100 MHz, 160 ppm wide, centred at 80 ppm.
const F1: AxisParams2D = AxisParams2D {
    sw_hz: 16_000.0,
    sf_mhz: 100.0,
    carrier_ppm: 80.0,
    reversed: false,
};

const ALL_MODES: [QuadMode2D; 5] = [
    QuadMode2D::MagnitudeQF,
    QuadMode2D::States,
    QuadMode2D::StatesTppi,
    QuadMode2D::Tppi,
    QuadMode2D::EchoAntiecho,
];

#[derive(Debug, Clone, Copy)]
struct Peak {
    f2_ppm: f64,
    f1_ppm: f64,
    amp: f64,
}

const fn peak(f2_ppm: f64, f1_ppm: f64, amp: f64) -> Peak {
    Peak {
        f2_ppm,
        f1_ppm,
        amp,
    }
}

/// Damped `t2` oscillator of a peak; `delay` is the digital-filter group delay in points.
fn direct(p: &Peak, axis: &AxisParams2D, n: usize, delay: f64) -> Complex64 {
    let points = n as f64 - delay;
    if points < 0.0 {
        return Complex64::new(0.0, 0.0);
    }
    let t = points / axis.sw_hz;
    let sense = if axis.reversed { -1.0 } else { 1.0 };
    let hz = (p.f2_ppm - axis.carrier_ppm) * axis.sf_mhz;
    Complex64::from_polar(p.amp * (-PI * 12.0 * t).exp(), sense * 2.0 * PI * hz * t)
}

/// Rows as a spectrometer would store them for `increments` values of `t1`.
fn acquire(
    quad: QuadMode2D,
    peaks: &[Peak],
    increments: usize,
    cols: usize,
    f2: AxisParams2D,
    f1: AxisParams2D,
    delay: f64,
) -> RawMatrix2D {
    acquire_late(quad, peaks, (increments, 0.0), cols, f2, f1, delay)
}

/// As [`acquire`], with the first `t1` point this part of a dwell after zero.
fn acquire_late(
    quad: QuadMode2D,
    peaks: &[Peak],
    (increments, late): (usize, f64),
    cols: usize,
    f2: AxisParams2D,
    f1: AxisParams2D,
    delay: f64,
) -> RawMatrix2D {
    let decay1 = |t: f64| (-PI * 60.0 * t).exp();
    let sense = if f1.reversed { -1.0 } else { 1.0 };
    // One entry per acquired row: the t1 modulation of a peak at offset `w` (rad/s).
    let mut modulations: Vec<Box<dyn Fn(f64) -> Complex64>> = Vec::new();
    for k in 0..increments {
        let t = (k as f64 + late) / f1.sw_hz;
        let real = |v: f64| Complex64::new(v, 0.0);
        let sign = if k % 2 == 1 { -1.0 } else { 1.0 };
        match quad {
            QuadMode2D::MagnitudeQF => {
                modulations.push(Box::new(move |w| Complex64::from_polar(decay1(t), w * t)));
            }
            QuadMode2D::States => {
                modulations.push(Box::new(move |w| real(decay1(t) * (w * t).cos())));
                modulations.push(Box::new(move |w| real(decay1(t) * (w * t).sin())));
            }
            QuadMode2D::StatesTppi => {
                modulations.push(Box::new(move |w| real(sign * decay1(t) * (w * t).cos())));
                modulations.push(Box::new(move |w| real(sign * decay1(t) * (w * t).sin())));
            }
            QuadMode2D::EchoAntiecho => {
                modulations.push(Box::new(move |w| Complex64::from_polar(decay1(t), w * t)));
                modulations.push(Box::new(move |w| Complex64::from_polar(decay1(t), -w * t)));
            }
            QuadMode2D::Tppi => {
                // Two rows per 1/SW, each advancing the pulse phase by 90 degrees.
                for half in 0..2 {
                    let row = (2 * k + half) as f64;
                    let t = row / (2.0 * f1.sw_hz);
                    modulations.push(Box::new(move |w| {
                        real(decay1(t) * (w * t + row * PI / 2.0).cos())
                    }));
                }
            }
        }
    }
    let mut data = Vec::with_capacity(modulations.len() * cols);
    for modulation in &modulations {
        for n in 0..cols {
            data.push(
                peaks
                    .iter()
                    .map(|p| {
                        let w = sense * 2.0 * PI * (p.f1_ppm - f1.carrier_ppm) * f1.sf_mhz;
                        modulation(w) * direct(p, &f2, n, delay)
                    })
                    .sum(),
            );
        }
    }
    RawMatrix2D {
        rows: modulations.len(),
        cols,
        data,
        quad_f1: quad,
        f2,
        f1,
        pulprog: String::new(),
    }
}

/// Deterministic Gaussian noise (SplitMix64 + Box-Muller).
struct Noise(u64);

impl Noise {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }

    fn complex(&mut self, sigma: f64) -> Complex64 {
        let r = sigma * (-2.0 * self.uniform().ln()).sqrt();
        Complex64::from_polar(r, 2.0 * PI * self.uniform())
    }

    fn add_to(&mut self, raw: &mut RawMatrix2D, sigma: f64) {
        for z in &mut raw.data {
            *z += self.complex(sigma);
        }
    }
}

fn process(raw: &RawMatrix2D, recipe: &DspRecipe2D) -> Arc<Processed2D> {
    let s = Pipeline2D::new()
        .process(raw, recipe)
        .expect("processing succeeds");
    assert_eq!(s.real.len(), s.rows_f1 * s.cols_f2);
    assert_eq!(
        (s.f1_ppm_axis.len(), s.f2_ppm_axis.len()),
        (s.rows_f1, s.cols_f2)
    );
    assert_eq!(
        (s.f1_sky_proj.len(), s.f2_sky_proj.len()),
        (s.rows_f1, s.cols_f2)
    );
    assert_eq!(
        (s.f1_sum_proj.len(), s.f2_sum_proj.len()),
        (s.rows_f1, s.cols_f2)
    );
    s
}

/// Index on a descending ppm axis nearest to `ppm`.
fn nearest(axis: &[f64], ppm: f64) -> usize {
    (0..axis.len())
        .min_by(|&a, &b| (axis[a] - ppm).abs().total_cmp(&(axis[b] - ppm).abs()))
        .unwrap()
}

/// Strongest point within a few resolution elements of the expected position.
fn apex(s: &Processed2D, p: &Peak) -> (usize, usize, f64) {
    let (i0, j0) = (
        nearest(&s.f1_ppm_axis, p.f1_ppm),
        nearest(&s.f2_ppm_axis, p.f2_ppm),
    );
    let mut best = (0, 0, 0.0_f64);
    for i in i0.saturating_sub(6)..(i0 + 7).min(s.rows_f1) {
        for j in j0.saturating_sub(6)..(j0 + 7).min(s.cols_f2) {
            let v = s.real[i * s.cols_f2 + j];
            if v.abs() > best.2.abs() {
                best = (i, j, v);
            }
        }
    }
    best
}

fn global_apex(s: &Processed2D) -> (usize, usize, f64) {
    let k = (0..s.real.len())
        .max_by(|&a, &b| s.real[a].abs().total_cmp(&s.real[b].abs()))
        .unwrap();
    (k / s.cols_f2, k % s.cols_f2, s.real[k])
}

fn assert_within_one_bin(s: &Processed2D, p: &Peak, (i, j): (usize, usize), what: &str) {
    let step2 = s.f2_ppm_axis[0] - s.f2_ppm_axis[1];
    let step1 = s.f1_ppm_axis[0] - s.f1_ppm_axis[1];
    assert!(step1 > 0.0 && step2 > 0.0, "{what}: ppm axes must descend");
    let (d2, d1) = (s.f2_ppm_axis[j] - p.f2_ppm, s.f1_ppm_axis[i] - p.f1_ppm);
    assert!(
        d2.abs() <= step2,
        "{what}: F2 off by {d2} ppm (bin {step2})"
    );
    assert!(
        d1.abs() <= step1,
        "{what}: F1 off by {d1} ppm (bin {step1})"
    );
}

fn cosine_squared() -> DspRecipe2D {
    DspRecipe2D {
        f2_zf_size: Some(512),
        f1_zf_size: Some(256),
        ..DspRecipe2D::default()
    }
}

// ------------------------------------------------------------------------------- quadrature

#[test]
fn every_quadrature_mode_places_peaks_within_one_bin() {
    // Offsets of opposite sign in the two dimensions, in two different quadrants.
    let peaks = [peak(7.313, 41.77, 1.0), peak(1.871, 127.31, 0.7)];
    for quad in ALL_MODES {
        let s = process(
            &acquire(quad, &peaks, 64, 256, F2, F1, 0.0),
            &cosine_squared(),
        );
        assert_eq!((s.rows_f1, s.cols_f2), (256, 512));
        let (i, j, v) = global_apex(&s);
        assert_within_one_bin(&s, &peaks[0], (i, j), &format!("{quad:?} strongest"));
        assert!(v > 0.0, "{quad:?}: strongest peak must be positive");
        let (i, j, v) = apex(&s, &peaks[1]);
        assert_within_one_bin(&s, &peaks[1], (i, j), &format!("{quad:?} second"));
        assert!(v > 0.0, "{quad:?}: second peak must be positive");

        // No quadrature image at the F1 mirror position.
        let image = apex(&s, &peak(7.313, 2.0 * F1.carrier_ppm - 41.77, 0.0)).2;
        let main = global_apex(&s).2;
        assert!(
            image.abs() < 0.02 * main,
            "{quad:?}: F1 image {image} vs peak {main}"
        );
    }
}

#[test]
fn phase_sensitive_modes_agree_on_the_same_absorptive_spectrum() {
    let peaks = [peak(7.313, 41.77, 1.0), peak(1.871, 127.31, -0.7)];
    let reference = process(
        &acquire(QuadMode2D::States, &peaks, 64, 256, F2, F1, 0.0),
        &cosine_squared(),
    );
    let top = global_apex(&reference).2;
    for quad in [QuadMode2D::StatesTppi, QuadMode2D::EchoAntiecho] {
        let s = process(
            &acquire(quad, &peaks, 64, 256, F2, F1, 0.0),
            &cosine_squared(),
        );
        let worst = s
            .real
            .iter()
            .zip(&reference.real)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        assert!(
            worst < 1e-10 * top,
            "{quad:?} deviates from States by {worst}"
        );
    }
}

#[test]
fn reversed_axes_restore_the_true_positions() {
    let p = [peak(7.313, 41.77, 1.0)];
    let (f2r, f1r) = (
        AxisParams2D {
            reversed: true,
            ..F2
        },
        AxisParams2D {
            reversed: true,
            ..F1
        },
    );
    for quad in ALL_MODES {
        let raw = acquire(quad, &p, 64, 256, f2r, f1r, 0.0);
        let s = process(&raw, &cosine_squared());
        let (i, j, v) = global_apex(&s);
        assert_within_one_bin(&s, &p[0], (i, j), &format!("{quad:?} reversed"));
        assert!(v > 0.0);

        // Without the flag the same data come out mirrored about both carriers.
        let s = process(
            &RawMatrix2D {
                f2: F2,
                f1: F1,
                ..raw
            },
            &cosine_squared(),
        );
        let (i, j, _) = global_apex(&s);
        assert_within_one_bin(
            &s,
            &peak(2.687, 118.23, 1.0),
            (i, j),
            &format!("{quad:?} mirrored"),
        );
    }
}

#[test]
fn states_tppi_moves_axial_peaks_to_the_f1_edge() {
    let p = [peak(7.313, 41.77, 1.0)];
    let axial = peak(3.02, 0.0, 3.0);
    for (quad, expected_row) in [(QuadMode2D::StatesTppi, 0), (QuadMode2D::States, 128)] {
        let mut raw = acquire(quad, &p, 64, 256, F2, F1, 0.0);
        // Magnetization that never evolved in t1 is identical in every cosine row.
        for pair in 0..64 {
            for n in 0..raw.cols {
                raw.data[2 * pair * raw.cols + n] += direct(&axial, &F2, n, 0.0);
            }
        }
        let s = process(&raw, &cosine_squared());
        let j = nearest(&s.f2_ppm_axis, axial.f2_ppm);
        let row = (0..s.rows_f1)
            .max_by(|&a, &b| {
                s.real[a * s.cols_f2 + j]
                    .abs()
                    .total_cmp(&s.real[b * s.cols_f2 + j].abs())
            })
            .unwrap();
        assert_eq!(row, expected_row, "{quad:?} axial ridge");
        let (i, j, _) = apex(&s, &p[0]);
        assert_within_one_bin(&s, &p[0], (i, j), "genuine peak");
    }
}

#[test]
fn unpaired_last_row_of_an_aborted_experiment_is_ignored() {
    let p = [peak(7.313, 41.77, 1.0)];
    let full = acquire(QuadMode2D::States, &p, 32, 128, F2, F1, 0.0);
    let mut aborted = full.clone();
    aborted.rows += 1;
    aborted
        .data
        .extend(std::iter::repeat_n(Complex64::new(9.0, -9.0), full.cols));
    assert_eq!(
        process(&aborted, &cosine_squared()).real,
        process(&full, &cosine_squared()).real
    );
}

// ----------------------------------------------------------------------- phase, sign, window

#[test]
fn edited_hsqc_keeps_ch_and_ch3_positive_and_ch2_negative() {
    let ch = peak(7.26, 128.4, 1.0);
    let ch2 = peak(3.71, 60.6, -0.8);
    let ch3 = peak(1.22, 14.3, 1.4);
    let mut raw = acquire(
        QuadMode2D::EchoAntiecho,
        &[ch, ch2, ch3],
        64,
        256,
        F2,
        F1,
        0.0,
    );
    raw.pulprog = "hsqcedetgpsisp2.3".to_owned();
    Noise(7).add_to(&mut raw, 0.02);

    // Baseline correction must not flatten either sign.
    let plain = process(&raw, &cosine_squared());
    let corrected = process(
        &raw,
        &DspRecipe2D {
            baseline_f2: true,
            baseline_f1: true,
            ..cosine_squared()
        },
    );
    for s in [&plain, &corrected] {
        assert!(s.is_phase_edited);
        for p in [&ch, &ch2, &ch3] {
            let (i, j, v) = apex(s, p);
            assert_within_one_bin(s, p, (i, j), "edited HSQC");
            assert_eq!(
                v.signum(),
                p.amp.signum(),
                "sign of the peak at {} ppm",
                p.f1_ppm
            );
            assert!(v.abs() > 20.0 * s.noise_sigma);
            let before = apex(&plain, p).2;
            assert!(
                (v / before - 1.0).abs() < 0.03,
                "height {v} vs {before} at {} ppm",
                p.f1_ppm
            );
        }
    }

    let magnitude = process(
        &raw,
        &DspRecipe2D {
            magnitude_mode: true,
            ..cosine_squared()
        },
    );
    assert!(
        !magnitude.is_phase_edited,
        "magnitude mode discards the edited sign"
    );
    assert!(magnitude.real.iter().all(|&v| v >= 0.0));
    raw.pulprog = "hsqcetgp".to_owned();
    assert!(!process(&raw, &cosine_squared()).is_phase_edited);
}

#[test]
fn phase_parameters_undo_known_phase_errors() {
    let p = [peak(7.313, 41.77, 1.0)];
    let clean = acquire(QuadMode2D::States, &p, 64, 256, F2, F1, 0.0);
    let reference = global_apex(&process(&clean, &cosine_squared()));

    // Zero order in F2: a receiver phase of +50 degrees on every sample.
    let mut raw = clean.clone();
    for z in &mut raw.data {
        *z *= Complex64::from_polar(1.0, 50f64.to_radians());
    }
    let s = process(
        &raw,
        &DspRecipe2D {
            f2_ph0_deg: 50.0,
            ..cosine_squared()
        },
    );
    let (i, j, v) = global_apex(&s);
    assert_eq!((i, j), (reference.0, reference.1));
    assert!((v / reference.2 - 1.0).abs() < 1e-9);

    // First order: the correction at fraction x is ph0 + ph1 * (x - pivot), so moving the pivot
    // trades exactly against ph0.
    let a = DspRecipe2D {
        f2_ph1_deg: 90.0,
        f2_pivot_frac: 0.4,
        f1_ph1_deg: -60.0,
        f1_pivot_frac: 0.7,
        ..cosine_squared()
    };
    let b = DspRecipe2D {
        f2_ph0_deg: -36.0,
        f2_pivot_frac: 0.0,
        f1_ph0_deg: 42.0,
        f1_pivot_frac: 0.0,
        ..a.clone()
    };
    let (sa, sb) = (process(&clean, &a), process(&clean, &b));
    let worst = sa
        .real
        .iter()
        .zip(&sb.real)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max);
    assert!(worst < 1e-9 * reference.2, "pivot mismatch {worst}");

    // First order in F1: starting t1 one dwell late advances the phase by 360 degrees * nu / SW.
    // With index 0 at +SW/2 that is ph(x) = 180 - 360 * x.
    let mut raw = acquire(QuadMode2D::States, &p, 65, 256, F2, F1, 0.0);
    raw.data.drain(..2 * raw.cols);
    raw.rows -= 2;
    let s = process(
        &raw,
        &DspRecipe2D {
            f1_ph0_deg: 180.0,
            f1_ph1_deg: -360.0,
            ..cosine_squared()
        },
    );
    let (i, j, v) = global_apex(&s);
    assert_eq!((i, j), (reference.0, reference.1));
    let decay = (-PI * 60.0 / F1.sw_hz).exp();
    assert!(
        (v / (reference.2 * decay) - 1.0).abs() < 1e-2,
        "F1 late start: {v} vs {}",
        reference.2
    );
}

#[test]
fn magnitude_mode_ignores_phase_and_group_delay() {
    let p = [peak(7.313, 41.77, 1.0)];
    for quad in ALL_MODES {
        let raw = acquire(quad, &p, 48, 128, F2, F1, 0.0);
        let base = DspRecipe2D {
            magnitude_mode: true,
            ..cosine_squared()
        };
        let twisted = DspRecipe2D {
            f2_ph0_deg: 77.0,
            f2_ph1_deg: 130.0,
            f1_ph0_deg: -35.0,
            f1_ph1_deg: 210.0,
            group_delay_f2: 67.98,
            ..base.clone()
        };
        let (a, b) = (process(&raw, &base), process(&raw, &twisted));
        let top = global_apex(&a).2;
        assert!(
            a.real
                .iter()
                .zip(&b.real)
                .all(|(x, y)| (x - y).abs() < 1e-9 * top),
            "{quad:?}"
        );
    }
}

#[test]
fn fractional_group_delay_is_removed_with_the_documented_zero_order_phase() {
    // Odd integer part and a fraction: a wrong constant term flips or skews the peak.
    let p = [peak(7.313, 41.77, 1.0)];
    let g = 23.37;
    let raw = acquire(QuadMode2D::States, &p, 32, 512, F2, F1, g);
    let recipe = DspRecipe2D {
        f2_apod: Apodization2D::Em { lb_hz: 8.0 },
        f2_zf_size: Some(1024),
        group_delay_f2: g,
        f2_ph0_deg: -180.0 * g,
        ..cosine_squared()
    };
    let s = process(&raw, &recipe);
    let m = process(
        &raw,
        &DspRecipe2D {
            magnitude_mode: true,
            ..recipe.clone()
        },
    );
    let (i, j, v) = global_apex(&s);
    assert_within_one_bin(&s, &p[0], (i, j), "delayed FID");
    let envelope = m.real[i * m.cols_f2 + j];
    assert!(
        v > 0.99 * envelope,
        "absorptive {v} vs magnitude {envelope}"
    );

    // Left uncorrected, the delay rolls the phase through about 23 turns across the spectrum.
    let s = process(
        &raw,
        &DspRecipe2D {
            group_delay_f2: 0.0,
            f2_ph0_deg: 0.0,
            ..recipe
        },
    );
    assert!(s.f2_sum_proj.iter().any(|&x| x < -0.3 * envelope));
}

#[test]
fn windows_match_their_formulas() {
    // One increment and one-hot FIDs expose the F2 window directly: a single sample at n has a
    // flat magnitude spectrum of height w[n].
    let cols = 33;
    let height = |apod: Apodization2D, n: usize| {
        let mut data = vec![Complex64::new(0.0, 0.0); cols];
        data[n] = Complex64::new(1.0, 0.0);
        let raw = RawMatrix2D {
            rows: 1,
            cols,
            data,
            quad_f1: QuadMode2D::MagnitudeQF,
            f2: F2,
            f1: F1,
            pulprog: String::new(),
        };
        process(
            &raw,
            &DspRecipe2D {
                f2_apod: apod,
                f1_apod: Apodization2D::None,
                fcor_f1: 1.0,
                ..DspRecipe2D::default()
            },
        )
        .f2_sky_proj[0]
    };
    for n in [0, 7, 16, 32] {
        let u = n as f64 / 32.0;
        let cases = [
            (Apodization2D::None, 1.0),
            (
                Apodization2D::Em { lb_hz: 25.0 },
                (-PI * 25.0 * n as f64 / F2.sw_hz).exp(),
            ),
            (Apodization2D::Sine { shift_deg: 0.0 }, (PI * u).sin()),
            (
                Apodization2D::Sine { shift_deg: 90.0 },
                (PI / 2.0 * u).cos(),
            ),
            (
                Apodization2D::Qsine { shift_deg: 60.0 },
                (PI / 3.0 * (1.0 + 2.0 * u)).sin().powi(2),
            ),
        ];
        for (apod, want) in cases {
            let got = height(apod, n);
            assert!(
                (got - want).abs() < 1e-12,
                "{apod:?} at {n}: {got} vs {want}"
            );
        }
    }
}

#[test]
fn exponential_window_broadens_f1_by_its_nominal_width_in_every_mode() {
    // Natural 60 Hz plus 600 Hz of broadening; TPPI rows are only half a dwell apart.
    let p = peak(7.313, 41.77, 1.0);
    let expected = 660.0 / (F1.sw_hz / 256.0);
    let recipe = DspRecipe2D {
        f1_apod: Apodization2D::Em { lb_hz: 600.0 },
        ..cosine_squared()
    };
    for quad in [
        QuadMode2D::States,
        QuadMode2D::StatesTppi,
        QuadMode2D::Tppi,
        QuadMode2D::EchoAntiecho,
    ] {
        let s = process(&acquire(quad, &[p], 64, 256, F2, F1, 0.0), &recipe);
        let width = f1_half_height_width(&s, &p) as f64;
        assert!(
            (width - expected).abs() <= 1.5,
            "{quad:?}: {width} points, expected {expected}"
        );
    }
}

// --------------------------------------------------------------------------------- clean-up

/// Mean `|intensity|` along F1 at one F2 column, skipping `skip` rows around `row`.
fn ridge(s: &Processed2D, j: usize, row: usize, skip: usize) -> f64 {
    let off: Vec<f64> = (0..s.rows_f1)
        .filter(|&i| i.abs_diff(row) > skip)
        .map(|i| s.real[i * s.cols_f2 + j].abs())
        .collect();
    off.iter().sum::<f64>() / off.len() as f64
}

#[test]
fn t1_noise_streak_is_suppressed_without_losing_peaks() {
    // Shot-to-shot gain instability turns a strong peak into a streak along F1.
    let strong = peak(2.09, 61.3, 1.0);
    let weak = peak(7.41, 118.9, 0.05);
    let mut raw = acquire(QuadMode2D::MagnitudeQF, &[strong], 128, 256, F2, F1, 0.0);
    let mut noise = Noise(42);
    for row in raw.data.chunks_exact_mut(raw.cols) {
        let gain = 1.0 + noise.complex(0.05).re;
        row.iter_mut().for_each(|z| *z *= gain);
    }
    let quiet = acquire(QuadMode2D::MagnitudeQF, &[weak], 128, 256, F2, F1, 0.0);
    raw.data
        .iter_mut()
        .zip(&quiet.data)
        .for_each(|(a, b)| *a += b);
    noise.add_to(&mut raw, 0.002);

    // Magnitude-mode QF spectra use an unshifted sine bell in F1 (suppressing the 1/d dispersive
    // wing) so the off-peak column level isolates the shot-to-shot t1 gain-instability streak.
    let base = DspRecipe2D {
        f1_apod: Apodization2D::Sine { shift_deg: 0.0 },
        ..cosine_squared()
    };
    let before = process(&raw, &base);
    let after = process(
        &raw,
        &DspRecipe2D {
            t1_noise_subtract: true,
            ..base
        },
    );
    let (i, j, v) = apex(&before, &strong);
    let (r0, r1) = (ridge(&before, j, i, 12), ridge(&after, j, i, 12));
    assert!(
        r0 > 5.0 * before.noise_sigma,
        "the test needs a visible streak: {r0}"
    );
    assert!(r1 < 0.5 * r0, "streak only fell from {r0} to {r1}");
    assert!((apex(&after, &strong).2 / v - 1.0).abs() < 0.03);
    let (i, j, w) = apex(&after, &weak);
    assert_within_one_bin(&after, &weak, (i, j), "weak cross-peak");
    assert!((w / apex(&before, &weak).2 - 1.0).abs() < 0.1);
}

#[test]
fn constant_t1_ridge_is_removed_from_phase_sensitive_spectra() {
    // A corrupted first increment adds the same offset to every F1 point of the column.
    let p = peak(3.71, 60.6, -1.0);
    let mut raw = acquire(QuadMode2D::StatesTppi, &[p], 64, 256, F2, F1, 0.0);
    for (n, z) in raw.data[..256].iter_mut().enumerate() {
        *z += 4.0 * direct(&peak(p.f2_ppm, 0.0, 1.0), &F2, n, 0.0);
    }
    let clean = process(
        &acquire(QuadMode2D::StatesTppi, &[p], 64, 256, F2, F1, 0.0),
        &cosine_squared(),
    );
    let before = process(&raw, &cosine_squared());
    let after = process(
        &raw,
        &DspRecipe2D {
            t1_noise_subtract: true,
            ..cosine_squared()
        },
    );
    let (i, j, v) = apex(&clean, &p);
    assert!(ridge(&after, j, i, 12) < 0.1 * ridge(&before, j, i, 12));
    assert!(
        (apex(&after, &p).2 / v - 1.0).abs() < 0.03,
        "negative peak keeps its height"
    );
}

#[test]
fn t1_ridge_level_is_not_biased_by_a_crowded_column() {
    // Six cross-peaks share one proton shift, as in an HMBC, on top of a constant ridge.
    let peaks: Vec<Peak> = [18.0, 40.0, 63.0, 90.0, 112.0, 139.0]
        .map(|c| peak(3.71, c, 1.0))
        .to_vec();
    let mut raw = acquire(QuadMode2D::States, &peaks, 64, 256, F2, F1, 0.0);
    for (n, z) in raw.data[..256].iter_mut().enumerate() {
        *z += 4.0 * direct(&peak(3.71, 0.0, 1.0), &F2, n, 0.0);
    }
    Noise(21).add_to(&mut raw, 0.05);
    let level = |s: &Processed2D| {
        let j = nearest(&s.f2_ppm_axis, 3.71);
        let rows: Vec<usize> = peaks
            .iter()
            .map(|p| nearest(&s.f1_ppm_axis, p.f1_ppm))
            .collect();
        let off: Vec<f64> = (0..s.rows_f1)
            .filter(|&i| rows.iter().all(|&r| i.abs_diff(r) > 10))
            .map(|i| s.real[i * s.cols_f2 + j])
            .collect();
        assert!(off.len() > 60);
        off.iter().sum::<f64>() / off.len() as f64
    };
    let before = process(&raw, &cosine_squared());
    let after = process(
        &raw,
        &DspRecipe2D {
            t1_noise_subtract: true,
            ..cosine_squared()
        },
    );
    let (b, a) = (level(&before), level(&after));
    assert!(b > 5.0 * before.noise_sigma, "ridge {b}");
    assert!(
        a.abs() < 0.3 * before.noise_sigma,
        "{a} left of {b}, sigma {}",
        before.noise_sigma
    );
}

#[test]
fn baseline_correction_flattens_offsets_in_both_dimensions() {
    let p = peak(7.313, 41.77, 1.0);
    let mut raw = acquire(QuadMode2D::States, &[p], 64, 256, F2, F1, 0.0);
    Noise(3).add_to(&mut raw, 0.02);
    let flat = process(&raw, &cosine_squared());
    // Distorted first points: a rolling F2 baseline under every row that the peak occupies.
    for row in raw.data.chunks_exact_mut(raw.cols) {
        let first = row[0];
        row[0] += first * 6.0;
        row[1] += first * 3.0;
    }
    let rolling = process(&raw, &cosine_squared());
    let fixed = process(
        &raw,
        &DspRecipe2D {
            baseline_f2: true,
            ..cosine_squared()
        },
    );
    let (i, j, v) = apex(&flat, &p);
    let off_peak = |s: &Processed2D| {
        let row = &s.real[i * s.cols_f2..][..s.cols_f2];
        let far: Vec<f64> = row
            .iter()
            .enumerate()
            .filter(|(k, _)| k.abs_diff(j) > 40)
            .map(|(_, x)| x.abs())
            .collect();
        far.iter().sum::<f64>() / far.len() as f64
    };
    assert!(off_peak(&rolling) > 5.0 * off_peak(&flat));
    assert!(
        off_peak(&fixed) < 1.5 * off_peak(&flat),
        "{} vs {}",
        off_peak(&fixed),
        off_peak(&flat)
    );
    assert!((apex(&fixed, &p).2 / v - 1.0).abs() < 0.05);

    // Magnitude spectra sit on a positive noise floor that F1 correction brings close to zero.
    let mut raw = acquire(QuadMode2D::MagnitudeQF, &[p], 64, 256, F2, F1, 0.0);
    Noise(3).add_to(&mut raw, 0.02);
    let median = |s: &Processed2D| {
        let mut v = s.real.clone();
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let plain = process(&raw, &cosine_squared());
    let fixed = process(
        &raw,
        &DspRecipe2D {
            baseline_f1: true,
            ..cosine_squared()
        },
    );
    assert!(
        median(&fixed).abs() < 0.25 * median(&plain),
        "floor {} -> {}",
        median(&plain),
        median(&fixed)
    );
    assert!((apex(&fixed, &p).2 / apex(&plain, &p).2 - 1.0).abs() < 0.04);
}

#[test]
fn symmetrization_keeps_cross_peaks_and_drops_one_sided_artifacts() {
    let pair = [peak(7.313, 2.12, 0.6), peak(2.12, 7.313, 0.6)];
    let artifact = peak(8.41, 4.02, 0.9);
    let peaks = [pair[0], pair[1], artifact];
    for (rows, cols) in [(256, 256), (128, 512)] {
        let raw = acquire(QuadMode2D::States, &peaks, 64, 128, F2, F2, 0.0);
        let recipe = DspRecipe2D {
            f2_zf_size: Some(cols),
            f1_zf_size: Some(rows),
            ..cosine_squared()
        };
        let before = process(&raw, &recipe);
        let after = process(
            &raw,
            &DspRecipe2D {
                symmetrize_homonuclear: true,
                ..recipe
            },
        );
        assert_eq!((after.rows_f1, after.cols_f2), (rows, cols));
        assert!(apex(&after, &artifact).2.abs() < 0.05 * apex(&before, &artifact).2);
        for p in &pair {
            let (i, j, v) = apex(&after, p);
            assert_within_one_bin(&after, p, (i, j), "symmetric pair");
            assert!(
                v > 0.7 * apex(&before, p).2,
                "{rows}x{cols}: {v} vs {}",
                apex(&before, p).2
            );
        }
        if rows == cols {
            let n = rows;
            for i in 0..n {
                for j in 0..n {
                    let (here, there) = (before.real[i * n + j], before.real[j * n + i]);
                    let want = here.abs().min(there.abs()).copysign(here);
                    assert!((after.real[i * n + j] - want).abs() < 1e-12);
                }
            }
        }
    }
}

// ------------------------------------------------------------------------- linear prediction

/// Depth of the dip between two peaks along F1: `1 - valley / lower peak` (0 = unresolved).
fn dip(s: &Processed2D, a: &Peak, b: &Peak) -> f64 {
    let j = nearest(&s.f2_ppm_axis, a.f2_ppm);
    let at = |i: usize| s.real[i * s.cols_f2 + j];
    let (ia, ib) = (
        nearest(&s.f1_ppm_axis, a.f1_ppm),
        nearest(&s.f1_ppm_axis, b.f1_ppm),
    );
    let (lo, hi) = (ia.min(ib), ia.max(ib));
    let valley = (lo..=hi).map(at).fold(f64::INFINITY, f64::min);
    1.0 - valley / at(ia).min(at(ib))
}

fn f1_half_height_width(s: &Processed2D, p: &Peak) -> usize {
    let (i, j, v) = apex(s, p);
    let above = |i: &usize| s.real[i * s.cols_f2 + j] > 0.5 * v;
    (i..s.rows_f1).take_while(above).count() + (0..i).rev().take_while(above).count()
}

#[test]
fn burg_linear_prediction_resolves_peaks_that_the_short_t1_merges() {
    // 48 increments over 160 ppm with a cosine-squared window show a pair 3 ppm apart as one hump.
    let (a, b) = (peak(7.2, 60.0, 1.0), peak(7.2, 63.0, 1.0));
    let recipe = DspRecipe2D {
        f1_zf_size: Some(512),
        ..cosine_squared()
    };
    let predicted = DspRecipe2D {
        f1_linear_prediction_points: 48,
        ..recipe.clone()
    };
    let mut raw = acquire(QuadMode2D::StatesTppi, &[a, b], 48, 128, F2, F1, 0.0);
    Noise(11).add_to(&mut raw, 0.01);
    let (plain, lp) = (process(&raw, &recipe), process(&raw, &predicted));
    assert!(
        dip(&plain, &a, &b) < 0.01,
        "pair must start unresolved: {}",
        dip(&plain, &a, &b)
    );
    assert!(
        dip(&lp, &a, &b) > 0.5,
        "pair still merged after prediction: {}",
        dip(&lp, &a, &b)
    );
    for p in [&a, &b] {
        let (i, j, v) = apex(&lp, p);
        assert!(v > 0.0);
        assert_within_one_bin(&lp, p, (i, j), "resolved pair");
    }

    // A lone peak must get narrower, stay put, and not split.
    let lone = peak(7.2, 47.3, 1.0);
    let mut raw = acquire(QuadMode2D::StatesTppi, &[lone], 48, 128, F2, F1, 0.0);
    Noise(12).add_to(&mut raw, 0.01);
    let (plain, lp) = (process(&raw, &recipe), process(&raw, &predicted));
    let (w0, w1) = (
        f1_half_height_width(&plain, &lone),
        f1_half_height_width(&lp, &lone),
    );
    assert!((w1 as f64) < 0.7 * w0 as f64, "width {w0} -> {w1} points");
    let (i, j, v) = global_apex(&lp);
    assert_within_one_bin(&lp, &lone, (i, j), "lone peak after prediction");
    let side = (0..lp.rows_f1)
        .filter(|r| r.abs_diff(i) > 2 * w0)
        .map(|r| lp.real[r * lp.cols_f2 + j].abs());
    assert!(
        side.fold(0.0, f64::max) < 0.05 * v,
        "prediction created a spurious peak"
    );
}

#[test]
fn linear_prediction_is_bounded_and_survives_degenerate_columns() {
    let p = [peak(7.313, 41.77, 1.0)];
    for quad in ALL_MODES {
        let raw = acquire(quad, &p, 32, 64, F2, F1, 0.0);
        let recipe = |points| DspRecipe2D {
            f1_linear_prediction_points: points,
            f1_zf_size: None,
            ..cosine_squared()
        };
        let increments = raw.rows / quad.rows_per_increment();
        let (double, excess) = (
            process(&raw, &recipe(increments)),
            process(&raw, &recipe(usize::MAX)),
        );
        assert_eq!(
            double.real, excess.real,
            "{quad:?}: prediction must stop at 2x"
        );
        // Zero-filling follows the predicted length.
        assert_eq!(double.rows_f1, 2 * process(&raw, &recipe(0)).rows_f1);
        let (i, j, _) = global_apex(&double);
        assert_within_one_bin(
            &double,
            &p[0],
            (i, j),
            &format!("{quad:?} noiseless prediction"),
        );
    }
    // All-zero and constant matrices have nothing to predict but must stay finite.
    for value in [0.0, 1.0] {
        let raw = RawMatrix2D {
            rows: 16,
            cols: 16,
            data: vec![Complex64::new(value, 0.0); 256],
            quad_f1: QuadMode2D::States,
            f2: F2,
            f1: F1,
            pulprog: String::new(),
        };
        let recipe = DspRecipe2D {
            f1_linear_prediction_points: 8,
            baseline_f2: true,
            baseline_f1: true,
            t1_noise_subtract: true,
            ..DspRecipe2D::default()
        };
        let s = process(&raw, &recipe);
        assert!(s.real.iter().all(|v| v.is_finite()) && s.noise_sigma.is_finite());
    }
}

// ----------------------------------------------------------------------- projections, noise

#[test]
fn projections_and_noise_match_the_matrix() {
    let peaks = [peak(7.313, 41.77, 1.0), peak(1.871, 127.31, -1.5)];
    let mut raw = acquire(QuadMode2D::EchoAntiecho, &peaks, 64, 256, F2, F1, 0.0);
    Noise(5).add_to(&mut raw, 0.05);
    let s = process(&raw, &cosine_squared());
    for j in 0..s.cols_f2 {
        let column = || s.real.iter().skip(j).step_by(s.cols_f2);
        let sky = column().fold(0.0, |m: f64, v| m.max(v.abs()));
        let sum: f64 = column().sum();
        assert_eq!(s.f2_sky_proj[j], sky);
        assert!((s.f2_sum_proj[j] - sum).abs() < 1e-9);
    }
    for i in 0..s.rows_f1 {
        let row = &s.real[i * s.cols_f2..][..s.cols_f2];
        assert_eq!(
            s.f1_sky_proj[i],
            row.iter().fold(0.0, |m: f64, v| m.max(v.abs()))
        );
        assert!((s.f1_sum_proj[i] - row.iter().sum::<f64>()).abs() < 1e-9);
    }
    // The negative peak is the tallest, and the skyline shows it as a positive maximum.
    let top = |proj: &[f64]| {
        (0..proj.len())
            .max_by(|&a, &b| proj[a].total_cmp(&proj[b]))
            .unwrap()
    };
    assert_within_one_bin(
        &s,
        &peaks[1],
        (top(&s.f1_sky_proj), top(&s.f2_sky_proj)),
        "skyline",
    );

    // Pure noise: MAD estimate against the exact sample standard deviation.
    let mut blank = acquire(QuadMode2D::States, &[], 64, 256, F2, F1, 0.0);
    Noise(6).add_to(&mut blank, 0.05);
    let s = process(&blank, &cosine_squared());
    let rms = (s.real.iter().map(|v| v * v).sum::<f64>() / s.real.len() as f64).sqrt();
    assert!(
        (s.noise_sigma / rms - 1.0).abs() < 0.05,
        "sigma {} vs rms {rms}",
        s.noise_sigma
    );
}

// ------------------------------------------------------------------------------------ cache

#[test]
fn cache_returns_the_same_spectrum_until_any_input_changes() {
    let raw = acquire(
        QuadMode2D::States,
        &[peak(7.313, 41.77, 1.0)],
        16,
        64,
        F2,
        F1,
        0.0,
    );
    let recipe = DspRecipe2D::default();
    let mut pipe = Pipeline2D::new();
    assert_eq!(pipe.max_cache_bytes(), DEFAULT_MAX_CACHE_2D_BYTES);
    assert_eq!(DEFAULT_MAX_CACHE_2D_BYTES, 256 * 1024 * 1024);
    let first = pipe.process(&raw, &recipe).unwrap();
    let again = pipe.process(&raw.clone(), &recipe.clone()).unwrap();
    assert!(Arc::ptr_eq(&first, &again));
    assert_eq!((pipe.cache_hits(), pipe.cached_entries()), (1, 1));
    assert_eq!(pipe.cached_bytes(), first.estimated_bytes());

    let mut raws = Vec::new();
    let mut vary = |edit: &dyn Fn(&mut RawMatrix2D)| {
        let mut r = raw.clone();
        edit(&mut r);
        raws.push(r);
    };
    vary(&|r| r.data[17].im += 1e-9);
    vary(&|r| r.quad_f1 = QuadMode2D::StatesTppi);
    vary(&|r| r.quad_f1 = QuadMode2D::EchoAntiecho);
    vary(&|r| r.pulprog = "hsqcedetgp".to_owned());
    vary(&|r| r.f2.carrier_ppm += 1e-6);
    vary(&|r| r.f1.sw_hz += 1e-3);
    vary(&|r| r.f1.sf_mhz += 1e-6);
    vary(&|r| r.f1.reversed = true);
    vary(&|r| (r.rows, r.cols) = (r.cols, r.rows));

    let mut recipes = Vec::new();
    let mut vary = |edit: &dyn Fn(&mut DspRecipe2D)| {
        let mut r = recipe.clone();
        edit(&mut r);
        recipes.push(r);
    };
    vary(&|r| r.f2_apod = Apodization2D::Sine { shift_deg: 90.0 });
    vary(&|r| r.f1_apod = Apodization2D::Sine { shift_deg: 90.0 });
    vary(&|r| r.f1_apod = Apodization2D::Qsine { shift_deg: 60.0 });
    vary(&|r| r.f2_zf_size = Some(64));
    vary(&|r| r.f1_zf_size = Some(64));
    vary(&|r| r.f1_linear_prediction_points = 8);
    vary(&|r| r.f2_ph0_deg = 1.0);
    vary(&|r| r.f2_ph1_deg = 1.0);
    vary(&|r| r.f2_pivot_frac = 1.0);
    vary(&|r| r.f1_ph0_deg = 1.0);
    vary(&|r| r.f1_ph1_deg = 1.0);
    vary(&|r| r.f1_pivot_frac = 1.0);
    vary(&|r| r.magnitude_mode = true);
    vary(&|r| r.t1_noise_subtract = true);
    vary(&|r| r.baseline_f2 = true);
    vary(&|r| r.baseline_f1 = true);
    vary(&|r| r.group_delay_f2 = 1.0);
    vary(&|r| r.fcor_f1 = 1.0);

    let mut hashes = std::collections::HashSet::from([first.recipe_hash]);
    for r in &raws {
        assert!(
            hashes.insert(pipe.process(r, &recipe).unwrap().recipe_hash),
            "raw change missed the key"
        );
    }
    for r in &recipes {
        assert!(
            hashes.insert(pipe.process(&raw, r).unwrap().recipe_hash),
            "{r:?} missed the key"
        );
    }
    assert_eq!(pipe.cache_hits(), 1, "every variation must be recomputed");
    // Homonuclear axes are needed to vary the last flag.
    let homonuclear = RawMatrix2D { f1: F2, ..raw };
    let symmetrized = DspRecipe2D {
        symmetrize_homonuclear: true,
        ..recipe.clone()
    };
    let a = pipe.process(&homonuclear, &recipe).unwrap().recipe_hash;
    assert_ne!(
        a,
        pipe.process(&homonuclear, &symmetrized)
            .unwrap()
            .recipe_hash
    );

    pipe.clear_cache();
    assert_eq!((pipe.cached_bytes(), pipe.cached_entries()), (0, 0));
}

#[test]
fn cache_evicts_least_recently_used_within_its_byte_cap() {
    let raw = acquire(
        QuadMode2D::States,
        &[peak(7.313, 41.77, 1.0)],
        16,
        32,
        F2,
        F1,
        0.0,
    );
    let recipe = |ph0: f64| DspRecipe2D {
        f2_ph0_deg: ph0,
        ..DspRecipe2D::default()
    };
    let size = process(&raw, &recipe(0.0)).estimated_bytes();
    assert!(size >= 32 * 64 * 8);

    let mut pipe = Pipeline2D::with_max_cache_bytes(2 * size + size / 2);
    let a = pipe.process(&raw, &recipe(0.0)).unwrap();
    pipe.process(&raw, &recipe(1.0)).unwrap();
    pipe.process(&raw, &recipe(0.0)).unwrap(); // refresh the older entry
    pipe.process(&raw, &recipe(2.0)).unwrap(); // evicts recipe(1.0)
    assert_eq!((pipe.cached_entries(), pipe.cached_bytes()), (2, 2 * size));
    assert!(Arc::ptr_eq(&a, &pipe.process(&raw, &recipe(0.0)).unwrap()));
    let hits = pipe.cache_hits();
    pipe.process(&raw, &recipe(1.0)).unwrap();
    assert_eq!(
        pipe.cache_hits(),
        hits,
        "the least recently used entry must be gone"
    );
    assert!(pipe.cached_bytes() <= pipe.max_cache_bytes());

    pipe.set_max_cache_bytes(size);
    assert_eq!((pipe.cached_entries(), pipe.cached_bytes()), (1, size));
    // A result larger than the whole budget is still returned, just not kept.
    let mut tiny = Pipeline2D::with_max_cache_bytes(size - 1);
    tiny.process(&raw, &recipe(0.0)).unwrap();
    assert_eq!((tiny.cached_entries(), tiny.cached_bytes()), (0, 0));
}

// ------------------------------------------------------------------------- sizes and errors

#[test]
fn output_sizes_are_clamped_powers_of_two() {
    let p = [peak(7.313, 41.77, 1.0)];
    let raw = acquire(QuadMode2D::States, &p, 20, 50, F2, F1, 0.0);
    let size = |f2_zf_size, f1_zf_size| {
        let s = process(
            &raw,
            &DspRecipe2D {
                f2_zf_size,
                f1_zf_size,
                ..DspRecipe2D::default()
            },
        );
        (s.cols_f2, s.rows_f1)
    };
    assert_eq!(size(None, None), (128, 64));
    assert_eq!(size(Some(300), Some(65)), (512, 128));
    assert_eq!(size(Some(0), Some(1)), (2, 2));
    assert_eq!(size(Some(usize::MAX), Some(16)), (MAX_F2_POINTS, 16));
    assert_eq!(size(Some(16), Some(usize::MAX)), (16, MAX_F1_POINTS));
    let tppi = acquire(QuadMode2D::Tppi, &p, 20, 50, F2, F1, 0.0);
    let s = process(&tppi, &DspRecipe2D::default());
    assert_eq!(
        (s.cols_f2, s.rows_f1),
        (128, 64),
        "40 TPPI rows are 20 complex increments"
    );
}

#[test]
fn degenerate_matrices_do_not_panic() {
    let busy = DspRecipe2D {
        f1_linear_prediction_points: 5,
        t1_noise_subtract: true,
        symmetrize_homonuclear: true,
        baseline_f2: true,
        baseline_f1: true,
        f2_apod: Apodization2D::Sine { shift_deg: 0.0 },
        ..DspRecipe2D::default()
    };
    for quad in ALL_MODES {
        for (rows, cols) in [(2, 1), (2, 2), (3, 5), (7, 3), (9, 1)] {
            for zf in [None, Some(0), Some(4)] {
                let raw = RawMatrix2D {
                    rows,
                    cols,
                    data: vec![Complex64::new(1.0, -0.5); rows * cols],
                    quad_f1: quad,
                    f2: F2,
                    f1: F2,
                    pulprog: String::new(),
                };
                let s = process(
                    &raw,
                    &DspRecipe2D {
                        f2_zf_size: zf,
                        f1_zf_size: zf,
                        ..busy.clone()
                    },
                );
                assert!(s.real.iter().all(|v| v.is_finite()));
            }
        }
    }
}

type Edit = fn(&mut RawMatrix2D, &mut DspRecipe2D);

#[test]
fn invalid_input_is_reported_as_an_error() {
    let good = acquire(
        QuadMode2D::States,
        &[peak(7.313, 41.77, 1.0)],
        8,
        16,
        F2,
        F1,
        0.0,
    );
    let recipe = DspRecipe2D::default();
    let mut pipe = Pipeline2D::new();
    let mut fail = |edit: &dyn Fn(&mut RawMatrix2D, &mut DspRecipe2D)| {
        let (mut raw, mut recipe) = (good.clone(), recipe.clone());
        edit(&mut raw, &mut recipe);
        pipe.process(&raw, &recipe).expect_err("must be rejected")
    };

    let empty: [Edit; 3] = [|r, _| r.rows = 0, |r, _| r.cols = 0, |r, _| r.data.clear()];
    for edit in empty {
        assert!(matches!(fail(&edit), NmrDspError::EmptyInput { .. }));
    }

    let bad_parameters: [(&str, Edit); 22] = [
        ("data", |r, _| r.data.truncate(100)),
        ("data", |r, _| r.rows = usize::MAX),
        ("data", |r, _| r.data[5].re = f64::NAN),
        ("data", |r, _| r.data[5].im = f64::INFINITY),
        ("rows", |r, _| {
            r.rows = 1;
            r.data.truncate(16);
        }),
        ("f2.sw_hz", |r, _| r.f2.sw_hz = 0.0),
        ("f2.sw_hz", |r, _| {
            (r.f2.sw_hz, r.f2.sf_mhz) = (1e300, 1e-300)
        }),
        ("f2.sf_mhz", |r, _| r.f2.sf_mhz = -400.0),
        ("f1.sw_hz", |r, _| r.f1.sw_hz = f64::NAN),
        ("f1.carrier_ppm", |r, _| r.f1.carrier_ppm = f64::INFINITY),
        ("f2_apod", |_, p| {
            p.f2_apod = Apodization2D::Em { lb_hz: f64::NAN }
        }),
        ("f2_apod", |_, p| {
            p.f2_apod = Apodization2D::Sine { shift_deg: 180.0 }
        }),
        ("f1_apod", |_, p| {
            p.f1_apod = Apodization2D::Qsine { shift_deg: -1.0 }
        }),
        ("f1_apod", |_, p| {
            p.f1_apod = Apodization2D::Qsine {
                shift_deg: f64::NAN,
            }
        }),
        ("f2_ph0_deg", |_, p| p.f2_ph0_deg = f64::NAN),
        ("f1_ph1_deg", |_, p| p.f1_ph1_deg = f64::INFINITY),
        ("group_delay_f2", |_, p| {
            p.group_delay_f2 = f64::NEG_INFINITY
        }),
        ("fcor_f1", |_, p| p.fcor_f1 = -0.01),
        ("fcor_f1", |_, p| p.fcor_f1 = 2.01),
        ("fcor_f1", |_, p| p.fcor_f1 = f64::NAN),
        ("fcor_f1", |_, p| p.fcor_f1 = f64::INFINITY),
        ("symmetrize_homonuclear", |_, p| {
            p.symmetrize_homonuclear = true
        }),
    ];
    for (expected, edit) in bad_parameters {
        match fail(&edit) {
            NmrDspError::InvalidParameter { param, .. } => assert_eq!(param, expected),
            other => panic!("{expected}: unexpected {other:?}"),
        }
    }

    // Finite samples whose transform overflows.
    let err = fail(&|r, _| r.data.fill(Complex64::new(1e308, 0.0)));
    assert!(matches!(err, NmrDspError::Numerical { .. }), "{err:?}");
    assert_eq!(
        (pipe.cached_entries(), pipe.cache_hits()),
        (0, 0),
        "failures are never cached"
    );
}

#[test]
fn fcor_f1_half_suppresses_f1_baseline_ridge() {
    // A one-sided causal F1 FID starting at t1 = 0 has a discrete Fourier transform DC pedestal
    // of +0.5 * s[0] across the entire F1 column unless the first increment is scaled by 0.5
    // (Bruker FCOR = 0.5, Otting et al. 1986).
    let p = peak(7.313, 41.77, 1.0);
    assert!((DspRecipe2D::default().fcor_f1 - 0.5).abs() < 1e-15);

    for quad in [
        QuadMode2D::States,
        QuadMode2D::StatesTppi,
        QuadMode2D::EchoAntiecho,
        QuadMode2D::Tppi,
    ] {
        let raw = acquire(quad, &[p], 64, 256, F2, F1, 0.0);
        let unscaled = process(
            &raw,
            &DspRecipe2D {
                f1_apod: Apodization2D::Qsine { shift_deg: 90.0 },
                fcor_f1: 1.0,
                ..cosine_squared()
            },
        );
        let scaled = process(
            &raw,
            &DspRecipe2D {
                f1_apod: Apodization2D::Qsine { shift_deg: 90.0 },
                fcor_f1: 0.5,
                ..cosine_squared()
            },
        );

        let (i, j, v_scaled) = global_apex(&scaled);
        assert_within_one_bin(&scaled, &p, (i, j), &format!("{quad:?} fcor_f1=0.5 peak"));
        assert!(v_scaled > 0.0, "{quad:?}: peak must remain positive");

        // Measure the constant off-peak F1 baseline offset far from the peak row.
        let far_mean = |s: &Processed2D| -> f64 {
            let vals: Vec<f64> = (0..s.rows_f1)
                .filter(|&r| r.abs_diff(i) > 32)
                .map(|r| s.real[r * s.cols_f2 + j])
                .collect();
            vals.iter().sum::<f64>() / vals.len() as f64
        };
        let offset_unscaled = far_mean(&unscaled);
        let offset_scaled = far_mean(&scaled);
        assert!(
            offset_unscaled > 0.01 * v_scaled,
            "{quad:?}: expected visible positive F1 ridge with fcor_f1=1.0, got {offset_unscaled}"
        );
        assert!(
            offset_scaled.abs() < 0.05 * offset_unscaled.abs(),
            "{quad:?}: fcor_f1=0.5 failed to suppress F1 ridge: {offset_unscaled} -> {offset_scaled}"
        );
    }
}

#[test]
fn recipe_round_trips_through_json() {
    let recipe = DspRecipe2D {
        f2_apod: Apodization2D::Em { lb_hz: 1.5 },
        f1_zf_size: Some(1024),
        magnitude_mode: true,
        fcor_f1: 1.0,
        ..DspRecipe2D::default()
    };
    let json = serde_json::to_string(&recipe).unwrap();
    assert_eq!(serde_json::from_str::<DspRecipe2D>(&json).unwrap(), recipe);

    // Backwards compatibility: JSON omitting `fcor_f1` defaults to 0.5.
    let mut val: serde_json::Value = serde_json::from_str(&json).unwrap();
    val.as_object_mut().unwrap().remove("fcor_f1");
    let decoded: DspRecipe2D = serde_json::from_value(val).unwrap();
    assert!((decoded.fcor_f1 - 0.5).abs() < 1e-15);
}

#[test]
fn red04_burg_lp_survives_subnormal_and_huge_columns_and_canonical_zero_cache_keys() {
    // RED-04 P1-1: Tiny columns (~1e-156, 1e-310) and large columns (~1e153) must never
    // overflow `-2.0 / energy` to `-inf`/`NaN` or lose Burg LP scale invariance.
    let p = peak(5.2, 40.0, 1.0);
    let base_raw = acquire(QuadMode2D::States, &[p], 32, 64, F2, F1, 0.0);
    let lp_recipe = DspRecipe2D {
        f1_linear_prediction_points: 16,
        f1_zf_size: Some(128),
        f2_zf_size: Some(64),
        ..cosine_squared()
    };

    for scale in [1e-156_f64, 1e-310_f64, 1e153_f64] {
        let mut raw = base_raw.clone();
        for z in &mut raw.data {
            *z *= scale;
        }
        let out = Pipeline2D::new()
            .process(&raw, &lp_recipe)
            .unwrap_or_else(|e| panic!("scale={scale:e} failed: {e}"));
        assert!(
            out.real.iter().all(|v| v.is_finite()),
            "scale={scale:e} produced non-finite output"
        );
        assert!(out.f1_sum_proj.iter().all(|v| v.is_finite()));
        assert!(out.f2_sum_proj.iter().all(|v| v.is_finite()));
    }

    // RED-04 P2-3: Right-edge ppm overflow rejected in AxisParams2D::validate
    // (left = -1.5e308 + 0.5e308 = -1.0e308 is finite, right = -1.5e308 - 0.5e308 = -inf).
    let bad_axis = AxisParams2D::new(1e308, 1.0, -1.5e308);
    let mut bad_raw = base_raw.clone();
    bad_raw.f2 = bad_axis;
    assert!(matches!(
        Pipeline2D::new().process(&bad_raw, &cosine_squared()),
        Err(NmrDspError::InvalidParameter { .. })
    ));

    // RED-04 P2-4: -0.0 and +0.0 produce identical BLAKE3 cache keys.
    let mut pipe = Pipeline2D::new();
    let r_pos = DspRecipe2D {
        f2_ph0_deg: 0.0,
        f1_ph0_deg: 0.0,
        group_delay_f2: 0.0,
        ..cosine_squared()
    };
    let r_neg = DspRecipe2D {
        f2_ph0_deg: -0.0,
        f1_ph0_deg: -0.0,
        group_delay_f2: -0.0,
        ..cosine_squared()
    };
    let a = pipe.process(&base_raw, &r_pos).unwrap();
    let b = pipe.process(&base_raw, &r_neg).unwrap();
    assert_eq!(a.recipe_hash, b.recipe_hash);
    assert_eq!(pipe.cached_entries(), 1);
    assert_eq!(pipe.cache_hits(), 1);
}

#[test]
fn bh3_p1_1_from_bruker2d_baseopt_already_shifted_avoids_double_shift() {
    use spectra_io::bruker2d::{
        Bruker2D, Experiment2DType, FnMode2D, IndirectAcquisitionParams, Ser2D,
    };
    use spectra_io::{AcquisitionParams, ParamSet};

    let acqus_raw = ParamSet::parse(
        "##$TD= 512\n##$DTYPA= 0\n##$BYTORDA= 0\n##$NC= 0\n##$SW= 12.0\n##$SW_h= 6000.0\n\
         ##$SFO1= 500.132\n##$BF1= 500.130\n##$O1= 2000.0\n##$DIGMOD= 3\n##$GRPDLY= 67.984\n\
         ##$NUC1= <1H>\n##$PULPROG= <hsqcetgp>\n##END=\n",
    );
    let acqus = AcquisitionParams::from_params(&acqus_raw).expect("acqus");
    let acqu2s_raw = ParamSet::parse(
        "##$TD= 4\n##$SW= 160.0\n##$SW_h= 20000.0\n##$SFO1= 125.77\n##$BF1= 125.76\n\
         ##$NUC1= <13C>\n##$FnMODE= 5\n##END=\n",
    );
    let acqu2s = IndirectAcquisitionParams::from_params(&acqu2s_raw).expect("acqu2s");

    let build_exp = |row0: Vec<Complex64>| {
        let cols = row0.len();
        let mut data = Vec::with_capacity(4 * cols);
        for _ in 0..4 {
            data.extend_from_slice(&row0);
        }
        Bruker2D {
            dir: std::path::PathBuf::new(),
            acqus: acqus.clone(),
            acqus_raw: acqus_raw.clone(),
            acqu2s: acqu2s.clone(),
            acqu2s_raw: acqu2s_raw.clone(),
            fn_mode: FnMode2D::StatesTppi,
            experiment_type: Experiment2DType::HSQC,
            ser: Some(Ser2D {
                rows_f1: 4,
                cols_f2: cols,
                declared_rows_f1: 4,
                data,
            }),
            processed: None,
            processed_2ri: None,
            processed_2ir: None,
            processed_2ii: None,
            procs: None,
            proc2s: None,
            procno: None,
            warnings: Vec::new(),
            fn_type: None,
            nus_schedule: None,
            nus_amount_pct: None,
            in0_s: None,
            initial_delay_half_dwell: false,
        }
    };

    // Already-shifted baseopt (DIGMOD == 3): impulse peak at index 0 -> effective_grpdly == 0.0.
    let mut shifted_row = vec![Complex64::new(0.0, 0.0); 256];
    for (k, z) in shifted_row.iter_mut().enumerate() {
        *z = Complex64::new((-0.05 * k as f64).exp(), 0.0);
    }
    let exp_shifted = build_exp(shifted_row);
    let (_, recipe_shifted) =
        RawMatrix2D::from_bruker2d(&exp_shifted).expect("from_bruker2d shifted baseopt");
    assert_eq!(recipe_shifted.group_delay_f2, 0.0);
    assert_eq!(recipe_shifted.f2_ph0_deg, 0.0);

    // Unshifted DIGMOD == 3: impulse peak at index 68 -> retains GRPDLY = 67.984.
    let mut unshifted_row = vec![Complex64::new(1e-4, 0.0); 256];
    for (idx, z) in unshifted_row.iter_mut().skip(68).enumerate() {
        *z = Complex64::new((-0.05 * idx as f64).exp(), 0.0);
    }
    let exp_unshifted = build_exp(unshifted_row);
    let (_, recipe_unshifted) =
        RawMatrix2D::from_bruker2d(&exp_unshifted).expect("from_bruker2d unshifted baseopt");
    assert!((recipe_unshifted.group_delay_f2 - 67.984).abs() < 1e-12);
    assert!((recipe_unshifted.f2_ph0_deg - (-180.0 * 67.984)).abs() < 1e-9);
}

#[test]
fn f1_lp_enabled_config_sharpens_16_increment_2d_spectrum_and_invalidates_hash() {
    let lone = peak(7.2, 47.3, 1.0);
    let raw = acquire(QuadMode2D::StatesTppi, &[lone], 16, 64, F2, F1, 0.0);
    let plain_recipe = DspRecipe2D {
        f2_zf_size: Some(128),
        f1_zf_size: Some(256),
        ..DspRecipe2D::default()
    };
    let lp_recipe = DspRecipe2D {
        f1_lp_enabled: true,
        f1_lp_order: 8,
        f1_lp_points: 16,
        ..plain_recipe.clone()
    };

    let mut pipe = Pipeline2D::new();
    let plain = pipe.process(&raw, &plain_recipe).unwrap();
    let lp = pipe.process(&raw, &lp_recipe).unwrap();

    assert_ne!(plain.recipe_hash, lp.recipe_hash);
    assert!(lp.real.iter().all(|v| v.is_finite()));
    let w_plain = f1_half_height_width(&plain, &lone);
    let w_lp = f1_half_height_width(&lp, &lone);
    assert!(
        w_lp < w_plain,
        "f1_lp_enabled must sharpen 16-increment F1 peak width ({w_plain} -> {w_lp})"
    );
    let (i, j, _) = global_apex(&lp);
    assert_within_one_bin(&lp, &lone, (i, j), "f1_lp_enabled peak");
}

/// Compared with TopSpin's `2rr`: QF and echo-antiecho data from Bruker run backwards in F1.
#[test]
fn bruker_f1_direction_by_acquisition_mode() {
    for (mode, reversed) in [
        (QuadMode2D::MagnitudeQF, true),
        (QuadMode2D::EchoAntiecho, true),
        (QuadMode2D::States, false),
        (QuadMode2D::StatesTppi, false),
        (QuadMode2D::Tppi, false),
    ] {
        assert_eq!(mode.bruker_f1_reversed(), reversed, "{mode:?}");
        let turned = if mode == QuadMode2D::EchoAntiecho { -90.0 } else { 0.0 };
        assert_eq!(mode.bruker_f2_ph0_offset(), turned, "{mode:?}");
    }
}

/// Whatever phase the receiver had, it is found from the peaks, also when they differ in sign.
#[test]
fn f2_phase_is_found_from_the_peaks() {
    for quad in [QuadMode2D::StatesTppi, QuadMode2D::EchoAntiecho] {
        for delay in [0.0, 70.5] {
            let peaks = [peak(7.2, 128.0, 1.0), peak(3.5, 52.0, 0.9), peak(1.3, 22.0, -0.6)];
            let mut raw = acquire(quad, &peaks, 64, 512, F2, F1, delay);
            Noise(7).add_to(&mut raw, 0.01);
            let recipe = DspRecipe2D {
                group_delay_f2: delay,
                f2_ph0_deg: -180.0 * delay,
                ..DspRecipe2D::default()
            };
            for off in [0.0, 37.0, 90.0, -120.0_f64] {
                let mut turned = raw.clone();
                let by = Complex64::from_polar(1.0, off.to_radians());
                turned.data.iter_mut().for_each(|z| *z *= by);
                let got = Pipeline2D::new()
                    .estimate_f2_phase(&turned, &recipe)
                    .unwrap()
                    .expect("there are peaks");
                // Processed with the phase that was found, it is as without the receiver's.
                let at = |raw: &RawMatrix2D, deg| {
                    process(raw, &DspRecipe2D { f2_ph0_deg: deg, ..recipe.clone() })
                };
                let (want, have) = (at(&raw, recipe.f2_ph0_deg), at(&turned, got));
                for p in &peaks {
                    let (w, h) = (apex(&want, p).2, apex(&have, p).2);
                    assert!((w - h).abs() < 0.03 * w.abs(), "{quad:?} {delay} {off}: {w} {h}");
                }
            }
        }
    }
    let raw = acquire(QuadMode2D::MagnitudeQF, &[peak(7.2, 128.0, 1.0)], 32, 256, F2, F1, 0.0);
    let none = Pipeline2D::new().estimate_f2_phase(&raw, &DspRecipe2D::default());
    assert_eq!(none.unwrap(), None);
    // Only water, whose tails say nothing.
    let raw = acquire(QuadMode2D::States, &[peak(5.0, 80.0, 1.0)], 32, 256, F2, F1, 0.0);
    let none = Pipeline2D::new().estimate_f2_phase(&raw, &DspRecipe2D::default());
    assert_eq!(none.unwrap(), None);
}

#[test]
fn f1_phase_is_found_from_the_peaks() {
    let peaks = [peak(7.2, 128.0, 1.0), peak(3.5, 52.0, 0.9), peak(1.3, 22.0, -0.6)];
    let free = DspRecipe2D { f1_phase_explicit: true, ..DspRecipe2D::default() };
    for quad in [QuadMode2D::StatesTppi, QuadMode2D::EchoAntiecho] {
        let want = process(&acquire(quad, &peaks, 64, 512, F2, F1, 0.0), &free);
        for late in [0.0, 0.1, 0.2] {
            let mut raw = acquire_late(quad, &peaks, (64, late), 512, F2, F1, 0.0);
            Noise(7).add_to(&mut raw, 0.01);
            let (ph0, ph1) =
                Pipeline2D::new().estimate_f1_phase(&raw, &free).unwrap().expect("there are peaks");
            assert!((ph1.abs() - 360.0 * late).abs() < 12.0, "{quad:?} {late}: {ph0} {ph1}");
            let have = process(&raw, &DspRecipe2D { f1_ph0_deg: ph0, f1_ph1_deg: ph1, ..free.clone() });
            for p in &peaks {
                let (w, h) = (apex(&want, p).2, apex(&have, p).2);
                assert!((w - h).abs() < 0.06 * w.abs(), "{quad:?} {late}: {w} {h}");
            }
        }
    }
    // One peak does not tell a first-order term.
    let raw = acquire(QuadMode2D::States, &peaks[..1], 64, 512, F2, F1, 0.0);
    let (ph0, ph1) = Pipeline2D::new().estimate_f1_phase(&raw, &free).unwrap().expect("a peak");
    assert!(ph0.abs() < 3.0 && ph1 == 0.0, "{ph0} {ph1}");
}

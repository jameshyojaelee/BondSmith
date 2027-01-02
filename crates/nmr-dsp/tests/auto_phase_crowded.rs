//! Automatic phase on crowded spectra with a known phase: overlapping aromatic multiplets next to
//! broad, strong alkyl signals.

use std::f64::consts::PI;

use nmr_dsp::phase::{AutoPhaseConfig, angle_diff_deg, auto_phase_with_carrier};
use nmr_dsp::FftCache;
use num_complex::Complex64;

const SF_MHZ: f64 = 400.13;
const SW_HZ: f64 = 8012.8;
const OFFSET_PPM: f64 = 16.0;

/// Small deterministic generator (xorshift).
struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }

    fn gauss(&mut self) -> f64 {
        (-2.0 * self.unit().max(1e-300).ln()).sqrt() * (2.0 * PI * self.unit()).cos()
    }
}

struct Line {
    ppm: f64,
    area: f64,
    width_hz: f64,
}

/// A singlet, doublet, triplet or quartet.
fn multiplet(lines: &mut Vec<Line>, random: &mut Random, ppm: f64, area: f64) {
    let width_hz = random.range(0.9, 2.0);
    let j = random.range(6.5, 8.0) / SF_MHZ;
    let pattern: &[f64] = match (random.unit() * 4.0) as usize {
        0 => &[1.0],
        1 => &[0.5, 0.5],
        2 => &[0.25, 0.5, 0.25],
        _ => &[0.125, 0.375, 0.375, 0.125],
    };
    for (i, share) in pattern.iter().enumerate() {
        let shift = (i as f64 - (pattern.len() - 1) as f64 / 2.0) * j;
        lines.push(Line { ppm: ppm + shift, area: area * share, width_hz });
    }
}

/// Largest phase error (degrees) over all signals of one random spectrum.
fn worst_phase_error(seed: u64) -> f64 {
    let mut random = Random(seed * 7919 + 104_729);
    for _ in 0..8 {
        random.unit();
    }
    let ph0 = random.range(-180.0, 180.0);
    let ph1 = random.range(-90.0, 90.0);
    let mut lines = Vec::new();
    for _ in 0..14 {
        let ppm = random.range(6.9, 8.0);
        multiplet(&mut lines, &mut random, ppm, 1.0);
    }
    for _ in 0..3 {
        lines.push(Line {
            ppm: random.range(1.55, 2.15),
            area: random.range(6.0, 15.0),
            width_hz: random.range(6.0, 25.0),
        });
    }
    for _ in 0..6 {
        let ppm = random.range(1.0, 4.5);
        multiplet(&mut lines, &mut random, ppm, 2.0);
    }

    let sw_ppm = SW_HZ / SF_MHZ;
    let phase_at = |ppm: f64| ph0 + ph1 * (OFFSET_PPM - ppm) / sw_ppm;
    let mut fid = vec![Complex64::new(0.0, 0.0); 32_768];
    for line in &lines {
        let hz = (line.ppm - (OFFSET_PPM - sw_ppm / 2.0)) * SF_MHZ;
        let step = Complex64::from_polar((-PI * line.width_hz / SW_HZ).exp(), 2.0 * PI * hz / SW_HZ);
        let mut z = Complex64::from_polar(line.area, phase_at(line.ppm).to_radians());
        for point in &mut fid {
            *point += z;
            z *= step;
        }
    }
    let noise = 0.6 * (-random.range(0.0, 5.0)).exp();
    for (i, point) in fid.iter_mut().enumerate() {
        *point += Complex64::new(random.gauss() * noise, random.gauss() * noise);
        *point *= (-PI * 0.3 * i as f64 / SW_HZ).exp();
    }
    fid[0] *= 0.5;

    let spectrum = FftCache::new().bruker_spectrum(&fid, 65_536);
    let cfg = AutoPhaseConfig {
        pulprog: "zg30".into(),
        solvent: "CDCl3".into(),
        temp_k: Some(298.0),
        offset_ppm: OFFSET_PPM,
        sw_hz: SW_HZ,
        sf_mhz: SF_MHZ,
        pivot_frac: 0.0,
        force_method: None,
        water_mask_ppm: None,
    };
    let found = auto_phase_with_carrier(&spectrum, &cfg, Some(6.0), &[]).params;
    lines
        .iter()
        .map(|line| {
            let at = found.ph0_deg + found.ph1_deg * (OFFSET_PPM - line.ppm) / sw_ppm;
            angle_diff_deg(at, phase_at(line.ppm)).abs()
        })
        .fold(0.0, f64::max)
}

#[test]
fn crowded_spectra_are_phased_within_five_degrees() {
    let errors: Vec<f64> = (1..=16).map(worst_phase_error).collect();
    assert!(
        errors.iter().all(|e| *e < 5.0),
        "phase error of each spectrum in degrees: {errors:.1?}"
    );
}

fn synthetic_three_peak_spectrum(td: usize, si: usize) -> Vec<Complex64> {
    let sw_ppm = SW_HZ / SF_MHZ;
    let mut fid = vec![Complex64::new(0.0, 0.0); td];
    for &(ppm, area) in &[(8.0, 5.0), (5.0, 5.0), (2.0, 5.0)] {
        let hz = (ppm - (OFFSET_PPM - sw_ppm / 2.0)) * SF_MHZ;
        let phi = (30.0 - 40.0 * (OFFSET_PPM - ppm) / sw_ppm).to_radians();
        let step = Complex64::from_polar((-PI * 1.5 / SW_HZ).exp(), 2.0 * PI * hz / SW_HZ);
        let mut z = Complex64::from_polar(area, phi);
        for point in &mut fid {
            *point += z;
            z *= step;
        }
    }
    let mut random = Random(42 * 7919 + 104_729);
    for point in &mut fid {
        *point += Complex64::new(random.gauss() * 0.02, random.gauss() * 0.02);
    }
    fid[0] *= 0.5;
    FftCache::new().bruker_spectrum(&fid, si)
}

#[test]
fn tail_refinement_stays_finite_on_late_non_finite_and_overflow_samples() {
    let base = synthetic_three_peak_spectrum(8_192, 16_384);
    let cfg = AutoPhaseConfig {
        pulprog: "zg30".into(),
        solvent: "CDCl3".into(),
        temp_k: Some(298.0),
        offset_ppm: OFFSET_PPM,
        sw_hz: SW_HZ,
        sf_mhz: SF_MHZ,
        pivot_frac: 0.0,
        force_method: None,
        water_mask_ppm: None,
    };
    for (label, idx, bad) in [
        ("inf_3_4", 12_288usize, Complex64::new(f64::INFINITY, 0.0)),
        ("neg_inf_3_4", 12_288, Complex64::new(f64::NEG_INFINITY, f64::INFINITY)),
        ("huge_1e308_3_4", 12_288, Complex64::new(1e308, 1e308)),
        ("nan_3_4", 12_288, Complex64::new(f64::NAN, 0.0)),
    ] {
        let mut spec = base.clone();
        spec[idx] = bad;
        let res = auto_phase_with_carrier(&spec, &cfg, None, &[]);
        assert!(
            res.params.ph0_deg.is_finite() && res.params.ph1_deg.is_finite(),
            "{label}: non-finite phase {:?}",
            res.params
        );
    }
}

#[test]
fn tail_refinement_does_not_overflow_on_tiny_sw_hz() {
    let spec = synthetic_three_peak_spectrum(2_048, 4_096);
    let cfg = AutoPhaseConfig {
        pulprog: "zg30".into(),
        solvent: "CDCl3".into(),
        temp_k: Some(298.0),
        offset_ppm: OFFSET_PPM,
        sw_hz: 1e-20,
        sf_mhz: SF_MHZ,
        pivot_frac: 0.0,
        force_method: None,
        water_mask_ppm: None,
    };
    let res = auto_phase_with_carrier(&spec, &cfg, None, &[]);
    assert!(
        res.params.ph0_deg.is_finite() && res.params.ph1_deg.is_finite(),
        "tiny sw_hz produced non-finite phase {:?}",
        res.params
    );
}

/// One line far stronger than all others (water) tells nothing about the slope of the phase, and
/// the weak signals away from it must not be turned.
#[test]
fn single_strong_line_keeps_weak_signals_upright() {
    let n = 65_536usize;
    for seed in 1..=6u64 {
        let mut random = Random(seed * 7919 + 104_729);
        for _ in 0..8 {
            random.unit();
        }
        let true_ph0 = random.range(-170.0, 170.0);
        let water = random.range(4.0, 7.0);
        let mut lines = vec![Line { ppm: water, area: 3000.0, width_hz: 6.0 }];
        for ppm in [0.6, 0.9, 1.3, 7.9, 8.4] {
            multiplet(&mut lines, &mut random, ppm, 1.0);
        }
        let turn = Complex64::from_polar(1.0, true_ph0.to_radians());
        let hz = |k: usize| SW_HZ * k as f64 / n as f64;
        let spec: Vec<Complex64> = (0..n)
            .map(|k| {
                let z: Complex64 = lines
                    .iter()
                    .map(|l| {
                        let d = (hz(k) - (OFFSET_PPM - l.ppm) * SF_MHZ) / (0.5 * l.width_hz);
                        Complex64::new(1.0, -d) * (l.area / l.width_hz / (1.0 + d * d))
                    })
                    .sum();
                z * turn + Complex64::new(random.gauss(), random.gauss()) * 0.002
            })
            .collect();
        let cfg = AutoPhaseConfig {
            pulprog: "zg30".into(),
            solvent: "CDCl3".into(),
            temp_k: Some(298.0),
            offset_ppm: OFFSET_PPM,
            sw_hz: SW_HZ,
            sf_mhz: SF_MHZ,
            pivot_frac: 0.0,
            force_method: None,
            water_mask_ppm: None,
        };
        let found = auto_phase_with_carrier(&spec, &cfg, None, &[]).params;
        for l in &lines {
            let x = (OFFSET_PPM - l.ppm) * SF_MHZ / SW_HZ;
            let error = angle_diff_deg(found.ph0_deg + found.ph1_deg * x, true_ph0).abs();
            assert!(error < 12.0, "seed {seed}: {error:.1} degrees off at {:.1} ppm ({found:?})", l.ppm);
        }
    }
}
